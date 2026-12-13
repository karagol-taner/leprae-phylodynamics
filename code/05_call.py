import os, sys, csv, json, shutil, subprocess, concurrent.futures
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

NCPU = max(1, os.cpu_count() or 2)


def run_pipe(cmd):
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed (exit {r.returncode}): {cmd}\n{r.stderr[-3000:]}")
    return r.stdout


def atomic_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = f"{dst}.tmp.{os.getpid()}"
    shutil.copyfile(src, tmp)
    os.replace(tmp, dst)


def build_callable_bed(excluded_bed_path, out_callable_bed_path):
    raw = []
    with open(excluded_bed_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            a, b = int(parts[1]), int(parts[2])
            if b > a:
                raw.append((max(0, a), min(cfg.REF_LENGTH, b)))
    raw.sort()
    merged = []
    for a, b in raw:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))

    callable_iv = []
    cur = 0
    for a, b in merged:
        if a > cur:
            callable_iv.append((cur, a))
        cur = max(cur, b)
    if cur < cfg.REF_LENGTH:
        callable_iv.append((cur, cfg.REF_LENGTH))

    excl_bp = sum(b - a for a, b in merged)
    call_bp = sum(b - a for a, b in callable_iv)
    if excl_bp + call_bp != cfg.REF_LENGTH or call_bp <= 0:
        cfg.die(f"callable complement check failed: excl={excl_bp}, call={call_bp}, ref={cfg.REF_LENGTH}")

    with open(out_callable_bed_path, "w") as out:
        for a, b in callable_iv:
            out.write(f"{cfg.REF_ACCESSION}\t{a}\t{b}\n")
    return call_bp, len(callable_iv)


def stage_ref_and_callable_bed(bed_drive):
    ref_dir = f"{cfg.SCRATCH}/ref"
    os.makedirs(ref_dir, exist_ok=True)
    local_ref = f"{ref_dir}/{os.path.basename(cfg.REF)}"
    for ext in ("", ".fai"):
        src = cfg.REF + ext
        dst = local_ref + ext
        if os.path.exists(src) and (not os.path.exists(dst) or os.path.getsize(dst) != os.path.getsize(src)):
            shutil.copyfile(src, dst)
    if not os.path.exists(local_ref + ".fai"):
        run_pipe(f"samtools faidx '{local_ref}'")
    local_callable = f"{ref_dir}/callable.bed"
    call_bp, n_iv = build_callable_bed(bed_drive, local_callable)
    return local_ref, local_callable, call_bp, n_iv


def format_call_cmd(mode, local_ref, bed_path, local_bam, local_bcf, region_cap=None):
    reg_opt = f"-r {region_cap}" if region_cap else ""
    base_mp = (
        f"bcftools mpileup -Ou -f '{local_ref}' -q {cfg.MIN_MAPQ} -Q {cfg.MIN_BASEQ} "
        f"-a FORMAT/AD,FORMAT/DP --max-depth 500"
    )
    call_part = f"bcftools call -m --ploidy 1 --skip-variants indels -Ob -o '{local_bcf}'"
    if mode == "mpileup_R":
        return f"{base_mp} -R '{bed_path}' '{local_bam}' | {call_part}"
    if mode == "mpileup_T":
        return f"{base_mp} -T '{bed_path}' '{local_bam}' | {call_part}"
    if mode == "view_R":
        return f"{base_mp} {reg_opt} '{local_bam}' | bcftools view -Ou -R '{bed_path}' | {call_part}"
    raise ValueError(f"unknown mode: {mode}")


def select_calling_mode(sample_bam_drive, local_ref):
    pwork = f"{cfg.SCRATCH}/probe_call"
    shutil.rmtree(pwork, ignore_errors=True)
    os.makedirs(pwork, exist_ok=True)
    lbam = f"{pwork}/probe.bam"
    shutil.copyfile(sample_bam_drive, lbam)
    if os.path.exists(sample_bam_drive + ".bai"):
        shutil.copyfile(sample_bam_drive + ".bai", lbam + ".bai")
    else:
        run_pipe(f"samtools index '{lbam}'")

    pbed = f"{pwork}/probe_callable.bed"
    with open(pbed, "w") as fh:
        fh.write(f"{cfg.REF_ACCESSION}\t0\t5000\n{cfg.REF_ACCESSION}\t6000\t10000\n")

    errors = []
    for mode in ("mpileup_R", "mpileup_T", "view_R"):
        pbcf = f"{pwork}/probe_{mode}.bcf"
        cmd = format_call_cmd(
            mode, local_ref, pbed, lbam, pbcf,
            region_cap=f"{cfg.REF_ACCESSION}:1-10000" if mode == "view_R" else None,
        )
        r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(pbcf) or os.path.getsize(pbcf) == 0:
            errors.append(f"{mode}: exit={r.returncode} stderr={r.stderr.strip()[-300:]}")
            continue
        q = subprocess.run(["bcftools", "query", "-f", "%POS\n", pbcf], capture_output=True, text=True)
        if q.returncode != 0:
            errors.append(f"{mode}: query exit={q.returncode}")
            continue
        pos_list = [int(x) for x in q.stdout.splitlines() if x.strip()]
        in_gap = [p for p in pos_list if 5001 <= p <= 6000 or p > 10000 or p < 1]
        has_left = any(1 <= p <= 5000 for p in pos_list)
        has_right = any(6001 <= p <= 10000 for p in pos_list)
        if has_left and has_right and not in_gap:
            shutil.rmtree(pwork, ignore_errors=True)
            return mode
        errors.append(
            f"{mode}: unexpected probe positions count={len(pos_list)} left={has_left} right={has_right} gap={len(in_gap)}"
        )

    shutil.rmtree(pwork, ignore_errors=True)
    cfg.die("all bcftools calling modes failed probe:\n  " + "\n  ".join(errors))


def require_validated():
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))


def call_one(idx, total, ind, local_ref, local_callable, mode):
    bam_drive = cfg.need(f"{cfg.DIRS['bam']}/{ind}.final.bam", f"alignment for {ind}")
    out_drive = f"{cfg.DIRS['vcf']}/{ind}.allsites.bcf"
    csi_drive = out_drive + ".csi"
    if os.path.exists(out_drive) and os.path.getsize(out_drive) > 0 and os.path.exists(csi_drive) and os.path.getsize(csi_drive) > 0:
        return out_drive

    print(f"[{idx}/{total}] calling all-sites BCF for {ind} ...", flush=True)
    work = f"{cfg.SCRATCH}/call_{ind}"
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)

    local_bam = f"{work}/{ind}.final.bam"
    shutil.copyfile(bam_drive, local_bam)
    if os.path.exists(bam_drive + ".bai"):
        shutil.copyfile(bam_drive + ".bai", local_bam + ".bai")
    else:
        run_pipe(f"samtools index '{local_bam}'")

    local_bcf = f"{work}/{ind}.allsites.bcf"
    run_pipe(format_call_cmd(mode, local_ref, local_callable, local_bam, local_bcf))
    run_pipe(f"bcftools index -f '{local_bcf}'")

    atomic_copy(local_bcf, out_drive)
    atomic_copy(local_bcf + ".csi", csi_drive)
    shutil.rmtree(work, ignore_errors=True)
    return out_drive


def main():
    cfg.mkdirs()
    os.makedirs(cfg.SCRATCH, exist_ok=True)
    require_validated()
    bed = cfg.need(f"{cfg.DIRS['mask']}/excluded.bed", "mask from 04_mask.py")
    tsv = cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohort table from 01_metadata.py")
    inds = sorted({r["individual"] for r in csv.DictReader(open(tsv), delimiter="\t")})
    local_ref, local_callable, call_bp, n_iv = stage_ref_and_callable_bed(bed)

    first_bam = cfg.need(f"{cfg.DIRS['bam']}/{inds[0]}.final.bam", f"alignment for {inds[0]}")
    mode = select_calling_mode(first_bam, local_ref)

    workers = max(1, min(8, NCPU))
    print(
        f"05_call.py calling {len(inds)} genomes across {workers} workers ({NCPU} vCPUs) "
        f"using mode={mode} ({call_bp} callable bp across {n_iv} intervals)",
        flush=True,
    )

    made = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        fut_map = {
            ex.submit(call_one, idx, len(inds), ind, local_ref, local_callable, mode): ind
            for idx, ind in enumerate(inds, 1)
        }
        for fut in concurrent.futures.as_completed(fut_map):
            ind = fut_map[fut]
            try:
                made.append(fut.result())
            except Exception as exc:
                for pending in fut_map:
                    pending.cancel()
                cfg.die(f"calling failed on {ind}: {exc}")

    if len(made) != len(inds):
        cfg.die(f"expected {len(inds)} call sets, produced {len(made)}")
    cfg.write_json("05_call.json", {
        "genomes": len(made),
        "calling_mode": mode,
        "callable_bp": call_bp,
        "callable_intervals": n_iv,
        "variants_only": False,
        "skip_indels": True,
        "min_mapq": cfg.MIN_MAPQ,
        "min_baseq": cfg.MIN_BASEQ,
        "mask": bed,
    })


if __name__ == "__main__":
    main()

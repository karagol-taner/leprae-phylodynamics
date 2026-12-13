import os, sys, csv, datetime, glob, json, re, shutil, subprocess, threading, collections, concurrent.futures
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

CIGAR_REF_OPS = set("MDN=X")
NCPU = max(1, os.cpu_count() or 2)
_PROGRESS_LOCK = threading.Lock()


def write_progress(ind, run_acc, stage):
    ts = datetime.datetime.now(datetime.timezone.utc).isoformat()
    msg = f"  [{ts[11:19]}Z] {ind}" + (f" / {run_acc}" if run_acc else "") + f": {stage}"
    print(msg, flush=True)
    with _PROGRESS_LOCK:
        try:
            p = f"{cfg.DIRS['results']}/03_progress.json"
            tmp = f"{p}.tmp.{os.getpid()}"
            with open(tmp, "w") as fh:
                json.dump({"individual": ind, "run": run_acc, "stage": stage, "updated_utc": ts}, fh, indent=2)
            os.replace(tmp, p)
        except OSError:
            pass


def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        cfg.die(f"command failed: {cmd}\n{r.stderr[-2500:]}")
    return r.stdout


def atomic_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = f"{dst}.tmp.{os.getpid()}"
    shutil.copyfile(src, tmp)
    os.replace(tmp, dst)


def bam_is_valid(path):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return False
    return subprocess.run(f"samtools quickcheck '{path}'", shell=True, capture_output=True).returncode == 0


def stage_reference():
    cfg.need(cfg.REF, "reference genome")
    ref_dir = f"{cfg.SCRATCH}/ref"
    os.makedirs(ref_dir, exist_ok=True)
    base = os.path.basename(cfg.REF)
    local_ref = f"{ref_dir}/{base}"
    for ext in ("", ".amb", ".ann", ".bwt", ".fai", ".pac", ".sa"):
        src = cfg.REF + ext
        dst = local_ref + ext
        if os.path.exists(src) and (not os.path.exists(dst) or os.path.getsize(dst) != os.path.getsize(src)):
            shutil.copyfile(src, dst)
    if not os.path.exists(local_ref + ".bwt"):
        run(f"bwa index '{local_ref}'")
    if not os.path.exists(local_ref + ".fai"):
        run(f"samtools faidx '{local_ref}'")
    return local_ref


def ref_span(cigar):
    total = 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        if op in CIGAR_REF_OPS:
            total += int(length)
    return total


def dedup_collapsed_bam(in_bam, out_bam, workdir, sort_threads=2):
    se_sam = f"{workdir}/se_raw.sam"
    pe_bam = f"{workdir}/pe_raw.bam"
    run(f"samtools view -h -F 1 '{in_bam}' > '{se_sam}'")
    pe_count = int(run(f"samtools view -c -f 1 '{in_bam}'").strip())

    headers = []
    best_se = {}
    with open(se_sam) as fh:
        for line in fh:
            if line.startswith("@"):
                headers.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            if flag & 4:
                continue
            rname, pos, cigar, qual = f[2], int(f[3]), f[5], f[10]
            end = pos + max(1, ref_span(cigar))
            is_rev = bool(flag & 16)
            key = (rname, pos, end, is_rev)
            qsum = sum(ord(ch) - 33 for ch in qual) if qual != "*" else 0
            prev = best_se.get(key)
            if prev is None or qsum > prev[0]:
                best_se[key] = (qsum, line)

    se_dedup_bam = f"{workdir}/se_dedup.bam"
    se_dedup_sam = f"{workdir}/se_dedup.sam"
    with open(se_dedup_sam, "w") as out:
        for h in headers:
            out.write(h)
        for _q, line in best_se.values():
            out.write(line)
    run(f"samtools view -b '{se_dedup_sam}' | samtools sort -@ {sort_threads} -o '{se_dedup_bam}' -")

    if pe_count > 0:
        run(f"samtools view -b -f 1 '{in_bam}' | samtools sort -n -@ {sort_threads} -o '{workdir}/pe.ns.bam' -")
        run(f"samtools fixmate -@ {sort_threads} -m '{workdir}/pe.ns.bam' '{workdir}/pe.fm.bam'")
        run(f"samtools sort -@ {sort_threads} -o '{workdir}/pe.cs.bam' '{workdir}/pe.fm.bam'")
        run(f"samtools markdup -@ {sort_threads} -r '{workdir}/pe.cs.bam' '{pe_bam}'")
        run(f"samtools merge -@ {sort_threads} -f '{out_bam}' '{se_dedup_bam}' '{pe_bam}'")
    else:
        shutil.copyfile(se_dedup_bam, out_bam)


def resolve_fastqs(acc, ind, manifest_map):
    v2_dir = f"{cfg.DIRS['fastq']}/{ind}"
    if os.path.isdir(v2_dir):
        v2_hits = sorted(
            p for p in glob.glob(f"{v2_dir}/{acc}*.fastq.gz") + glob.glob(f"{v2_dir}/{acc}*.fq.gz")
            if os.path.basename(p) in (
                f"{acc}.fastq.gz", f"{acc}_1.fastq.gz", f"{acc}_2.fastq.gz",
                f"{acc}.fq.gz", f"{acc}_1.fq.gz", f"{acc}_2.fq.gz",
            ) and os.path.getsize(p) > 0
        )
        if v2_hits:
            return v2_hits
    if acc in manifest_map:
        paths = [p for p in manifest_map[acc].split(";") if p and os.path.exists(p)]
        if paths:
            return sorted(paths)
    for d in list(cfg.LEGACY_FASTQ_DIRS):
        if not os.path.isdir(d):
            continue
        hits = sorted(
            p for p in glob.glob(f"{d}/{acc}*.fastq.gz") + glob.glob(f"{d}/{acc}*.fq.gz")
            if os.path.basename(p) in (
                f"{acc}.fastq.gz", f"{acc}_1.fastq.gz", f"{acc}_2.fastq.gz",
                f"{acc}.fq.gz", f"{acc}_1.fq.gz", f"{acc}_2.fq.gz",
            )
        )
        if hits:
            return hits
    cfg.die(f"no fastq files found for {acc} ({ind})")


def stage_fastqs(fq_paths, workdir):
    tot_in = sum(os.path.getsize(p) for p in fq_paths)
    free_b = shutil.disk_usage(workdir).free
    if tot_in <= 5 * (1024 ** 3) and free_b > max(20 * (1024 ** 3), tot_in * 6):
        staged = []
        for idx, src in enumerate(fq_paths):
            dst = f"{workdir}/in_{idx}_{os.path.basename(src)}"
            shutil.copyfile(src, dst)
            staged.append(dst)
        return staged, staged
    return fq_paths, []


def cleanup_files(paths):
    for p in paths:
        if p and os.path.exists(p):
            try:
                os.remove(p)
            except OSError:
                pass


def sanitize_fastq_one(src_path, dst_path, compress_out=False):
    is_gz = src_path.endswith(".gz")
    in_proc = (
        subprocess.Popen(["gzip", "-dc", src_path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=4 * 1024 * 1024)
        if is_gz else None
    )
    in_fh = in_proc.stdout if in_proc else open(src_path, "rb", buffering=4 * 1024 * 1024)
    dst_raw_fh = open(dst_path, "wb") if compress_out else None
    out_proc = (
        subprocess.Popen(["gzip", "-1", "-c"], stdin=subprocess.PIPE, stdout=dst_raw_fh, stderr=subprocess.DEVNULL, bufsize=4 * 1024 * 1024)
        if compress_out else None
    )
    out_fh = out_proc.stdin if out_proc else open(dst_path, "wb", buffering=4 * 1024 * 1024)

    total = 0
    bad = 0
    framing_ok = True
    early_stop = False
    reason = "ok"
    try:
        while True:
            h = in_fh.readline()
            if not h:
                break
            s = in_fh.readline()
            p = in_fh.readline()
            q = in_fh.readline()
            if not s or not p or not q:
                framing_ok = False
                early_stop = True
                reason = "truncated_record_at_eof"
                break
            if not h.startswith(b"@") or not p.startswith(b"+"):
                framing_ok = False
                early_stop = True
                reason = f"framing_error_at_record_{total + 1}"
                break
            s_clean = s.rstrip(b"\r\n")
            q_clean = q.rstrip(b"\r\n")
            total += 1
            if len(s_clean) == 0 or len(s_clean) != len(q_clean):
                bad += 1
                h_clean = h.rstrip(b"\r\n")
                out_fh.write(h_clean + b"\nN\n+\n!\n")
            else:
                out_fh.write(h + s + p + q)
    except BaseException:
        early_stop = True
        raise
    finally:
        try:
            out_fh.close()
        except OSError:
            pass
        if in_proc is not None:
            if early_stop and in_proc.poll() is None:
                in_proc.kill()
            try:
                in_proc.stdout.close()
            except OSError:
                pass
            in_rc = in_proc.wait()
        else:
            in_fh.close()
            in_rc = 0
        if out_proc is not None:
            if early_stop and out_proc.poll() is None:
                out_proc.kill()
            out_rc = out_proc.wait()
            dst_raw_fh.close()
        else:
            out_rc = 0

    if is_gz and framing_ok and in_rc != 0:
        framing_ok = False
        reason = f"gzip_decompress_exit_{in_rc}"
    if compress_out and framing_ok and out_rc != 0:
        framing_ok = False
        reason = f"gzip_compress_exit_{out_rc}"

    if not framing_ok:
        cleanup_files([dst_path])
        return False, reason, total, bad
    if total == 0:
        cleanup_files([dst_path])
        return False, "zero_records", 0, 0
    if bad / total > 0.001:
        cleanup_files([dst_path])
        return False, f"too_many_malformed_records_{bad}_of_{total}", total, bad
    return True, "ok", total, bad


def refetch_run_from_sra(acc, ind, run_work, threads):
    sra_tmp = f"{run_work}/sra_refetch"
    shutil.rmtree(sra_tmp, ignore_errors=True)
    os.makedirs(sra_tmp, exist_ok=True)
    fq_t = max(1, min(8, threads))
    write_progress(ind, acc, "sra_prefetch")
    run(f"prefetch {acc} -O '{sra_tmp}' --max-size u")
    write_progress(ind, acc, "sra_fasterq_dump")
    run(f"fasterq-dump {acc} -O '{sra_tmp}' --split-3 --skip-technical -e {fq_t} -t '{sra_tmp}'")
    p1, p2, pse = f"{sra_tmp}/{acc}_1.fastq", f"{sra_tmp}/{acc}_2.fastq", f"{sra_tmp}/{acc}.fastq"
    if os.path.exists(p1) and os.path.exists(p2):
        extracted = [p1, p2]
    elif os.path.exists(pse):
        extracted = [pse]
    else:
        produced = sorted(glob.glob(f"{sra_tmp}/{acc}*.fastq"))
        if not produced:
            cfg.die(f"fasterq-dump produced no FASTQ files for {acc}")
        extracted = produced

    dest_dir = f"{cfg.DIRS['fastq']}/{ind}"
    os.makedirs(dest_dir, exist_ok=True)
    write_progress(ind, acc, "sra_persist_clean_fastq")

    def compress_and_store(fpath):
        bn = os.path.basename(fpath)
        gz_tmp = f"{sra_tmp}/{bn}.gz"
        run(f"gzip -1 -c '{fpath}' > '{gz_tmp}'")
        atomic_copy(gz_tmp, f"{dest_dir}/{bn}.gz")
        cleanup_files([gz_tmp])
        dst_local = f"{run_work}/clean_{bn}"
        os.replace(fpath, dst_local)
        return dst_local

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(extracted))) as ex:
        local_ready = list(ex.map(compress_and_store, extracted))

    shutil.rmtree(sra_tmp, ignore_errors=True)
    return local_ready


def refetch_legacy_from_ena(acc, ind, run_work):
    dl_tsv = f"{cfg.DIRS['metadata']}/download_list.tsv"
    if not os.path.exists(dl_tsv):
        return []
    ftp_field = ""
    for r in csv.DictReader(open(dl_tsv), delimiter="\t"):
        if r["run_accession"] == acc:
            ftp_field = r.get("fastq_ftp", "")
            break
    urls = [u.strip() for u in ftp_field.split(";") if u.strip()]
    if not urls:
        return []
    ena_tmp = f"{run_work}/ena_refetch"
    shutil.rmtree(ena_tmp, ignore_errors=True)
    os.makedirs(ena_tmp, exist_ok=True)
    dest_dir = f"{cfg.DIRS['fastq']}/{ind}"
    os.makedirs(dest_dir, exist_ok=True)
    write_progress(ind, acc, "ena_https_refetch_truncated_legacy")
    local_ready = []
    for u in urls:
        https_url = u if u.startswith("http") else f"https://{u}"
        bn = os.path.basename(u)
        tmp_gz = f"{ena_tmp}/{bn}"
        r = subprocess.run(f"wget -q --tries=3 --timeout=90 -O '{tmp_gz}' '{https_url}'", shell=True)
        if r.returncode != 0 or not os.path.exists(tmp_gz) or os.path.getsize(tmp_gz) == 0:
            shutil.rmtree(ena_tmp, ignore_errors=True)
            return []
        if subprocess.run(["gzip", "-t", tmp_gz], capture_output=True).returncode != 0:
            shutil.rmtree(ena_tmp, ignore_errors=True)
            return []
        atomic_copy(tmp_gz, f"{dest_dir}/{bn}")
        dst_local = f"{run_work}/clean_{bn}"
        os.replace(tmp_gz, dst_local)
        local_ready.append(dst_local)
    shutil.rmtree(ena_tmp, ignore_errors=True)
    return sorted(local_ready)


def recover_fastqs(acc, ind, fq_drive, run_work, threads):
    is_legacy = any(not p.startswith(cfg.DIRS["fastq"]) for p in fq_drive)
    if is_legacy:
        ena_clean = refetch_legacy_from_ena(acc, ind, run_work)
        if ena_clean:
            return ena_clean

    write_progress(ind, acc, "fastq_stream_sanitize_check")
    tot_in = sum(os.path.getsize(p) for p in fq_drive)
    free_b = shutil.disk_usage(run_work).free
    compress_out = free_b < (tot_in * 8 + 10 * (1024 ** 3))
    ext = ".fastq.gz" if compress_out else ".fastq"
    targets = [f"{run_work}/sanitized_{i}_{acc}{ext}" for i in range(len(fq_drive))]

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, len(fq_drive))) as ex:
        futs = [ex.submit(sanitize_fastq_one, src, dst, compress_out) for src, dst in zip(fq_drive, targets)]
        results = [f.result() for f in futs]

    all_ok = all(r[0] for r in results)
    totals = [r[2] for r in results]
    bads = sum(r[3] for r in results)
    same_len = len(set(totals)) == 1

    if all_ok and same_len and bads > 0:
        write_progress(ind, acc, f"sanitized_{bads}_records_of_{totals[0]}")
        return targets

    cleanup_files(targets)
    reasons = "; ".join(r[1] for r in results if not r[0]) or (
        f"mate_count_mismatch_{totals}" if not same_len else "zero_len_mismatch_records_found"
    )
    write_progress(ind, acc, f"fallback_sra_refetch ({reasons})")
    return refetch_run_from_sra(acc, ind, run_work, threads)


def bwa_aln_se(reads_file, rg, out_bam, workdir, tag, local_ref, threads):
    sort_t = max(1, min(8, threads))
    sai = f"{workdir}/{tag}.sai"
    run(f"bwa aln -l 1024 -n 0.01 -o 2 -t {threads} '{local_ref}' '{reads_file}' > '{sai}'")
    run(f"bwa samse -r '{rg}' '{local_ref}' '{sai}' '{reads_file}' "
        f"| samtools view -b -F 4 -q {cfg.MIN_MAPQ} - | samtools sort -@ {sort_t} -o '{out_bam}' -")
    cleanup_files([sai, reads_file])


def align_run(acc, ind, ancient, layout, workdir, manifest_map, local_ref, threads):
    part_drive = f"{cfg.DIRS['bam']}/_part_{ind}__{acc}.bam"
    if bam_is_valid(part_drive):
        write_progress(ind, acc, "reusing_checkpointed_run_bam")
        return part_drive

    run_work = f"{workdir}/run_{acc}"
    shutil.rmtree(run_work, ignore_errors=True)
    os.makedirs(run_work, exist_ok=True)

    write_progress(ind, acc, "staging_and_trimming")
    fq_drive = resolve_fastqs(acc, ind, manifest_map)
    tot_in = sum(os.path.getsize(p) for p in fq_drive)
    fq, staged_cleanup = stage_fastqs(fq_drive, run_work)
    free_b = shutil.disk_usage(run_work).free
    uncompressed_ok = free_b > (tot_in * 6 + 8 * (1024 ** 3))

    rg = f"@RG\\tID:{acc}\\tSM:{ind}\\tPL:ILLUMINA\\tLB:{acc}"
    out_local = f"{run_work}/{acc}.bam"
    sort_t = max(1, min(8, threads))

    if ancient:
        ar_t = max(1, min(16, threads))
        gz_flag = "" if uncompressed_ok else "--gzip"
        ext = "" if uncompressed_ok else ".gz"
        pre = f"{run_work}/{acc}.ar"
        sub_bams = []
        if layout == "PAIRED" and len(fq) >= 2:
            ar_cmd = (
                f"AdapterRemoval --threads {ar_t} --file1 '{{f1}}' --file2 '{{f2}}' --basename '{pre}' "
                f"--collapse --trimns --trimqualities --minlength 30 {gz_flag}"
            ).strip()
            r_ar = subprocess.run(ar_cmd.format(f1=fq[0], f2=fq[1]), shell=True, capture_output=True, text=True)
            cleanup_files(staged_cleanup)
            if r_ar.returncode != 0:
                cleanup_files(glob.glob(f"{pre}*"))
                fq_rec = recover_fastqs(acc, ind, fq_drive, run_work, threads)
                write_progress(ind, acc, "trimming_recovered_fastq")
                if len(fq_rec) >= 2:
                    run(ar_cmd.format(f1=fq_rec[0], f2=fq_rec[1]))
                else:
                    run(f"AdapterRemoval --threads {ar_t} --file1 '{fq_rec[0]}' --basename '{pre}' "
                        f"--trimns --trimqualities --minlength 30 {gz_flag}".strip())
                cleanup_files(fq_rec)
            write_progress(ind, acc, "bwa_aln")
            for idx, cand in enumerate((
                f"{pre}.collapsed{ext}",
                f"{pre}.collapsed.truncated{ext}",
                f"{pre}.singleton.truncated{ext}",
                f"{pre}.truncated{ext}",
            )):
                if os.path.exists(cand) and os.path.getsize(cand) > 64:
                    sb = f"{run_work}/{acc}.se{idx}.bam"
                    bwa_aln_se(cand, rg, sb, run_work, f"{acc}_se{idx}", local_ref, threads)
                    sub_bams.append(sb)
            p1, p2 = f"{pre}.pair1.truncated{ext}", f"{pre}.pair2.truncated{ext}"
            if os.path.exists(p1) and os.path.exists(p2) and os.path.getsize(p1) > 64:
                s1, s2 = f"{run_work}/{acc}.p1.sai", f"{run_work}/{acc}.p2.sai"
                pb = f"{run_work}/{acc}.pe.bam"
                run(f"bwa aln -l 1024 -n 0.01 -o 2 -t {threads} '{local_ref}' '{p1}' > '{s1}'")
                run(f"bwa aln -l 1024 -n 0.01 -o 2 -t {threads} '{local_ref}' '{p2}' > '{s2}'")
                run(f"bwa sampe -r '{rg}' '{local_ref}' '{s1}' '{s2}' '{p1}' '{p2}' "
                    f"| samtools view -b -F 4 -q {cfg.MIN_MAPQ} - | samtools sort -@ {sort_t} -o '{pb}' -")
                cleanup_files([s1, s2, p1, p2])
                sub_bams.append(pb)
            if not sub_bams:
                cfg.die(f"AdapterRemoval produced no non-empty output reads for {acc}")
            if len(sub_bams) == 1:
                shutil.copyfile(sub_bams[0], out_local)
            else:
                run(f"samtools merge -@ {sort_t} -f '{out_local}' " + " ".join(f"'{b}'" for b in sub_bams))
        else:
            ar_se_cmd = (
                f"AdapterRemoval --threads {ar_t} --file1 '{{f1}}' --basename '{pre}' "
                f"--trimns --trimqualities --minlength 30 {gz_flag}"
            ).strip()
            r_ar = subprocess.run(ar_se_cmd.format(f1=fq[0]), shell=True, capture_output=True, text=True)
            cleanup_files(staged_cleanup)
            if r_ar.returncode != 0:
                cleanup_files(glob.glob(f"{pre}*"))
                fq_rec = recover_fastqs(acc, ind, fq_drive, run_work, threads)
                write_progress(ind, acc, "trimming_recovered_fastq")
                run(ar_se_cmd.format(f1=fq_rec[0]))
                cleanup_files(fq_rec)
            write_progress(ind, acc, "bwa_aln")
            bwa_aln_se(f"{pre}.truncated{ext}", rg, out_local, run_work, f"{acc}_se", local_ref, threads)
    else:
        fp_t = max(1, min(16, threads))
        pre = f"{run_work}/{acc}.fp"
        ext = ".fq" if uncompressed_ok else ".fq.gz"
        z_opt = "" if uncompressed_ok else "-z 1"
        if layout == "PAIRED" and len(fq) >= 2:
            o1, o2 = f"{pre}_1{ext}", f"{pre}_2{ext}"
            fp_cmd = f"fastp -i '{{f1}}' -I '{{f2}}' -o '{o1}' -O '{o2}' {z_opt} -j '{pre}.json' -h /dev/null -w {fp_t}"
            r_fp = subprocess.run(fp_cmd.format(f1=fq[0], f2=fq[1]), shell=True, capture_output=True, text=True)
            cleanup_files(staged_cleanup)
            if r_fp.returncode != 0:
                cleanup_files([o1, o2, f"{pre}.json"])
                fq_rec = recover_fastqs(acc, ind, fq_drive, run_work, threads)
                if len(fq_rec) >= 2:
                    run(fp_cmd.format(f1=fq_rec[0], f2=fq_rec[1]))
                    reads = f"'{o1}' '{o2}'"
                    to_clean = [o1, o2]
                else:
                    o_se = f"{pre}{ext}"
                    run(f"fastp -i '{fq_rec[0]}' -o '{o_se}' {z_opt} -j '{pre}.json' -h /dev/null -w {fp_t}")
                    reads = f"'{o_se}'"
                    to_clean = [o_se]
                cleanup_files(fq_rec)
            else:
                reads = f"'{o1}' '{o2}'"
                to_clean = [o1, o2]
        else:
            o1 = f"{pre}{ext}"
            fp_se_cmd = f"fastp -i '{{f1}}' -o '{o1}' {z_opt} -j '{pre}.json' -h /dev/null -w {fp_t}"
            r_fp = subprocess.run(fp_se_cmd.format(f1=fq[0]), shell=True, capture_output=True, text=True)
            cleanup_files(staged_cleanup)
            if r_fp.returncode != 0:
                cleanup_files([o1, f"{pre}.json"])
                fq_rec = recover_fastqs(acc, ind, fq_drive, run_work, threads)
                run(fp_se_cmd.format(f1=fq_rec[0]))
                cleanup_files(fq_rec)
            reads = f"'{o1}'"
            to_clean = [o1]
        write_progress(ind, acc, "bwa_mem")
        run(f"bwa mem -t {threads} -R '{rg}' '{local_ref}' {reads} "
            f"| samtools view -@ {min(4, sort_t)} -b -F 4 -q {cfg.MIN_MAPQ} - "
            f"| samtools sort -@ {sort_t} -o '{out_local}' -")
        cleanup_files(to_clean)

    if not bam_is_valid(out_local):
        cfg.die(f"produced invalid BAM for {acc} ({ind})")
    atomic_copy(out_local, part_drive)
    shutil.rmtree(run_work, ignore_errors=True)
    write_progress(ind, acc, "checkpointed_run_bam")
    return part_drive


def compute_bam_qc(bam_path, ind, runs):
    mapped = int(run(f"samtools view -c -F 4 '{bam_path}'").strip())
    stats = run(
        f"samtools depth -a '{bam_path}' | awk '{{s+=$3; if($3>=1)c1++; if($3>=2)c2++; if($3>=3)c3++}} "
        f"END{{printf \"%.4f %d %d %d\", s/{cfg.REF_LENGTH}, c1+0, c2+0, c3+0}}'"
    ).split()
    return {
        "individual": ind,
        "cohort": runs[0]["cohort"],
        "runs": len(runs),
        "is_ancient": runs[0]["is_ancient"],
        "udg_treated": str(all(r.get("udg_treated") == "True" for r in runs)),
        "mapped_reads": mapped,
        "mean_depth": float(stats[0]),
        "breadth_1x": round(int(stats[1]) / cfg.REF_LENGTH, 6),
        "breadth_2x": round(int(stats[2]) / cfg.REF_LENGTH, 6),
        "breadth_3x": round(int(stats[3]) / cfg.REF_LENGTH, 6),
    }


def write_qc_cache(ind, qc_obj):
    p = f"{cfg.DIRS['qc']}/{ind}.qc.json"
    tmp = f"{p}.tmp.{os.getpid()}"
    with open(tmp, "w") as fh:
        json.dump(qc_obj, fh, indent=2, sort_keys=True)
    os.replace(tmp, p)


def cleanup_part_bams(ind):
    for p in glob.glob(f"{cfg.DIRS['bam']}/_part_{ind}__*.bam"):
        try:
            os.remove(p)
        except OSError:
            pass


def process_individual(idx, total, ind, runs, manifest_map, local_ref, threads):
    final = f"{cfg.DIRS['bam']}/{ind}.final.bam"
    bai = final + ".bai"
    qc_cache = f"{cfg.DIRS['qc']}/{ind}.qc.json"
    if bam_is_valid(final) and os.path.exists(bai) and os.path.getsize(bai) > 0:
        cleanup_part_bams(ind)
        if not os.path.exists(qc_cache):
            write_qc_cache(ind, compute_bam_qc(final, ind, runs))
        return

    print(f"[{idx}/{total}] aligning {ind} ({len(runs)} run(s), {threads} threads) ...", flush=True)
    work = f"{cfg.SCRATCH}/work_{ind}"
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)
    ancient = runs[0]["is_ancient"] == "True"
    udg = all(r.get("udg_treated") == "True" for r in runs)
    sort_t = max(1, min(8, threads))

    part_bams = [
        align_run(r["run_accession"], ind, ancient, r["library_layout"], work, manifest_map, local_ref, threads)
        for r in runs
    ]
    merged = f"{work}/{ind}.merged.bam"
    if len(part_bams) == 1:
        shutil.copyfile(part_bams[0], merged)
    else:
        run(f"samtools merge -@ {sort_t} -f '{merged}' " + " ".join(f"'{p}'" for p in part_bams))

    local_final = f"{work}/{ind}.final.bam"
    dedup = f"{work}/{ind}.dedup.bam"
    if ancient:
        dedup_collapsed_bam(merged, dedup, work, sort_threads=sort_t)
        run(f"samtools index '{dedup}'")
        mapped_n = int(run(f"samtools view -c -F 4 '{dedup}'").strip())
        if mapped_n == 0:
            shutil.copyfile(dedup, local_final)
        elif udg:
            run(f"bam trimBam '{dedup}' '{work}/{ind}.trim.bam' {cfg.ADNA_UDG_TRIM} --clip")
            run(f"samtools sort -@ {sort_t} -o '{local_final}' '{work}/{ind}.trim.bam'")
        else:
            md_dir = f"{cfg.DIRS['qc']}/mapdamage_{ind}"
            shutil.rmtree(md_dir, ignore_errors=True)
            rescaled = f"{work}/{ind}.rescaled.bam"
            r_md = subprocess.run(
                f"mapDamage -i '{dedup}' -r '{local_ref}' -d '{md_dir}' "
                f"--rescale --rescale-out '{rescaled}'",
                shell=True, capture_output=True, text=True,
            )
            if r_md.returncode == 0 and os.path.exists(rescaled) and os.path.getsize(rescaled) > 0:
                run(f"samtools sort -@ {sort_t} -o '{local_final}' '{rescaled}'")
            else:
                run(f"bam trimBam '{dedup}' '{work}/{ind}.trim.bam' {cfg.ADNA_UDG_TRIM} --clip")
                run(f"samtools sort -@ {sort_t} -o '{local_final}' '{work}/{ind}.trim.bam'")
    else:
        run(f"samtools sort -n -@ {sort_t} -o '{work}/{ind}.ns.bam' '{merged}'")
        run(f"samtools fixmate -@ {sort_t} -m '{work}/{ind}.ns.bam' '{work}/{ind}.fm.bam'")
        run(f"samtools sort -@ {sort_t} -o '{work}/{ind}.cs.bam' '{work}/{ind}.fm.bam'")
        run(f"samtools markdup -@ {sort_t} -r '{work}/{ind}.cs.bam' '{local_final}'")

    run(f"samtools index -@ {sort_t} '{local_final}'")
    qc_obj = compute_bam_qc(local_final, ind, runs)
    atomic_copy(local_final, final)
    atomic_copy(local_final + ".bai", bai)
    write_qc_cache(ind, qc_obj)
    cleanup_part_bams(ind)
    shutil.rmtree(work, ignore_errors=True)
    print(f"[{idx}/{total}] finished {ind} (depth={qc_obj['mean_depth']:.2f}x, breadth3x={qc_obj['breadth_3x']:.3f})", flush=True)


def require_validated():
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))


def total_input_bytes(ind, runs, manifest_map):
    tot = 0
    for r in runs:
        for p in resolve_fastqs(r["run_accession"], ind, manifest_map):
            if os.path.exists(p):
                tot += os.path.getsize(p)
    return tot


def main():
    cfg.mkdirs()
    os.makedirs(cfg.SCRATCH, exist_ok=True)
    require_validated()
    tsv = cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohort table from 01_metadata.py")
    local_ref = stage_reference()
    print(f"03_align.py using {NCPU} vCPUs; staged reference at {local_ref}", flush=True)

    manifest_map = {}
    mpath = f"{cfg.DIRS['metadata']}/fastq_manifest.tsv"
    if os.path.exists(mpath):
        for r in csv.DictReader(open(mpath), delimiter="\t"):
            manifest_map[r["run_accession"]] = r["fastq_paths"]

    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    by_ind = collections.OrderedDict()
    for r in rows:
        by_ind.setdefault(r["individual"], []).append(r)

    total = len(by_ind)
    indexed_items = list(enumerate(by_ind.items(), 1))

    solo_items = []
    parallel_modern = []
    for idx, (ind, runs) in indexed_items:
        if runs[0]["is_ancient"] == "True" or total_input_bytes(ind, runs, manifest_map) > 4 * (1024 ** 3):
            solo_items.append((idx, ind, runs))
        else:
            parallel_modern.append((idx, ind, runs))

    for idx, ind, runs in solo_items:
        process_individual(idx, total, ind, runs, manifest_map, local_ref, NCPU)

    mod_workers = max(1, min(4, NCPU // 4))
    t_per_mod = max(2, NCPU // mod_workers)
    if mod_workers == 1:
        for idx, ind, runs in parallel_modern:
            process_individual(idx, total, ind, runs, manifest_map, local_ref, NCPU)
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=mod_workers) as ex:
            futs = [
                ex.submit(process_individual, idx, total, ind, runs, manifest_map, local_ref, t_per_mod)
                for idx, ind, runs in parallel_modern
            ]
            for fut in futs:
                fut.result()

    def load_or_compute_qc(item):
        ind, runs = item
        qc_cache = f"{cfg.DIRS['qc']}/{ind}.qc.json"
        if os.path.exists(qc_cache):
            return json.load(open(qc_cache))
        final = cfg.need(f"{cfg.DIRS['bam']}/{ind}.final.bam", f"final bam for {ind}")
        obj = compute_bam_qc(final, ind, runs)
        write_qc_cache(ind, obj)
        return obj

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(8, NCPU)) as ex:
        qc = list(ex.map(load_or_compute_qc, by_ind.items()))

    low_3x = [q["individual"] for q in qc if q["cohort"] != "outgroup_lepromatosis" and q["breadth_3x"] < cfg.MIN_CALLABLE_FRAC]
    cfg.write_json("03_alignment_qc.json", {
        "genomes": len(qc),
        "per_genome": qc,
        "below_primary_breadth_gate": low_3x,
    })
    qc_tsv = f"{cfg.DIRS['qc']}/alignment_qc.tsv"
    tmp_tsv = f"{qc_tsv}.tmp"
    with open(tmp_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc[0]), delimiter="\t")
        w.writeheader()
        w.writerows(qc)
    os.replace(tmp_tsv, qc_tsv)


if __name__ == "__main__":
    main()

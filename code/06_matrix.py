import os, sys, csv, hashlib, json, shutil, subprocess, collections, statistics, concurrent.futures
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

NCPU = max(1, os.cpu_count() or 2)
CROSSMAP_SENSITIVITY_DROP = frozenset(("GC96", "JDS097"))

def load_excluded_mask(bed_path):
    arr = bytearray(cfg.REF_LENGTH)
    h = hashlib.sha256()
    with open(bed_path, "rb") as raw_fh:
        data = raw_fh.read()
        h.update(data)
    for line in data.decode("utf-8").splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        a, b = int(parts[1]), int(parts[2])
        a = max(0, min(cfg.REF_LENGTH, a))
        b = max(0, min(cfg.REF_LENGTH, b))
        if b > a:
            arr[a:b] = b"\x01" * (b - a)
    return arr, h.hexdigest()

def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        cfg.die(f"command failed: {cmd}\n{r.stderr[-4000:]}")
    return r.stdout

def atomic_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = f"{dst}.tmp.{os.getpid()}"
    shutil.copyfile(src, tmp)
    os.replace(tmp, dst)

def genotype(ref, alt, gt, ad, dp, min_depth=None):
    if min_depth is None:
        min_depth = cfg.MIN_DEPTH
    if dp is None or dp < min_depth:
        return "N"
    if gt in (".", "./.", ""):
        return "N"
    if alt == "." and gt == "0":
        if not ad or ad == ".":
            return "N"
        c0 = ad.partition(",")[0]
        if not c0.isdigit():
            return "N"
        ref_n = int(c0)
        if ref_n <= 0 or (ref_n / max(ref_n, dp)) < cfg.MIN_ALLELE_FRAC:
            return "N"
        return ref

    tok = gt.replace("|", "/").partition("/")[0]
    if not tok.isdigit():
        return "N"
    idx = int(tok)
    alleles = [ref] + ([] if alt in (".", "") else alt.split(","))
    if idx >= len(alleles):
        return "N"
    base = alleles[idx].upper()
    if len(base) != 1 or base not in "ACGT":
        return "N"
    if not ad or ad == ".":
        return "N"
    try:
        counts = [(0 if x in ("", ".") else int(x)) for x in ad.split(",")]
    except ValueError:
        return "N"
    if not counts or idx >= len(counts):
        return "N"
    denom = max(sum(counts), dp)
    if denom <= 0 or (counts[idx] / denom) < cfg.MIN_ALLELE_FRAC:
        return "N"
    return base

def require_validated():
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))

def stream_query(merged_bcf):
    err_path = f"{cfg.SCRATCH}/bcftools_query_{os.getpid()}.err"
    err_fh = open(err_path, "w")
    p = subprocess.Popen(
        f"bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT:%AD:%DP]\\n' '{merged_bcf}'",
        shell=True, stdout=subprocess.PIPE, stderr=err_fh, text=True, bufsize=1,
    )
    early_exit = True
    try:
        for line in p.stdout:
            line = line.rstrip("\n")
            if line:
                yield line
        early_exit = False
    finally:
        if early_exit and p.poll() is None:
            p.kill()
        try:
            p.stdout.close()
        except OSError:
            pass
        rc = p.wait()
        err_fh.close()
    if rc != 0:
        err = open(err_path).read() if os.path.exists(err_path) else ""
        try:
            os.remove(err_path)
        except OSError:
            pass
        cfg.die(f"bcftools query failed (exit {rc}):\n{err[-3000:]}")
    try:
        os.remove(err_path)
    except OSError:
        pass

def write_fasta(path, taxa, seq_dict):
    tmp = f"{path}.tmp"
    with open(tmp, "w") as fh:
        for t in taxa:
            fh.write(f">{t}\n{''.join(seq_dict[t])}\n")
    os.replace(tmp, path)

def pairwise_cohort_distances(taxa, cohort_of, seq_dict, callable_bp):
    pairs_by_group = collections.defaultdict(list)
    norm_by_group = collections.defaultdict(list)
    n_sites = len(seq_dict[taxa[0]]) if taxa else 0
    for i in range(len(taxa)):
        ti = taxa[i]
        ci = cohort_of[ti]
        si = seq_dict[ti]
        for j in range(i + 1, len(taxa)):
            tj = taxa[j]
            cj = cohort_of[tj]
            sj = seq_dict[tj]
            diffs = 0
            shared_var = 0
            for k in range(n_sites):
                bi, bj = si[k], sj[k]
                if bi != "N" and bj != "N":
                    shared_var += 1
                    if bi != bj:
                        diffs += 1
            key = "__vs__".join(sorted((ci, cj)))
            pairs_by_group[key].append(diffs)
            if shared_var > 0 and n_sites > 0:
                eff_mb = (callable_bp * (shared_var / n_sites)) / 1e6
                if eff_mb > 0:
                    norm_by_group[key].append(diffs / eff_mb)
    out = {}
    for key, vals in sorted(pairs_by_group.items()):
        nvals = norm_by_group[key]
        out[key] = {
            "pairs": len(vals),
            "raw_snp_min": min(vals),
            "raw_snp_median": round(statistics.median(vals), 2),
            "raw_snp_max": max(vals),
            "snps_per_callable_mb_median": round(statistics.median(nvals), 4) if nvals else None,
        }
    return out

def prepare_merged_bcf(inds):
    merged_drive = f"{cfg.DIRS['matrix']}/merged.allsites.bcf"
    mwork = f"{cfg.SCRATCH}/matrix_work"
    shutil.rmtree(mwork, ignore_errors=True)
    os.makedirs(mwork, exist_ok=True)
    local_merged = f"{mwork}/merged.allsites.bcf"

    if os.path.exists(merged_drive) and os.path.getsize(merged_drive) > 0 and os.path.exists(merged_drive + ".csi"):
        free_b = shutil.disk_usage(mwork).free
        if free_b > os.path.getsize(merged_drive) * 3:
            shutil.copyfile(merged_drive, local_merged)
            shutil.copyfile(merged_drive + ".csi", local_merged + ".csi")
            return local_merged, mwork
        return merged_drive, mwork

    bcf_drives = [cfg.need(f"{cfg.DIRS['vcf']}/{ind}.allsites.bcf", f"call set for {ind}") for ind in inds]
    tot_bcf = sum(os.path.getsize(p) for p in bcf_drives)
    free_b = shutil.disk_usage(mwork).free
    if free_b > tot_bcf * 4 + 4 * (1024 ** 3):
        vdir = f"{mwork}/vcfs"
        os.makedirs(vdir, exist_ok=True)

        def stage_one(p):
            dst = f"{vdir}/{os.path.basename(p)}"
            shutil.copyfile(p, dst)
            if os.path.exists(p + ".csi"):
                shutil.copyfile(p + ".csi", dst + ".csi")
            return dst

        with concurrent.futures.ThreadPoolExecutor(max_workers=min(8, NCPU)) as ex:
            bcf_inputs = list(ex.map(stage_one, bcf_drives))
    else:
        bcf_inputs = bcf_drives

    lst = f"{mwork}/bcf.list"
    with open(lst, "w") as fh:
        for p in bcf_inputs:
            fh.write(f"{p}\n")
    print(f"Merging {len(bcf_inputs)} BCFs with {NCPU} threads ...", flush=True)
    run(f"bcftools merge --threads {NCPU} -m all -0 -Ob -o '{local_merged}' -l '{lst}'")
    run(f"bcftools index --threads {min(8, NCPU)} -f '{local_merged}'")
    atomic_copy(local_merged, merged_drive)
    atomic_copy(local_merged + ".csi", merged_drive + ".csi")
    shutil.rmtree(f"{mwork}/vcfs", ignore_errors=True)
    return local_merged, mwork

def main():
    cfg.mkdirs()
    os.makedirs(cfg.SCRATCH, exist_ok=True)
    require_validated()
    tsv = cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohort table")
    mask_bed = cfg.need(f"{cfg.DIRS['mask']}/excluded.bed", "excluded.bed")
    mask = json.load(open(cfg.need(f"{cfg.DIRS['results']}/04_mask.json", "04_mask.json")))
    is_excluded, mask_sha256 = load_excluded_mask(mask_bed)
    callable_bp = cfg.REF_LENGTH - sum(is_excluded)
    if callable_bp != mask["callable_positions"]:
        cfg.die(f"excluded.bed callable bp ({callable_bp}) disagrees with 04_mask.json ({mask['callable_positions']})")

    rows = list(csv.DictReader(open(tsv), delimiter="\t"))
    cohort_of = {}
    ancient_of = {}
    for r in rows:
        cohort_of[r["individual"]] = r["cohort"]
        ancient_of[r["individual"]] = (r.get("is_ancient") == "True")
    inds = sorted(cohort_of.keys())

    merged, mwork = prepare_merged_bcf(inds)
    sample_names = [s.strip() for s in run(f"bcftools query -l '{merged}'").splitlines() if s.strip()]
    if set(sample_names) != set(inds) or len(sample_names) != len(inds):
        cfg.die(f"merged BCF sample header mismatch: got {len(sample_names)} samples, expected {len(inds)}")

    c3 = collections.Counter()
    c2 = collections.Counter()
    min_d2 = cfg.MIN_DEPTH_RELAXED
    min_d3 = cfg.MIN_DEPTH
    for line in stream_query(merged):
        f = line.split("\t")
        pos = int(f[0])
        if pos < 1 or pos > cfg.REF_LENGTH or is_excluded[pos - 1]:
            continue
        ref, alt = f[1].upper(), f[2]
        if len(ref) != 1 or ref not in "ACGT":
            continue
        for ind, cell in zip(sample_names, f[3:]):
            gt, _, rest = cell.partition(":")
            ad, _, dp_s = rest.partition(":")
            dp = int(dp_s) if dp_s.isdigit() else None
            if dp is None or dp < min_d2:
                continue
            if genotype(ref, alt, gt, ad, dp, min_d2) != "N":
                c2[ind] += 1
                if dp >= min_d3 and genotype(ref, alt, gt, ad, dp, min_d3) != "N":
                    c3[ind] += 1

    primary_leprae = sorted(
        i for i in inds
        if cohort_of[i] != "outgroup_lepromatosis" and (c3[i] / callable_bp) >= cfg.MIN_CALLABLE_FRAC
    )
    lowcov_leprae = sorted(
        i for i in inds
        if cohort_of[i] != "outgroup_lepromatosis"
        and ancient_of.get(i, False)
        and i not in primary_leprae
        and (c2[i] / callable_bp) >= cfg.MIN_CALLABLE_FRAC_RELAXED
    )
    dropped_lowcov = sorted(
        i for i in inds
        if cohort_of[i] != "outgroup_lepromatosis"
        and i not in primary_leprae
        and i not in lowcov_leprae
    )
    outgroup = sorted(
        i for i in inds
        if cohort_of[i] == "outgroup_lepromatosis" and (c3[i] / callable_bp) >= 0.20
    )

    if not primary_leprae:
        cfg.die("no M. leprae genomes passed the primary 3x callable-genome breadth gate")
    if not outgroup:
        cfg.die("no outgroup_lepromatosis genomes passed the 20% callable-genome breadth gate")

    idx_of = {ind: k for k, ind in enumerate(sample_names)}
    ml_taxa = sorted(primary_leprae + outgroup)
    ml_low_taxa = sorted(primary_leprae + lowcov_leprae + outgroup)
    beast_taxa = sorted(primary_leprae)
    beast_no_xmap_taxa = sorted(i for i in primary_leprae if i not in CROSSMAP_SENSITIVITY_DROP)
    beast_low_taxa = sorted(primary_leprae + lowcov_leprae)

    ml_seqs = {i: [] for i in ml_taxa}
    ml_const = collections.Counter()
    ml_sites = []

    ml_low_seqs = {i: [] for i in ml_low_taxa}
    ml_low_const = collections.Counter()
    ml_low_sites = []

    beast_seqs = {i: [] for i in beast_taxa}
    beast_const = collections.Counter()
    beast_sites = []

    beast_nx_seqs = {i: [] for i in beast_no_xmap_taxa}
    beast_nx_const = collections.Counter()
    beast_nx_sites = []

    beast_low_seqs = {i: [] for i in beast_low_taxa}
    beast_low_const = collections.Counter()
    beast_low_sites = []

    lowcov_set = set(lowcov_leprae)

    for line in stream_query(merged):
        f = line.split("\t")
        pos, ref, alt = int(f[0]), f[1].upper(), f[2]
        if pos < 1 or pos > cfg.REF_LENGTH or is_excluded[pos - 1]:
            continue
        if len(ref) != 1 or ref not in "ACGT":
            continue
        cells = f[3:]
        calls_3x = {}
        calls_mixed = {}
        for ind in ml_low_taxa:
            cell = cells[idx_of[ind]]
            gt, _, rest = cell.partition(":")
            ad, _, dp_s = rest.partition(":")
            dp = int(dp_s) if dp_s.isdigit() else None
            b3 = genotype(ref, alt, gt, ad, dp, min_d3)
            calls_3x[ind] = b3
            calls_mixed[ind] = (
                genotype(ref, alt, gt, ad, dp, min_d2)
                if ind in lowcov_set else b3
            )

        b_calls = [calls_3x[i] for i in beast_taxa]
        b_miss = b_calls.count("N") / len(b_calls)
        b_obs = {c for c in b_calls if c != "N"}
        if b_obs and b_miss <= cfg.MAX_MISSING_SITE:
            if len(b_obs) == 1:
                beast_const[next(iter(b_obs))] += 1
            else:
                beast_sites.append((pos, ref))
                for i, c in zip(beast_taxa, b_calls):
                    beast_seqs[i].append(c)

        if beast_no_xmap_taxa:
            bnx_calls = [calls_3x[i] for i in beast_no_xmap_taxa]
            bnx_miss = bnx_calls.count("N") / len(bnx_calls)
            bnx_obs = {c for c in bnx_calls if c != "N"}
            if bnx_obs and bnx_miss <= cfg.MAX_MISSING_SITE:
                if len(bnx_obs) == 1:
                    beast_nx_const[next(iter(bnx_obs))] += 1
                else:
                    beast_nx_sites.append((pos, ref))
                    for i, c in zip(beast_no_xmap_taxa, bnx_calls):
                        beast_nx_seqs[i].append(c)

        bl_calls = [calls_mixed[i] for i in beast_low_taxa]
        bl_prim = [calls_3x[i] for i in beast_taxa]
        bl_obs = {c for c in bl_calls if c != "N"}
        if bl_obs and (bl_prim.count("N") / len(bl_prim)) <= cfg.MAX_MISSING_SITE:
            if len(bl_obs) == 1:
                beast_low_const[next(iter(bl_obs))] += 1
            else:
                beast_low_sites.append((pos, ref))
                for i, c in zip(beast_low_taxa, bl_calls):
                    beast_low_seqs[i].append(c)

        m_calls = [calls_3x[i] for i in ml_taxa]
        m_obs = {c for c in m_calls if c != "N"}
        if m_obs and b_miss <= cfg.MAX_MISSING_SITE:
            if len(m_obs) == 1:
                ml_const[next(iter(m_obs))] += 1
            else:
                ml_sites.append((pos, ref))
                for i, c in zip(ml_taxa, m_calls):
                    ml_seqs[i].append(c)

        mlw_calls = [calls_mixed[i] for i in ml_low_taxa]
        mlw_obs = {c for c in mlw_calls if c != "N"}
        if mlw_obs and b_miss <= cfg.MAX_MISSING_SITE:
            if len(mlw_obs) == 1:
                ml_low_const[next(iter(mlw_obs))] += 1
            else:
                ml_low_sites.append((pos, ref))
                for i, c in zip(ml_low_taxa, mlw_calls):
                    ml_low_seqs[i].append(c)

    shutil.rmtree(mwork, ignore_errors=True)

    if not beast_sites or not ml_sites:
        cfg.die("no variable sites survived filtering")

    ml_fasta = f"{cfg.DIRS['matrix']}/ml_outgroup.fasta"
    beast_fasta = f"{cfg.DIRS['matrix']}/beast_leprae.fasta"
    beast_nx_fasta = f"{cfg.DIRS['matrix']}/beast_leprae_no_crossmap_tips.fasta"
    write_fasta(ml_fasta, ml_taxa, ml_seqs)
    write_fasta(beast_fasta, beast_taxa, beast_seqs)
    if beast_no_xmap_taxa and beast_nx_sites:
        write_fasta(beast_nx_fasta, beast_no_xmap_taxa, beast_nx_seqs)

    ml_low_fasta = f"{cfg.DIRS['matrix']}/ml_with_lowcov.fasta"
    beast_low_fasta = f"{cfg.DIRS['matrix']}/beast_leprae_with_lowcov.fasta"
    if lowcov_leprae:
        write_fasta(ml_low_fasta, ml_low_taxa, ml_low_seqs)
        write_fasta(beast_low_fasta, beast_low_taxa, beast_low_seqs)

    beast_sites_tsv = f"{cfg.DIRS['matrix']}/beast_leprae_sites.tsv"
    tmp_sites = f"{beast_sites_tsv}.tmp"
    with open(tmp_sites, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["col_index_0", "pos_1based", "ref_base"])
        for idx, (pos, rbase) in enumerate(beast_sites):
            w.writerow([idx, pos, rbase])
    os.replace(tmp_sites, beast_sites_tsv)

    ml_weights = {b: ml_const.get(b, 0) for b in "ACGT"}
    beast_weights = {b: beast_const.get(b, 0) for b in "ACGT"}
    beast_nx_weights = {b: beast_nx_const.get(b, 0) for b in "ACGT"}
    ml_low_weights = {b: ml_low_const.get(b, 0) for b in "ACGT"}
    beast_low_weights = {b: beast_low_const.get(b, 0) for b in "ACGT"}

    for label, wdict, slist in (
        ("ml_primary", ml_weights, ml_sites),
        ("beast_primary", beast_weights, beast_sites),
        ("beast_no_crossmap_tips", beast_nx_weights, beast_nx_sites),
    ):
        tot = sum(wdict.values()) + len(slist)
        if tot > callable_bp:
            cfg.die(f"{label}: constant+variable ({tot}) exceeds callable genome ({callable_bp})")

    pw = pairwise_cohort_distances(beast_taxa, cohort_of, beast_seqs, callable_bp)

    breadth_table = {
        i: {
            "cohort": cohort_of[i],
            "callable_3x_bp": c3[i],
            "callable_3x_frac": round(c3[i] / callable_bp, 6),
            "callable_2x_bp": c2[i],
            "callable_2x_frac": round(c2[i] / callable_bp, 6),
            "status": (
                "primary" if i in primary_leprae else
                "outgroup" if i in outgroup else
                "lowcov_sensitivity" if i in lowcov_leprae else
                "excluded_low_breadth"
            ),
        }
        for i in inds
    }
    bt_tsv = f"{cfg.DIRS['qc']}/callable_breadth.tsv"
    tmp_bt = f"{bt_tsv}.tmp"
    with open(tmp_bt, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["individual", "cohort", "callable_3x_bp", "callable_3x_frac", "callable_2x_bp", "callable_2x_frac", "status"])
        for i, d in breadth_table.items():
            w.writerow([i, d["cohort"], d["callable_3x_bp"], d["callable_3x_frac"], d["callable_2x_bp"], d["callable_2x_frac"], d["status"]])
    os.replace(tmp_bt, bt_tsv)

    cfg.write_json("06_matrix.json", {
        "mask_version": mask.get("mask_version", 1),
        "mask_bed_sha256": mask_sha256,
        "callable_positions": callable_bp,
        "primary_leprae_genomes": primary_leprae,
        "lowcov_sensitivity_genomes": lowcov_leprae,
        "dropped_lowcov_genomes": dropped_lowcov,
        "outgroup_genomes": outgroup,
        "ml_primary": {
            "taxa": len(ml_taxa),
            "variable_sites": len(ml_sites),
            "constant_site_weights": ml_weights,
            "alignment": ml_fasta,
        },
        "beast_primary": {
            "taxa": len(beast_taxa),
            "variable_sites": len(beast_sites),
            "constant_site_weights": beast_weights,
            "alignment": beast_fasta,
            "sites_tsv": beast_sites_tsv,
        },
        "beast_no_crossmap_tips": {
            "enabled": bool(beast_no_xmap_taxa and beast_nx_sites),
            "excluded_tips": sorted(set(beast_taxa) - set(beast_no_xmap_taxa)),
            "taxa": len(beast_no_xmap_taxa),
            "variable_sites": len(beast_nx_sites),
            "constant_site_weights": beast_nx_weights,
            "alignment": beast_nx_fasta if (beast_no_xmap_taxa and beast_nx_sites) else None,
        },
        "ml_with_lowcov": {
            "enabled": bool(lowcov_leprae),
            "taxa": len(ml_low_taxa) if lowcov_leprae else 0,
            "variable_sites": len(ml_low_sites) if lowcov_leprae else 0,
            "constant_site_weights": ml_low_weights if lowcov_leprae else {},
            "alignment": ml_low_fasta if lowcov_leprae else None,
        },
        "beast_with_lowcov": {
            "enabled": bool(lowcov_leprae),
            "taxa": len(beast_low_taxa) if lowcov_leprae else 0,
            "variable_sites": len(beast_low_sites) if lowcov_leprae else 0,
            "constant_site_weights": beast_low_weights if lowcov_leprae else {},
            "alignment": beast_low_fasta if lowcov_leprae else None,
        },
        "pairwise_cohort_snp_distances": pw,
        "per_genome_callable_breadth": breadth_table,
    })

if __name__ == "__main__":
    main()

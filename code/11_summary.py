import os, sys, collections, csv, json, shutil, subprocess
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

def compute_sgw_canonical_snp_placement():
    lc_aln = f"{cfg.DIRS['matrix']}/beast_leprae_with_lowcov.fasta"
    coh_tsv = f"{cfg.DIRS['metadata']}/cohorts.tsv"
    if not os.path.exists(lc_aln) or not os.path.exists(coh_tsv):
        return None
    cohort_of = {}
    for r in csv.DictReader(open(coh_tsv), delimiter="\t"):
        cohort_of[r["individual"]] = r["cohort"]

    seqs, cur = {}, None
    for line in open(lc_aln):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    if "SGW_S3_1" not in seqs:
        return None

    prim = sorted(k for k in seqs if k != "SGW_S3_1")
    poly_cols = [i for i in range(len(seqs["SGW_S3_1"])) if len({seqs[k][i] for k in prim if seqs[k][i] in "ACGT"}) >= 2]
    pi_cols = [
        i for i in poly_cols
        if sum(1 for v in collections.Counter(seqs[k][i] for k in prim if seqs[k][i] in "ACGT").values() if v >= 2) >= 2
    ]

    priv = collections.Counter()
    for i, c in enumerate(seqs["SGW_S3_1"]):
        if c not in "ACGT":
            continue
        col = [seqs[k][i] for k in prim if seqs[k][i] in "ACGT"]
        if col and c not in set(col):
            maj = collections.Counter(col).most_common(1)[0][0]
            priv[f"{maj}>{c}"] += 1

    from scipy import stats

    def cp_pct_ci95(k, n):
        if n <= 0:
            return [None, None]
        lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
        return [round(100.0 * lo, 2), round(100.0 * hi, 2)]

    def rank_matches(cols, top_n=10):
        rows = []
        for k in prim:
            sh = sum(1 for i in cols if seqs["SGW_S3_1"][i] in "ACGT" and seqs[k][i] in "ACGT")
            df = sum(1 for i in cols if seqs["SGW_S3_1"][i] in "ACGT" and seqs[k][i] in "ACGT" and seqs["SGW_S3_1"][i] != seqs[k][i])
            if sh > 0:
                rows.append({
                    "individual": k,
                    "cohort": cohort_of.get(k, "unknown"),
                    "mismatches": df,
                    "shared_called_sites": sh,
                    "mismatch_pct": round(100.0 * df / sh, 2),
                    "mismatch_pct_ci95_clopper_pearson": cp_pct_ci95(df, sh),
                })
        rows.sort(key=lambda r: (r["mismatch_pct"], r["mismatches"], r["individual"]))
        top = rows[:top_n]
        if top:
            d0, n0 = top[0]["mismatches"], top[0]["shared_called_sites"]
            for r in top:
                di, ni = r["mismatches"], r["shared_called_sites"]
                _, p_f = stats.fisher_exact([[d0, n0 - d0], [di, ni - di]])
                r["fisher_p_vs_rank1"] = round(float(p_f), 4)
        return top

    sq_taxa = [k for k in prim if cohort_of.get(k) == "modern_uk_squirrel"]
    non_sq = [k for k in prim if cohort_of.get(k) != "modern_uk_squirrel"]
    brownsea_excl_cols = []
    for i in poly_cols:
        sq_calls = [seqs[k][i] for k in sq_taxa if seqs[k][i] in "ACGT"]
        ns_calls = [seqs[k][i] for k in non_sq if seqs[k][i] in "ACGT"]
        if len(sq_calls) == len(sq_taxa) and len(set(sq_calls)) == 1 and len(set(ns_calls)) == 1 and sq_calls[0] != ns_calls[0]:
            brownsea_excl_cols.append((i, ns_calls[0], sq_calls[0]))

    sgw_bw_called = [(i, anc, der, seqs["SGW_S3_1"][i]) for i, anc, der in brownsea_excl_cols if seqs["SGW_S3_1"][i] in "ACGT"]
    barcode_summary = {
        "brownsea_exclusive_crown_synapomorphies": len(brownsea_excl_cols),
        "sgw_callable_at_brownsea_synapomorphies": len(sgw_bw_called),
        "sgw_ancestral_allele_at_brownsea_synapomorphies": sum(1 for _, anc, _, b in sgw_bw_called if b == anc),
        "sgw_derived_allele_at_brownsea_synapomorphies": sum(1 for _, _, der, b in sgw_bw_called if b == der),
    }

    return {
        "with_lowcov_total_variable_sites": len(seqs["SGW_S3_1"]),
        "primary_leprae_variable_sites": len(poly_cols),
        "primary_leprae_parsimony_informative_sites": len(pi_cols),
        "sgw_called_on_primary_variable_sites": sum(1 for i in poly_cols if seqs["SGW_S3_1"][i] in "ACGT"),
        "sgw_called_on_parsimony_informative_sites": sum(1 for i in pi_cols if seqs["SGW_S3_1"][i] in "ACGT"),
        "sgw_private_singletons_at_2x": sum(priv.values()),
        "sgw_private_ct_and_ga_transitions_at_2x": priv["C>T"] + priv["G>A"],
        "sgw_private_spectrum_at_2x": dict(sorted(priv.items())),
        "haplotype_barcode_brownsea_crown": barcode_summary,
        "closest_on_parsimony_informative_snps": rank_matches(pi_cols, top_n=10),
        "closest_on_all_primary_variable_snps": rank_matches(poly_cols, top_n=10),
    }

def main():
    cfg.mkdirs()
    ta = os.environ.get("TREEANNOTATOR_BIN") or shutil.which("treeannotator")
    mcc_trees = {}
    for mname in ("ucld", "strict", "ucld_skyline", "no_crossmap_ucld", "no_crossmap_strict", "with_lowcov_ucld"):
        in_t = f"{cfg.DIRS['beast']}/leprae_{mname}.trees"
        out_t = f"{cfg.DIRS['beast']}/leprae_{mname}_mcc.tree"
        if ta and os.path.exists(in_t) and not os.path.exists(out_t):
            ta_env = dict(os.environ)
            ta_env.pop("JAVA_TOOL_OPTIONS", None)
            ta_env.pop("BEAGLE_LIB", None)
            r = subprocess.run(
                [ta, "-burnin", "10", "-height", "median", "-lowMem", "true", os.path.basename(in_t), os.path.basename(out_t)],
                cwd=cfg.DIRS["beast"], capture_output=True, text=True, env=ta_env,
            )
            if r.returncode == 0 and os.path.exists(out_t):
                print(f"Built MCC tree for {mname}: {out_t}")
            else:
                sys.stderr.write(f"WARNING: treeannotator failed on {in_t} (exit {r.returncode}): {(r.stdout + r.stderr)[-400:]}\n")
        if os.path.exists(out_t):
            mcc_trees[mname] = out_t

    bundle = {"mcc_trees": mcc_trees}
    sgw_placement = compute_sgw_canonical_snp_placement()
    if sgw_placement is not None:
        bundle["sgw_s3_1_canonical_snp_placement"] = sgw_placement

    for fn in (
        "01_cohorts.json", "01_validation.json", "02_fetch.json", "03_alignment_qc.json",
        "04_mask.json", "05_call.json", "06_matrix.json", "07_tree.json",
        "08_beast.json", "09_clock.json", "10_regime.json",
    ):
        p = f"{cfg.DIRS['results']}/{fn}"
        if os.path.exists(p):
            bundle[fn[:-5]] = json.load(open(p))

    out = cfg.write_json("11_summary_receipts.json", bundle)
    print(f"Wrote consolidated summary receipts to {out}")

if __name__ == "__main__":
    main()

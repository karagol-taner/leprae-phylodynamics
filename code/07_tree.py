import os, sys, csv, glob, hashlib, json, random, re, shutil, subprocess
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

def input_signature(aln, weights, outgroup):
    h = hashlib.sha256()
    with open(aln, "rb") as fh:
        while True:
            chunk = fh.read(1048576)
            if not chunk:
                break
            h.update(chunk)
    meta = json.dumps({"weights": weights, "outgroup": sorted(outgroup)}, sort_keys=True).encode("utf-8")
    h.update(meta)
    return h.hexdigest()

def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        cfg.die(f"command failed: {cmd}\n{(r.stdout + chr(10) + r.stderr)[-4000:]}")
    return r.stdout

def atomic_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = dst + f".tmp.{os.getpid()}"
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)

def root_tree_on_outgroup(tree, outgroup_set):
    og_present = [t for t in tree.get_terminals() if t.name in outgroup_set]
    in_present = [t for t in tree.get_terminals() if t.name not in outgroup_set]
    if og_present and in_present:
        if tree.common_ancestor(og_present) is tree.root:
            tree.root_with_outgroup(in_present[0])
        og_clade = tree.common_ancestor(og_present)
        stem = og_clade.branch_length or 0.0
        tree.root_with_outgroup(og_present, outgroup_branch_length=stem / 2.0)
    return og_present, in_present

def require_validated():
    import json as _json
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = _json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))

def root_to_tip_regression(treefile, outgroup_set, dates_mid, exclude_tips=frozenset()):
    from Bio import Phylo
    tree = Phylo.read(treefile, "newick")
    root_tree_on_outgroup(tree, outgroup_set)
    ingroup_tips = [
        t for t in tree.get_terminals()
        if t.name not in outgroup_set and t.name not in exclude_tips and t.name in dates_mid
    ]
    if len(ingroup_tips) < 4:
        return None
    mrca = tree.common_ancestor(ingroup_tips)
    xs = [dates_mid[t.name] for t in ingroup_tips]
    ys = [tree.distance(mrca, t) for t in ingroup_tips]

    def linreg(x, y):
        n = len(x)
        mx = sum(x) / n
        my = sum(y) / n
        sxx = sum((xi - mx) ** 2 for xi in x)
        syy = sum((yi - my) ** 2 for yi in y)
        sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
        if sxx == 0 or syy == 0:
            return 0.0, 0.0, 0.0
        slope = sxy / sxx
        r = sxy / ((sxx * syy) ** 0.5)
        return slope, r, r * r

    slope, r_obs, r2_obs = linreg(xs, ys)
    rng = random.Random(1729)
    n_perm = 10000
    ge = 0
    x_shuf = xs[:]
    for _ in range(n_perm):
        rng.shuffle(x_shuf)
        sp, rp, _ = linreg(x_shuf, ys)
        if rp >= r_obs:
            ge += 1
    p_perm = (ge + 1) / (n_perm + 1)
    return {
        "role": "descriptive_heuristic_prescreen_tips_share_ancestry",
        "ingroup_tips": len(ingroup_tips),
        "excluded_tips": sorted(exclude_tips),
        "slope_subst_per_site_per_year": slope,
        "correlation_r": round(r_obs, 6),
        "r_squared": round(r2_obs, 6),
        "x_intercept_tmrca_ce": round(sum(xs) / len(xs) - (sum(ys) / len(ys)) / slope, 2) if slope > 0 else None,
        "p_value_10000_permutations": round(p_perm, 6),
    }

def run_iqtree(aln, weights, outgroup, prefix, prev_sig=None):
    from Bio import Phylo
    treefile = f"{prefix}.treefile"
    sig = input_signature(aln, weights, outgroup)
    if not (os.path.exists(treefile) and prev_sig == sig):
        tag = os.path.basename(prefix)
        sdir = os.path.join(cfg.SCRATCH, f"iqtree_{tag}")
        shutil.rmtree(sdir, ignore_errors=True)
        os.makedirs(sdir, exist_ok=True)
        local_aln = os.path.join(sdir, os.path.basename(aln))
        shutil.copy2(aln, local_aln)
        local_prefix = os.path.join(sdir, tag)
        print(f"Running IQ-TREE on {tag} ({os.cpu_count()} vCPUs) ...", flush=True)
        run(f"'{cfg.IQTREE}' -s '{local_aln}' -m GTR+F+G4 -fconst "
            f"{weights['A']},{weights['C']},{weights['G']},{weights['T']} "
            f"-o {','.join(outgroup)} -B 1000 -alrt 1000 -nt AUTO -redo --prefix '{local_prefix}'")
        for fpath in glob.glob(f"{local_prefix}.*"):
            if fpath.endswith(".ckp.gz"):
                continue
            ext = fpath[len(local_prefix):]
            atomic_copy(fpath, f"{prefix}{ext}")
        shutil.rmtree(sdir, ignore_errors=True)
    else:
        print(f"Reusing up-to-date IQ-TREE result at {treefile} (SHA-256 verified).", flush=True)
    log = f"{prefix}.iqtree"
    run_log = f"{prefix}.log"
    text = open(cfg.need(log, "IQ-TREE report")).read()
    log_txt = open(run_log).read() if os.path.exists(run_log) else ""
    if "outgroup taxon" not in text and "-o " not in text and "-o " not in log_txt:
        cfg.die(f"IQ-TREE did not record outgroup rooting in {log}")
    og_set = set(outgroup)
    tr = Phylo.read(treefile, "newick")
    root_tree_on_outgroup(tr, og_set)
    present_og = og_set & {t.name for t in tr.get_terminals()}
    if not any({t.name for t in cl.get_terminals()} == present_og for cl in tr.root.clades):
        cfg.die(f"outgroup taxa are not monophyletic after rooting {treefile}")
    rooted_nwk = f"{prefix}.rooted.nwk"
    Phylo.write(tr, rooted_nwk, "newick")
    return treefile, log, sig

def main():
    cfg.mkdirs()
    require_validated()
    m = json.load(open(cfg.need(f"{cfg.DIRS['results']}/06_matrix.json", "matrix summary")))
    rows = list(csv.DictReader(open(cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohorts")),
                               delimiter="\t"))
    outgroup = m["outgroup_genomes"]
    if not outgroup:
        cfg.die("no outgroup taxa; rooting cannot be specified")

    dates_mid = {}
    for r in rows:
        if r["date_min"] and r["date_max"]:
            dates_mid[r["individual"]] = 0.5 * (float(r["date_min"]) + float(r["date_max"]))

    prev_json_path = f"{cfg.DIRS['results']}/07_tree.json"
    prev_json = json.load(open(prev_json_path)) if os.path.exists(prev_json_path) else {}

    mp = m["ml_primary"]
    prefix_main = f"{cfg.DIRS['tree']}/leprae_ml"
    tf_main, log_main, sig_main = run_iqtree(
        cfg.resolve_path(mp["alignment"], "matrix"),
        mp["constant_site_weights"],
        outgroup,
        prefix_main,
        prev_sig=prev_json.get("input_signature_sha256"),
    )
    rtt = root_to_tip_regression(tf_main, set(outgroup), dates_mid)
    rtt_114 = root_to_tip_regression(tf_main, set(outgroup), dates_mid, exclude_tips=frozenset(("GC96", "JDS097")))

    low_res = None
    mw = m.get("ml_with_lowcov", {})
    if mw.get("enabled") and mw.get("alignment"):
        prefix_low = f"{cfg.DIRS['tree']}/leprae_ml_with_lowcov"
        prev_low_sig = (prev_json.get("lowcov_sensitivity_tree") or {}).get("input_signature_sha256")
        tf_low, log_low, sig_low = run_iqtree(
            cfg.resolve_path(mw["alignment"], "matrix"),
            mw["constant_site_weights"],
            outgroup,
            prefix_low,
            prev_sig=prev_low_sig,
        )
        low_res = {"treefile": tf_low, "report": log_low, "input_signature_sha256": sig_low}

    cfg.write_json("07_tree.json", {
        "input_signature_sha256": sig_main,
        "outgroup": outgroup,
        "treefile": tf_main,
        "report": log_main,
        "constant_sites_passed": mp["constant_site_weights"],
        "root_to_tip_regression": rtt,
        "root_to_tip_regression_114_no_crossmap_tips": rtt_114,
        "lowcov_sensitivity_tree": low_res,
    })

if __name__ == "__main__":
    main()

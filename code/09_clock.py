import os, sys, csv, glob, hashlib, math, random, re, statistics, xml.etree.ElementTree as ET
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")
m08 = import_module("08_beast")

REPLICATES = 20
DRT_CHAIN = 25000000
DRT_SAMPLE = 5000
SEED = 1729
MIN_ESS = 200.0
MAX_SPLIT_RHAT = 1.02

def hpd(xs, frac=0.95):
    xs = sorted(xs)
    if len(xs) < 2:
        cfg.die("too few posterior samples for an HPD")
    k = max(1, int(len(xs) * frac))
    best = min(((xs[i + k - 1] - xs[i], i) for i in range(len(xs) - k + 1)))
    return xs[best[1]], xs[best[1] + k - 1]

def ess(xs):
    n = len(xs)
    if n < 10:
        return 0.0
    mean = sum(xs) / n
    centered = [x - mean for x in xs]
    var = sum(c * c for c in centered) / n
    if var <= 0.0:
        return float(n)
    max_lag = min(n - 1, 2000)
    act = 1.0
    prev_pair = None
    for lag in range(1, max_lag, 2):
        if lag + 1 >= n:
            break
        r1 = sum(centered[i] * centered[i + lag] for i in range(n - lag)) / (n * var)
        r2 = sum(centered[i] * centered[i + lag + 1] for i in range(n - lag - 1)) / (n * var)
        pair = r1 + r2
        if pair <= 0.0:
            break
        if prev_pair is not None and pair > prev_pair:
            pair = prev_pair
        act += 2.0 * pair
        prev_pair = pair
    return round(n / max(1.0, act), 2)

def read_log_table(path, burnin=0.10):
    if not os.path.exists(path):
        return None
    header = None
    cols = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            cols = {h: [] for h in header}
            continue
        if len(f) != len(header):
            continue
        for h, v in zip(header, f):
            try:
                cols[h].append(float(v))
            except ValueError:
                pass
    if not header or not cols[header[0]]:
        return None
    n = len(cols[header[0]])
    cut = int(n * burnin)
    return {k: v[cut:] for k, v in cols.items() if len(v) == n}

def split_rhat(chains):
    if len(chains) < 2:
        return None
    min_len = min(len(c) for c in chains)
    half = min_len // 2
    if half < 20:
        return None
    splits = []
    for c in chains:
        splits.append(c[:half])
        splits.append(c[half:2 * half])
    means = [statistics.mean(s) for s in splits]
    vars_within = [statistics.variance(s) for s in splits]
    w_var = statistics.mean(vars_within)
    grand = statistics.mean(means)
    b_over_n = sum((m - grand) ** 2 for m in means) / (len(splits) - 1)
    if w_var <= 0.0:
        return 1.0 if b_over_n <= 0.0 else 99.0
    var_plus = ((half - 1.0) / half) * w_var + b_over_n
    return round(math.sqrt(max(1.0, var_plus / w_var)), 4)

def aicm(log_likelihoods):
    if len(log_likelihoods) < 10:
        return None
    m = statistics.mean(log_likelihoods)
    v = statistics.variance(log_likelihoods)
    return round(-2.0 * m + 2.0 * v, 3)

def summarise_model(name, log_path, max_tip_date=2016.0):
    tab = read_log_table(log_path)
    if tab is None:
        return None
    ll_col = "treeLikelihood" if "treeLikelihood" in tab else "likelihood"
    th_col = "Tree.t:alignment.height" if "Tree.t:alignment.height" in tab else "treeHeight"
    key_params = ["posterior", ll_col, "prior", "clockRate.c", th_col]
    if "ucldStdev.c" in tab:
        key_params.append("ucldStdev.c")
    mrca_cols = [c for c in tab if c.startswith("mrca.") or c.startswith("mrca_")]

    stem = log_path[:-4]
    sub_logs = sorted(glob.glob(f"{stem}_s[0-9]*.log"))
    sub_pairs = []
    for sp in sub_logs:
        st = read_log_table(sp, burnin=0.20)
        if st is not None and len(st.get("clockRate.c", [])) >= 100:
            sub_pairs.append((os.path.basename(sp)[:-4], st))

    if len(sub_pairs) >= 2:
        per_chain_ess = {
            nm: {p: ess(st[p]) for p in key_params if p in st}
            for nm, st in sub_pairs
        }
        ess_map = {
            p: round(min(ess(st[p]) for _, st in sub_pairs if p in st), 2)
            for p in key_params if p in tab and all(p in st for _, st in sub_pairs)
        }
        pooled_ess_sum = {
            p: round(sum(ess(st[p]) for _, st in sub_pairs if p in st), 2)
            for p in key_params if p in tab and all(p in st for _, st in sub_pairs)
        }
        rhat_map = {
            p: split_rhat([st[p] for _, st in sub_pairs])
            for p in key_params if p in tab and all(p in st for _, st in sub_pairs)
        }
    else:
        per_chain_ess = None
        ess_map = {p: ess(tab[p]) for p in key_params if p in tab}
        pooled_ess_sum = None
        rhat_map = {}

    cr = tab["clockRate.c"]
    cr_lo, cr_hi = hpd(cr)
    th_vals = tab[th_col]
    root_dates_ce = [max_tip_date - h for h in th_vals]
    min_ess_val = min(ess_map.values()) if ess_map else 0.0
    out = {
        "log": log_path,
        "post_burnin_samples": len(cr),
        "ess": ess_map,
        "min_ess": min_ess_val,
        "min_per_chain_ess": min_ess_val,
        "converged_ess_ge_200": bool(ess_map and min_ess_val >= MIN_ESS),
        "aicm": aicm(tab[ll_col]),
        "clock_rate_median": statistics.median(cr),
        "clock_rate_hpd95": [cr_lo, cr_hi],
        "tree_height_years_median": round(statistics.median(th_vals), 2),
        "tree_height_years_hpd95": [round(x, 2) for x in hpd(th_vals)],
        "root_tmrca_ce_median": round(statistics.median(root_dates_ce), 2),
        "root_tmrca_ce_hpd95": [round(x, 2) for x in hpd(root_dates_ce)],
        "clade_mrca_date_ce": {},
        "clade_mrca_age_years": {},
    }
    if len(sub_pairs) >= 2:
        out["independent_chains_combined"] = len(sub_pairs)
        out["per_chain_ess"] = per_chain_ess
        out["pooled_ess_sum"] = pooled_ess_sum
        out["per_chain_clock_rate_medians"] = [statistics.median(st["clockRate.c"]) for _, st in sub_pairs]
        out["per_chain_tree_height_medians"] = [round(statistics.median(st[th_col]), 2) for _, st in sub_pairs]
    if "ucldStdev.c" in tab:
        sd = tab["ucldStdev.c"]
        out["ucld_stdev_median"] = round(statistics.median(sd), 5)
        out["ucld_stdev_hpd95"] = [round(x, 5) for x in hpd(sd)]
    if "rateStat.c.coefficientOfVariation" in tab:
        cov = tab["rateStat.c.coefficientOfVariation"]
        out["rate_cov_median"] = round(statistics.median(cov), 5)
        out["rate_cov_hpd95"] = [round(x, 5) for x in hpd(cov)]
    for mc in mrca_cols:
        vals = tab[mc]
        m = re.search(r"\(([^)]+)\)", mc)
        label = m.group(1) if m else mc
        mono_col = f"monophyletic({label})"
        mono_prob = round(statistics.mean(tab[mono_col]), 4) if mono_col in tab else None
        if len(sub_pairs) >= 2 and all(mc in st for _, st in sub_pairs):
            mc_ess = round(min(ess(st[mc]) for _, st in sub_pairs), 2)
            mc_ess_sum = round(sum(ess(st[mc]) for _, st in sub_pairs), 2)
            mc_rhat = split_rhat([st[mc] for _, st in sub_pairs])
            rhat_map[f"mrca:{label}"] = mc_rhat
            per_chain_ce = [
                round(statistics.median(st[mc]) if mc.startswith("mrca.date(") else statistics.median(max_tip_date - v for v in st[mc]), 2)
                for _, st in sub_pairs
            ]
        else:
            mc_ess = ess(vals)
            mc_ess_sum = None
            mc_rhat = None
            per_chain_ce = None
        if mc.startswith("mrca.date("):
            dates_ce = vals
            ages_yr = [max_tip_date - v for v in vals]
        else:
            ages_yr = vals
            dates_ce = [max_tip_date - v for v in vals]
        ce_entry = {
            "median": round(statistics.median(dates_ce), 2),
            "hpd95": [round(x, 2) for x in hpd(dates_ce)],
            "ess": mc_ess,
            "posterior_prob_monophyletic": mono_prob,
        }
        if mc_ess_sum is not None:
            ce_entry["pooled_ess_sum"] = mc_ess_sum
            ce_entry["split_rhat"] = mc_rhat
            ce_entry["per_chain_medians_ce"] = per_chain_ce
        out["clade_mrca_date_ce"][label] = ce_entry
        out["clade_mrca_age_years"][label] = {
            "median": round(statistics.median(ages_yr), 2),
            "hpd95": [round(x, 2) for x in hpd(ages_yr)],
            "ess": mc_ess,
            "posterior_prob_monophyletic": mono_prob,
        }
    if len(sub_pairs) >= 2:
        valid_rhats = [v for v in rhat_map.values() if v is not None]
        max_rhat = max(valid_rhats) if valid_rhats else None
        out["split_rhat"] = rhat_map
        out["max_split_rhat"] = max_rhat
        out["converged_rhat_le_1_02"] = bool(max_rhat is not None and max_rhat <= MAX_SPLIT_RHAT)
        out["converged"] = bool(out["converged_ess_ge_200"] and out["converged_rhat_le_1_02"])
    else:
        out["split_rhat"] = None
        out["max_split_rhat"] = None
        out["converged_rhat_le_1_02"] = None
        out["converged"] = out["converged_ess_ge_200"]
    return out

def write_clustered_randomised():
    src = cfg.need(f"{cfg.DIRS['beast']}/leprae_ucld.xml", "relaxed-clock XML from 08_beast.py")
    src_sha = hashlib.sha256(open(src, "rb").read()).hexdigest()
    sha_file = f"{cfg.DIRS['beast']}/drt_source_sha256.txt"
    prev_sha = open(sha_file).read().strip() if os.path.exists(sha_file) else ""
    force_regen = (prev_sha != src_sha)
    rows = list(csv.DictReader(open(cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohorts")), delimiter="\t"))
    cohort_of = {r["individual"]: r["cohort"] for r in rows}
    rooted_main = f"{cfg.DIRS['tree']}/leprae_ml.rooted.nwk"

    tree = ET.parse(src)
    root = tree.getroot()
    trait_el = root.find(".//trait[@id='dateTrait.t:alignment']")
    if trait_el is None:
        cfg.die("no dateTrait.t:alignment found in leprae_ucld.xml")

    pairs = [p.strip() for p in trait_el.attrib["value"].split(",") if p.strip()]
    names = [p.split("=")[0].strip() for p in pairs]
    dates = [float(p.split("=")[1].strip()) for p in pairs]

    clusters = {}
    for idx, (n, d) in enumerate(zip(names, dates)):
        ckey = (cohort_of.get(n, "other"), int(round(d / 25.0)))
        clusters.setdefault(ckey, []).append(idx)
    cluster_keys = sorted(clusters.keys())
    cluster_rep_dates = [statistics.mean(dates[i] for i in clusters[k]) for k in cluster_keys]

    rng = random.Random(SEED)
    made = []
    for rep in range(REPLICATES):
        tcopy = ET.parse(src)
        rcopy = tcopy.getroot()
        run_el = rcopy.find("run")
        run_el.attrib["chainLength"] = str(DRT_CHAIN)
        state_el = run_el.find("state")
        if state_el is not None:
            state_el.attrib["storeEvery"] = str(DRT_SAMPLE)

        prior_el = rcopy.find(".//distribution[@id='prior']")
        for child in list(prior_el):
            if child.attrib.get("id", "").startswith("tipPrior_"):
                prior_el.remove(child)
        for child in list(run_el):
            if child.tag == "operator" and child.attrib.get("id", "").startswith("tipDate_"):
                run_el.remove(child)
        tracelog = rcopy.find(".//logger[@id='tracelog']")
        tracelog.attrib["fileName"] = f"drt_{rep:02d}.log"
        tracelog.attrib["logEvery"] = str(DRT_SAMPLE)
        for child in list(tracelog):
            if child.attrib.get("idref", "").startswith("tipPrior_"):
                tracelog.remove(child)
        treelog = rcopy.find(".//logger[@id='treelog']")
        treelog.attrib["fileName"] = f"drt_{rep:02d}.trees"
        treelog.attrib["logEvery"] = str(DRT_SAMPLE)

        perm_dates = cluster_rep_dates[:]
        rng.shuffle(perm_dates)
        assigned = [0.0] * len(names)
        for c_idx, ckey in enumerate(cluster_keys):
            for tip_i in clusters[ckey]:
                assigned[tip_i] = round(perm_dates[c_idx], 1)

        new_trait = ",\n      ".join(f"{n}={d:.1f}" for n, d in zip(names, assigned))
        rcopy.find(".//trait[@id='dateTrait.t:alignment']").attrib["value"] = new_trait

        shuf_mid = {n: d for n, d in zip(names, assigned)}
        shuf_nwk = m08.build_starting_chronogram(rooted_main, set(names), shuf_mid)
        init_el = run_el.find("init")
        if init_el is not None:
            if shuf_nwk and init_el.attrib.get("id") == "StartTree.t":
                init_el.attrib["newick"] = shuf_nwk
            else:
                run_el.remove(init_el)
                rt = ET.SubElement(run_el, "init", {
                    "id": "RandomTree.t", "spec": "RandomTree",
                    "estimate": "false", "initial": "@Tree.t:alignment", "taxa": "@alignment",
                })
                pm = ET.SubElement(rt, "populationModel", {"id": "CP0.t", "spec": "ConstantPopulation"})
                p_el = ET.SubElement(pm, "parameter", {"id": "randomPopSize.t", "name": "popSize"})
                p_el.text = "2000.0"

        out = f"{cfg.DIRS['beast']}/drt_{rep:02d}.xml"
        if not force_regen and os.path.exists(out) and os.path.exists(f"{cfg.DIRS['beast']}/drt_{rep:02d}.log"):
            made.append(out)
            continue
        tcopy.write(out, encoding="utf-8", xml_declaration=True)
        made.append(out)
    open(sha_file, "w").write(src_sha + "\n")
    return made

def main():
    cfg.mkdirs()
    made = write_clustered_randomised()
    if "--stage-only" in sys.argv or os.environ.get("CLOCK_STAGE_ONLY") == "1":
        print(f"Staged {len(made)} clustered DRT XMLs ({DRT_CHAIN} steps each)")
        return
    rows = list(csv.DictReader(open(cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohorts")), delimiter="\t"))
    max_tip_date = max(
        float(r["date_max"]) for r in rows if r["cohort"] != "outgroup_lepromatosis" and r.get("date_max")
    )

    models = {}
    for mname in ("strict", "ucld", "ucld_skyline", "no_crossmap_strict", "no_crossmap_ucld", "with_lowcov_ucld"):
        lp = f"{cfg.DIRS['beast']}/leprae_{mname}.log"
        res = summarise_model(mname, lp, max_tip_date=max_tip_date)
        if res is not None:
            models[mname] = res

    if "strict" not in models or "ucld" not in models:
        cfg.write_json("09_clock.json", {
            "randomised_xml": made,
            "drt_chain_length": DRT_CHAIN,
            "models_completed": list(models.keys()),
            "status": "XMLs written; run BEAST on leprae_strict.xml, leprae_ucld.xml (and optional "
                      "leprae_ucld_skyline.xml) plus drt_*.xml, then rerun 09_clock.py",
        })
        return

    aicm_strict = models["strict"]["aicm"]
    aicm_ucld = models["ucld"]["aicm"]
    delta_aicm_strict_minus_ucld = round(aicm_strict - aicm_ucld, 3)
    ucld_sd_lo = models["ucld"]["ucld_stdev_hpd95"][0]
    strict_conv = models["strict"]["converged"]
    ucld_conv = models["ucld"]["converged"]
    preferred_clock = (
        "ucld" if (ucld_conv and delta_aicm_strict_minus_ucld > 10.0 and ucld_sd_lo > 0.05) else "strict"
    )

    reps = {}
    for i in range(REPLICATES):
        tab = read_log_table(f"{cfg.DIRS['beast']}/drt_{i:02d}.log")
        if tab and "clockRate.c" in tab:
            reps[f"drt_{i:02d}"] = list(hpd(tab["clockRate.c"]))

    drt_complete = (len(reps) == REPLICATES)
    drt_by_clock = {}
    for cname in ("strict", "ucld"):
        cmed = models[cname]["clock_rate_median"]
        clo, chi = models[cname]["clock_rate_hpd95"]
        c_cont = [k for k, (a, b) in reps.items() if a <= cmed <= b]
        c_over = [k for k, (a, b) in reps.items() if not (chi < a or b < clo)]
        drt_by_clock[cname] = {
            "clock_rate_median": cmed,
            "clock_rate_hpd95": [clo, chi],
            "replicates_containing_real_median": c_cont,
            "replicates_overlapping_real": c_over,
            "cr1_passed": bool(drt_complete and len(c_cont) == 0),
            "cr2_passed": bool(drt_complete and len(c_over) == 0),
        }

    primary_cr_med = models[preferred_clock]["clock_rate_median"]
    primary_cr_lo, primary_cr_hi = models[preferred_clock]["clock_rate_hpd95"]
    containing_med = drt_by_clock[preferred_clock]["replicates_containing_real_median"]
    overlapping = drt_by_clock[preferred_clock]["replicates_overlapping_real"]

    out_json = {
        "max_tip_date_ce": max_tip_date,
        "convergence_thresholds": {
            "min_per_chain_ess": MIN_ESS,
            "max_split_rhat": MAX_SPLIT_RHAT,
        },
        "models": models,
        "aicm_comparison": {
            "strict_aicm": aicm_strict,
            "ucld_aicm": aicm_ucld,
            "delta_aicm_strict_minus_ucld": delta_aicm_strict_minus_ucld,
            "strict_converged": strict_conv,
            "ucld_converged": ucld_conv,
            "preferred_clock": preferred_clock,
        },
        "drt_replicates_completed": len(reps),
        "drt_replicates_expected": REPLICATES,
        "drt_by_clock": drt_by_clock,
        "real_clock_rate_median": primary_cr_med,
        "real_clock_rate_hpd95": [primary_cr_lo, primary_cr_hi],
        "randomised_hpd95": reps,
        "replicates_containing_real_median": containing_med,
        "replicates_overlapping_real": overlapping,
        "temporal_signal_cr1_passed": (drt_complete and len(containing_med) == 0),
        "temporal_signal_cr2_passed": (drt_complete and len(overlapping) == 0),
    }
    cfg.write_json("09_clock.json", out_json)

    if not drt_complete:
        cfg.die(f"only {len(reps)} of {REPLICATES} clustered DRT runs have logs; run remaining drt_*.xml")
    if not models[preferred_clock]["converged"]:
        sys.stderr.write(
            f"WARNING: preferred clock model '{preferred_clock}' did not meet convergence gate "
            f"(min_per_chain_ess={models[preferred_clock]['min_per_chain_ess']}, "
            f"max_split_rhat={models[preferred_clock]['max_split_rhat']})\n"
        )
    if overlapping:
        sys.stderr.write(
            f"WARNING: real clock rate 95% HPD overlaps {len(overlapping)} of {REPLICATES} "
            f"clustered date-randomised replicates ({overlapping}); CR1={len(containing_med) == 0}\n"
        )

if __name__ == "__main__":
    main()

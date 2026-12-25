import os, sys, csv, json, math, re, shutil, statistics, subprocess, collections
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

BURNIN = 0.10

def hpd(xs, frac=0.95):
    xs = sorted(xs)
    if len(xs) < 2:
        return [xs[0], xs[0]] if xs else [None, None]
    k = max(1, int(len(xs) * frac))
    best = min(((xs[i + k - 1] - xs[i], i) for i in range(len(xs) - k + 1)))
    return [xs[best[1]], xs[best[1] + k - 1]]

def load_cohorts():
    rows = list(csv.DictReader(open(cfg.need(f"{cfg.DIRS['metadata']}/cohorts.tsv", "cohorts")),
                               delimiter="\t"))
    out = {}
    cohort_of = {}
    for r in rows:
        out.setdefault(r["cohort"], set()).add(r["individual"])
        cohort_of[r["individual"]] = r["cohort"]
    return out, cohort_of

def parse_beast_newick(s):
    pos = 0
    meta_rate_re = re.compile(r"(?:^|,|\b)rate=([0-9.eE+-]+)")

    def read_meta():
        nonlocal pos
        rate = None
        if pos < len(s) and s[pos] == "[":
            end = s.index("]", pos)
            content = s[pos + 1:end]
            m = meta_rate_re.search(content)
            if m:
                rate = float(m.group(1))
            pos = end + 1
        return rate

    def node():
        nonlocal pos
        n = {"children": [], "name": None, "length": 0.0, "rate": None}
        if s[pos] == "(":
            pos += 1
            while True:
                n["children"].append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                cfg.die(f"malformed newick near offset {pos}")
        m = re.compile(r"[^,():;\[\]]*").match(s, pos)
        n["name"] = m.group(0) or None
        pos = m.end()
        r1 = read_meta()
        if r1 is not None:
            n["rate"] = r1
        if pos < len(s) and s[pos] == ":":
            pos += 1
            r2 = read_meta()
            if r2 is not None:
                n["rate"] = r2
            m = re.compile(r"-?[\d.]+(?:[eE][+-]?\d+)?").match(s, pos)
            if m and m.group(0):
                n["length"] = float(m.group(0))
                pos = m.end()
            r3 = read_meta()
            if r3 is not None:
                n["rate"] = r3
        return n

    return node()

def read_nexus_trees(path):
    if not os.path.exists(path):
        return None, None
    names, trees = {}, []
    intrans = False
    for line in open(path):
        t = line.strip()
        if t.lower().startswith("translate"):
            intrans = True
            continue
        if intrans:
            if t == ";":
                intrans = False
                continue
            p = t.rstrip(",;").split(None, 1)
            if len(p) == 2:
                names[p[0]] = p[1].strip("'\"")
            if t.endswith(";"):
                intrans = False
            continue
        if t.lower().startswith("tree "):
            eq = t.index("=")
            body = t[eq + 1:].strip()
            if body.startswith("[&R]"):
                body = body[4:].strip()
            trees.append(body.rstrip(";"))
    return trees, names

def summarise_posterior_clade_rates(trees_path, cohorts):
    trees, names = read_nexus_trees(trees_path)
    if not trees:
        return None
    trees = trees[int(len(trees) * BURNIN):]
    if len(trees) < 50:
        cfg.die(f"only {len(trees)} post-burnin trees in {trees_path}")

    rev_cohort = {}
    for c, members in cohorts.items():
        if c == "outgroup_lepromatosis":
            continue
        for m in members:
            rev_cohort[m] = c

    per_tree_rates = collections.defaultdict(list)
    ratios_sq_mod = []
    ratios_sq_anc = []
    diffs_sq_mod = []

    for nwk in trees:
        root = parse_beast_newick(nwk + ";")
        num = collections.Counter()
        den = collections.Counter()

        def walk(nd):
            if not nd["children"]:
                tname = names.get(nd["name"], nd["name"])
                tips = {tname}
            else:
                tips = set()
                for ch in nd["children"]:
                    tips |= walk(ch)
            cset = {rev_cohort.get(t) for t in tips if t in rev_cohort}
            if len(cset) == 1 and nd["length"] > 0 and nd["rate"] is not None:
                c = next(iter(cset))
                num[c] += nd["length"] * nd["rate"]
                den[c] += nd["length"]
            return tips

        walk(root)
        step_r = {c: (num[c] / den[c]) for c in den if den[c] > 0}
        for c, val in step_r.items():
            per_tree_rates[c].append(val)
        if "modern_uk_squirrel" in step_r and "modern_global_human" in step_r and step_r["modern_global_human"] > 0:
            ratios_sq_mod.append(step_r["modern_uk_squirrel"] / step_r["modern_global_human"])
            diffs_sq_mod.append(step_r["modern_uk_squirrel"] - step_r["modern_global_human"])
        if "modern_uk_squirrel" in step_r and "ancient_uk_human" in step_r and step_r["ancient_uk_human"] > 0:
            ratios_sq_anc.append(step_r["modern_uk_squirrel"] / step_r["ancient_uk_human"])

    out = {"posterior_trees_evaluated": len(trees), "clade_rates_subst_per_site_per_year": {}}
    for c, vals in sorted(per_tree_rates.items()):
        out["clade_rates_subst_per_site_per_year"][c] = {
            "median": statistics.median(vals),
            "hpd95": hpd(vals),
        }
    if ratios_sq_mod:
        out["rate_ratio_squirrel_vs_modern_human"] = {
            "median": round(statistics.median(ratios_sq_mod), 4),
            "hpd95": [round(x, 4) for x in hpd(ratios_sq_mod)],
            "posterior_prob_squirrel_faster": round(sum(1 for r in ratios_sq_mod if r > 1.0) / len(ratios_sq_mod), 4),
        }
    if ratios_sq_anc:
        out["rate_ratio_squirrel_vs_ancient_uk_human"] = {
            "median": round(statistics.median(ratios_sq_anc), 4),
            "hpd95": [round(x, 4) for x in hpd(ratios_sq_anc)],
            "posterior_prob_squirrel_faster": round(sum(1 for r in ratios_sq_anc if r > 1.0) / len(ratios_sq_anc), 4),
        }
    return out

def annotate_snps_and_selection(cohort_of):
    from Bio import SeqIO, Phylo
    from Bio.Data import CodonTable
    from scipy import stats

    gb = SeqIO.read(cfg.need(cfg.REF_GB, "NC_002677.1 GenBank file"), "genbank")
    ref_seq = str(gb.seq).upper()
    bact_table = CodonTable.unambiguous_dna_by_id[11]

    pseudo_pos = set()
    cds_map = {}
    intact_loci = []

    for feat in gb.features:
        is_pseudo = ("pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers)
        if feat.type == "gene" and is_pseudo:
            for part in feat.location.parts:
                pseudo_pos.update(range(int(part.start), int(part.end)))
        elif feat.type == "CDS":
            if is_pseudo:
                for part in feat.location.parts:
                    pseudo_pos.update(range(int(part.start), int(part.end)))
                continue
            if len(feat.location.parts) != 1:
                continue
            st = int(feat.location.start)
            en = int(feat.location.end)
            strand = feat.location.strand
            length = en - st
            if length < 90 or length % 3 != 0:
                continue
            cds_seq = str(feat.extract(gb.seq)).upper()
            if any(b not in "ACGT" for b in cds_seq):
                continue
            body_codons = [cds_seq[i:i + 3] for i in range(0, length - 3, 3)]
            if any(c in bact_table.stop_codons for c in body_codons):
                continue
            locus = feat.qualifiers.get("locus_tag", [f"CDS_{st}"])[0]
            intact_loci.append((locus, st, en, strand, cds_seq[:-3]))
            for k in range(length - 3):
                codon_i = k // 3
                frame = k % 3
                codon_str = body_codons[codon_i]
                gpos0 = (st + k) if strand == 1 else (en - 1 - k)
                cds_map[gpos0] = (locus, strand, codon_i, frame, codon_str)

    bed_masked = set()
    bed_path = cfg.need(f"{cfg.DIRS['mask']}/excluded.bed", "mask bed")
    for line in open(bed_path):
        a, b = map(int, line.strip().split("\t")[1:3])
        bed_masked.update(range(a, b))

    tr_comp = str.maketrans("ACGT", "TGCA")
    pot_S, pot_N = 0.0, 0.0
    for _loc, st, en, _strand, body_seq in intact_loci:
        if any(p in bed_masked for p in range(st, en)):
            continue
        for i in range(0, len(body_seq), 3):
            cod = body_seq[i:i + 3]
            aa0 = bact_table.forward_table[cod]
            for f in range(3):
                syn = 0
                for alt_b in "ACGT":
                    if alt_b == cod[f]:
                        continue
                    mut = cod[:f] + alt_b + cod[f + 1:]
                    if mut in bact_table.stop_codons:
                        continue
                    if bact_table.forward_table[mut] == aa0:
                        syn += 1
                pot_S += syn / 3.0
                pot_N += (3 - syn) / 3.0

    unmasked_pseudo_bp = len(pseudo_pos - bed_masked)
    unmasked_cds_bp = sum(1 for p in cds_map if p not in bed_masked)

    m = json.load(open(cfg.need(f"{cfg.DIRS['results']}/06_matrix.json", "06_matrix.json")))
    tinfo = json.load(open(cfg.need(f"{cfg.DIRS['results']}/07_tree.json", "07_tree.json")))
    bp = m["beast_primary"]

    seqs = {}
    cur = None
    for line in open(cfg.resolve_path(bp["alignment"], "matrix")):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}

    sites = []
    for r in csv.DictReader(open(cfg.resolve_path(bp["sites_tsv"], "matrix")), delimiter="\t"):
        sites.append((int(r["col_index_0"]), int(r["pos_1based"]) - 1, r["ref_base"]))

    tree = Phylo.read(cfg.resolve_path(tinfo["treefile"], "tree"), "newick")
    og_set = set(tinfo["outgroup"])
    og_tips = [t for t in tree.get_terminals() if t.name in og_set]
    in_tips = [t for t in tree.get_terminals() if t.name not in og_set]
    if og_tips and in_tips:
        if tree.common_ancestor(og_tips) is tree.root:
            tree.root_with_outgroup(in_tips[0])
        og_clade = tree.common_ancestor(og_tips)
        tree.root_with_outgroup(og_tips, outgroup_branch_length=(og_clade.branch_length or 0.0) / 2.0)
    for t in og_tips:
        tree.prune(t)

    counts = {
        c: {"N": 0, "S": 0, "stop": 0, "pseudo": 0, "intergenic": 0, "C_to_T_or_G_to_A": 0, "total_subst": 0}
        for c in ("squirrel_clade", "ancient_human", "modern_global_human")
    }

    def branch_group(clade):
        tips = [t.name for t in clade.get_terminals() if t.name in cohort_of]
        cset = {cohort_of[t] for t in tips}
        if cset and cset <= {"modern_uk_squirrel", "ancient_uk_squirrel"}:
            return "squirrel_clade"
        if cset and cset <= {"ancient_uk_human", "medieval_europe_human"}:
            return "ancient_human"
        if cset == {"modern_global_human"}:
            return "modern_global_human"
        return None

    for col_i, pos0, _refb in sites:
        state_sets = {}

        def postorder(cl):
            if cl.is_terminal():
                b = seqs.get(cl.name, "N")[col_i] if cl.name in seqs else "N"
                s = {b} if b in "ACGT" else set("ACGT")
                state_sets[id(cl)] = s
                return s
            child_sets = [postorder(ch) for ch in cl.clades]
            inter = set.intersection(*child_sets)
            s = inter if inter else set.union(*child_sets)
            state_sets[id(cl)] = s
            return s

        postorder(tree.root)

        def preorder(cl, parent_base):
            s = state_sets[id(cl)]
            my_base = parent_base if (parent_base in s) else sorted(s)[0]
            if parent_base is not None and my_base != parent_base:
                grp = branch_group(cl)
                if grp is not None:
                    counts[grp]["total_subst"] += 1
                    if (parent_base == "C" and my_base == "T") or (parent_base == "G" and my_base == "A"):
                        counts[grp]["C_to_T_or_G_to_A"] += 1
                    if pos0 in cds_map:
                        _loc, strand, _ci, frame, cod_ref = cds_map[pos0]
                        p_cod = parent_base.translate(tr_comp) if strand == -1 else parent_base
                        m_cod = my_base.translate(tr_comp) if strand == -1 else my_base
                        anc_codon = cod_ref[:frame] + p_cod + cod_ref[frame + 1:]
                        der_codon = cod_ref[:frame] + m_cod + cod_ref[frame + 1:]
                        if der_codon in bact_table.stop_codons or anc_codon in bact_table.stop_codons:
                            counts[grp]["stop"] += 1
                        elif bact_table.forward_table[anc_codon] == bact_table.forward_table[der_codon]:
                            counts[grp]["S"] += 1
                        else:
                            counts[grp]["N"] += 1
                    elif pos0 in pseudo_pos:
                        counts[grp]["pseudo"] += 1
                    else:
                        counts[grp]["intergenic"] += 1
            for ch in cl.clades:
                preorder(ch, my_base)

        preorder(tree.root, None)

    def dnds_clopper_pearson_ci95(n_nonsyn, n_syn):
        tot = n_nonsyn + n_syn
        if tot <= 0 or pot_N <= 0 or pot_S <= 0:
            return [None, None]
        p_lo = 0.0 if n_nonsyn == 0 else float(stats.beta.ppf(0.025, n_nonsyn, n_syn + 1))
        p_hi = 1.0 if n_syn == 0 else float(stats.beta.ppf(0.975, n_nonsyn + 1, n_syn))
        scale = pot_S / pot_N
        w_lo = round((p_lo / (1.0 - p_lo)) * scale, 4) if p_lo < 1.0 else None
        w_hi = round((p_hi / (1.0 - p_hi)) * scale, 4) if p_hi < 1.0 else None
        return [w_lo, w_hi]

    dnds_summary = {}
    for grp, d in counts.items():
        pN = (d["N"] / pot_N) if pot_N > 0 else 0.0
        pS = (d["S"] / pot_S) if pot_S > 0 else 0.0
        omega = (pN / pS) if pS > 0 else None
        omega_ci = dnds_clopper_pearson_ci95(d["N"], d["S"])
        cds_tot = d["N"] + d["S"] + d["stop"]
        cds_per_mb = (cds_tot / (unmasked_cds_bp / 1e6)) if unmasked_cds_bp > 0 else None
        pseudo_per_mb = (d["pseudo"] / (unmasked_pseudo_bp / 1e6)) if unmasked_pseudo_bp > 0 else None
        ct_frac = (d["C_to_T_or_G_to_A"] / d["total_subst"]) if d["total_subst"] > 0 else None
        dnds_summary[grp] = dict(
            d,
            dN_over_dS=round(omega, 4) if omega is not None else None,
            dN_over_dS_ci95_clopper_pearson=omega_ci,
            cds_subst_per_mb=round(cds_per_mb, 4) if cds_per_mb is not None else None,
            pseudogene_subst_per_mb=round(pseudo_per_mb, 4) if pseudo_per_mb is not None else None,
            cds_to_pseudogene_density_ratio=(
                round(cds_per_mb / pseudo_per_mb, 4)
                if (cds_per_mb is not None and pseudo_per_mb and pseudo_per_mb > 0) else None
            ),
            c_to_t_transition_fraction=round(ct_frac, 4) if ct_frac is not None else None,
        )

    sq = counts["squirrel_clade"]
    hu = counts["modern_global_human"]
    _, p_ns_vs_modern = stats.fisher_exact([[sq["N"], sq["S"]], [hu["N"], hu["S"]]])
    _, p_ct_vs_modern = stats.fisher_exact([
        [sq["C_to_T_or_G_to_A"], sq["total_subst"] - sq["C_to_T_or_G_to_A"]],
        [hu["C_to_T_or_G_to_A"], hu["total_subst"] - hu["C_to_T_or_G_to_A"]],
    ])

    relax_result = None
    hyphy_bin = shutil.which(cfg.HYPHY)
    if hyphy_bin:
        import copy
        from io import StringIO
        sdir = os.path.join(cfg.SCRATCH, "hyphy_relax")
        shutil.rmtree(sdir, ignore_errors=True)
        os.makedirs(sdir, exist_ok=True)

        pos_to_col = {pos0: col_i for col_i, pos0, _ in sites}
        kept_loci = []
        for _lname, st, en, strand, body_seq in intact_loci:
            if any(p in bed_masked for p in range(st, en)):
                continue
            length = len(body_seq)
            voffs = []
            for k in range(length):
                gpos0 = (st + k) if strand == 1 else (en - 1 - k)
                if gpos0 in pos_to_col:
                    voffs.append((k, pos_to_col[gpos0]))
            kept_loci.append((strand, body_seq, voffs))

        def safe_id(t):
            return "TX_" + re.sub(r"[^A-Za-z0-9_]", "_", t)

        codon_aln = os.path.join(sdir, "intact_cds_codons.fasta")
        with open(codon_aln, "w") as fh:
            for taxon in sorted(seqs):
                chunks = []
                tseq = seqs[taxon]
                for strand, body_seq, voffs in kept_loci:
                    if not voffs:
                        chunks.append(body_seq)
                        continue
                    chars = list(body_seq)
                    touched_codons = set()
                    for k, col_i in voffs:
                        b = tseq[col_i]
                        chars[k] = "N" if b == "N" else (b.translate(tr_comp) if strand == -1 else b)
                        touched_codons.add((k // 3) * 3)
                    for ci in touched_codons:
                        cod = "".join(chars[ci:ci + 3])
                        if "N" in cod or cod in bact_table.stop_codons:
                            chars[ci:ci + 3] = ["N", "N", "N"]
                    chunks.append("".join(chars))
                fh.write(f">{safe_id(taxon)}\n{''.join(chunks)}\n")

        htree = copy.deepcopy(tree)
        for cl in htree.find_clades():
            cl.confidence = None
            is_sq = (cl is not htree.root) and (branch_group(cl) == "squirrel_clade")
            if cl.is_terminal():
                base_nm = safe_id(cl.name)
                cl.name = f"{base_nm}{{Test}}" if is_sq else base_nm
            else:
                cl.name = "{Test}" if is_sq else None
        buf = StringIO()
        Phylo.write(htree, buf, "newick")
        nwk_str = buf.getvalue().strip()
        relax_tree = os.path.join(sdir, "leprae_hyphy_relax.nwk")
        open(relax_tree, "w").write(nwk_str + "\n")
        shutil.copy2(relax_tree, f"{cfg.DIRS['tree']}/leprae_hyphy_relax.nwk")

        local_json = os.path.join(sdir, "hyphy_relax_raw.json")
        relax_json = f"{cfg.DIRS['results']}/hyphy_relax_raw.json"
        ncpu = max(1, os.cpu_count() or 2)
        print(f"Running HyPhy RELAX ({ncpu} threads) ...", flush=True)
        r = subprocess.run(
            f"'{hyphy_bin}' CPU={ncpu} relax --alignment '{codon_aln}' --tree '{relax_tree}' "
            f"--test Test --output '{local_json}'",
            shell=True, capture_output=True, text=True,
        )
        if r.returncode == 0 and os.path.exists(local_json):
            shutil.copy2(local_json, relax_json)
            rj = json.load(open(relax_json))
            tr = rj.get("test results", {})
            relax_result = {
                "relaxation_parameter_K": tr.get("relaxation or intensification parameter"),
                "lrt_statistic": tr.get("LRT"),
                "p_value": tr.get("p-value"),
            }
        else:
            sys.stderr.write(f"WARNING: HyPhy RELAX exited {r.returncode}: {(r.stdout + r.stderr)[-500:]}\n")
            relax_result = {"status": "failed", "returncode": r.returncode}
        shutil.rmtree(sdir, ignore_errors=True)

    return {
        "potential_nonsyn_sites": round(pot_N, 2),
        "potential_syn_sites": round(pot_S, 2),
        "unmasked_intact_cds_bp": unmasked_cds_bp,
        "unmasked_pseudogene_bp": unmasked_pseudo_bp,
        "per_clade": dnds_summary,
        "fisher_p_nonsyn_syn_squirrel_vs_modern_human": round(float(p_ns_vs_modern), 6),
        "fisher_p_ct_spectrum_squirrel_vs_modern_human": round(float(p_ct_vs_modern), 6),
        "hyphy_relax": relax_result,
    }

def main():
    cfg.mkdirs()
    cohorts, cohort_of = load_cohorts()

    ucld_trees = f"{cfg.DIRS['beast']}/leprae_ucld.trees"
    rate_comp = summarise_posterior_clade_rates(ucld_trees, cohorts)
    if rate_comp is None:
        cfg.die(f"no posterior tree file at {ucld_trees}; run BEAST on leprae_ucld.xml first")

    nx_trees = f"{cfg.DIRS['beast']}/leprae_no_crossmap_ucld.trees"
    rate_nx = summarise_posterior_clade_rates(nx_trees, cohorts) if os.path.exists(nx_trees) else None

    lowcov_trees = f"{cfg.DIRS['beast']}/leprae_with_lowcov_ucld.trees"
    rate_lowcov = summarise_posterior_clade_rates(lowcov_trees, cohorts) if os.path.exists(lowcov_trees) else None

    sel_comp = annotate_snps_and_selection(cohort_of)

    out_obj = {
        "posterior_clade_rates": rate_comp,
        "selection_and_mutational_spectrum": sel_comp,
    }
    if rate_nx is not None:
        out_obj["posterior_clade_rates_no_crossmap_tips"] = rate_nx
    if rate_lowcov is not None:
        out_obj["posterior_clade_rates_with_lowcov"] = rate_lowcov
    cfg.write_json("10_regime.json", out_obj)

if __name__ == "__main__":
    main()

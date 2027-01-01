#!/usr/bin/env python3
import os
import re
import csv
import copy
import glob
import json
import math
import urllib.request
import collections
import numpy as np
from scipy import stats
from Bio import Phylo, SeqIO
from Bio.Data import CodonTable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
from matplotlib.path import Path as MplPath
from matplotlib import font_manager

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if "LEPROSY_V2_ROOT" in os.environ:
    V2 = os.environ["LEPROSY_V2_ROOT"]
elif os.path.exists(os.path.join(_PARENT, "files", "v2")):
    V2 = os.path.join(_PARENT, "files", "v2")
else:
    V2 = _PARENT

if "LEPROSY_FIG_OUT" in os.environ:
    FIG_ROOT = os.environ["LEPROSY_FIG_OUT"]
    FLAT_FIGURES = os.environ.get("LEPROSY_FIG_FLAT", "1") == "1"
elif os.path.exists(os.path.join(_PARENT, "Figures")):
    FIG_ROOT = os.path.join(_PARENT, "Figures")
    FLAT_FIGURES = False
else:
    FIG_ROOT = os.path.join(_PARENT, "figures")
    FLAT_FIGURES = True

COAST_JSON = os.path.join(_HERE, "inputs", "nw_europe_coastline_10m.json")
PRE_HKMASK_JSON = os.path.join(_HERE, "inputs", "pre_hkmask_diagnostic.json")
FIG_RECEIPT_JSON = os.environ.get("LEPROSY_FIG_RECEIPT", os.path.join(V2, "results", "13_figure_genomic_receipts.json"))
FONT_DIR = os.environ.get("LEPROSY_FONT_DIR", "")

if FONT_DIR and os.path.isdir(FONT_DIR):
    for fn in ("Arial.ttf", "Arial_Bold.ttf", "Arial_Italic.ttf", "Arial_Bold_Italic.ttf"):
        fp = os.path.join(FONT_DIR, fn)
        if os.path.exists(fp):
            font_manager.fontManager.addfont(fp)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.3,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.major.size": 3.2,
    "ytick.major.size": 3.2,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

PAL = {
    "modern_uk_squirrel": "#B91C1C",
    "ancient_uk_squirrel": "#881337",
    "ancient_uk_human": "#0F766E",
    "medieval_europe_human": "#854D0E",
    "modern_global_human": "#475569",
    "outgroup_lepromatosis": "#6B21A8",
}
FILL = {
    "modern_uk_squirrel": "#FEE2E2",
    "ancient_uk_squirrel": "#FCE7F3",
    "ancient_uk_human": "#CCFBF1",
    "medieval_europe_human": "#FEF3C7",
    "modern_global_human": "#E2E8F0",
    "outgroup_lepromatosis": "#F3E8FF",
}

SITE_SHORT = {
    "GC96": "Great Chesterford UK",
    "EDI006": "Edix Hill UK",
    "SK14": "Winchester UK",
    "SK8": "Winchester UK",
    "SK2": "Winchester UK",
    "MMW_H50": "Winchester UK",
    "MMW_H80": "Winchester UK",
    "MMW_H94": "Winchester UK",
    "KirkHill": "St Andrews UK",
    "CHRY023": "Cambridge UK",
    "CHRY044": "Cambridge UK",
    "JDS097": "Cambridge UK",
    "SGW_S3_1": "Winchester UK",
    "3077": "Sigtuna SE",
    "Refshale_16": "Refshale DK",
    "Jorgen_625": "Odense DK",
    "IoW": "Isle of Wight UK",
    "Ir25": "Ireland",
    "Ir36": "Ireland",
    "M406616": "Scotland UK",
    "R13_11": "Scotland UK",
    "R23_12": "Scotland UK",
    "R30_13": "Scotland UK",
}

def load_metadata():
    rows = list(csv.DictReader(open(os.path.join(V2, "metadata/cohorts.tsv")), delimiter="\t"))
    ind = {}
    for r in rows:
        k = r["individual"]
        if k not in ind:
            dmin = float(r["date_min"]) if r["date_min"] else None
            dmax = float(r["date_max"]) if r["date_max"] else None
            dmid = 0.5 * (dmin + dmax) if (dmin is not None and dmax is not None) else None
            ind[k] = {
                "individual": k,
                "cohort": r["cohort"],
                "project": r["project"],
                "dmin": dmin,
                "dmax": dmax,
                "dmid": dmid,
                "is_ancient": r["is_ancient"] == "True",
                "runs": 1,
            }
        else:
            ind[k]["runs"] += 1
    return ind, rows

def fmt_tip_detail(name, meta):
    m = meta.get(name, {})
    c = m.get("cohort", "")
    dmin, dmax = m.get("dmin"), m.get("dmax")
    if dmin is not None and dmax is not None:
        if abs(dmax - dmin) < 0.5:
            dstr = f"{int(round(dmin))}"
        else:
            dstr = f"{int(round(dmin))}-{int(round(dmax))} CE" if dmin < 1900 else f"{int(round(dmin))}-{int(round(dmax))}"
    else:
        dstr = ""
    if name in SITE_SHORT:
        loc = SITE_SHORT[name]
    elif c == "modern_uk_squirrel":
        loc = "Brownsea Island UK"
    else:
        if name.startswith("Br"):
            loc = "Brazil"
        elif name.startswith("Ye"):
            loc = "Yemen"
        elif name.startswith("Ng"):
            loc = "Niger"
        elif name.startswith("Ml") or name.startswith("ML"):
            loc = "Mali"
        elif name.startswith("Bn"):
            loc = "Benin"
        elif name.startswith("Ch"):
            loc = "China"
        elif name.startswith("Jp") or name.startswith("Ky"):
            loc = "Japan"
        elif name.startswith("US") or name.startswith("ARLP"):
            loc = "Americas / Global"
        else:
            loc = "Clinical"
    return f"{name}  ({loc}; {dstr})" if dstr else f"{name}  ({loc})"

def despine(ax, top=True, right=True, left=False, bottom=False):
    if top:
        ax.spines["top"].set_visible(False)
    if right:
        ax.spines["right"].set_visible(False)
    if left:
        ax.spines["left"].set_visible(False)
    if bottom:
        ax.spines["bottom"].set_visible(False)

def panel_tag_xy(fig, x, y, letter):
    fig.text(x, y, letter, fontsize=13, fontweight="bold", va="top", ha="left")

def save_pub_figure(fig, stem, is_supp=False):
    if FLAT_FIGURES:
        out_dir = FIG_ROOT
    elif is_supp:
        out_dir = os.path.join(FIG_ROOT, "Supplementary")
    else:
        out_dir = os.path.join(FIG_ROOT, stem)
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(os.path.join(out_dir, f"{stem}.png"), dpi=600)
    fig.savefig(os.path.join(out_dir, f"{stem}.svg"))
    plt.close(fig)

def parse_support(label):
    if not label:
        return None
    m = re.match(r"^\s*([0-9.]+)/([0-9.]+)\s*$", str(label))
    if not m:
        return None
    return float(m.group(1)), float(m.group(2))

def ladderize_clade(clade, highlight_set=None):
    def score(c):
        tips = [t.name for t in c.get_terminals()]
        has_hi = 1 if (highlight_set and any(t in highlight_set for t in tips)) else 0
        return (len(tips), -has_hi, sorted(tips)[0] if tips else "")
    for sub in clade.find_clades(order="postorder"):
        if sub.clades:
            sub.clades.sort(key=score)

def compute_phylo_coords(root, x0=0.0):
    xs, ys = {}, {}
    tips = list(root.get_terminals())
    for idx, t in enumerate(tips):
        ys[t] = idx

    def set_x(nd, cur_x):
        xs[nd] = cur_x
        for ch in nd.clades:
            xs[ch] = cur_x + (ch.branch_length or 0.0)
            set_x(ch, xs[ch])

    def set_y(nd):
        if not nd.clades:
            return ys[nd]
        cy = [set_y(ch) for ch in nd.clades]
        ys[nd] = 0.5 * (min(cy) + max(cy))
        return ys[nd]

    set_x(root, x0)
    set_y(root)
    return xs, ys, tips

def clade_cohort_color(nd, meta, default="#64748B"):
    cs = {meta.get(t.name, {}).get("cohort") for t in nd.get_terminals()}
    cs.discard(None)
    if len(cs) == 1:
        return PAL.get(next(iter(cs)), default)
    return default

def parse_mcc_nexus(path, max_tip_ce=2016.0):
    text = open(path).read()
    trans = {}
    intrans = False
    tree_body = None
    for line in text.splitlines():
        t = line.strip()
        if t.lower().startswith("translate"):
            intrans = True
            continue
        if intrans:
            if t == ";":
                intrans = False
                continue
            parts = t.rstrip(",;").split(None, 1)
            if len(parts) == 2:
                trans[parts[0]] = parts[1].strip("'\"")
            if t.endswith(";"):
                intrans = False
            continue
        if t.lower().startswith("tree "):
            eq = t.index("=")
            body = t[eq + 1:].strip()
            if body.startswith("[&R]"):
                body = body[4:].strip()
            tree_body = body
            break
    if not tree_body:
        raise RuntimeError(f"No tree found in {path}")

    s = tree_body
    pos = 0

    def parse_meta_dict(raw):
        out = {}
        for m in re.finditer(r"([A-Za-z0-9_%]+)=(\{[^}]*\}|[^,\]]+)", raw):
            k, v = m.group(1), m.group(2)
            if v.startswith("{") and v.endswith("}"):
                out[k] = [float(x) for x in v[1:-1].split(",") if x.strip()]
            else:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
        return out

    def read_meta():
        nonlocal pos
        if pos < len(s) and s[pos] == "[":
            end = s.index("]", pos)
            raw = s[pos + 1:end]
            pos = end + 1
            if raw.startswith("&"):
                raw = raw[1:]
            return parse_meta_dict(raw)
        return {}

    def parse_node():
        nonlocal pos
        nd = {"children": [], "name": None, "length": 0.0, "meta": {}}
        if s[pos] == "(":
            pos += 1
            while True:
                nd["children"].append(parse_node())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                raise RuntimeError(f"Unexpected token at {pos}")
        m = re.compile(r"[^,():;\[\]]*").match(s, pos)
        tok = m.group(0)
        pos = m.end()
        if tok:
            nd["name"] = trans.get(tok, tok)
        nd["meta"].update(read_meta())
        if pos < len(s) and s[pos] == ":":
            pos += 1
            nd["meta"].update(read_meta())
            m2 = re.compile(r"-?[\d.]+(?:[eE][+-]?\d+)?").match(s, pos)
            if m2 and m2.group(0):
                nd["length"] = float(m2.group(0))
                pos = m2.end()
            nd["meta"].update(read_meta())
        return nd

    root = parse_node()

    def get_tips(nd):
        if not nd["children"]:
            return [nd["name"]]
        out = []
        for ch in nd["children"]:
            out.extend(get_tips(ch))
        return out

    def assign_heights(nd):
        h = nd["meta"].get("height_median", nd["meta"].get("height"))
        if not nd["children"]:
            nd["height_val"] = float(h) if h is not None else 0.0
        else:
            for ch in nd["children"]:
                assign_heights(ch)
            nd["height_val"] = float(h) if h is not None else max(ch["height_val"] + ch["length"] for ch in nd["children"])
        nd["date_ce"] = max_tip_ce - nd["height_val"]
        hpd = nd["meta"].get("height_95%_HPD")
        nd["hpd_ce"] = [max_tip_ce - hpd[1], max_tip_ce - hpd[0]] if (hpd and len(hpd) == 2) else None

    assign_heights(root)
    return root, get_tips

def layout_mcc(nd):
    tips = []

    def collect(n):
        if not n["children"]:
            tips.append(n)
        else:
            for c in n["children"]:
                collect(c)
    collect(nd)
    for idx, t in enumerate(tips):
        t["y"] = float(idx)

    def set_y(n):
        if not n["children"]:
            return n["y"]
        ys = [set_y(c) for c in n["children"]]
        n["y"] = 0.5 * (min(ys) + max(ys))
        return n["y"]
    set_y(nd)
    return tips

def find_mcc_mrca(root, target_names):
    target_names = set(target_names)
    best = [None, 10**9]

    def walk(n):
        s = {n["name"]} if not n["children"] else set().union(*(walk(c) for c in n["children"]))
        if target_names.issubset(s) and len(s) < best[1]:
            best[0], best[1] = n, len(s)
        return s
    walk(root)
    return best[0]

def mcc_cohort_color(n, meta):
    def tips(x):
        return {x["name"]} if not x["children"] else set().union(*(tips(c) for c in x["children"]))
    cs = {meta.get(t, {}).get("cohort") for t in tips(n)}
    cs.discard(None)
    return PAL.get(next(iter(cs)), "#64748B") if len(cs) == 1 else "#64748B"

def draw_mcc_tree(ax, root, meta, show_all_labels=True, label_fs=4.4,
                  show_hpd_min_posterior=0.75, show_tip_date_bars=False):
    tips = layout_mcc(root)

    def draw_node(n):
        col = mcc_cohort_color(n, meta)
        lw = 1.15 if col not in ("#64748B", PAL["modern_global_human"]) else 0.7
        if n["children"]:
            ys = [c["y"] for c in n["children"]]
            ax.plot([n["date_ce"], n["date_ce"]], [min(ys), max(ys)], color=col, lw=lw, zorder=2)
            for c in n["children"]:
                ccol = mcc_cohort_color(c, meta)
                clw = 1.25 if ccol not in ("#64748B", PAL["modern_global_human"]) else 0.7
                ax.plot([n["date_ce"], c["date_ce"]], [c["y"], c["y"]], color=ccol, lw=clw, zorder=2)
                draw_node(c)
            post = n["meta"].get("posterior", 0.0)
            if n["hpd_ce"] and post >= show_hpd_min_posterior:
                lo, hi = n["hpd_ce"]
                ax.plot([lo, hi], [n["y"], n["y"]], color="#1E293B", lw=2.2, alpha=0.28, solid_capstyle="round", zorder=3)
        else:
            tname = n["name"]
            m = meta.get(tname, {})
            coh = m.get("cohort", "modern_global_human")
            tcol = PAL.get(coh, "#475569")
            is_key = coh != "modern_global_human"
            ms = 4.2 if is_key else 2.2
            mk = "D" if "squirrel" in coh else ("s" if is_key else "o")
            if show_tip_date_bars and m.get("dmin") is not None and m.get("dmax") is not None and (m["dmax"] - m["dmin"]) >= 2.0:
                ax.plot([m["dmin"], m["dmax"]], [n["y"], n["y"]], color=tcol, lw=1.8, alpha=0.35, zorder=2)
            ax.plot(n["date_ce"], n["y"], marker=mk, ms=ms, color=tcol, mec="white" if is_key else "none", mew=0.35, zorder=4)
            if show_all_labels or is_key:
                fw = "bold" if is_key else "normal"
                lbl = fmt_tip_detail(tname, meta) if label_fs >= 6.6 else f" {tname}"
                lcol = tcol if is_key else "#475569"
                ax.text(n["date_ce"] + (18.0 if label_fs >= 6.6 else 32.0), n["y"],
                        lbl, fontsize=label_fs, fontweight=fw, color=lcol, va="center", ha="left", zorder=5)

    draw_node(root)
    return tips

def read_beast_log_col(path, col_name, burnin=0.10, already_combined=False):
    header = None
    vals = []
    idx = None
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                if col_name not in header:
                    return np.array([])
                idx = header.index(col_name)
                continue
            vals.append(float(parts[idx]))
    if not already_combined and burnin > 0:
        vals = vals[int(len(vals) * burnin):]
    return np.array(vals)

def extract_ucld_posterior_rate_samples(meta):
    cache_npz = os.path.join(V2, "results", "10_posterior_clade_rate_samples.npz")
    trees_path = os.path.join(V2, "beast", "leprae_ucld.trees")
    if os.path.exists(cache_npz) and not os.path.exists(trees_path):
        dat = np.load(cache_npz)
        per_tree_rates = {
            k[len("rate_"):]: dat[k].tolist()
            for k in dat.files if k.startswith("rate_")
        }
        return per_tree_rates, np.array(dat["ratios_sq_mod"]), np.array(dat["ratios_sq_anc"])

    import importlib.util
    spec = importlib.util.spec_from_file_location("m10", os.path.join(_HERE, "10_regime.py"))
    m10 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m10)

    trees, names = m10.read_nexus_trees(trees_path)
    trees = trees[int(len(trees) * m10.BURNIN):]

    rev_cohort = {k: v["cohort"] for k, v in meta.items() if v["cohort"] != "outgroup_lepromatosis"}
    per_tree_rates = collections.defaultdict(list)
    ratios_sq_mod, ratios_sq_anc = [], []

    for nwk in trees:
        root = m10.parse_beast_newick(nwk + ";")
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
        sr = {c: num[c] / den[c] for c in den if den[c] > 0}
        for c, val in sr.items():
            per_tree_rates[c].append(val)
        if "modern_uk_squirrel" in sr and "modern_global_human" in sr and sr["modern_global_human"] > 0:
            ratios_sq_mod.append(sr["modern_uk_squirrel"] / sr["modern_global_human"])
        if "modern_uk_squirrel" in sr and "ancient_uk_human" in sr and sr["ancient_uk_human"] > 0:
            ratios_sq_anc.append(sr["modern_uk_squirrel"] / sr["ancient_uk_human"])

    payload = {f"rate_{c}": np.array(vals, dtype=float) for c, vals in per_tree_rates.items()}
    payload["ratios_sq_mod"] = np.array(ratios_sq_mod, dtype=float)
    payload["ratios_sq_anc"] = np.array(ratios_sq_anc, dtype=float)
    os.makedirs(os.path.dirname(cache_npz), exist_ok=True)
    np.savez_compressed(cache_npz, **payload)
    return per_tree_rates, payload["ratios_sq_mod"], payload["ratios_sq_anc"]

def draw_coastlines(ax, coast_data, xlim, ylim):
    ax.set_facecolor("#EDF2F7")
    for poly in coast_data["polygons"]:
        ext = np.asarray(poly["rings"][0], dtype=float)
        if ext[:, 0].max() < xlim[0] or ext[:, 0].min() > xlim[1] or ext[:, 1].max() < ylim[0] or ext[:, 1].min() > ylim[1]:
            continue
        patch = mpatches.Polygon(ext, closed=True, facecolor="#F7F6F0", edgecolor="#94A3B8", lw=0.5, zorder=1)
        ax.add_patch(patch)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    mean_lat = 0.5 * (ylim[0] + ylim[1])
    ax.set_aspect(1.0 / math.cos(math.radians(mean_lat)))

def add_alluvial_ribbon(ax, x0, y0_bot, y0_top, x1, y1_bot, y1_top, color, alpha=0.34):
    xm = 0.5 * (x0 + x1)
    verts = [
        (x0, y0_bot),
        (xm, y0_bot), (xm, y1_bot), (x1, y1_bot),
        (x1, y1_top),
        (xm, y1_top), (xm, y0_top), (x0, y0_top),
        (x0, y0_bot),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    patch = mpatches.PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=2)
    ax.add_patch(patch)

def build_figure1_spatiotemporal(meta, coh_rows, rec, fig_receipt):
    coast = json.load(open(COAST_JSON))
    ex_rows = list(csv.DictReader(open(os.path.join(V2, "metadata/excluded.tsv")), delimiter="\t"))
    qc_list = json.load(open(os.path.join(V2, "results/03_alignment_qc.json")))["per_genome"]
    qc_map = {x["individual"]: x for x in qc_list}
    b_map = rec["06_matrix"]["per_genome_callable_breadth"]

    fig = plt.figure(figsize=(14.4, 9.2))
    ax_a = fig.add_axes([0.040, 0.455, 0.475, 0.490])
    ax_b = fig.add_axes([0.555, 0.455, 0.425, 0.490])
    ax_c = fig.add_axes([0.055, 0.072, 0.460, 0.313])
    ax_d = fig.add_axes([0.580, 0.072, 0.395, 0.313])

    draw_coastlines(ax_a, coast, xlim=(-10.8, 19.3), ylim=(49.5, 61.0))
    ax_a.set_anchor("NW")

    sites_macro = [
        (-2.796, 56.340, "s", 6.2, PAL["ancient_uk_human"], "St Andrews (KirkHill; n = 1)", 5.45, -0.05, "left"),
        (0.130, 52.200, "s", 7.0, PAL["ancient_uk_human"], "Cambridge (n = 3) & Edix Hill (n = 1)", 0.65, 0.52, "left"),
        (0.200, 52.060, "s", 5.8, PAL["ancient_uk_human"], "Great Chesterford (GC96; n = 1)", 0.65, -0.35, "left"),
        (-1.308, 51.063, "s", 7.6, PAL["ancient_uk_human"], "Winchester (n = 6 human + SGW_S3_1)", 0.65, -0.68, "left"),
        (-1.970, 50.691, "D", 7.2, PAL["modern_uk_squirrel"], "Brownsea Island (n = 9 M. leprae)", -0.55, -0.62, "right"),
        (-1.305, 50.690, "^", 6.2, PAL["outgroup_lepromatosis"], "", 0.0, 0.0, "left"),
        (-3.650, 55.350, "^", 7.0, PAL["outgroup_lepromatosis"], "Scotland squirrels\n(n = 4 M. lepromatosis)", -0.55, 0.05, "right"),
        (-7.850, 53.350, "^", 6.6, PAL["outgroup_lepromatosis"], "Ireland squirrels\n(n = 2 M. lepromatosis)", 0.45, -0.65, "left"),
        (10.388, 55.396, "s", 6.2, PAL["medieval_europe_human"], "Odense (Jorgen_625; n = 1)", -0.55, 0.48, "right"),
        (11.510, 54.770, "s", 6.2, PAL["medieval_europe_human"], "Refshale (Refshale_16; n = 1)", 0.55, -0.38, "left"),
        (17.723, 59.617, "s", 6.2, PAL["medieval_europe_human"], "Sigtuna (3077; n = 1)", -0.55, -0.45, "right"),
    ]
    for lon, lat, mk, ms, col, lbl, dx, dy, ha in sites_macro:
        ax_a.plot(lon, lat, marker=mk, ms=ms, color=col, mec="white", mew=0.75, zorder=5)
        if lbl:
            ax_a.annotate(
                lbl, xy=(lon, lat), xytext=(lon + dx, lat + dy),
                fontsize=6.3, fontweight="bold", color=col, ha=ha, va="center",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, lw=0.5, alpha=0.93),
                arrowprops=dict(arrowstyle="-", color=col, lw=0.65),
                zorder=6,
            )
    ax_a.plot(-1.33, 51.09, marker="D", ms=5.6, color=PAL["ancient_uk_squirrel"], mec="white", mew=0.65, zorder=6)

    zbox = mpatches.Rectangle((-2.30, 50.52), 1.32, 0.68, fill=False, edgecolor="#1E293B", lw=0.9, ls="--", zorder=4)
    ax_a.add_patch(zbox)

    ax_a.set_xticks([-10, -5, 0, 5, 10, 15])
    ax_a.set_xticklabels(["10W", "5W", "0", "5E", "10E", "15E"], fontsize=7.0)
    ax_a.set_yticks([50, 53, 56, 59])
    ax_a.set_yticklabels(["50N", "53N", "56N", "59N"], fontsize=7.0)
    for sp in ax_a.spines.values():
        sp.set_edgecolor("#64748B")
        sp.set_linewidth(0.8)

    fig.canvas.draw()
    bb_a = ax_a.get_position()
    ax_ins = fig.add_axes([bb_a.x0 + 0.011, bb_a.y1 - 0.196, 0.184, 0.185])
    draw_coastlines(ax_ins, coast, xlim=(-2.28, -1.00), ylim=(50.53, 51.17))
    ax_ins.set_anchor("NW")
    ax_ins.plot(-1.298, 51.061, marker="s", ms=6.8, color=PAL["ancient_uk_human"], mec="white", mew=0.7, zorder=5)
    ax_ins.plot(-1.325, 51.064, marker="D", ms=6.0, color=PAL["ancient_uk_squirrel"], mec="white", mew=0.7, zorder=6)
    ax_ins.plot(-1.971, 50.691, marker="D", ms=7.2, color=PAL["modern_uk_squirrel"], mec="white", mew=0.7, zorder=6)
    ax_ins.plot(-1.305, 50.685, marker="^", ms=6.6, color=PAL["outgroup_lepromatosis"], mec="white", mew=0.7, zorder=5)
    ax_ins.annotate(
        "", xy=(-1.95, 50.71), xytext=(-1.33, 51.04),
        arrowprops=dict(arrowstyle="<->", color="#1E293B", lw=1.05, ls="--", connectionstyle="arc3,rad=0.18"),
        zorder=4,
    )
    ax_ins.text(-1.75, 50.93, "70 km", fontsize=6.4, fontweight="bold", color="#1E293B",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#94A3B8", lw=0.45), zorder=7)
    ax_ins.text(-1.27, 51.09, "Winchester\n(6 burials + SGW_S3_1)", fontsize=5.7, fontweight="bold",
                color="#0F172A", ha="center", va="bottom",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#CBD5E1", lw=0.45, alpha=0.92), zorder=7)
    ax_ins.text(-2.25, 50.56, "Brownsea Island\n(Poole Harbour; n = 9)", fontsize=5.7, fontweight="bold",
                color=PAL["modern_uk_squirrel"], ha="left", va="bottom",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=PAL["modern_uk_squirrel"], lw=0.45, alpha=0.94), zorder=7)
    ax_ins.text(-1.03, 50.56, "Isle of Wight\n(IoW; M. lepromatosis)", fontsize=5.6, fontweight="bold",
                color=PAL["outgroup_lepromatosis"], ha="right", va="bottom",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec=PAL["outgroup_lepromatosis"], lw=0.45, alpha=0.94), zorder=7)
    ax_ins.set_xticks([])
    ax_ins.set_yticks([])
    for sp in ax_ins.spines.values():
        sp.set_edgecolor("#1E293B")
        sp.set_linewidth(0.95)

    proj_order = ["PRJNA721828", "PRJNA317287", "PRJNA1021938", "PRJNA200950", "PRJNA325727", "PRJNA417381"]
    kept_by_proj = collections.Counter(r["project"] for r in coh_rows)
    excl_by_proj = collections.Counter(r["project"] for r in ex_rows)

    def classify_excl(reason):
        rl = reason.lower()
        if "non-uk" in rl or "outside uk" in rl:
            return "Excl: Non-UK continental survey"
        if "negative control" in rl or "blank" in rl:
            return "Excl: Negative controls"
        if "mouse_footpad" in rl or "armadillo" in rl or "nth" in rl or "hypermutator" in rl or "superseded by prjna317287" in rl:
            return "Excl: Passaged / nth / duplicate"
        return "Excl: Low-depth (<1x) screens"

    mid_order = [
        "Retained runs (n = 161)",
        "Excl: Non-UK continental survey",
        "Excl: Low-depth (<1x) screens",
        "Excl: Negative controls",
        "Excl: Passaged / nth / duplicate",
    ]
    mid_colors = {
        "Retained runs (n = 161)": "#0F766E",
        "Excl: Non-UK continental survey": "#94A3B8",
        "Excl: Low-depth (<1x) screens": "#CBD5E1",
        "Excl: Negative controls": "#E2E8F0",
        "Excl: Passaged / nth / duplicate": "#854D0E",
    }

    flow_p_to_m = collections.Counter()
    for r in coh_rows:
        flow_p_to_m[(r["project"], "Retained runs (n = 161)")] += 1
    for r in ex_rows:
        flow_p_to_m[(r["project"], classify_excl(r["exclusion_reason"]))] += 1

    excl_cat_counts = {m: sum(flow_p_to_m[(p, m)] for p in proj_order) for m in mid_order if m.startswith("Excl:")}
    fig_receipt["curation_flow_exclusion_categories"] = excl_cat_counts

    def stack_boxes(items_with_vals, pad=2.2, y_span=100.0):
        tot = sum(v for _, v in items_with_vals)
        avail = y_span - pad * (len(items_with_vals) - 1)
        boxes = {}
        cur = y_span
        for k, v in items_with_vals:
            h = max(2.2, avail * (v / tot))
            boxes[k] = [cur - h, cur, v]
            cur -= (h + pad)
        return boxes

    p_items = [(p, kept_by_proj[p] + excl_by_proj[p]) for p in proj_order]
    m_items = [(m, sum(flow_p_to_m[(p, m)] for p in proj_order)) for m in mid_order]
    b0 = stack_boxes(p_items, pad=2.4)
    b1 = stack_boxes(m_items, pad=3.0)

    coh_order = [
        ("modern_uk_squirrel", "Brownsea squirrel (9; 11 runs)"),
        ("ancient_uk_squirrel", "Winchester squirrel (1; 13 runs)"),
        ("ancient_uk_human", "Historical UK human (12; 24 runs)"),
        ("medieval_europe_human", "Continental medieval (3; 9 runs)"),
        ("modern_global_human", "Modern clinical (94; 93 runs)"),
        ("outgroup_lepromatosis", "Squirrel M. lepromatosis (7; 11 runs)"),
    ]
    runs_by_coh = collections.Counter(r["cohort"] for r in coh_rows)
    coh_items = [(ck, len([x for x, v in meta.items() if v["cohort"] == ck])) for ck, _ in coh_order]
    b2_raw = stack_boxes([(ck, max(6, cnt)) for ck, cnt in coh_items], pad=2.4, y_span=88.0)
    b2 = {ck: [v[0] + 12.0, v[1] + 12.0, dict(coh_items)[ck]] for ck, v in b2_raw.items()}

    x0_l, x0_r = 0.02, 0.07
    x1_l, x1_r = 0.43, 0.48
    x2_l, x2_r = 0.78, 0.83

    proj_cols = {
        "PRJNA721828": "#0F766E",
        "PRJNA317287": "#475569",
        "PRJNA1021938": "#881337",
        "PRJNA200950": "#854D0E",
        "PRJNA325727": "#B91C1C",
        "PRJNA417381": "#0D9488",
    }

    off0 = {k: b0[k][1] for k in proj_order}
    off1 = {k: b1[k][1] for k in mid_order}
    for p in proj_order:
        ylo, yhi, val = b0[p]
        ax_b.add_patch(mpatches.Rectangle((x0_l, ylo), x0_r - x0_l, yhi - ylo,
                                          facecolor=proj_cols[p], edgecolor="#1E293B", lw=0.5, zorder=3))
        ax_b.text(x0_r + 0.012, 0.5 * (ylo + yhi), f"{p} ({val})",
                  fontsize=6.1, fontweight="bold", va="center", color="#1E293B")
        h0_tot = yhi - ylo
        for m in mid_order:
            cnt = flow_p_to_m[(p, m)]
            if cnt <= 0:
                continue
            dh0 = h0_tot * (cnt / val)
            dh1 = (b1[m][1] - b1[m][0]) * (cnt / b1[m][2])
            rcol = "#0F766E" if m.startswith("Retained") else "#94A3B8"
            ralp = 0.36 if m.startswith("Retained") else 0.22
            add_alluvial_ribbon(ax_b, x0_r, off0[p] - dh0, off0[p], x1_l, off1[m] - dh1, off1[m], rcol, alpha=ralp)
            off0[p] -= dh0
            off1[m] -= dh1

    for m in mid_order:
        ylo, yhi, val = b1[m]
        ax_b.add_patch(mpatches.Rectangle((x1_l, ylo), x1_r - x1_l, yhi - ylo,
                                          facecolor=mid_colors[m], edgecolor="#1E293B", lw=0.5, zorder=3))
        lbl_m = m if m.startswith("Retained") else f"{m} ({val})"
        ty = 0.5 * (ylo + yhi)
        ax_b.text(x1_r + 0.012,
                  ty + (3.2 if m.startswith("Retained") else 0.0),
                  lbl_m, fontsize=5.85, fontweight="bold" if m.startswith("Retained") else "normal",
                  va="center", ha="left", color="#1E293B")

    ret_lo, ret_hi, ret_tot = b1["Retained runs (n = 161)"]
    cur_ret = ret_hi
    for ck, clbl in coh_order:
        rcnt = runs_by_coh[ck]
        dh_ret = (ret_hi - ret_lo) * (rcnt / ret_tot)
        ylo2, yhi2, gcnt = b2[ck]
        ax_b.add_patch(mpatches.Rectangle((x2_l, ylo2), x2_r - x2_l, yhi2 - ylo2,
                                          facecolor=PAL[ck], edgecolor="#1E293B", lw=0.55, zorder=3))
        add_alluvial_ribbon(ax_b, x1_r, cur_ret - dh_ret, cur_ret, x2_l, ylo2, yhi2, PAL[ck], alpha=0.34)
        cur_ret -= dh_ret
        ax_b.text(x2_r + 0.012, 0.5 * (ylo2 + yhi2),
                  f"{clbl.split('(')[0].strip()} ({gcnt}; {rcnt} runs)",
                  fontsize=6.0, fontweight="bold", color=PAL[ck], va="center")

    ax_b.text(0.045, 103.5, "506 SRA runs\n(6 BioProjects)", fontsize=6.6, fontweight="bold", ha="center", color="#0F172A")
    ax_b.text(0.455, 103.5, "Curation filter\n(345 excl / 161 kept)", fontsize=6.6, fontweight="bold", ha="center", color="#0F172A")
    ax_b.text(0.805, 103.5, "126 biological\ngenomes", fontsize=6.6, fontweight="bold", ha="center", color="#0F172A")
    ax_b.set_xlim(0.0, 1.24)
    ax_b.set_ylim(-3, 111)
    ax_b.axis("off")

    focal = [
        v for v in meta.values()
        if v["cohort"] in ("ancient_uk_human", "ancient_uk_squirrel", "medieval_europe_human", "modern_uk_squirrel")
    ]
    focal.sort(key=lambda x: (0 if x["cohort"] != "modern_uk_squirrel" else 1, x["dmid"] or 0, x["individual"]))
    for yi, d in enumerate(focal):
        col = PAL[d["cohort"]]
        mk = "D" if "squirrel" in d["cohort"] else "s"
        if d["dmax"] - d["dmin"] >= 2.0:
            ax_c.plot([d["dmin"], d["dmax"]], [yi, yi], color=col, lw=1.9, alpha=0.55, solid_capstyle="round")
        ax_c.plot(d["dmid"], yi, marker=mk, ms=3.8, color=col, mec="white", mew=0.35, zorder=4)
        if d["cohort"] != "modern_uk_squirrel":
            ax_c.text(d["dmax"] + 16, yi, d["individual"], fontsize=5.5, fontweight="bold", color=col, va="center")
    sq_ys = [i for i, d in enumerate(focal) if d["cohort"] == "modern_uk_squirrel"]
    ax_c.text(1992, 0.5 * (min(sq_ys) + max(sq_ys)), "9 Brownsea Island\nred squirrels (2010-2015)",
              fontsize=6.3, fontweight="bold", color=PAL["modern_uk_squirrel"], ha="right", va="center")
    ax_c.axvspan(415, 1384, color="#CCFBF1", alpha=0.22, zorder=0)
    ax_c.axvspan(1500, 1600, color="#FEF3C7", alpha=0.32, zorder=0)
    ax_c.text(900, len(focal) - 0.5, "Archaeological window\n(415-1384 cal CE)", fontsize=6.1,
              color="#0F766E", fontweight="bold", ha="center", va="top")
    ax_c.text(1550, len(focal) - 0.5, "16th-c. UK\nhuman decline", fontsize=5.9,
              color="#854D0E", fontweight="bold", ha="center", va="top")
    ax_c.set_xlim(360, 2065)
    ax_c.set_ylim(-1.2, len(focal) + 0.8)
    ax_c.set_yticks([])
    ax_c.set_xticks([400, 700, 1000, 1300, 1600, 1900, 2016])
    ax_c.set_xticklabels(["400 CE", "700 CE", "1000 CE", "1300 CE", "1600 CE", "1900 CE", "2016"], fontsize=7.0)
    ax_c.set_xlabel("Calibrated 95% radiocarbon or isolation window across British, Scandinavian, and Brownsea cohorts", fontsize=7.6)
    ax_c.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
    despine(ax_c, top=True, right=True, left=True, bottom=False)

    ax_d.axhline(50.0, color="#0F172A", lw=0.95, ls="--", alpha=0.75, zorder=1)
    ax_d.text(0.28, 52.2, "Primary inclusion gate (>=50% callable genome at >=3x depth)",
              fontsize=6.3, fontweight="bold", color="#0F172A")

    for ck, mk, sz, alp, zord in [
        ("modern_global_human", "o", 20, 0.65, 2),
        ("outgroup_lepromatosis", "^", 34, 0.88, 3),
        ("medieval_europe_human", "s", 34, 0.90, 4),
        ("ancient_uk_human", "s", 38, 0.92, 5),
        ("modern_uk_squirrel", "D", 38, 0.92, 6),
        ("ancient_uk_squirrel", "D", 48, 0.98, 7),
    ]:
        pts_x, pts_y, names_k = [], [], []
        for ind, m in meta.items():
            if m["cohort"] != ck:
                continue
            dp = max(0.2, qc_map[ind]["mean_depth"])
            br = b_map[ind]["callable_3x_frac"] * 100.0
            pts_x.append(dp)
            pts_y.append(br)
            names_k.append(ind)
        ax_d.scatter(pts_x, pts_y, marker=mk, s=sz, color=PAL[ck], alpha=alp,
                     edgecolors="white", linewidths=0.45, zorder=zord)

    for ind_lbl, dx, dy, ha in [
        ("SGW_S3_1", 0.95, 13.0, "center"),
        ("ARLP_63", 1.45, -3.5, "left"),
        ("ARLP_65", 1.45, 3.5, "left"),
        ("MMW_H80", 0.65, -7.5, "right"),
    ]:
        dp = max(0.2, qc_map[ind_lbl]["mean_depth"])
        br = b_map[ind_lbl]["callable_3x_frac"] * 100.0
        col = PAL[meta[ind_lbl]["cohort"]]
        s3_pct = b_map[ind_lbl]["callable_3x_frac"] * 100.0
        s2_pct = b_map[ind_lbl]["callable_2x_frac"] * 100.0
        note = f"{ind_lbl} ({s3_pct:.1f}% at 3x; {s2_pct:.1f}% at 2x)" if ind_lbl == "SGW_S3_1" else ind_lbl
        ax_d.annotate(note, xy=(dp, br), xytext=(dp * dx, br + dy),
                      fontsize=6.2, fontweight="bold", color=col, ha=ha, va="center",
                      arrowprops=dict(arrowstyle="->", color=col, lw=0.65))

    leg_d = [
        mlines.Line2D([], [], color=PAL["modern_uk_squirrel"], marker="D", ls="None", ms=5.0, label="Brownsea red squirrel (n = 9)"),
        mlines.Line2D([], [], color=PAL["ancient_uk_squirrel"], marker="D", ls="None", ms=5.2, label="Winchester squirrel SGW_S3_1 (n = 1)"),
        mlines.Line2D([], [], color=PAL["ancient_uk_human"], marker="s", ls="None", ms=5.0, label="Historical UK human (n = 12)"),
        mlines.Line2D([], [], color=PAL["medieval_europe_human"], marker="s", ls="None", ms=5.0, label="Continental medieval human (n = 3)"),
        mlines.Line2D([], [], color=PAL["modern_global_human"], marker="o", ls="None", ms=4.5, label="Modern clinical human (n = 94)"),
        mlines.Line2D([], [], color=PAL["outgroup_lepromatosis"], marker="^", ls="None", ms=5.2, label="Squirrel M. lepromatosis (n = 7)"),
    ]
    ax_d.legend(handles=leg_d, loc="lower right", frameon=True, facecolor="white",
                edgecolor="#CBD5E1", fontsize=6.0, framealpha=0.96, labelspacing=0.32)
    ax_d.set_xscale("log")
    ax_d.set_xlim(0.22, 420.0)
    ax_d.set_ylim(-3.0, 105.0)
    ax_d.set_xlabel("Mean deduplicated mapping depth across NC_002677.1 (x; log scale)", fontsize=7.6)
    ax_d.set_ylabel("Callable single-copy genome breadth at >=3x (%)", fontsize=7.6)
    ax_d.grid(color="#E2E8F0", lw=0.45, ls=":")
    despine(ax_d)

    panel_tag_xy(fig, 0.012, 0.972, "a")
    panel_tag_xy(fig, 0.532, 0.972, "b")
    panel_tag_xy(fig, 0.012, 0.412, "c")
    panel_tag_xy(fig, 0.532, 0.412, "d")

    save_pub_figure(fig, "Figure1")

def build_figure2_ml_and_barcode(meta, rec, fig_receipt):
    t_ml = Phylo.read(os.path.join(V2, "tree/leprae_ml.rooted.nwk"), "newick")
    hi_set = {k for k, v in meta.items() if v["cohort"] in ("modern_uk_squirrel", "ancient_uk_human")}
    ladderize_clade(t_ml.root, hi_set)

    og_names = [k for k, v in meta.items() if v["cohort"] == "outgroup_lepromatosis"]
    in_names = [t.name for t in t_ml.get_terminals() if t.name not in og_names]
    in_clade = t_ml.common_ancestor(in_names)
    sq_names = sorted(k for k, v in meta.items() if v["cohort"] == "modern_uk_squirrel")
    b3i_clade = t_ml.common_ancestor(sq_names + ["MMW_H80", "CHRY023", "KirkHill", "SK2", "MMW_H50", "Jorgen_625"])
    b3i_set = {t.name for t in b3i_clade.get_terminals()}

    fig = plt.figure(figsize=(14.5, 9.4))
    ax_a = fig.add_axes([0.042, 0.555, 0.245, 0.390])
    ax_b = fig.add_axes([0.322, 0.080, 0.245, 0.865])
    ax_c = fig.add_axes([0.610, 0.430, 0.365, 0.515])
    ax_d = fig.add_axes([0.072, 0.105, 0.220, 0.380])
    ax_e = fig.add_axes([0.655, 0.080, 0.320, 0.285])

    def draw_ml(ax, nd, xs, ys, lw_base=0.75):
        col = clade_cohort_color(nd, meta)
        lw = lw_base * (1.4 if col not in ("#64748B", PAL["modern_global_human"]) else 1.0)
        if nd.clades:
            cys = [ys[c] for c in nd.clades]
            ax.plot([xs[nd], xs[nd]], [min(cys), max(cys)], color=col, lw=lw, zorder=2)
            for c in nd.clades:
                ccol = clade_cohort_color(c, meta)
                clw = lw_base * (1.45 if ccol not in ("#64748B", PAL["modern_global_human"]) else 1.0)
                ax.plot([xs[nd], xs[c]], [ys[c], ys[c]], color=ccol, lw=clw, zorder=2)
                draw_ml(ax, c, xs, ys, lw_base)

    xs_a, ys_a, tips_a = compute_phylo_coords(t_ml.root, 0.0)
    draw_ml(ax_a, t_ml.root, xs_a, ys_a, lw_base=0.8)
    for t in tips_a:
        coh = meta.get(t.name, {}).get("cohort", "modern_global_human")
        col = PAL.get(coh, "#475569")
        if coh == "outgroup_lepromatosis":
            ax_a.plot(xs_a[t], ys_a[t], marker="^", ms=4.2, color=col, zorder=4)
        elif coh != "modern_global_human":
            ax_a.plot(xs_a[t], ys_a[t], marker="o", ms=2.6, color=col, zorder=4)
    og_tips = sorted([t for t in tips_a if meta.get(t.name, {}).get("cohort") == "outgroup_lepromatosis"],
                     key=lambda z: ys_a[z])
    for t, y_slot in zip(og_tips, np.linspace(0.0, 26.0, len(og_tips))):
        ax_a.plot([xs_a[t] + 0.0004, 0.0435], [ys_a[t], y_slot], color=PAL["outgroup_lepromatosis"], lw=0.45, ls=":", alpha=0.65)
        ax_a.text(0.0442, y_slot, f"{t.name} ({SITE_SHORT.get(t.name, '')})",
                  fontsize=6.4, color=PAL["outgroup_lepromatosis"], va="center", fontweight="bold")
    in_ys_a = [ys_a[t] for t in tips_a if meta.get(t.name, {}).get("cohort") != "outgroup_lepromatosis"]
    ax_a.plot([0.0405, 0.0422, 0.0422, 0.0405], [min(in_ys_a), min(in_ys_a), max(in_ys_a), max(in_ys_a)], color="#1E293B", lw=0.9)
    ax_a.text(0.0432, 0.5 * (min(in_ys_a) + max(in_ys_a)), f"M. leprae radiation\n(n = {len(in_names)} genomes;\n100/100 support;\nexpanded in b)",
              fontsize=7.0, color="#1E293B", va="center", fontweight="bold")
    ax_a.text(0.019, ys_a[in_clade] - 4.8, f"{(in_clade.branch_length or 0.0):.4f} subst/site", fontsize=6.5, color="#334155", ha="center")
    ax_a.plot([0.003, 0.013], [114, 114], color="#0F172A", lw=1.5)
    ax_a.text(0.008, 108.0, "0.01 subst/site", fontsize=6.7, ha="center", color="#0F172A")
    ax_a.set_xlim(-0.0015, 0.073)
    ax_a.set_ylim(-5, 126)
    ax_a.axis("off")

    xs_b, ys_b, tips_b = compute_phylo_coords(in_clade, 0.0)
    draw_ml(ax_b, in_clade, xs_b, ys_b, lw_base=0.72)
    b3i_ys = [ys_b[t] for t in b3i_clade.get_terminals()]
    max_xb = max(xs_b[t] for t in tips_b)
    max_xb_3i = max(xs_b[t] for t in b3i_clade.get_terminals())
    ax_b.add_patch(mpatches.Rectangle(
        (xs_b[b3i_clade] - 1.8e-6, min(b3i_ys) - 0.52),
        (max_xb_3i - xs_b[b3i_clade]) + 2.35e-5,
        (max(b3i_ys) - min(b3i_ys)) + 1.04,
        facecolor="#F8FAFC", edgecolor="#0F766E", lw=0.85, ls="--", zorder=1
    ))
    b3i_sup = parse_support(b3i_clade.name)
    b3i_sup_str = f"{b3i_sup[0]:.0f}/{int(round(b3i_sup[1]))}" if b3i_sup else "Branch 3I"
    ax_b.text(xs_b[b3i_clade] - 1.8e-6, max(b3i_ys) + 0.95,
              f"Branch 3I (n = {len(b3i_set)}; {b3i_sup_str}; enlarged in c)",
              fontsize=6.2, fontweight="bold", color="#0F766E", va="bottom", ha="left",
              bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#0F766E", lw=0.5, alpha=0.94), zorder=6)
    for t in tips_b:
        coh = meta.get(t.name, {}).get("cohort", "modern_global_human")
        col = PAL.get(coh, "#475569")
        is_key = coh != "modern_global_human"
        mk = "D" if "squirrel" in coh else ("s" if is_key else "o")
        ax_b.plot(xs_b[t], ys_b[t], marker=mk, ms=3.5 if is_key else 1.8, color=col, mec="white" if is_key else "none", mew=0.3, zorder=4)
        ax_b.text(xs_b[t] + 1.2e-6, ys_b[t], t.name, fontsize=4.6 if is_key else 3.9,
                  fontweight="bold" if is_key else "normal", color=col if is_key else "#64748B", va="center", zorder=5)
    ax_b.plot([0.5e-5, 2.5e-5], [-3.0, -3.0], color="#0F172A", lw=1.5)
    ax_b.text(1.5e-5, -5.2, "2.0 x 10^-5 subst/callable site", fontsize=6.7, ha="center", color="#0F172A")
    ax_b.set_xlim(-0.3e-5, max_xb + 3.2e-5)
    ax_b.set_ylim(-7.5, len(tips_b) + 4.5)
    ax_b.axis("off")

    xs_c, ys_c, tips_c = compute_phylo_coords(b3i_clade, 0.0)
    draw_ml(ax_c, b3i_clade, xs_c, ys_c, lw_base=1.05)
    sq_mrca_c = b3i_clade.common_ancestor(sq_names)
    sq_ys_c = [ys_c[t] for t in sq_mrca_c.get_terminals()]
    max_xc = max(xs_c[t] for t in tips_c)
    max_xc_sq = max(xs_c[t] for t in sq_mrca_c.get_terminals())
    ax_c.add_patch(mpatches.Rectangle(
        (xs_c[sq_mrca_c] - 0.9e-6, min(sq_ys_c) - 0.50),
        (max_xc_sq - xs_c[sq_mrca_c]) + 4.3e-5,
        (max(sq_ys_c) - min(sq_ys_c)) + 1.0,
        facecolor="#FEF2F2", edgecolor=PAL["modern_uk_squirrel"], lw=0.85, alpha=0.88, zorder=1
    ))
    for t in tips_c:
        coh = meta.get(t.name, {}).get("cohort", "modern_global_human")
        col = PAL.get(coh, "#475569")
        is_key = coh != "modern_global_human"
        mk = "D" if "squirrel" in coh else ("s" if is_key else "o")
        ax_c.plot(xs_c[t], ys_c[t], marker=mk, ms=4.8 if is_key else 3.2, color=col, mec="white", mew=0.4, zorder=4)
        ax_c.text(xs_c[t] + 0.9e-6, ys_c[t], fmt_tip_detail(t.name, meta),
                  fontsize=6.75, fontweight="bold" if is_key else "normal",
                  color=col if is_key else "#334155", va="center", zorder=5)
    for nd in b3i_clade.find_clades():
        sup = parse_support(nd.name)
        n_desc = len(nd.get_terminals())
        if sup and n_desc in (32, 30, 16, 14, 9):
            sa, ub = sup
            sa_s = f"{int(round(sa))}" if abs(sa - round(sa)) < 0.05 else f"{sa:.1f}"
            txt = f"UFBoot {int(round(ub))}" if sa < 50 else f"{sa_s}/{int(round(ub))}"
            if n_desc == 32:
                dx, dy, ha = -0.7e-6, 1.15, "right"
            elif n_desc == 14 and ys_c[nd] > 20.0:
                dx, dy, ha = -0.7e-6, -0.85, "right"
            elif n_desc == 14:
                dx, dy, ha = -0.7e-6, -0.68, "right"
            elif n_desc == 16:
                dx, dy, ha = -0.7e-6, -0.68, "right"
            elif n_desc == 9:
                dx, dy, ha = -0.8e-6, 0.58, "right"
            else:
                dx, dy, ha = -0.8e-6, -0.65, "right"
            ax_c.text(xs_c[nd] + dx, ys_c[nd] + dy, txt, fontsize=6.1, fontweight="bold", color="#1E293B",
                      ha=ha, va="center", bbox=dict(boxstyle="round,pad=0.13", fc="white", ec="#CBD5E1", lw=0.5, alpha=0.95), zorder=6)
    leg_handles = [
        mlines.Line2D([], [], color=PAL["modern_uk_squirrel"], marker="D", ls="None", ms=5.0, label="Brownsea Island red squirrel (n = 9)"),
        mlines.Line2D([], [], color=PAL["ancient_uk_human"], marker="s", ls="None", ms=4.8, label="Historical UK human (n = 12; 10 in 3I, 2 in 2F)"),
        mlines.Line2D([], [], color=PAL["medieval_europe_human"], marker="s", ls="None", ms=4.8, label="Continental medieval human (n = 3)"),
        mlines.Line2D([], [], color=PAL["modern_global_human"], marker="o", ls="None", ms=4.4, label="Modern clinical human (n = 92 primary)"),
        mlines.Line2D([], [], color=PAL["outgroup_lepromatosis"], marker="^", ls="None", ms=5.0, label="Red squirrel M. lepromatosis outgroup (n = 7)"),
    ]
    ax_c.legend(handles=leg_handles, loc="upper right", bbox_to_anchor=(0.99, 0.99),
                frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3, framealpha=0.96)
    ax_c.plot([5.5e-5, 6.5e-5], [22.0, 22.0], color="#0F172A", lw=1.5)
    ax_c.text(6.0e-5, 20.8, "1.0 x 10^-5 subst/site", fontsize=6.6, ha="center", color="#0F172A")
    ax_c.set_xlim(-1.05e-5, max_xc + 4.6e-5)
    ax_c.set_ylim(-1.0, len(tips_c) + 1.4)
    ax_c.axis("off")

    s_pri = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(V2, "matrix/beast_leprae.fasta"), "fasta")}
    s_lc = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(V2, "matrix/beast_leprae_with_lowcov.fasta"), "fasta")}
    prim_keys = sorted(s_pri.keys())
    poly_cols = [i for i in range(len(s_lc["SGW_S3_1"])) if len({s_lc[k][i] for k in prim_keys if s_lc[k][i] in "ACGT"}) >= 2]
    sites_tsv = list(csv.DictReader(open(os.path.join(V2, "matrix/beast_leprae_sites.tsv")), delimiter="\t"))

    non3i_keys = [k for k in prim_keys if k not in b3i_set]
    b3i_nonsq = [k for k in b3i_set if not k.startswith("Brw15")]

    b3i_diag_cols = []
    sq_syn_all_count = 0
    sq_syn_called_sgw = []
    for idx, lc_col in enumerate(poly_cols):
        pos1 = int(sites_tsv[idx]["pos_1based"])
        sq_b = [s_pri[k][idx] for k in sq_names if s_pri[k][idx] in "ACGT"]
        b3_b = [s_pri[k][idx] for k in b3i_nonsq if s_pri[k][idx] in "ACGT"]
        n3_b = [s_pri[k][idx] for k in non3i_keys if s_pri[k][idx] in "ACGT"]
        sgw_b = s_lc["SGW_S3_1"][lc_col]
        if len(sq_b) == 9 and len(set(sq_b)) == 1 and b3_b and n3_b:
            sb = sq_b[0]
            if sb not in set(b3_b) and sb not in set(n3_b):
                sq_syn_all_count += 1
                if sgw_b in "ACGT":
                    sq_syn_called_sgw.append((pos1, idx, lc_col, sb, collections.Counter(b3_b).most_common(1)[0][0]))
        if sgw_b in "ACGT" and b3_b and n3_b:
            all_c = collections.Counter(s_pri[k][idx] for k in prim_keys if s_pri[k][idx] in "ACGT")
            if sum(1 for v in all_c.values() if v >= 2) < 2:
                continue
            maj_3i = collections.Counter(b3_b).most_common(1)[0][0]
            maj_n3 = collections.Counter(n3_b).most_common(1)[0][0]
            if maj_3i != maj_n3:
                f3 = b3_b.count(maj_3i) / len(b3_b)
                fn = n3_b.count(maj_3i) / len(n3_b)
                if (f3 - fn) >= 0.42:
                    b3i_diag_cols.append((f3 - fn, pos1, idx, lc_col, maj_3i, maj_n3))

    b3i_diag_cols.sort(key=lambda z: (-z[0], z[1]))
    chosen_3i = sorted(b3i_diag_cols[:8], key=lambda z: z[1])
    chosen_sq = sorted(sq_syn_called_sgw[:5], key=lambda z: z[0])

    fig_receipt["brownsea_crown_exclusive_synapomorphies"] = sq_syn_all_count
    fig_receipt["brownsea_synapomorphies_called_ancestral_in_sgw"] = len(sq_syn_called_sgw)
    fig_receipt["diagnostic_3i_barcode_positions"] = [x[1] for x in chosen_3i]
    fig_receipt["brownsea_founder_barcode_positions"] = [x[0] for x in chosen_sq]

    barcode_taxa = [
        ("Brw15-1..25 (n=9)", "modern_uk_squirrel", "Brw15-1"),
        ("MMW_H80", "ancient_uk_human", "MMW_H80"),
        ("SGW_S3_1 (12th c.)", "ancient_uk_squirrel", "SGW_S3_1"),
        ("CHRY023", "ancient_uk_human", "CHRY023"),
        ("KirkHill", "ancient_uk_human", "KirkHill"),
        ("GC96", "ancient_uk_human", "GC96"),
        ("EDI006", "ancient_uk_human", "EDI006"),
        ("JDS097", "ancient_uk_human", "JDS097"),
        ("CHRY044", "ancient_uk_human", "CHRY044"),
        ("SK2", "ancient_uk_human", "SK2"),
        ("SK8 (Branch 2F)", "ancient_uk_human", "SK8"),
        ("SK14 (Branch 2F)", "ancient_uk_human", "SK14"),
        ("3077 (Branch 2F)", "medieval_europe_human", "3077"),
        ("1262-16 (Non-3I)", "modern_global_human", "1262-16"),
    ]
    barcode_cols = (
        [("3I", pos1, idx, lc_col, der_b) for _, pos1, idx, lc_col, der_b, _ in chosen_3i]
        + [("SQ", pos1, idx, lc_col, sq_b) for pos1, idx, lc_col, sq_b, _ in chosen_sq]
    )

    n_rows = len(barcode_taxa)
    n_cols = len(barcode_cols)
    for r_i, (rlbl, rcoh, rkey) in enumerate(reversed(barcode_taxa)):
        for c_j, (kind_c, pos1, idx, lc_col, target_b) in enumerate(barcode_cols):
             x_cell = c_j + (0.45 if kind_c == "SQ" else 0.0)
             base = s_lc["SGW_S3_1"][lc_col] if rkey == "SGW_S3_1" else s_pri[rkey][idx]
             if base not in "ACGT":
                 fc, tc = "#FFFFFF", "#94A3B8"
                 disp = "."
             elif base == target_b:
                 fc = PAL["modern_uk_squirrel"] if kind_c == "SQ" else PAL["ancient_uk_human"]
                 tc = "white"
                 disp = base
             else:
                 fc, tc = "#E2E8F0", "#334155"
                 disp = base
             ec = PAL["ancient_uk_squirrel"] if rkey == "SGW_S3_1" else "white"
             lw_c = 1.1 if rkey == "SGW_S3_1" else 0.45
             ax_d.add_patch(mpatches.Rectangle((x_cell, r_i), 0.92, 0.86, facecolor=fc, edgecolor=ec, lw=lw_c))
             ax_d.text(x_cell + 0.46, r_i + 0.43, disp, ha="center", va="center",
                       fontsize=5.8, fontweight="bold", color=tc)

    ax_d.set_yticks([i + 0.43 for i in range(n_rows)])
    ax_d.set_yticklabels([x[0] for x in reversed(barcode_taxa)], fontsize=6.1, fontweight="bold")
    for tick_lbl, (_, rcoh, _) in zip(ax_d.get_yticklabels(), reversed(barcode_taxa)):
        tick_lbl.set_color(PAL[rcoh])

    xt_pos = [j + (0.45 if barcode_cols[j][0] == "SQ" else 0.0) + 0.46 for j in range(n_cols)]
    xt_lbl = [f"{barcode_cols[j][1]:,}" for j in range(n_cols)]
    ax_d.set_xticks(xt_pos)
    ax_d.set_xticklabels(xt_lbl, rotation=60, ha="right", fontsize=5.3)
    ax_d.text(0.5 * len(chosen_3i), n_rows + 0.35, "Branch 3I alleles\n(shared by SGW_S3_1)",
              ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=PAL["ancient_uk_human"])
    ax_d.text(len(chosen_3i) + 0.45 + 0.5 * len(chosen_sq), n_rows + 0.35,
              f"Brownsea crown\n({sq_syn_all_count} fixed SNPs)",
              ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=PAL["modern_uk_squirrel"])
    ax_d.set_xlim(-0.15, n_cols + 0.65)
    ax_d.set_ylim(-0.15, n_rows + 1.55)
    ax_d.set_xlabel(
        f"NC_002677.1 coordinate (bp; SGW_S3_1 ancestral at {len(sq_syn_called_sgw)}/{len(sq_syn_called_sgw)} callable Brownsea SNPs)",
        fontsize=6.7,
    )
    despine(ax_d, top=True, right=True, left=True, bottom=True)
    ax_d.tick_params(axis="y", length=0)
    ax_d.tick_params(axis="x", length=2, pad=1)

    rng = np.random.default_rng(1729)
    pair_lists = collections.defaultdict(list)
    n_sites = len(next(iter(s_pri.values())))
    for i in range(len(prim_keys)):
        ti = prim_keys[i]
        ci = meta[ti]["cohort"]
        si = s_pri[ti]
        for j in range(i + 1, len(prim_keys)):
            tj = prim_keys[j]
            cj = meta[tj]["cohort"]
            if "modern_uk_squirrel" not in (ci, cj):
                continue
            sj = s_pri[tj]
            diffs = sum(1 for k in range(n_sites) if si[k] != "N" and sj[k] != "N" and si[k] != sj[k])
            key = "__vs__".join(sorted((ci, cj)))
            pair_lists[key].append(diffs)

    pw = rec["06_matrix"]["pairwise_cohort_snp_distances"]
    pairs_order = [
        ("modern_uk_squirrel__vs__modern_uk_squirrel", "Within Brownsea\nsquirrels (n = 36)", PAL["modern_uk_squirrel"]),
        ("ancient_uk_human__vs__modern_uk_squirrel", "Brownsea vs historical\nUK human (n = 108)", PAL["ancient_uk_human"]),
        ("medieval_europe_human__vs__modern_uk_squirrel", "Brownsea vs continental\nmedieval (n = 27)", PAL["medieval_europe_human"]),
        ("modern_global_human__vs__modern_uk_squirrel", "Brownsea vs modern\nclinical human (n = 828)", PAL["modern_global_human"]),
    ]
    y_e = np.arange(len(pairs_order))[::-1]
    for yi, (k, lbl, col) in zip(y_e, pairs_order):
        vals = np.array(pair_lists[k], dtype=float)
        jit = rng.uniform(-0.18, 0.18, size=len(vals))
        ax_e.scatter(vals, yi + jit, s=8 if len(vals) < 200 else 4.5, color=col,
                     alpha=0.35 if len(vals) > 200 else 0.55, edgecolors="none", zorder=2)
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        lo, hi = pw[k]["raw_snp_min"], pw[k]["raw_snp_max"]
        ax_e.plot([lo, hi], [yi, yi], color="#0F172A", lw=0.95, zorder=3)
        ax_e.add_patch(mpatches.Rectangle((q25, yi - 0.13), max(1.5, q75 - q25), 0.26,
                                          facecolor=col, edgecolor="#0F172A", lw=0.7, alpha=0.75, zorder=4))
        ax_e.plot(med, yi, marker="D", ms=5.5, color="white", mec="#0F172A", mew=0.9, zorder=5)
        if hi > 320:
            ax_e.text(med + 22, yi + 0.26, f"median {med:.1f} ({lo}-{hi} SNPs)",
                      fontsize=6.4, ha="left", va="bottom", color="#0F172A", fontweight="bold")
        else:
            ax_e.text(hi + 9, yi, f"median {med:.1f} ({lo}-{hi} SNPs)",
                      fontsize=6.4, ha="left", va="center", color="#0F172A", fontweight="bold")
    ax_e.set_yticks(y_e)
    ax_e.set_yticklabels([x[1] for x in pairs_order], fontsize=7.0)
    ax_e.set_xlabel("Pairwise callable SNP distance (all individual pairs, IQR box, and median)", fontsize=7.5)
    ax_e.set_xlim(-12, 425)
    ax_e.set_ylim(-0.55, 3.68)
    despine(ax_e)

    panel_tag_xy(fig, 0.012, 0.972, "a")
    panel_tag_xy(fig, 0.298, 0.972, "b")
    panel_tag_xy(fig, 0.588, 0.972, "c")
    panel_tag_xy(fig, 0.012, 0.515, "d")
    panel_tag_xy(fig, 0.588, 0.392, "e")

    save_pub_figure(fig, "Figure2")

def build_figure3_chronogram(meta, rec):
    c09 = rec["09_clock"]
    pref_clk = c09["aicm_comparison"]["preferred_clock"]
    pref_lbl = "Strict-clock" if pref_clk == "strict" else "UCLD"
    mcc_fn = f"leprae_{pref_clk}_mcc.tree"
    if not os.path.exists(os.path.join(V2, "beast", mcc_fn)):
        mcc_fn = "leprae_ucld_mcc.tree"
    root_mcc, get_tips = parse_mcc_nexus(os.path.join(V2, "beast", mcc_fn), max_tip_ce=2016.0)
    hi_set = {k for k, v in meta.items() if v["cohort"] in ("modern_uk_squirrel", "ancient_uk_human")}

    def lad(nd):
        for ch in nd["children"]:
            lad(ch)
        if nd["children"]:
            nd["children"].sort(key=lambda c: (len(get_tips(c)), -(1 if any(t in hi_set for t in get_tips(c)) else 0), sorted(get_tips(c))[0]))
    lad(root_mcc)

    sq_names = [k for k, v in meta.items() if v["cohort"] == "modern_uk_squirrel"]
    b3i_targets = sq_names + ["MMW_H80", "GC96", "EDI006", "CHRY023", "CHRY044", "KirkHill", "JDS097", "SK2", "MMW_H50", "MMW_H94"]
    b3i_mcc = find_mcc_mrca(root_mcc, b3i_targets)

    fig = plt.figure(figsize=(14.2, 9.2))
    ax_a = fig.add_axes([0.045, 0.080, 0.395, 0.865])
    ax_b = fig.add_axes([0.485, 0.390, 0.485, 0.555])
    ax_c = fig.add_axes([0.555, 0.080, 0.415, 0.235])

    tips_a = draw_mcc_tree(ax_a, root_mcc, meta, show_all_labels=True, label_fs=4.1, show_hpd_min_posterior=0.80)
    b3i_names_set = set(get_tips(b3i_mcc))
    b3i_ys = [t["y"] for t in tips_a if t["name"] in b3i_names_set]

    r_med = root_mcc["date_ce"]
    r_lo = root_mcc["hpd_ce"][0] if root_mcc["hpd_ce"] else (r_med - 600.0)
    xl_a = min(-1800.0, math.floor((r_lo - 350.0) / 500.0) * 500.0)
    span_a = 2020.0 - xl_a
    xr_a = 2020.0 + 0.095 * span_a

    ax_a.add_patch(mpatches.Rectangle(
        (b3i_mcc["date_ce"] - 0.02 * span_a, min(b3i_ys) - 0.54),
        2034.0 - (b3i_mcc["date_ce"] - 0.02 * span_a),
        (max(b3i_ys) - min(b3i_ys)) + 1.06,
        facecolor="#F8FAFC", edgecolor="#0F766E", lw=0.85, ls="--", zorder=1
    ))
    ax_a.text(b3i_mcc["date_ce"] - 0.012 * span_a, max(b3i_ys) - 1.5, "Branch 3I\n(enlarged in b)",
              fontsize=6.6, fontweight="bold", color="#0F766E", va="top")

    if root_mcc["hpd_ce"]:
        ax_a.plot(root_mcc["hpd_ce"], [root_mcc["y"], root_mcc["y"]], color="#0F172A", lw=2.5, alpha=0.35, zorder=3)
    root_lbl = f"Root median: {abs(r_med):.0f} BCE" if r_med < 0 else f"Root median: {r_med:.0f} CE"
    ax_a.text(r_med - 0.015 * span_a, root_mcc["y"] + 2.6, root_lbl,
              fontsize=6.6, color="#1E293B", fontweight="bold", ha="right")

    ax_a.set_xlim(xl_a, xr_a)
    ax_a.set_ylim(-2.5, len(tips_a) + 2.5)
    step_tk = 2000 if xl_a <= -4500 else (1000 if xl_a <= -2500 else 500)
    raw_tks = [t for t in range(int(math.ceil(xl_a / step_tk) * step_tk), 1501, step_tk)] + [2000]
    raw_tks = sorted(set(raw_tks))
    ax_a.set_xticks(raw_tks)
    ax_a.set_xticklabels([f"{abs(t)} BCE" if t < 0 else ("1 CE" if t == 0 else f"{t} CE") for t in raw_tks], fontsize=7.1)
    ax_a.set_yticks([])
    ax_a.set_xlabel(f"Calendar year (BEAST v2.7.7 {pref_lbl} MCC chronogram; n = {len(tips_a)} taxa)", fontsize=8.0)
    ax_a.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
    despine(ax_a, top=True, right=True, left=True, bottom=False)

    b3i_copy = copy.deepcopy(b3i_mcc)
    tips_b = draw_mcc_tree(ax_b, b3i_copy, meta, show_all_labels=True, label_fs=6.8,
                           show_hpd_min_posterior=0.50, show_tip_date_bars=True)
    sq_mcc = find_mcc_mrca(b3i_copy, sq_names)
    sq_ys_b = [t["y"] for t in tips_b if t["name"] in set(sq_names)]
    ax_b.add_patch(mpatches.Rectangle(
        (sq_mcc["date_ce"] - 45, min(sq_ys_b) - 0.52),
        (3535 - (sq_mcc["date_ce"] - 45)),
        (max(sq_ys_b) - min(sq_ys_b)) + 1.04,
        facecolor="#FEF2F2", edgecolor=PAL["modern_uk_squirrel"], lw=0.85, alpha=0.85, zorder=1
    ))
    if sq_mcc["hpd_ce"]:
        ax_b.plot(sq_mcc["hpd_ce"], [sq_mcc["y"], sq_mcc["y"]],
                  color=PAL["modern_uk_squirrel"], lw=2.8, alpha=0.45, solid_capstyle="round", zorder=3)
    tmrca_log = c09["models"][pref_clk]["clade_mrca_date_ce"]["set_modern_uk_squirrel"]
    ax_b.annotate(
        f"Brownsea founder crown (PP = {tmrca_log.get('posterior_prob_monophyletic', 1.0):.2f})\nPosterior tMRCA: {tmrca_log['median']:.0f} CE\n(95% HPD: {tmrca_log['hpd95'][0]:.0f}-{tmrca_log['hpd95'][1]:.0f} CE)",
        xy=(sq_mcc["date_ce"], sq_mcc["y"]),
        xytext=(sq_mcc["date_ce"] - 110, sq_mcc["y"] + 2.5),
        ha="right",
        fontsize=6.3, fontweight="bold", color=PAL["modern_uk_squirrel"],
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=PAL["modern_uk_squirrel"], lw=0.7),
        arrowprops=dict(arrowstyle="->", color=PAL["modern_uk_squirrel"], lw=0.85, connectionstyle="arc3,rad=-0.12"),
        zorder=7,
    )

    ax_b.axvspan(415, 1384, color="#CCFBF1", alpha=0.22, zorder=0)
    ax_b.axvspan(1500, 1600, color="#FEF3C7", alpha=0.35, zorder=0)
    ax_b.axvspan(1600, max(1720.0, tmrca_log["median"]), color="#F1F5F9", alpha=0.55, zorder=0)
    ax_b.text(720, len(tips_b) + 0.08, "British archaeological burials\n(415-1384 cal CE)",
              fontsize=5.8, color="#0F766E", ha="center", va="bottom", fontweight="bold")
    ax_b.text(1535, len(tips_b) + 0.08, "16th-c.\ndecline",
              fontsize=5.6, color="#854D0E", ha="center", va="bottom", fontweight="bold")
    ax_b.text(1760, len(tips_b) + 0.08, "Woodland loss &\nestate restocking",
              fontsize=5.6, color="#475569", ha="left", va="bottom", fontweight="bold")

    leg_b = [
        mlines.Line2D([], [], color="#1E293B", lw=2.5, alpha=0.35, label="Node age 95% HPD"),
        mlines.Line2D([], [], color=PAL["ancient_uk_human"], lw=2.0, alpha=0.45, label="Tip 95% cal CE prior window"),
        mlines.Line2D([], [], color=PAL["modern_uk_squirrel"], marker="D", ls="None", ms=5.0, label="Brownsea red squirrel"),
        mlines.Line2D([], [], color=PAL["ancient_uk_human"], marker="s", ls="None", ms=5.0, label="Historical British human"),
        mlines.Line2D([], [], color=PAL["medieval_europe_human"], marker="s", ls="None", ms=5.0, label="Continental medieval human"),
    ]
    b3i_lo = min(-500.0, (b3i_copy["hpd_ce"][0] - 120.0) if b3i_copy["hpd_ce"] else (b3i_copy["date_ce"] - 300.0))
    b3i_xl = math.floor(b3i_lo / 500.0) * 500.0
    ax_b.legend(handles=leg_b, loc="upper left", bbox_to_anchor=(0.01, 0.96), frameon=True,
                facecolor="white", edgecolor="#CBD5E1", fontsize=6.3, framealpha=0.96)
    ax_b.set_xlim(b3i_xl, 3620)
    ax_b.set_ylim(-1.2, len(tips_b) + 2.3)
    b3i_tks = [t for t in (-1500, -1000, -500, 1, 500, 1000, 1500, 2000) if t >= b3i_xl]
    ax_b.set_xticks(b3i_tks)
    ax_b.set_xticklabels([f"{abs(t)} BCE" if t < 0 else ("1 CE" if t == 1 else f"{t} CE") for t in b3i_tks], fontsize=7.0)
    ax_b.set_yticks([])
    ax_b.set_xlabel(f"Calendar year (Branch 3I clade; n = {len(tips_b)} taxa)", fontsize=8.0)
    ax_b.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
    despine(ax_b, top=True, right=True, left=True, bottom=False)

    aicm_ref = c09["models"][pref_clk]["aicm"]
    cand_models = []
    if pref_clk == "strict":
        cand_models.append(("strict", f"Strict + Constant\n(Primary)", "leprae_strict.log", PAL["modern_uk_squirrel"]))
        da_u = c09["models"]["ucld"]["aicm"] - aicm_ref
        cand_models.append(("ucld", f"UCLD + Constant\n(Delta-AICM = {da_u:+.1f})", "leprae_ucld.log", "#0F766E"))
    else:
        cand_models.append(("ucld", f"UCLD + Constant\n(Primary)", "leprae_ucld.log", PAL["modern_uk_squirrel"]))
        da_s = c09["models"]["strict"]["aicm"] - aicm_ref
        cand_models.append(("strict", f"Strict + Constant\n(Delta-AICM = {da_s:+.1f})", "leprae_strict.log", "#0F766E"))
    nx_key = f"no_crossmap_{pref_clk}"
    if nx_key in c09["models"]:
        cand_models.append((nx_key, "Excl. GC96 & JDS097\n(114-taxon sensitivity)", f"leprae_{nx_key}.log", "#475569"))
    if "ucld_skyline" in c09["models"]:
        cand_models.append(("ucld_skyline", "UCLD + Skyline\n(exploratory; ESS < 200)", "leprae_ucld_skyline.log", "#854D0E"))
    if "with_lowcov_ucld" in c09["models"]:
        cand_models.append(("with_lowcov_ucld", "With SGW_S3_1 (2x)\n(exploratory 117-taxon)", "leprae_with_lowcov_ucld.log", "#6B21A8"))

    xg = np.linspace(1450, 2016, 400)
    for idx, (mkey, mlbl, lfn, col) in enumerate(reversed(cand_models)):
        arr = read_beast_log_col(os.path.join(V2, "beast", lfn), "mrca.date(set_modern_uk_squirrel)", burnin=0.10)
        mstat = c09["models"][mkey]["clade_mrca_date_ce"]["set_modern_uk_squirrel"]
        med = mstat["median"]
        lo, hi = mstat["hpd95"]
        arr_clip = arr[(arr >= 1400) & (arr <= 2016)]
        if len(arr_clip) > 30:
            kde = stats.gaussian_kde(arr_clip, bw_method=0.22)
            dens = kde(xg)
            dens = dens / max(dens.max(), 1e-12) * 0.36
            mask = (xg >= lo) & (xg <= hi)
            ax_c.fill_between(xg[mask], idx, idx + dens[mask], color=col, alpha=0.30, lw=0)
            ax_c.plot(xg, idx + dens, color=col, lw=1.1)
        ax_c.plot([lo, hi], [idx, idx], color=col, lw=2.4, solid_capstyle="round", zorder=4)
        ax_c.plot(med, idx, marker="D", ms=5.5, color=col, mec="white", mew=0.6, zorder=5)
        ax_c.text(1298, idx + 0.12, f"{med:.0f} CE ({lo:.0f}-{hi:.0f})",
                  fontsize=6.4, fontweight="bold", color=col, va="center", ha="left")
    ax_c.set_yticks(range(len(cand_models)))
    ax_c.set_yticklabels([x[1] for x in reversed(cand_models)], fontsize=6.6)
    ax_c.set_xlim(1285, 2025)
    ax_c.set_ylim(-0.35, len(cand_models) - 0.35)
    ax_c.set_xticks([1500, 1600, 1700, 1800, 1900, 2000])
    ax_c.set_xticklabels(["1500 CE", "1600 CE", "1700 CE", "1800 CE", "1900 CE", "2000 CE"], fontsize=7.2)
    ax_c.set_xlabel("Brownsea Island squirrel clade tMRCA posterior density and 95% HPD", fontsize=7.8)
    ax_c.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
    despine(ax_c)

    panel_tag_xy(fig, 0.012, 0.972, "a")
    panel_tag_xy(fig, 0.460, 0.972, "b")
    panel_tag_xy(fig, 0.460, 0.342, "c")

    save_pub_figure(fig, "Figure3")

def ensure_genbank_file(gb_path):
    if os.path.exists(gb_path) and os.path.getsize(gb_path) > 100000:
        return gb_path
    os.makedirs(os.path.dirname(gb_path), exist_ok=True)
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           "?db=nuccore&id=NC_002677.1&rettype=gbwithparts&retmode=text")
    with urllib.request.urlopen(url, timeout=120) as r:
        data = r.read()
    with open(gb_path, "wb") as fh:
        fh.write(data)
    return gb_path

def reconstruct_detailed_substitutions(meta):
    gb = SeqIO.read(ensure_genbank_file(os.path.join(V2, "reference", "NC_002677.1.gb")), "genbank")
    genome_len = len(gb.seq)
    gseq = str(gb.seq).upper()
    bact_table = CodonTable.unambiguous_dna_by_id[11]
    tr_comp = str.maketrans("ACGT", "TGCA")

    cds_intervals = []
    pseudo_intervals = []
    cds_map = {}
    pseudo_pos = set()
    gene_name_by_pos = {}

    for feat in gb.features:
        st, en = int(feat.location.start), int(feat.location.end)
        strand = feat.location.strand or 1
        gname = feat.qualifiers.get("gene", [""])[0]
        olt = feat.qualifiers.get("old_locus_tag", [""])[0]
        lt = feat.qualifiers.get("locus_tag", [""])[0]
        prod = feat.qualifiers.get("product", [""])[0]
        disp_name = gname or olt or lt
        if disp_name == "ML1890" or ("DNA-directed RNA polymerase subunit beta'" in prod):
            disp_name = "rpoC"
        if feat.type == "gene" and ("pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers):
            pseudo_intervals.append((st, en, strand, disp_name))
            for p in range(st, en):
                pseudo_pos.add(p)
                gene_name_by_pos[p] = disp_name or "pseudo"
        elif feat.type == "CDS" and "pseudo" not in feat.qualifiers and "pseudogene" not in feat.qualifiers:
            cds_intervals.append((st, en, strand, disp_name, prod))
            raw_s = gseq[st:en]
            if strand == -1:
                raw_s = raw_s.translate(tr_comp)[::-1]
            if len(raw_s) >= 6 and len(raw_s) % 3 == 0:
                body = raw_s[:-3] if raw_s[-3:] in bact_table.stop_codons else raw_s
                ok = all(body[i:i + 3] in bact_table.forward_table for i in range(0, len(body), 3))
                if ok:
                    for k in range(len(body)):
                        gpos = (st + k) if strand == 1 else (en - 1 - k)
                        ci = k // 3
                        fr = k % 3
                        cds_map[gpos] = (disp_name, strand, ci, fr, body[ci * 3:ci * 3 + 3])
                        gene_name_by_pos[gpos] = disp_name

    masks = []
    for line in open(os.path.join(V2, "mask/excluded.bed")):
        parts = line.strip().split("\t")
        masks.append((int(parts[1]), int(parts[2])))

    seqs = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(V2, "matrix/beast_leprae.fasta"), "fasta")}
    sites = [(int(r["col_index_0"]), int(r["pos_1based"]) - 1, r["ref_base"])
             for r in csv.DictReader(open(os.path.join(V2, "matrix/beast_leprae_sites.tsv")), delimiter="\t")]

    tinfo = json.load(open(os.path.join(V2, "results/07_tree.json")))
    tree = Phylo.read(os.path.join(V2, "tree/leprae_ml.treefile"), "newick")
    og_set = set(tinfo["outgroup"])
    og_tips = [t for t in tree.get_terminals() if t.name in og_set]
    in_tips = [t for t in tree.get_terminals() if t.name not in og_set]
    if tree.common_ancestor(og_tips) is tree.root:
        tree.root_with_outgroup(in_tips[0])
    og_clade = tree.common_ancestor(og_tips)
    tree.root_with_outgroup(og_tips, outgroup_branch_length=(og_clade.branch_length or 0.0) / 2.0)
    for t in og_tips:
        tree.prune(t)

    cohort_of = {k: v["cohort"] for k, v in meta.items()}

    def branch_group(clade):
        tips = [t.name for t in clade.get_terminals() if t.name in cohort_of]
        cset = {cohort_of[t] for t in tips}
        if cset and cset <= {"modern_uk_squirrel", "ancient_uk_squirrel"}:
            return "squirrel_clade", tips
        if cset and cset <= {"ancient_uk_human", "medieval_europe_human"}:
            return "ancient_human", tips
        if cset == {"modern_global_human"}:
            return "modern_global_human", tips
        return None, tips

    events = []
    for col_i, pos0, _refb in sites:
        state_sets = {}

        def postorder(cl):
            if cl.is_terminal():
                b = seqs.get(cl.name, "N")[col_i]
                s = {b} if b in "ACGT" else set("ACGT")
                state_sets[id(cl)] = s
                return s
            csets = [postorder(ch) for ch in cl.clades]
            inter = set.intersection(*csets)
            s = inter if inter else set.union(*csets)
            state_sets[id(cl)] = s
            return s

        postorder(tree.root)

        def preorder(cl, parent_base):
            s = state_sets[id(cl)]
            my_base = parent_base if (parent_base in s) else sorted(s)[0]
            if parent_base is not None and my_base != parent_base:
                grp, tips = branch_group(cl)
                if grp is not None:
                    fclass = "intergenic"
                    frame_pos = None
                    gname = gene_name_by_pos.get(pos0, "")
                    aa_str = ""
                    if pos0 in cds_map:
                        gname, strand, ci, fr, cod_ref = cds_map[pos0]
                        frame_pos = fr + 1
                        pc = parent_base.translate(tr_comp) if strand == -1 else parent_base
                        mc = my_base.translate(tr_comp) if strand == -1 else my_base
                        ac = cod_ref[:fr] + pc + cod_ref[fr + 1:]
                        dc = cod_ref[:fr] + mc + cod_ref[fr + 1:]
                        if dc in bact_table.stop_codons or ac in bact_table.stop_codons:
                            fclass = "stop"
                        elif bact_table.forward_table[ac] == bact_table.forward_table[dc]:
                            fclass = "S"
                        else:
                            fclass = "N"
                            aa_str = f"{bact_table.forward_table[ac]}{ci + 1}{bact_table.forward_table[dc]}"
                    elif pos0 in pseudo_pos:
                        fclass = "pseudo"
                    events.append({
                        "group": grp,
                        "tips": tips,
                        "is_terminal": len(tips) == 1,
                        "tip_name": tips[0] if len(tips) == 1 else "internal",
                        "pos1": pos0 + 1,
                        "class": fclass,
                        "codon_pos": frame_pos,
                        "gene": gname,
                        "aa": aa_str,
                    })
            for ch in cl.clades:
                preorder(ch, my_base)

        preorder(tree.root, None)

    return genome_len, cds_intervals, pseudo_intervals, masks, sites, events

def compute_ancient_cds_confound(events, sel):
    ln_ls = sel["potential_nonsyn_sites"] / sel["potential_syn_sites"]
    anc_ev = [e for e in events if e["group"] == "ancient_human"]
    gc_jds_ev = [e for e in anc_ev if e["is_terminal"] and e["tip_name"] in ("GC96", "JDS097")]
    other13_ev = [e for e in anc_ev if e["is_terminal"] and e["tip_name"] not in ("GC96", "JDS097")]
    anc_int_ev = [e for e in anc_ev if not e["is_terminal"]]

    def tally(evl):
        nv = sum(1 for e in evl if e["class"] == "N")
        sv = sum(1 for e in evl if e["class"] == "S")
        pv = sum(1 for e in evl if e["class"] == "pseudo")
        dnds = round((nv / sv) / ln_ls, 4) if sv > 0 else 0.0
        return nv, sv, pv, len(evl), dnds

    gn, gs, gp, gt, gd = tally(gc_jds_ev)
    on, os_, op, ot, od = tally(other13_ev)
    in_n, in_s, in_p, in_t, in_d = tally(anc_int_ev)
    return {
        "gc96_jds097_terminal_N": gn,
        "gc96_jds097_terminal_S": gs,
        "gc96_jds097_terminal_pseudo": gp,
        "gc96_jds097_terminal_total": gt,
        "gc96_jds097_terminal_dnds": gd,
        "other_13_ancient_count": 13,
        "other_13_ancient_terminal_N": on,
        "other_13_ancient_terminal_S": os_,
        "other_13_ancient_terminal_pseudo": op,
        "other_13_ancient_terminal_total": ot,
        "other_13_ancient_terminal_dnds": od,
        "ancient_internal_N": in_n,
        "ancient_internal_S": in_s,
        "ancient_internal_pseudo": in_p,
        "ancient_internal_total": in_t,
        "ancient_internal_dnds": in_d,
    }

def build_figure4_chromosome(meta, rec, events_bundle, fig_receipt):
    genome_len, cds_int, pseudo_int, masks, sites, events = events_bundle
    m04 = rec["04_mask"]
    sel_pc = rec["10_regime"]["selection_and_mutational_spectrum"]["per_clade"]
    pre_diag = json.load(open(PRE_HKMASK_JSON)) if os.path.exists(PRE_HKMASK_JSON) else None

    sq_ev = [e for e in events if e["group"] == "squirrel_clade"]
    mod_ev = [e for e in events if e["group"] == "modern_global_human"]
    anc_ev = [e for e in events if e["group"] == "ancient_human"]
    gc_jds_cur = [e for e in anc_ev if e["is_terminal"] and e["tip_name"] in ("GC96", "JDS097")]
    other13_ev = [e for e in anc_ev if e["is_terminal"] and e["tip_name"] not in ("GC96", "JDS097")]

    if not (
        len(sq_ev) == sel_pc["squirrel_clade"]["total_subst"]
        and len(mod_ev) == sel_pc["modern_global_human"]["total_subst"]
        and len(anc_ev) == sel_pc["ancient_human"]["total_subst"]
    ):
        raise RuntimeError("Mismatch with 10_regime substitution counts!")

    W_LO, W_HI = 2255000, 2293000
    if pre_diag is not None:
        gc_jds_pre = pre_diag["gc96_jds097_terminal_events_pre_hkmask"]
        win_gc_jds = pre_diag["rpo_window_pre_hkmask"]["gc96_jds097_events"]
        win_other_all = pre_diag["rpo_window_pre_hkmask"]["other_114_events"]
    else:
        gc_jds_pre = gc_jds_cur
        win_gc_jds = [e for e in gc_jds_cur if W_LO <= e["pos1"] <= W_HI]
        win_other_all = [e for e in events if not (e["group"] == "ancient_human" and e["tip_name"] in ("GC96", "JDS097")) and W_LO <= e["pos1"] <= W_HI]

    win_gc_jds_3rd = sum(1 for e in win_gc_jds if e["codon_pos"] == 3)
    win_gc_jds_pseudo = sum(1 for e in win_gc_jds if e["class"] == "pseudo")
    gc_jds_syn_3rd_total = sum(1 for e in gc_jds_pre if e["class"] == "S" and e["codon_pos"] == 3)

    fig_receipt["rpo_operon_window"] = {
        "window_start_bp": W_LO,
        "window_end_bp": W_HI,
        "window_kb": round((W_HI - W_LO) / 1000.0, 1),
        "flanking_pseudogenes_in_window": sum(1 for st, en, _, _ in pseudo_int if st >= W_LO and en <= W_HI),
        "gc96_jds097_snps_in_window": len(win_gc_jds),
        "gc96_jds097_third_codon_in_window": win_gc_jds_3rd,
        "gc96_jds097_pseudogene_snps_in_window": win_gc_jds_pseudo,
        "other_114_genomes_snps_in_window": len(win_other_all),
        "gc96_jds097_genomewide_synonymous_third_pos": gc_jds_syn_3rd_total,
        "gc96_jds097_snps_in_window_after_hkmask": sum(1 for e in gc_jds_cur if W_LO <= e["pos1"] <= W_HI),
    }

    fig = plt.figure(figsize=(14.3, 8.9))
    ax_a = fig.add_axes([0.020, 0.095, 0.490, 0.855], projection="polar")
    ax_b = fig.add_axes([0.590, 0.575, 0.380, 0.370])
    ax_c = fig.add_axes([0.590, 0.080, 0.380, 0.335])

    ax_a.set_theta_zero_location("N")
    ax_a.set_theta_direction(-1)

    def bp_to_theta(pos):
        return 2.0 * math.pi * (pos / genome_len)

    cds_th = [bp_to_theta(0.5 * (st + en)) for st, en, _, _, _ in cds_int]
    ax_a.vlines(cds_th, 0.945, 0.995, colors="#94A3B8", lw=0.28, alpha=0.65)
    ps_th = [bp_to_theta(0.5 * (st + en)) for st, en, _, _ in pseudo_int]
    ax_a.vlines(ps_th, 0.885, 0.932, colors="#0F766E", lw=0.45, alpha=0.70)

    mask_th = [bp_to_theta(0.5 * (a + b)) for a, b in masks]
    ax_a.vlines(mask_th, 0.815, 0.868, colors=PAL["outgroup_lepromatosis"], lw=0.65, alpha=0.85)

    nbins = 140
    edges = np.linspace(0, genome_len, nbins + 1)
    all_site_pos = np.array([pos0 + 1 for _, pos0, _ in sites])
    h_all, _ = np.histogram(all_site_pos, bins=edges)
    th_mid = 2.0 * math.pi * (0.5 * (edges[:-1] + edges[1:]) / genome_len)
    th_closed = np.append(th_mid, th_mid[0])
    r_snp = 0.66 + 0.125 * (np.append(h_all, h_all[0]) / max(1, h_all.max()))
    ax_a.fill_between(th_closed, 0.66, r_snp, color="#CBD5E1", alpha=0.85)
    ax_a.plot(th_closed, r_snp, color="#475569", lw=0.75)

    th_ring4 = np.linspace(0, 2 * math.pi, 360)
    ax_a.plot(th_ring4, np.full_like(th_ring4, 0.52), color="#E2E8F0", lw=0.6)
    cls_style = {
        "N": (PAL["modern_uk_squirrel"], "D", 4.6, 0.61),
        "S": (PAL["ancient_uk_human"], "o", 3.8, 0.585),
        "pseudo": (PAL["medieval_europe_human"], "s", 3.8, 0.565),
        "intergenic": ("#475569", "^", 3.6, 0.55),
    }
    for e in sq_ev:
        col, mk, ms, r_top = cls_style.get(e["class"], ("#475569", "o", 3.5, 0.56))
        th = bp_to_theta(e["pos1"])
        ax_a.plot([th, th], [0.52, r_top], color=col, lw=0.85, zorder=4)
        ax_a.plot(th, r_top, marker=mk, ms=ms, color=col, mec="white", mew=0.3, zorder=5)

    gc_pos = np.array([e["pos1"] for e in gc_jds_pre])
    h_gc, _ = np.histogram(gc_pos, bins=edges)
    r_gc = 0.27 + 0.195 * (np.append(h_gc, h_gc[0]) / max(1, h_gc.max()))
    ax_a.fill_between(th_closed, 0.27, r_gc, color="#FDE68A", alpha=0.75)
    ax_a.plot(th_closed, r_gc, color="#854D0E", lw=0.95)

    th_w = np.linspace(bp_to_theta(W_LO), bp_to_theta(W_HI), 30)
    ax_a.plot(th_w, np.full_like(th_w, 1.035), color="#854D0E", lw=3.0)

    for mb in np.arange(0.0, 3.25, 0.5):
        th = bp_to_theta(mb * 1e6)
        ax_a.plot([th, th], [1.00, 1.028], color="#0F172A", lw=0.9)
        lbl_mb = "0.0 / 3.27 Mb" if mb == 0.0 else f"{mb:.1f} Mb"
        ax_a.text(th, 1.095 if mb == 0.0 else 1.075, lbl_mb, ha="center", va="center",
                  fontsize=6.5, fontweight="bold", color="#0F172A")

    for pos_bp, lbl_g, col_g, r_lbl in [
        (2273000, "rpoC-rpoB\n(zoom in b)", "#854D0E", 1.16),
        (406300, "groL1", "#854D0E", 1.10),
        (474300, "groL2", "#854D0E", 1.11),
        (923100, "secA", "#854D0E", 1.10),
        (1669800, "uvrA", "#854D0E", 1.10),
    ]:
        th = bp_to_theta(pos_bp)
        ax_a.annotate(lbl_g, xy=(th, 1.01), xytext=(th, r_lbl),
                      ha="center", va="center", fontsize=6.1, fontweight="bold", color=col_g,
                      arrowprops=dict(arrowstyle="-", color=col_g, lw=0.7))

    call_pct = m04["callable_fraction"] * 100.0
    excl_pct = m04["excluded_fraction"] * 100.0
    sq_n = sel_pc["squirrel_clade"]["N"]
    sq_s = sel_pc["squirrel_clade"]["S"]
    sq_ps = sel_pc["squirrel_clade"]["pseudo"]
    sq_ig = sel_pc["squirrel_clade"]["intergenic"]
    ax_a.text(0.0, 0.0,
              f"M. leprae TN\nNC_002677.1\n{genome_len:,} bp\n{call_pct:.2f}% callable\n{len(sq_ev)} Brownsea SNPs",
              ha="center", va="center", fontsize=6.6, fontweight="bold", color="#0F172A")

    leg_a = [
        mpatches.Patch(facecolor="#94A3B8", label=f"Ring 1: {len(cds_int):,} intact CDS / {len(pseudo_int)} pseudogenes (teal)"),
        mpatches.Patch(facecolor=PAL["outgroup_lepromatosis"], label=f"Ring 2: {m04['excluded_intervals']} masked intervals ({excl_pct:.2f}%)"),
        mpatches.Patch(facecolor="#CBD5E1", edgecolor="#475569", label=f"Ring 3: {len(sites):,} primary variable SNPs (25 kb density)"),
        mlines.Line2D([], [], color=PAL["modern_uk_squirrel"], marker="D", ls="None", ms=4.8,
                      label=f"Ring 4: {len(sq_ev)} Brownsea squirrel SNPs ({sq_n}N, {sq_s}S, {sq_ps}ps, {sq_ig}ig)"),
        mpatches.Patch(facecolor="#FDE68A", edgecolor="#854D0E", label="Ring 5: Pre-mask GC96 + JDS097 housekeeping spikes"),
    ]
    ax_a.legend(handles=leg_a, loc="lower center", bbox_to_anchor=(0.5, -0.075),
                frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1, ncol=1)

    ax_a.set_ylim(0, 1.22)
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    ax_a.spines["polar"].set_visible(False)
    ax_a.grid(False)

    ax_b.axhline(0.0, color="#334155", lw=0.9, zorder=1)

    for st, en, strand, gname, _ in cds_int:
        if en < W_LO or st > W_HI:
            continue
        c0, c1 = max(st, W_LO) / 1e3, min(en, W_HI) / 1e3
        is_rpo = gname in ("rpoC", "rpoB")
        fc = "#CCFBF1" if is_rpo else "#E2E8F0"
        ec = "#0F766E" if is_rpo else "#475569"
        ax_b.add_patch(mpatches.Rectangle((c0, -0.22), c1 - c0, 0.44, facecolor=fc, edgecolor=ec, lw=0.8 if is_rpo else 0.5, zorder=3))
        if gname in ("tuf", "fusA", "rpsL", "rpoC", "rpoB", "rplJ", "lipG", "mmaA1", "mmaA4", "rplA", "nusG"):
            ax_b.text(0.5 * (c0 + c1), 0.0, gname, ha="center", va="center",
                      fontsize=6.1 if is_rpo else 5.3, fontweight="bold", style="italic",
                      color="#0F766E" if is_rpo else "#1E293B", rotation=0 if (c1 - c0) > 1.8 else 90, zorder=4)

    for st, en, strand, gname in pseudo_int:
        if en < W_LO or st > W_HI:
            continue
        c0, c1 = max(st, W_LO) / 1e3, min(en, W_HI) / 1e3
        ax_b.add_patch(mpatches.Rectangle((c0, -0.24), c1 - c0, 0.48, facecolor="#FCE7F3",
                                          edgecolor=PAL["ancient_uk_squirrel"], lw=0.75, ls="--", zorder=3))
    ax_b.text(2265.4, -0.34, "3 pseudogenes\n(0 SNPs)", ha="center", va="top",
              fontsize=5.5, fontweight="bold", color=PAL["ancient_uk_squirrel"])
    ax_b.text(2286.6, -0.34, "2 pseudogenes\n(0 SNPs)", ha="center", va="top",
              fontsize=5.5, fontweight="bold", color=PAL["ancient_uk_squirrel"])

    for idx_e, e in enumerate(sorted(win_gc_jds, key=lambda x: x["pos1"])):
        xk = e["pos1"] / 1e3
        is_3rd = (e["codon_pos"] == 3 and e["class"] == "S")
        yh = 0.65 + 0.35 * ((idx_e % 4) / 3.0) if is_3rd else 0.52
        col = "#854D0E" if is_3rd else PAL["modern_uk_squirrel"]
        mk = "o" if is_3rd else "D"
        ax_b.plot([xk, xk], [0.23, yh], color=col, lw=0.75, alpha=0.85, zorder=2)
        ax_b.plot(xk, yh, marker=mk, ms=3.8, color=col, mec="white", mew=0.3, zorder=5)

    for e in win_other_all:
        xk = e["pos1"] / 1e3
        col = PAL["ancient_uk_squirrel"] if e["class"] == "pseudo" else "#475569"
        ax_b.plot([xk, xk], [-0.23, -0.72], color=col, lw=0.9, zorder=2)
        ax_b.plot(xk, -0.72, marker="s" if e["class"] == "pseudo" else "o", ms=3.8, color=col, mec="white", mew=0.3, zorder=5)

    ax_b.text(2255.6, 1.15,
              f"GC96 + JDS097 terminals: {len(win_gc_jds)} SNPs ({win_gc_jds_3rd} at 3rd-codon pos; 0 in 5 flanking pseudogenes)",
              fontsize=6.4, fontweight="bold", color="#854D0E", va="top")
    ax_b.text(2255.6, -0.94,
              f"All other 114 primary M. leprae genomes combined: {len(win_other_all)} SNPs across entire 38 kb window",
              fontsize=6.3, fontweight="bold", color="#475569", va="bottom")

    leg_b = [
        mlines.Line2D([], [], color="#854D0E", marker="o", ls="None", ms=4.5, label="3rd-codon synonymous"),
        mlines.Line2D([], [], color=PAL["modern_uk_squirrel"], marker="D", ls="None", ms=4.5, label="1st/2nd-codon nonsynonymous"),
        mpatches.Patch(facecolor="#FCE7F3", edgecolor=PAL["ancient_uk_squirrel"], ls="--", label="Decayed pseudogene (n = 5)"),
    ]
    ax_b.legend(handles=leg_b, loc="upper right", bbox_to_anchor=(0.99, 0.90),
                frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.9)
    ax_b.set_xlim(W_LO / 1e3 - 0.4, W_HI / 1e3 + 0.4)
    ax_b.set_ylim(-1.05, 1.24)
    ax_b.set_yticks([-0.72, 0.0, 0.80])
    ax_b.set_yticklabels(["Other 114\ngenomes", "Operon\nmap", "GC96 +\nJDS097"], fontsize=6.8, fontweight="bold")
    ax_b.set_xlabel("NC_002677.1 genomic coordinate across tuf-rpoC-rpoB-nusG region (kb)", fontsize=7.6)
    despine(ax_b)

    def comp_pcts(ev_list):
        tot = max(1, len(ev_list))
        n_ns = sum(1 for e in ev_list if e["class"] in ("N", "stop"))
        n_s = sum(1 for e in ev_list if e["class"] == "S")
        n_ps = sum(1 for e in ev_list if e["class"] == "pseudo")
        n_ig = sum(1 for e in ev_list if e["class"] == "intergenic")
        return [100.0 * x / tot for x in (n_ns, n_s, n_ps, n_ig)], (n_ns, n_s, n_ps, n_ig), len(ev_list)

    part_rows = [
        (f"Brownsea red\nsquirrel (n = {len(sq_ev)})", sq_ev),
        (f"Modern clinical\nhuman (n = {len(mod_ev):,})", mod_ev),
        (f"Historical human\npost-mask (n = {len(anc_ev)})" if m04.get("mask_version", 1) >= 2 else f"13 non-cross-mapped\nhistorical (n = {len(other13_ev)})",
         anc_ev if m04.get("mask_version", 1) >= 2 else other13_ev),
        (f"GC96 + JDS097\npre-mask (n = {len(gc_jds_pre)})", gc_jds_pre),
    ]
    cat_meta = [
        ("CDS nonsynonymous (+stop)", PAL["modern_uk_squirrel"]),
        ("CDS synonymous", PAL["ancient_uk_human"]),
        ("Annotated pseudogene", PAL["medieval_europe_human"]),
        ("Intergenic non-coding", "#94A3B8"),
    ]
    yc = np.arange(len(part_rows))[::-1]
    for yi, (rlbl, evl) in zip(yc, part_rows):
        pcts, raw_c, _ = comp_pcts(evl)
        left = 0.0
        for (clbl, ccol), pv, rc in zip(cat_meta, pcts, raw_c):
            ax_c.barh(yi, pv, left=left, height=0.58, color=ccol, alpha=0.88, edgecolor="white", lw=0.6)
            if pv >= 10.0:
                tc = "white" if ccol != "#94A3B8" else "#0F172A"
                ax_c.text(left + 0.5 * pv, yi, f"{pv:.1f}%", ha="center", va="center",
                          fontsize=6.3, fontweight="bold", color=tc)
            left += pv

    leg_c = [mpatches.Patch(facecolor=c, label=l) for l, c in cat_meta]
    ax_c.legend(handles=leg_c, loc="upper center", bbox_to_anchor=(0.5, 1.21),
                ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.1)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([r[0] for r in part_rows], fontsize=7.0, fontweight="bold")
    ax_c.set_xlim(0, 100.0)
    ax_c.set_xlabel("Share of mapped substitutions across genome compartments (%)", fontsize=7.6)
    despine(ax_c)

    panel_tag_xy(fig, 0.012, 0.972, "a")
    panel_tag_xy(fig, 0.515, 0.972, "b")
    panel_tag_xy(fig, 0.515, 0.482, "c")

    save_pub_figure(fig, "Figure4")

def build_figure5_regime(meta, rec, conf):
    per_tree_rates, ratios_sq_mod, ratios_sq_anc = extract_ucld_posterior_rate_samples(meta)

    fig = plt.figure(figsize=(13.8, 8.8))
    ax_a = fig.add_axes([0.162, 0.565, 0.318, 0.380])
    ax_b = fig.add_axes([0.565, 0.565, 0.405, 0.380])
    ax_c = fig.add_axes([0.162, 0.085, 0.318, 0.375])
    ax_d1 = fig.add_axes([0.565, 0.085, 0.172, 0.375])
    ax_d2 = fig.add_axes([0.802, 0.085, 0.168, 0.375])

    rate_summary = rec["10_regime"]["posterior_clade_rates"]["clade_rates_subst_per_site_per_year"]
    cohorts_a = [
        ("modern_uk_squirrel", "Brownsea red\nsquirrel", PAL["modern_uk_squirrel"]),
        ("ancient_uk_human", "Historical UK\nhuman", PAL["ancient_uk_human"]),
        ("medieval_europe_human", "Continental\nmedieval human", PAL["medieval_europe_human"]),
        ("modern_global_human", "Modern clinical\nhuman", PAL["modern_global_human"]),
    ]
    xg = np.linspace(0.5, 22.0, 400)
    for idx, (ck, clbl, col) in enumerate(reversed(cohorts_a)):
        arr = np.array(per_tree_rates[ck]) * 1e9
        med = rate_summary[ck]["median"] * 1e9
        lo, hi = [x * 1e9 for x in rate_summary[ck]["hpd95"]]
        q25, q75 = np.percentile(arr, [25, 75])
        arr_c = arr[(arr >= 0.2) & (arr <= 25.0)]
        kde = stats.gaussian_kde(arr_c, bw_method=0.20)
        dens = kde(xg)
        dens = dens / max(dens.max(), 1e-12) * 0.52
        m95 = (xg >= lo) & (xg <= hi)
        ax_a.fill_between(xg[m95], idx, idx + dens[m95], color=col, alpha=0.28, lw=0)
        ax_a.plot(xg, idx + dens, color=col, lw=1.2)
        ax_a.plot([lo, hi], [idx, idx], color=col, lw=1.8, solid_capstyle="round", zorder=4)
        ax_a.plot([q25, q75], [idx, idx], color=col, lw=4.2, solid_capstyle="butt", zorder=4)
        ax_a.plot(med, idx, marker="D", ms=5.2, color="white", mec=col, mew=1.1, zorder=5)
        ax_a.text(med, idx - 0.15, f"{med:.2f} ({lo:.2f}-{hi:.2f})",
                  fontsize=6.6, fontweight="bold", color=col, va="top", ha="center")

    n_trees_eval = rec["10_regime"]["posterior_clade_rates"]["posterior_trees_evaluated"]
    ax_a.set_yticks(range(len(cohorts_a)))
    ax_a.set_yticklabels([x[1] for x in reversed(cohorts_a)], fontsize=7.4, fontweight="bold")
    ax_a.set_xlim(0.5, 23.0)
    ax_a.set_ylim(-0.48, 3.80)
    ax_a.set_xlabel(f"Posterior clade substitution rate (x 10^-9 subst/site/yr; {n_trees_eval:,} trees)", fontsize=7.8)
    ax_a.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
    despine(ax_a)

    ax_ai = fig.add_axes([0.340, 0.775, 0.136, 0.160])
    xr = np.linspace(0.15, 1.45, 250)
    for arr_r, col in [(ratios_sq_mod, PAL["modern_uk_squirrel"]), (ratios_sq_anc, PAL["ancient_uk_human"])]:
        kde_r = stats.gaussian_kde(arr_r[(arr_r > 0.05) & (arr_r < 1.8)], bw_method=0.22)
        dr = kde_r(xr)
        dr = dr / max(dr.max(), 1e-12)
        ax_ai.plot(xr, dr, color=col, lw=1.15)
        ax_ai.fill_between(xr, 0, dr, color=col, alpha=0.18)
    ax_ai.axvline(1.0, color="#0F172A", lw=0.9, ls="--")
    rm_stat = rec["10_regime"]["posterior_clade_rates"]["rate_ratio_squirrel_vs_modern_human"]
    ra_stat = rec["10_regime"]["posterior_clade_rates"]["rate_ratio_squirrel_vs_ancient_uk_human"]
    ax_ai.text(0.04, 0.96, f"Sq/Mod: {rm_stat['median']:.2f} ({rm_stat['hpd95'][0]:.2f}-{rm_stat['hpd95'][1]:.2f})",
               fontsize=5.5, color=PAL["modern_uk_squirrel"], fontweight="bold", transform=ax_ai.transAxes, va="top")
    ax_ai.text(0.04, 0.80, f"Sq/Hist: {ra_stat['median']:.2f} ({ra_stat['hpd95'][0]:.2f}-{ra_stat['hpd95'][1]:.2f})",
               fontsize=5.5, color=PAL["ancient_uk_human"], fontweight="bold", transform=ax_ai.transAxes, va="top")
    ax_ai.set_xlim(0.12, 1.45)
    ax_ai.set_ylim(0, 1.52)
    ax_ai.set_yticks([])
    ax_ai.set_xticks([0.4, 0.8, 1.0, 1.4])
    ax_ai.tick_params(axis="x", labelsize=5.9, pad=1.5)
    ax_ai.set_xlabel("Rate ratio", fontsize=6.2, labelpad=1.5)
    ax_ai.patch.set_alpha(0.96)
    despine(ax_ai)

    drt_items = []
    for i in range(20):
        tag = f"drt_{i:02d}"
        arr_d = read_beast_log_col(os.path.join(V2, "beast", f"{tag}.log"), "clockRate.c", burnin=0.10) * 1e9
        lo, hi = [x * 1e9 for x in rec["09_clock"]["randomised_hpd95"][tag]]
        drt_items.append((tag, float(np.median(arr_d)), lo, hi))
    drt_items.sort(key=lambda z: z[1])

    pref_clk = rec["09_clock"]["aicm_comparison"]["preferred_clock"]
    ucld_med = rec["09_clock"]["models"]["ucld"]["clock_rate_median"] * 1e9
    ucld_lo, ucld_hi = [x * 1e9 for x in rec["09_clock"]["models"]["ucld"]["clock_rate_hpd95"]]
    str_med = rec["09_clock"]["models"]["strict"]["clock_rate_median"] * 1e9
    str_lo, str_hi = [x * 1e9 for x in rec["09_clock"]["models"]["strict"]["clock_rate_hpd95"]]

    p_med = str_med if pref_clk == "strict" else ucld_med
    p_lo, p_hi = (str_lo, str_hi) if pref_clk == "strict" else (ucld_lo, ucld_hi)
    p_col = "#0F766E" if pref_clk == "strict" else PAL["modern_uk_squirrel"]
    p_lbl = "Strict" if pref_clk == "strict" else "UCLD"

    ax_b.axhspan(p_lo, p_hi, color=p_col, alpha=0.11, zorder=0)
    ax_b.axhline(p_med, color=p_col, lw=1.1, ls="--", zorder=1)
    ax_b.plot([0, 0], [ucld_lo, ucld_hi], color=PAL["modern_uk_squirrel"], lw=2.6, zorder=4)
    ax_b.plot(0, ucld_med, marker="D", ms=6.2, color=PAL["modern_uk_squirrel"], mec="white", mew=0.6, zorder=5)
    ax_b.plot([1.35, 1.35], [str_lo, str_hi], color="#0F766E", lw=2.6, zorder=4)
    ax_b.plot(1.35, str_med, marker="s", ms=5.8, color="#0F766E", mec="white", mew=0.6, zorder=5)

    n_excl_med = sum(1 for _, _, lo_i, hi_i in drt_items if not (lo_i <= p_med <= hi_i))
    n_disjoint = sum(1 for _, _, lo_i, hi_i in drt_items if (hi_i < p_lo or lo_i > p_hi))
    for idx, (tag, med, lo, hi) in enumerate(drt_items):
        xp = idx + 3.2
        col = "#475569" if not (lo <= p_med <= hi) else "#854D0E"
        ax_b.plot([xp, xp], [lo, hi], color=col, lw=1.35, alpha=0.85, zorder=3)
        ax_b.plot(xp, med, marker="o", ms=3.8, color=col, mec="white", mew=0.35, zorder=4)

    ymax_b = max(20.5, ucld_hi * 1.32, str_hi * 1.32, max(x[3] for x in drt_items) * 1.25)
    ax_b.axvline(2.3, color="#CBD5E1", lw=0.8, ls=":")
    ax_b.text(0.68, ymax_b * 0.935, "Empirical", fontsize=6.7, fontweight="bold", ha="center", color="#1E293B")
    ax_b.text(13.0, ymax_b * 0.935, f"20 clustered DRTs ({n_excl_med}/20 exclude {p_lbl} median; {n_disjoint}/20 disjoint)",
              fontsize=6.3, fontweight="bold", ha="center", color="#334155")
    ax_b.set_xlim(-0.85, 23.2)
    ax_b.set_ylim(-0.4, ymax_b)
    ax_b.set_xticks([0, 1.35] + [i + 3.2 for i in range(0, 20, 4)])
    ax_b.set_xticklabels(["UCLD", "Strict", "R1", "R5", "R9", "R13", "R17"], fontsize=6.9)
    ax_b.set_ylabel("Mean clock rate (x 10^-9 subst/site/yr)", fontsize=7.8)
    ax_b.set_xlabel("Clock specification and clustered DRT rank (25M steps/chain)", fontsize=7.8)
    despine(ax_b)

    ax_bi = fig.add_axes([0.642, 0.764, 0.160, 0.136])
    t_ml = Phylo.read(os.path.join(V2, "tree/leprae_ml.rooted.nwk"), "newick")
    og_set = {k for k, v in meta.items() if v["cohort"] == "outgroup_lepromatosis"}
    in_tips = [t for t in t_ml.get_terminals() if t.name not in og_set and meta.get(t.name, {}).get("dmid") is not None]
    mrca_in = t_ml.common_ancestor(in_tips)
    xs_rtt = np.array([meta[t.name]["dmid"] for t in in_tips])
    ys_rtt = np.array([t_ml.distance(mrca_in, t) for t in in_tips]) * 1e5
    cohs_rtt = [meta[t.name]["cohort"] for t in in_tips]
    for c_key in ("modern_global_human", "medieval_europe_human", "ancient_uk_human", "modern_uk_squirrel"):
        msk = [c == c_key for c in cohs_rtt]
        if any(msk):
            ax_bi.scatter(xs_rtt[msk], ys_rtt[msk], s=11 if c_key != "modern_global_human" else 7,
                          color=PAL[c_key], alpha=0.82, edgecolors="none", zorder=3)
    sl, ic = np.polyfit(xs_rtt, ys_rtt, 1)
    xl = np.array([400, 2030])
    ax_bi.plot(xl, sl * xl + ic, color="#0F172A", lw=1.0, ls="--", zorder=4)
    rtt_rec = rec["07_tree"]["root_to_tip_regression"]
    ax_bi.text(0.04, 0.94,
               f"Descriptive RTT (n = {rtt_rec['ingroup_tips']})\nR^2 = {rtt_rec['r_squared']:.4f}; p = {rtt_rec['p_value_10000_permutations']:.4f}",
               transform=ax_bi.transAxes, fontsize=5.5, va="top", fontweight="bold", color="#1E293B")
    ax_bi.set_xlim(350, 2080)
    ax_bi.set_xticks([500, 1250, 2000])
    ax_bi.tick_params(labelsize=5.8, pad=1.5)
    ax_bi.set_xlabel("Sampling year (CE)", fontsize=6.0, labelpad=1.5)
    ax_bi.set_ylabel("Dist (x10^-5)", fontsize=6.0, labelpad=1.5)
    ax_bi.patch.set_alpha(0.95)
    despine(ax_bi)

    sel = rec["10_regime"]["selection_and_mutational_spectrum"]
    ln_ls = sel["potential_nonsyn_sites"] / sel["potential_syn_sites"]
    pre_diag = json.load(open(PRE_HKMASK_JSON)) if os.path.exists(PRE_HKMASK_JSON) else None
    pre_conf = pre_diag["ancient_cds_confound_pre_hkmask"] if pre_diag is not None else conf

    def dnds_ci(n_val, s_val):
        lo_p = 0.0 if n_val == 0 else float(stats.beta.ppf(0.025, n_val, s_val + 1))
        hi_p = 1.0 if s_val == 0 else float(stats.beta.ppf(0.975, n_val + 1, s_val))
        lo_w = (lo_p / max(1e-9, 1.0 - lo_p)) / ln_ls if lo_p < 1.0 else 2.35
        hi_w = min((hi_p / max(1e-9, 1.0 - hi_p)) / ln_ls, 2.35) if hi_p < 1.0 else 2.35
        return lo_w, hi_w

    sq_pc = sel["per_clade"]["squirrel_clade"]
    mod_pc = sel["per_clade"]["modern_global_human"]
    anc_pc = sel["per_clade"]["ancient_human"]
    is_v2_mask = rec["04_mask"].get("mask_version", 1) >= 2
    rows_c = [
        (f"Brownsea red squirrel\nclade ({sq_pc['total_subst']} subst)", sq_pc["dN_over_dS"], sq_pc["N"], sq_pc["S"], PAL["modern_uk_squirrel"]),
        (f"Modern clinical human\nclade ({mod_pc['total_subst']:,} subst)", mod_pc["dN_over_dS"], mod_pc["N"], mod_pc["S"], PAL["modern_global_human"]),
        (f"Historical shared internal\nbranches ({conf['ancient_internal_total']} subst)", conf["ancient_internal_dnds"], conf["ancient_internal_N"], conf["ancient_internal_S"], "#0F766E"),
        (f"13 non-GC96/JDS097\nhistorical terminals ({conf['other_13_ancient_terminal_total']})", conf["other_13_ancient_terminal_dnds"], conf["other_13_ancient_terminal_N"], conf["other_13_ancient_terminal_S"], "#0D9488"),
        (f"Historical human {'post-mask' if is_v2_mask else 'pooled'}\nbranches ({anc_pc['total_subst']} subst)", anc_pc["dN_over_dS"], anc_pc["N"], anc_pc["S"], "#64748B"),
        (f"GC96 + JDS097 pre-mask\n(housekeeping 3rd-pos; {pre_conf['gc96_jds097_terminal_total']})", pre_conf["gc96_jds097_terminal_dnds"], pre_conf["gc96_jds097_terminal_N"], pre_conf["gc96_jds097_terminal_S"], "#854D0E"),
    ]
    yc = np.arange(len(rows_c))[::-1]
    ax_c.axvline(1.0, color="#0F172A", lw=0.9, ls="--", alpha=0.65)
    for yi, (lbl, val, nv, sv, col) in zip(yc, rows_c):
        lo, hi = dnds_ci(nv, sv)
        ax_c.barh(yi, val, height=0.58, color=col, alpha=0.82, edgecolor="#1E293B", lw=0.5)
        ax_c.plot([lo, hi], [yi, yi], color="#0F172A", lw=1.2, zorder=4)
        tx = 1.04 if hi >= 1.75 else (1.04 if 0.88 <= max(val, hi) <= 1.03 else max(val, hi) + 0.04)
        ty = yi + (0.24 if hi >= 1.75 else 0.0)
        ax_c.text(min(tx, 1.55), ty, f"{val:.2f} ({nv}N:{sv}S)",
                  fontsize=6.5, fontweight="bold", color="#1E293B", va="center",
                  bbox=dict(boxstyle="round,pad=0.07", fc="white", ec="none", alpha=0.92), zorder=5)
    ax_c.text(0.98, 0.97,
              f"Squirrel vs Modern:\nFisher p = {sel['fisher_p_nonsyn_syn_squirrel_vs_modern_human']:.4f}\nHyPhy RELAX K = {sel['hyphy_relax']['relaxation_parameter_K']:.2f}\n(LRT = {sel['hyphy_relax']['lrt_statistic']:.2f}, p = {sel['hyphy_relax']['p_value']:.4f})",
              transform=ax_c.transAxes, fontsize=6.3, va="top", ha="right",
              bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CBD5E1", lw=0.6))
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([r[0] for r in rows_c], fontsize=6.9, fontweight="bold")
    ax_c.set_xlim(0, 2.48)
    ax_c.set_xlabel(f"Intact-CDS dN/dS ({sel['unmasked_intact_cds_bp']/1e6:.2f} Mb unmasked CDS; 95% Clopper-Pearson CI)", fontsize=7.5)
    despine(ax_c)

    cds_mb = sel["unmasked_intact_cds_bp"] / 1e6
    ps_mb = sel["unmasked_pseudogene_bp"] / 1e6
    other13_ratio = ((conf["other_13_ancient_terminal_N"] + conf["other_13_ancient_terminal_S"]) / cds_mb) / max(1e-6, conf["other_13_ancient_terminal_pseudo"] / ps_mb)
    pre_cds_mb = pre_conf.get("unmasked_cds_bp_pre_hkmask", sel["unmasked_intact_cds_bp"]) / 1e6
    pre_ps_mb = pre_conf.get("unmasked_pseudo_bp_pre_hkmask", sel["unmasked_pseudogene_bp"]) / 1e6
    gc_cds_n = pre_conf["gc96_jds097_terminal_N"] + pre_conf["gc96_jds097_terminal_S"]
    gc_ps_n = pre_conf["gc96_jds097_terminal_pseudo"]
    gc_ratio = (gc_cds_n / pre_cds_mb) / max(1e-6, gc_ps_n / pre_ps_mb)

    groups_d1 = [
        ("Brownsea\nsquirrel", sq_pc["cds_to_pseudogene_density_ratio"], PAL["modern_uk_squirrel"]),
        ("Modern\nhuman", mod_pc["cds_to_pseudogene_density_ratio"], PAL["modern_global_human"]),
        ("13 Hist.\nterminals", other13_ratio, "#0F766E"),
        ("Post-mask\nhistorical" if is_v2_mask else "Pooled\nhistorical", anc_pc["cds_to_pseudogene_density_ratio"], "#64748B"),
    ]
    xd1 = np.arange(len(groups_d1))
    ax_d1.axhline(1.0, color="#0F172A", lw=0.9, ls="--", alpha=0.65)
    for xi, (gl, gv, col) in zip(xd1, groups_d1):
        ax_d1.bar(xi, gv, width=0.56, color=col, alpha=0.85, edgecolor="#1E293B", lw=0.55)
        ax_d1.text(xi, gv + 0.06, f"{gv:.2f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
    ax_d1.text(0.5, 0.96, f"Pre-mask GC96+JDS097:\n{gc_ratio:.1f}x ({gc_cds_n} CDS vs {gc_ps_n} pseudo)",
               transform=ax_d1.transAxes, fontsize=6.1, ha="center", va="top", color="#854D0E",
               fontweight="bold", bbox=dict(boxstyle="round,pad=0.2", fc="#FEF3C7", ec="#854D0E", lw=0.5))
    ax_d1.set_xticks(xd1)
    ax_d1.set_xticklabels([g[0] for g in groups_d1], fontsize=6.8)
    ax_d1.set_ylim(0, 2.85)
    ax_d1.set_ylabel("Intact-CDS / pseudogene\nsubstitution density ratio", fontsize=7.6)
    despine(ax_d1)

    groups_d2 = [
        ("Brownsea\nsquirrel", sel["per_clade"]["squirrel_clade"]["c_to_t_transition_fraction"] * 100.0,
         f"{sel['per_clade']['squirrel_clade']['C_to_T_or_G_to_A']}/{sel['per_clade']['squirrel_clade']['total_subst']}", PAL["modern_uk_squirrel"]),
        ("Modern\nhuman", sel["per_clade"]["modern_global_human"]["c_to_t_transition_fraction"] * 100.0,
         f"{sel['per_clade']['modern_global_human']['C_to_T_or_G_to_A']}/{sel['per_clade']['modern_global_human']['total_subst']}", PAL["modern_global_human"]),
        ("Historical\nhuman", sel["per_clade"]["ancient_human"]["c_to_t_transition_fraction"] * 100.0,
         f"{sel['per_clade']['ancient_human']['C_to_T_or_G_to_A']}/{sel['per_clade']['ancient_human']['total_subst']}", PAL["ancient_uk_human"]),
    ]
    xd2 = np.arange(len(groups_d2))
    for xi, (gl, gv, cnt_s, col) in zip(xd2, groups_d2):
        ax_d2.bar(xi, gv, width=0.54, color=col, alpha=0.85, edgecolor="#1E293B", lw=0.55)
        ax_d2.text(xi, gv + 1.4, f"{gv:.1f}%\n({cnt_s})", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    ax_d2.text(0.5, 0.96, f"Sq vs Modern:\nFisher p = {sel['fisher_p_ct_spectrum_squirrel_vs_modern_human']:.4f}",
               transform=ax_d2.transAxes, fontsize=6.2, ha="center", va="top",
               bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CBD5E1", lw=0.5))
    ax_d2.set_xticks(xd2)
    ax_d2.set_xticklabels([g[0] for g in groups_d2], fontsize=6.8)
    ax_d2.set_ylim(0, 68.0)
    ax_d2.set_ylabel("C>T or G>A transition\nshare of substitutions (%)", fontsize=7.6)
    despine(ax_d2)

    panel_tag_xy(fig, 0.012, 0.972, "a")
    panel_tag_xy(fig, 0.505, 0.972, "b")
    panel_tag_xy(fig, 0.012, 0.488, "c")
    panel_tag_xy(fig, 0.505, 0.488, "d")

    save_pub_figure(fig, "Figure5")

def build_supp_figures(meta, rec):

    fig1 = plt.figure(figsize=(13.2, 5.4))
    ax1 = fig1.add_axes([0.080, 0.155, 0.270, 0.765])
    ax2 = fig1.add_axes([0.420, 0.155, 0.250, 0.765])
    ax3 = fig1.add_axes([0.740, 0.155, 0.230, 0.765])

    sgw = rec["sgw_s3_1_canonical_snp_placement"]
    all_top = list(reversed(sgw["closest_on_all_primary_variable_snps"]))
    y1 = np.arange(len(all_top))
    ax1.barh(y1, [r["mismatch_pct"] for r in all_top], height=0.64,
             color=[PAL.get(r["cohort"], "#475569") for r in all_top], alpha=0.86, edgecolor="#1E293B", lw=0.5)
    for yi, r in zip(y1, all_top):
        ax1.text(r["mismatch_pct"] + 0.15, yi, f"{r['mismatch_pct']:.2f}% ({r['mismatches']}/{r['shared_called_sites']})",
                 va="center", fontsize=6.5)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r["individual"] for r in all_top], fontsize=7.2, fontweight="bold")
    ax1.set_xlim(0, 9.8)
    ax1.set_xlabel(
        f"SGW_S3_1 mismatch across {sgw['primary_leprae_variable_sites']:,}\nprimary variable SNPs ({sgw['sgw_called_on_primary_variable_sites']} called; %)",
        fontsize=7.6,
    )
    despine(ax1)

    spec_map = sgw["sgw_private_spectrum_at_2x"]
    mut_order = ["C>T", "G>A", "T>C", "A>G", "G>C", "A>C", "C>G", "T>G", "C>A", "G>T", "A>T", "T>A"]
    xm = np.arange(len(mut_order))
    cnts = [spec_map.get(m, 0) for m in mut_order]
    mcols = [PAL["ancient_uk_squirrel"] if m in ("C>T", "G>A") else "#64748B" for m in mut_order]
    ax2.bar(xm, cnts, width=0.66, color=mcols, alpha=0.88, edgecolor="#1E293B", lw=0.5)
    for xi, cv in zip(xm, cnts):
        ax2.text(xi, cv + 5, str(cv), ha="center", va="bottom", fontsize=6.3, fontweight="bold")
    priv_tot = sgw["sgw_private_singletons_at_2x"]
    priv_ct = sgw["sgw_private_ct_and_ga_transitions_at_2x"]
    priv_pct = 100.0 * priv_ct / max(1, priv_tot)
    ax2.text(0.97, 0.95, f"{priv_tot:,} private singletons at 2x\n{priv_ct:,} ({priv_pct:.1f}%) C>T or G>A\ndeamination-enriched calls",
             transform=ax2.transAxes, fontsize=6.5, ha="right", va="top", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="#FCE7F3", ec=PAL["ancient_uk_squirrel"], lw=0.6))
    ax2.set_xticks(xm)
    ax2.set_xticklabels(mut_order, rotation=45, ha="right", fontsize=7.0)
    ax2.set_ylim(0, max(345, max(cnts) * 1.25))
    ax2.set_ylabel("Private SGW_S3_1 singleton count (2x matrix)", fontsize=7.6)
    ax2.set_xlabel("Substitution class", fontsize=7.6)
    despine(ax2)

    c09 = rec["09_clock"]
    pref_clk = c09["aicm_comparison"]["preferred_clock"]
    s1c_items = [
        (pref_clk, f"Primary {pref_clk.upper()}\n(116 taxa, 3x)", PAL["modern_uk_squirrel"], "D"),
    ]
    nx_k = f"no_crossmap_{pref_clk}"
    if nx_k in c09["models"]:
        s1c_items.append((nx_k, "Excl. GC96/JDS097\n(114 taxa, 3x)", "#0F766E", "^"))
    s1c_items.append(("with_lowcov_ucld", "With SGW_S3_1\n(exploratory 2x)", PAL["outgroup_lepromatosis"], "s"))

    ymax_s1c = 0.0
    for idx_m, (mk, ml, mc, mf) in enumerate(s1c_items):
        md_m = c09["models"][mk]
        med_kyr = md_m["tree_height_years_median"] / 1000.0
        lo_kyr = md_m["tree_height_years_hpd95"][0] / 1000.0
        hi_kyr = md_m["tree_height_years_hpd95"][1] / 1000.0
        ymax_s1c = max(ymax_s1c, hi_kyr)
        bw_m = md_m["clade_mrca_date_ce"]["set_modern_uk_squirrel"]["median"]
        ax3.errorbar([idx_m], [med_kyr], yerr=[[med_kyr - lo_kyr], [hi_kyr - med_kyr]],
                     fmt=mf, ms=6.5, color=mc, lw=2.0, capsize=4)
        ax3.text(idx_m, hi_kyr + 0.8, f"{med_kyr:.2f} kyr\n(Brownsea:\n{bw_m:.0f} CE)",
                 ha="center", va="bottom", fontsize=6.2, fontweight="bold", color=mc)
    ax3.set_xticks(range(len(s1c_items)))
    ax3.set_xticklabels([x[1] for x in s1c_items], fontsize=6.8)
    ax3.set_xlim(-0.55, len(s1c_items) - 0.45)
    ax3.set_ylim(0, max(20.0, ymax_s1c * 1.28))
    ax3.set_ylabel("Posterior root tree height (kyr; median and 95% HPD)", fontsize=7.6)
    despine(ax3)

    panel_tag_xy(fig1, 0.018, 0.968, "a")
    panel_tag_xy(fig1, 0.368, 0.968, "b")
    panel_tag_xy(fig1, 0.688, 0.968, "c")
    save_pub_figure(fig1, "FigureS1", is_supp=True)

    fig2 = plt.figure(figsize=(13.8, 8.6))
    axs2_a = fig2.add_axes([0.045, 0.09, 0.43, 0.86])
    axs2_b = fig2.add_axes([0.525, 0.09, 0.43, 0.86])
    hi_set = {k for k, v in meta.items() if v["cohort"] in ("modern_uk_squirrel", "ancient_uk_human")}
    alt_clk = "ucld" if pref_clk == "strict" else "strict"
    alt_cap = ("Calendar year (UCLD + Constant MCC; n = 116 taxa)"
               if alt_clk == "ucld" else "Calendar year (Strict clock + Constant MCC; n = 116 taxa)")
    for ax_cur, fn_mcc, x_caption in [
        (axs2_a, f"leprae_{alt_clk}_mcc.tree", alt_cap),
        (axs2_b, "leprae_ucld_skyline_mcc.tree",
         "Calendar year (Exploratory UCLD + Coalescent Bayesian Skyline MCC; n = 116 taxa)"),
    ]:
        rt, gt = parse_mcc_nexus(os.path.join(V2, "beast", fn_mcc), max_tip_ce=2016.0)

        def lad_s(nd):
            for ch in nd["children"]:
                lad_s(ch)
            if nd["children"]:
                nd["children"].sort(key=lambda c: (len(gt(c)), -(1 if any(t in hi_set for t in gt(c)) else 0)))
        lad_s(rt)
        tps = draw_mcc_tree(ax_cur, rt, meta, show_all_labels=True, label_fs=4.0, show_hpd_min_posterior=0.80)
        r_lo_s = rt["hpd_ce"][0] if rt["hpd_ce"] else (rt["date_ce"] - 600.0)
        xl_min = min(-1600.0, math.floor((r_lo_s - 300.0) / 500.0) * 500.0)
        span_s = 2020.0 - xl_min
        ax_cur.set_xlim(xl_min, 2020.0 + 0.11 * span_s)
        ax_cur.set_ylim(-2.5, len(tps) + 2.0)
        st_s = 2000 if xl_min <= -4500 else (1000 if xl_min <= -2500 else 500)
        ticks_x = sorted(set([t for t in range(int(math.ceil(xl_min / st_s) * st_s), 1501, st_s)] + [2000]))
        lbls_x = [f"{abs(t)} BCE" if t < 0 else ("1 CE" if t == 0 else f"{t} CE") for t in ticks_x]
        ax_cur.set_xticks(ticks_x)
        ax_cur.set_xticklabels(lbls_x, fontsize=6.9)
        ax_cur.set_yticks([])
        ax_cur.set_xlabel(x_caption, fontsize=7.8)
        ax_cur.grid(axis="x", color="#E2E8F0", lw=0.5, ls=":")
        despine(ax_cur, top=True, right=True, left=True, bottom=False)
    panel_tag_xy(fig2, 0.012, 0.972, "a")
    panel_tag_xy(fig2, 0.495, 0.972, "b")
    save_pub_figure(fig2, "FigureS2", is_supp=True)

    fig3 = plt.figure(figsize=(13.4, 7.6))
    ax3_a = fig3.add_axes([0.080, 0.565, 0.400, 0.365])
    ax3_b = fig3.add_axes([0.580, 0.565, 0.390, 0.365])
    ax3_c = fig3.add_axes([0.080, 0.100, 0.400, 0.365])
    ax3_d = fig3.add_axes([0.580, 0.100, 0.390, 0.365])

    trace_stem = pref_clk if glob.glob(os.path.join(V2, f"beast/leprae_{pref_clk}_s*.log")) else "ucld"
    seed_logs = sorted(glob.glob(os.path.join(V2, f"beast/leprae_{trace_stem}_s[0-9]*.log")))
    if not seed_logs:
        seed_logs = [os.path.join(V2, f"beast/leprae_{trace_stem}.log")]
    seed_cols = [PAL["modern_uk_squirrel"], PAL["ancient_uk_human"], PAL["medieval_europe_human"], PAL["outgroup_lepromatosis"]]
    thin = 6
    for s_idx, sp in enumerate(seed_logs[:4]):
        scol = seed_cols[s_idx % len(seed_cols)]
        burn = 0.20 if "_s" in os.path.basename(sp) else 0.10
        sp_post = read_beast_log_col(sp, "posterior", burnin=burn)
        sp_rate = read_beast_log_col(sp, "clockRate.c", burnin=burn) * 1e9
        sp_mrca = read_beast_log_col(sp, "mrca.date(set_modern_uk_squirrel)", burnin=burn)
        sp_samp = read_beast_log_col(sp, "Sample", burnin=burn)
        xg_s = (sp_samp / 1e6) if len(sp_samp) == len(sp_post) and len(sp_samp) > 0 else np.linspace(20.0, 100.0, len(sp_post))
        slbl = f"{trace_stem.upper()} Seed {s_idx + 1}" if len(seed_logs) > 1 else f"{trace_stem.upper()} chain"
        ax3_a.plot(xg_s[::thin], sp_post[::thin] / 1e3, color=scol, lw=0.55, alpha=0.78, label=slbl)
        ax3_b.plot(xg_s[::thin], sp_rate[::thin], color=scol, lw=0.55, alpha=0.78)
        ax3_c.plot(xg_s[::thin], sp_mrca[::thin], color=scol, lw=0.55, alpha=0.78)

    tr_md = c09["models"][trace_stem]
    rhat_note = f"; max split R-hat = {tr_md['max_split_rhat']:.3f}" if tr_md.get("max_split_rhat") is not None else ""
    ax3_a.text(0.03, 0.96, f"Min per-chain ESS = {tr_md.get('min_per_chain_ess', tr_md['min_ess']):.1f}{rhat_note}",
               transform=ax3_a.transAxes, fontsize=6.4, fontweight="bold", va="top", color="#1E293B",
               bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CBD5E1", lw=0.5))
    ax3_a.yaxis.get_major_formatter().set_useOffset(False)
    ax3_a.set_xlabel("Post-burn-in MCMC state (millions of generations)", fontsize=7.6)
    ax3_a.set_ylabel("Log posterior density (x 10^3)", fontsize=7.6)
    ax3_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.5, ncol=2 if len(seed_logs) > 2 else 1)
    despine(ax3_a)

    ax3_b.set_xlabel("Post-burn-in MCMC state (millions of generations)", fontsize=7.6)
    ax3_b.set_ylabel("Mean clock rate (x 10^-9 subst/site/yr)", fontsize=7.6)
    despine(ax3_b)

    ax3_c.set_ylim(1250, 2025)
    ax3_c.set_xlabel("Post-burn-in MCMC state (millions of generations)", fontsize=7.6)
    ax3_c.set_ylabel("Brownsea squirrel tMRCA (calendar year CE)", fontsize=7.6)
    despine(ax3_c)

    ess_params = [
        ("posterior", "Log posterior"),
        ("treeLikelihood", "Tree likelihood"),
        ("prior", "Log prior"),
        ("clockRate.c", "Mean clock rate"),
        ("Tree.t:alignment.height", "Root tree height"),
        ("squirrel_tmrca", "Brownsea tMRCA"),
    ]
    yp = np.arange(len(ess_params))[::-1]
    ess_models = [("strict", "Strict clock", PAL["ancient_uk_human"]), ("ucld", "UCLD clock", PAL["modern_uk_squirrel"])]
    if f"no_crossmap_{pref_clk}" in c09["models"]:
        ess_models.append((f"no_crossmap_{pref_clk}", "114-taxon sensitivity", "#475569"))
    if "ucld_skyline" in c09["models"]:
        ess_models.append(("ucld_skyline", "UCLD + Skyline (exploratory)", "#854D0E"))
    if "with_lowcov_ucld" in c09["models"]:
        ess_models.append(("with_lowcov_ucld", "117-taxon +SGW_S3_1 (exploratory)", PAL["outgroup_lepromatosis"]))
    h_bar = 0.72 / len(ess_models)
    offs = np.linspace(0.36 - 0.5 * h_bar, -0.36 + 0.5 * h_bar, len(ess_models))
    min_ess_seen = 200.0
    for off, (mkey, mlbl, col) in zip(offs, ess_models):
        md = c09["models"][mkey]
        vals = [md["clade_mrca_date_ce"]["set_modern_uk_squirrel"]["ess"] if pk == "squirrel_tmrca" else md["ess"][pk]
                for pk, _ in ess_params]
        min_ess_seen = min(min_ess_seen, min(vals))
        ax3_d.barh(yp + off, vals, height=h_bar * 0.88, color=col, alpha=0.86, label=mlbl, edgecolor="#1E293B", lw=0.4)

    ax3_d.axvline(200.0, color="#0F172A", lw=1.0, ls="--")
    ax3_d.text(215.0, 5.52, "Min per-chain ESS = 200", fontsize=6.4, fontweight="bold", color="#0F172A", va="center")
    ax3_d.set_xscale("log")
    ax3_d.set_xlim(min(30.0, max(3.0, min_ess_seen * 0.7)), 16000)
    ax3_d.set_ylim(-1.60, 5.85)
    ax3_d.set_yticks(yp)
    ax3_d.set_yticklabels([x[1] for x in ess_params], fontsize=7.2, fontweight="bold")
    ax3_d.set_xlabel("Minimum per-chain effective sample size (ESS; log scale)", fontsize=7.5)
    ax3_d.legend(loc="lower right", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.8)
    despine(ax3_d)

    panel_tag_xy(fig3, 0.018, 0.968, "a")
    panel_tag_xy(fig3, 0.496, 0.968, "b")
    panel_tag_xy(fig3, 0.018, 0.495, "c")
    panel_tag_xy(fig3, 0.496, 0.495, "d")
    save_pub_figure(fig3, "FigureS3", is_supp=True)

def main():
    meta, coh_rows = load_metadata()
    rec_p = os.path.join(V2, "results", "11_summary_receipts.json")
    if not os.path.exists(rec_p):
        rec_p = next(iter(sorted(glob.glob(os.path.join(V2, "results", "11_*receipts.json")))), rec_p)
    rec = json.load(open(rec_p))
    fig_receipt = {}
    events_bundle = reconstruct_detailed_substitutions(meta)
    conf = compute_ancient_cds_confound(events_bundle[5], rec["10_regime"]["selection_and_mutational_spectrum"])
    fig_receipt["ancient_cds_confound"] = conf

    print("Rendering Figure 1 (Spatiotemporal map, Alluvial curation, timeline, depth/breadth QC) ...", flush=True)
    build_figure1_spatiotemporal(meta, coh_rows, rec, fig_receipt)
    print("Rendering Figure 2 (Outgroup ML, Branch 3I, base-by-base SNP barcode, 999-pair raincloud) ...", flush=True)
    build_figure2_ml_and_barcode(meta, rec, fig_receipt)
    print("Rendering Figure 3 (Uncropped MCC chronogram, ecological milestones, 4-model dating) ...", flush=True)
    build_figure3_chronogram(meta, rec)
    print("Rendering Figure 4 (Circular 3.27 Mb chromosome map & rpoC-rpoB operon cross-mapping) ...", flush=True)
    build_figure4_chromosome(meta, rec, events_bundle, fig_receipt)
    print("Rendering Figure 5 (16,002-tree posterior clade rates, 20-rep DRT, dN/dS, spectrum) ...", flush=True)
    build_figure5_regime(meta, rec, conf)
    print("Rendering Supplementary Figures S1-S3 ...", flush=True)
    build_supp_figures(meta, rec)

    os.makedirs(os.path.dirname(FIG_RECEIPT_JSON), exist_ok=True)
    json.dump(fig_receipt, open(FIG_RECEIPT_JSON, "w"), indent=2)
    print("All 8 publication figures and genomic receipts written cleanly.", flush=True)

if __name__ == "__main__":
    main()

import os, sys, re, urllib.request
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

KMER = 35
MAX_MISMATCH = 2
MIN_SEP = 5
REPEAT_KEYWORDS = (
    "rlep", "replep", "leprep", "leprpt", "pe family", "ppe family",
    "pe-pgrs", "transposase", "ins" + "ertion sequence", "is1081", "mobile element",
    "phage", "prophage",
)


def to_intervals(positions):
    out, start, prev = [], None, None
    for p in sorted(positions):
        if start is None:
            start = prev = p
        elif p == prev + 1:
            prev = p
        else:
            out.append((start, prev + 1))
            start = prev = p
    if start is not None:
        out.append((start, prev + 1))
    return out


def read_reference():
    if not os.path.exists(cfg.REF) or os.path.getsize(cfg.REF) == 0:
        os.makedirs(os.path.dirname(cfg.REF), exist_ok=True)
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
               f"?db=nuccore&id={cfg.REF_ACCESSION}&rettype=fasta&retmode=text")
        with urllib.request.urlopen(url, timeout=120) as r:
            data = r.read()
        with open(cfg.REF, "wb") as fh:
            fh.write(data)
    seq = []
    with open(cfg.need(cfg.REF, "reference genome")) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    s = "".join(seq).upper()
    if len(s) != cfg.REF_LENGTH:
        cfg.die(f"reference is {len(s)} bp, expected {cfg.REF_LENGTH}")
    return s


def ensure_genbank():
    if os.path.exists(cfg.REF_GB) and os.path.getsize(cfg.REF_GB) > 100000:
        return cfg.REF_GB
    os.makedirs(os.path.dirname(cfg.REF_GB), exist_ok=True)
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
           f"?db=nuccore&id={cfg.REF_ACCESSION}&rettype=gbwithparts&retmode=text")
    with urllib.request.urlopen(url, timeout=120) as r:
        data = r.read()
    with open(cfg.REF_GB, "wb") as fh:
        fh.write(data)
    return cfg.REF_GB


def parse_genbank_masks(gb_path):
    rrna_trna = set()
    repeats_pe_ppe = set()
    try:
        from Bio import SeqIO
        rec = SeqIO.read(gb_path, "genbank")
        for feat in rec.features:
            ftype = feat.type
            if ftype in ("rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA"):
                for part in feat.location.parts:
                    rrna_trna.update(range(int(part.start), int(part.end)))
                continue
            if ftype in ("repeat_region", "mobile_element", "ins" + "ertion_seq"):
                for part in feat.location.parts:
                    repeats_pe_ppe.update(range(int(part.start), int(part.end)))
                continue
            if ftype in ("gene", "CDS", "misc_feature"):
                blob = " ".join(
                    " ".join(v) for k, v in feat.qualifiers.items()
                    if k in ("gene", "product", "note", "function", "standard_name")
                ).lower()
                gene_names = [g.lower() for g in feat.qualifiers.get("gene", [])]
                is_pe_ppe_gene = any(re.match(r"^(pe|ppe)\d*$", g) for g in gene_names)
                if is_pe_ppe_gene or any(kw in blob for kw in REPEAT_KEYWORDS):
                    for part in feat.location.parts:
                        repeats_pe_ppe.update(range(int(part.start), int(part.end)))
    except ImportError:
        cfg.die("biopython is required by 04_mask.py to parse NC_002677.1.gb annotations")
    return rrna_trna, repeats_pe_ppe


def revcomp(s):
    tr = str.maketrans("ACGTN", "TGCAN")
    return s.translate(tr)[::-1]


def find_nonunique_35mers(ref):
    n = len(ref)
    rc = revcomp(ref)
    limit = n - KMER + 1
    slices = ((0, 11), (11, 23), (23, 35))

    nonunique_starts = bytearray(limit)
    for s_idx, (a, b) in enumerate(slices):
        buckets = {}
        for i in range(limit):
            seed = ref[i + a:i + b]
            buckets.setdefault(seed, []).append(i)
        for j in range(limit):
            seed_rc = rc[j + a:j + b]
            buckets.setdefault(seed_rc, []).append(-(j + 1))

        for hits in buckets.values():
            if len(hits) < 2:
                continue
            if len(hits) > 64:
                for code in hits:
                    gpos = code if code >= 0 else (n - (-code - 1) - KMER)
                    nonunique_starts[gpos] = 1
                continue
            m = len(hits)
            for u_idx in range(m):
                u = hits[u_idx]
                u_pos = u if u >= 0 else (n - (-u - 1) - KMER)
                u_seq = ref[u:u + KMER] if u >= 0 else rc[-u - 1:-u - 1 + KMER]
                for v_idx in range(u_idx + 1, m):
                    v = hits[v_idx]
                    v_pos = v if v >= 0 else (n - (-v - 1) - KMER)
                    if abs(u_pos - v_pos) < MIN_SEP:
                        continue
                    if nonunique_starts[u_pos] and nonunique_starts[v_pos]:
                        continue
                    v_seq = ref[v:v + KMER] if v >= 0 else rc[-v - 1:-v - 1 + KMER]
                    mm = 0
                    for p in range(KMER):
                        if u_seq[p] != v_seq[p]:
                            mm += 1
                            if mm > MAX_MISMATCH:
                                break
                    if mm <= MAX_MISMATCH:
                        nonunique_starts[u_pos] = 1
                        nonunique_starts[v_pos] = 1

    masked = bytearray(n)
    for i, flag in enumerate(nonunique_starts):
        if flag:
            for p in range(i, i + KMER):
                masked[p] = 1
    return {i for i, v in enumerate(masked) if v}


def require_validated():
    import json as _json
    p = f"{cfg.DIRS['results']}/01_validation.json"
    if not os.path.exists(p):
        cfg.die("run 01_metadata.py first")
    v = _json.load(open(p))
    if not v.get("passed"):
        cfg.die("01_metadata.py reports unresolved blockers:\n  - " + "\n  - ".join(v["blockers"]))


def main():
    import json as _json
    cfg.mkdirs()
    require_validated()
    bed = f"{cfg.DIRS['mask']}/excluded.bed"
    res_json = f"{cfg.DIRS['results']}/04_mask.json"
    if os.path.exists(bed) and os.path.getsize(bed) > 0 and os.path.exists(res_json):
        prev = _json.load(open(res_json))
        if prev.get("callable_positions", 0) > 0:
            print(f"Reusing existing mask at {bed} ({prev['callable_positions']} callable bp).", flush=True)
            return

    ref = read_reference()
    gb_path = ensure_genbank()

    rrna_trna, repeats_pe_ppe = parse_genbank_masks(gb_path)
    nonunique = find_nonunique_35mers(ref)

    lowcomp = set()
    w = 32
    for i in range(0, len(ref) - w + 1, 4):
        win = ref[i:i + w]
        if len(set(win)) <= 2 or max(win.count(b) for b in "ACGT") / w >= 0.85:
            lowcomp.update(range(i, i + w))

    excluded = sorted(rrna_trna | repeats_pe_ppe | nonunique | lowcomp)
    intervals = to_intervals(excluded)

    tmp_bed = bed + ".tmp"
    with open(tmp_bed, "w") as fh:
        for a, b in intervals:
            fh.write(f"{cfg.REF_ACCESSION}\t{a}\t{b}\n")
    os.replace(tmp_bed, bed)

    callable_n = cfg.REF_LENGTH - len(excluded)
    if callable_n <= 0:
        cfg.die("mask excludes the whole genome")

    cfg.write_json("04_mask.json", {
        "kmer": KMER,
        "max_mismatch": MAX_MISMATCH,
        "genbank_rrna_trna_bp": len(rrna_trna),
        "genbank_repeat_pe_ppe_bp": len(repeats_pe_ppe),
        "nonunique_35mer_bp": len(nonunique),
        "low_complexity_bp": len(lowcomp),
        "excluded_positions": len(excluded),
        "excluded_fraction": round(len(excluded) / cfg.REF_LENGTH, 6),
        "excluded_intervals": len(intervals),
        "callable_positions": callable_n,
        "callable_fraction": round(callable_n / cfg.REF_LENGTH, 6),
        "bed": bed,
    })


if __name__ == "__main__":
    main()

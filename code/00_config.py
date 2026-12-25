import os, sys, json, shutil

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if "LEPROSY_V2_ROOT" in os.environ:
    ROOT = os.environ["LEPROSY_V2_ROOT"]
elif os.path.exists(os.path.join(_PARENT, "files", "v2")):
    ROOT = os.path.join(_PARENT, "files", "v2")
else:
    ROOT = _PARENT
SCRATCH = os.environ.get("LEPROSY_V2_SCRATCH", os.path.join(ROOT, "scratch"))

LEGACY_FASTQ_DIRS = tuple(
    p for p in os.environ.get("LEPROSY_LEGACY_FASTQ", "").split(":") if p
)

REF           = f"{ROOT}/reference/NC_002677.1.fasta"
REF_GB        = f"{ROOT}/reference/NC_002677.1.gb"
REF_ACCESSION = "NC_002677.1"
REF_LENGTH    = 3268203

DIRS = {k: f"{ROOT}/{k}" for k in
        ("metadata", "fastq", "bam", "mask", "vcf", "matrix", "tree", "beast", "results", "qc")}

PROJECTS = {
    "PRJNA200950":  "Schuenemann 2013 & Mendum 2014, medieval Winchester and European M. leprae",
    "PRJNA325727":  "Avanzi 2016, British Isles red squirrel M. leprae and M. lepromatosis",
    "PRJNA317287":  "Benjak 2018, modern global clinical M. leprae isolates",
    "PRJNA1021938": "Urban 2024, medieval Winchester human and red squirrel M. leprae",
    "PRJNA417381":  "Schuenemann 2018, early medieval Great Chesterford UK M. leprae (GC96)",
    "PRJNA721828":  "Pfrengle 2021, medieval English and Scottish M. leprae genomes",
}

IQTREE = (
    os.environ.get("IQTREE_BIN")
    or shutil.which("iqtree3")
    or shutil.which("iqtree2")
    or shutil.which("iqtree")
    or "iqtree2"
)
BEAST  = os.environ.get("BEAST_BIN") or shutil.which("beast") or "beast"
HYPHY  = os.environ.get("HYPHY_BIN") or shutil.which("hyphy") or "hyphy"

MIN_DEPTH                 = 3
MIN_DEPTH_RELAXED         = 2
MIN_MAPQ                  = 30
MIN_BASEQ                 = 30
MIN_ALLELE_FRAC           = 0.90
MAX_MISSING_SITE          = 0.20
MIN_CALLABLE_FRAC         = 0.50
MIN_CALLABLE_FRAC_RELAXED = 0.03
ADNA_UDG_TRIM             = 2

def die(msg):
    sys.stderr.write(f"FATAL: {msg}\n")
    raise SystemExit(1)

def need(path, what):
    if not os.path.exists(path):
        die(f"{what} not found at {path}")
    return path

def mkdirs():
    for d in DIRS.values():
        os.makedirs(d, exist_ok=True)

def _rel_paths(obj):
    pref = ROOT.rstrip("/") + "/"
    if isinstance(obj, str):
        if obj.startswith(pref):
            return obj[len(pref):]
        for sub in DIRS:
            marker = f"/{sub}/"
            if marker in obj and os.path.isabs(obj):
                return f"{sub}/{obj.split(marker, 1)[1]}"
        return obj
    if isinstance(obj, list):
        return [_rel_paths(v) for v in obj]
    if isinstance(obj, dict):
        return {k: _rel_paths(v) for k, v in obj.items()}
    return obj

def write_json(name, obj):
    mkdirs()
    p = f"{DIRS['results']}/{name}"
    with open(p, "w") as fh:
        json.dump(_rel_paths(obj), fh, indent=2, sort_keys=True)
    return p

def resolve_path(stored, subdir):
    if stored:
        if os.path.exists(stored):
            return stored
        cand = os.path.join(ROOT, stored)
        if os.path.exists(cand):
            return cand
    return f"{DIRS[subdir]}/{os.path.basename(stored)}"

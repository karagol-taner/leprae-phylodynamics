import os, sys, csv, glob, subprocess, urllib.request, concurrent.futures
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

MAX_DOWNLOAD_WORKERS = 4


def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        cfg.die(f"command failed: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def ensure_reference_files():
    os.makedirs(os.path.dirname(cfg.REF), exist_ok=True)
    if not os.path.exists(cfg.REF) or os.path.getsize(cfg.REF) == 0:
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
               f"?db=nuccore&id={cfg.REF_ACCESSION}&rettype=fasta&retmode=text")
        with urllib.request.urlopen(url, timeout=120) as r:
            data = r.read()
        with open(cfg.REF, "wb") as fh:
            fh.write(data)
    seq_len = sum(len(l.strip()) for l in open(cfg.REF) if not l.startswith(">"))
    if seq_len != cfg.REF_LENGTH:
        cfg.die(f"reference {cfg.REF} is {seq_len} bp, expected {cfg.REF_LENGTH}")
    if not os.path.exists(cfg.REF_GB) or os.path.getsize(cfg.REF_GB) < 100000:
        url_gb = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                  f"?db=nuccore&id={cfg.REF_ACCESSION}&rettype=gbwithparts&retmode=text")
        with urllib.request.urlopen(url_gb, timeout=120) as r:
            data_gb = r.read()
        with open(cfg.REF_GB, "wb") as fh:
            fh.write(data_gb)


def find_existing_fastqs(acc, ind):
    search_dirs = [f"{cfg.DIRS['fastq']}/{ind}"] + list(cfg.LEGACY_FASTQ_DIRS)
    for d in search_dirs:
        if not os.path.isdir(d):
            continue
        hits = sorted(
            p for p in glob.glob(f"{d}/{acc}*.fastq.gz") + glob.glob(f"{d}/{acc}*.fq.gz")
            if os.path.basename(p) in (
                f"{acc}.fastq.gz", f"{acc}_1.fastq.gz", f"{acc}_2.fastq.gz",
                f"{acc}.fq.gz", f"{acc}_1.fq.gz", f"{acc}_2.fq.gz",
            ) and os.path.getsize(p) > 0
        )
        if hits:
            return hits, ("v2_fastq" if d.startswith(cfg.DIRS["fastq"]) else "reused_local_cache")
    return [], None


def download_from_ena_ftp(acc, ftp_field, dest_dir):
    if not ftp_field:
        return []
    urls = [u.strip() for u in ftp_field.split(";") if u.strip()]
    if not urls:
        return []
    os.makedirs(dest_dir, exist_ok=True)
    tmp_dir = f"{cfg.SCRATCH}/ena_{acc}"
    subprocess.run(f"rm -rf '{tmp_dir}' && mkdir -p '{tmp_dir}'", shell=True, check=True)
    saved = []
    for u in urls:
        https_url = u if u.startswith("http") else f"https://{u}"
        bn = os.path.basename(u)
        tmp_out = f"{tmp_dir}/{bn}"
        final_out = f"{dest_dir}/{bn}"
        r = subprocess.run(
            f"wget -q --tries=3 --timeout=90 -O '{tmp_out}' '{https_url}'",
            shell=True, capture_output=True, text=True,
        )
        if r.returncode != 0 or not os.path.exists(tmp_out) or os.path.getsize(tmp_out) == 0:
            subprocess.run(f"rm -rf '{tmp_dir}'", shell=True)
            return []
        run(f"mv '{tmp_out}' '{final_out}'")
        saved.append(final_out)
    subprocess.run(f"rm -rf '{tmp_dir}'", shell=True)
    return sorted(saved)


def download_via_sra(acc, dest_dir):
    os.makedirs(dest_dir, exist_ok=True)
    tmp = f"{cfg.SCRATCH}/sra_{acc}"
    run(f"rm -rf '{tmp}' && mkdir -p '{tmp}'")
    run(f"prefetch {acc} -O '{tmp}' --max-size u")
    run(f"fasterq-dump {acc} -O '{tmp}' --split-3 --skip-technical -e 2 -t '{tmp}'")
    produced = sorted(f for f in os.listdir(tmp) if f.startswith(acc) and f.endswith(".fastq"))
    if not produced:
        cfg.die(f"no fastq produced for {acc}")
    saved = []
    for f in produced:
        run(f"gzip -f '{tmp}/{f}'")
        run(f"mv '{tmp}/{f}.gz' '{dest_dir}/'")
        saved.append(f"{dest_dir}/{f}.gz")
    run(f"rm -rf '{tmp}'")
    return sorted(saved)


def fetch_one(idx, total, row):
    acc, ind = row["run_accession"], row["individual"]
    hits, origin = find_existing_fastqs(acc, ind)
    if hits:
        return {"run_accession": acc, "individual": ind, "origin": origin, "fastq_paths": ";".join(hits)}
    dest_dir = f"{cfg.DIRS['fastq']}/{ind}"
    print(f"[{idx}/{total}] downloading {acc} ({ind}) ...", flush=True)
    hits = download_from_ena_ftp(acc, row.get("fastq_ftp", ""), dest_dir)
    origin = "downloaded_ena_https"
    if not hits:
        hits = download_via_sra(acc, dest_dir)
        origin = "downloaded_sra_toolkit"
    print(f"[{idx}/{total}] finished {acc} ({origin})", flush=True)
    return {"run_accession": acc, "individual": ind, "origin": origin, "fastq_paths": ";".join(hits)}


def main():
    cfg.mkdirs()
    os.makedirs(cfg.SCRATCH, exist_ok=True)
    ensure_reference_files()
    tsv = cfg.need(f"{cfg.DIRS['metadata']}/download_list.tsv", "download list from 01_metadata.py")
    rows = list(csv.DictReader(open(tsv), delimiter="\t"))

    manifest = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_DOWNLOAD_WORKERS) as ex:
        futs = [ex.submit(fetch_one, i, len(rows), r) for i, r in enumerate(rows, 1)]
        for fut in futs:
            manifest.append(fut.result())

    if len(manifest) != len(rows):
        cfg.die(f"expected {len(rows)} runs, resolved {len(manifest)}")

    reused_n = sum(1 for m in manifest if m["origin"] in ("v2_fastq", "reused_local_cache"))
    downloaded_n = len(manifest) - reused_n

    manifest_path = f"{cfg.DIRS['metadata']}/fastq_manifest.tsv"
    with open(manifest_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["run_accession", "individual", "origin", "fastq_paths"], delimiter="\t")
        w.writeheader()
        w.writerows(manifest)

    cfg.write_json("02_fetch.json", {
        "runs_total": len(manifest),
        "runs_cached_locally": reused_n,
        "runs_downloaded_new": downloaded_n,
        "manifest_tsv": manifest_path,
    })


if __name__ == "__main__":
    main()

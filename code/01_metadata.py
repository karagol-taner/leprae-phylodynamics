import csv, io, re, time, urllib.request
import os, sys
from importlib import import_module
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
cfg = import_module("00_config")

FIELDS = ("run_accession,sample_accession,sample_alias,library_name,"
          "collection_date,country,scientific_name,library_layout,"
          "instrument_platform,read_count,fastq_ftp")

NEGATIVE_CONTROL_MARKERS = ("water_blank", "negcontrol", "neg_control", "blank", "control_")

EXCLUDE = {
    "water_blank": "extraction negative control",
    "SK12": "non-leprous control skeleton (Mendum 2014)",
    "SK7":  "low-coverage SNP-genotyping screen only, no whole genome",
    "SK18": "low-coverage SNP-genotyping screen only, no whole genome",
    "SK19": "low-coverage SNP-genotyping screen only, no whole genome",
    "SK23": "low-coverage SNP-genotyping screen only, no whole genome",
    "10V":      "low-coverage Sigtuna screening library (<1M reads, un-enriched)",
    "3092V":    "low-coverage Sigtuna screening library (un-enriched)",
    "3093F":    "low-coverage Sigtuna screening library (un-enriched)",
    "3159Hsin": "low-coverage Sigtuna screening library (un-enriched)",
    "32H":      "low-coverage Sigtuna screening library (un-enriched)",
    "3320V":    "low-coverage Sigtuna screening library (un-enriched)",
    "3401H":    "low-coverage Sigtuna screening library (un-enriched)",
    "FI3320":   "low-coverage Sigtuna screening library (un-enriched)",
    "Jorgen_1020": "low-coverage Odense screening library (<0.4M reads, un-enriched)",
    "Michael_99":  "low-coverage screening library (<0.2M reads, un-enriched)",
    "Refshale_2":  "low-coverage Refshale screening library (<0.5M reads, un-enriched)",
    "Refshale_26": "low-coverage Refshale screening library (<0.2M reads, un-enriched)",
    "Refshale_32": "low-coverage Refshale screening library (<0.3M reads, un-enriched)",
    "Refshale_36": "low-coverage Refshale screening library (<0.4M reads, un-enriched)",
    "Body 188": "continental early medieval sample outside UK historical expansion scope",
    "SK11":     "continental early medieval sample outside UK historical expansion scope",
    "T18":      "continental early medieval sample outside UK historical expansion scope",
    "KirkHill_SG":       "un-enriched shotgun screen superseded by UDG-captured KirkHill_lep_udg",
    "KirkHill_lep":      "non-UDG capture library superseded by high-coverage UDG KirkHill_lep_udg",
    "Dryburn-Bridge_SG": "un-enriched shotgun screen (<1x coverage in Pfrengle 2021)",
    "Dryburn-Bridge_lep": "low-coverage non-UDG library (<1x whole-genome threshold in Pfrengle 2021)",
}

EXCLUDE_MODERN_IN_200950 = (
    "S2", "S3", "S5", "S6", "S7", "S9", "S10", "S11", "S12", "S13", "S14", "S15", "S10V3"
)

COHORT = {
    "SK2": "ancient_uk_human",
    "SK8": "ancient_uk_human",
    "SK14": "ancient_uk_human",
    "MMW_H50": "ancient_uk_human",
    "MMW_H80": "ancient_uk_human",
    "MMW_H94": "ancient_uk_human",
    "GC96": "ancient_uk_human",
    "EDI006": "ancient_uk_human",
    "KirkHill": "ancient_uk_human",
    "CHRY023": "ancient_uk_human",
    "CHRY044": "ancient_uk_human",
    "JDS097": "ancient_uk_human",
    "SGW_S3_1": "ancient_uk_squirrel",
    "3077": "medieval_europe_human",
    "Jorgen_625": "medieval_europe_human",
    "Refshale_16": "medieval_europe_human",
}

UDG_TREATED_INDIVIDUALS = {
    "GC96", "EDI006", "KirkHill", "CHRY023", "CHRY044", "JDS097",
}

ANCIENT_COHORTS = {"ancient_uk_human", "ancient_uk_squirrel", "medieval_europe_human"}


def read_required(path, key):
    if not os.path.exists(path):
        cfg.die(f"required input {path} is missing")
    with open(path) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r.get(key) and not r[key].startswith("#")]
    return {r[key]: r for r in rows}


def fetch(project):
    cache = f"{cfg.DIRS['metadata']}/ena_{project}.tsv"
    if os.path.exists(cache):
        text = open(cache).read()
        first = text.splitlines()[0] if text else ""
        if "fastq_ftp" in first and "read_count" in first:
            rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
            if rows:
                return rows
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport"
           f"?accession={project}&result=read_run&fields={FIELDS}&format=tsv")
    text = None
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                text = r.read().decode()
            break
        except Exception as exc:
            last = exc
            time.sleep(5 * (attempt + 1))
    if text is None:
        cfg.die(f"ENA did not return run metadata for {project}: {last}")
    open(cache, "w").write(text)
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    if not rows:
        cfg.die(f"ENA returned no runs for {project}")
    return rows


def classify(row, project, ind_map, passage_map):
    alias = row["sample_alias"]
    if any(m in alias.lower() for m in NEGATIVE_CONTROL_MARKERS):
        return None, alias, "negative control"
    mapped = ind_map.get(alias)
    if mapped and mapped.get("action") == "exclude_screen":
        return None, mapped["individual"], mapped["decision_source"]
    if alias in EXCLUDE:
        return None, alias, EXCLUDE[alias]
    if project == "PRJNA200950" and alias in EXCLUDE_MODERN_IN_200950:
        return None, alias, "modern strain superseded by PRJNA317287 clinical cohort (includes S15 hypermutator)"

    individual = mapped["individual"] if mapped else alias

    if row["scientific_name"] == "Mycobacterium lepromatosis":
        return "outgroup_lepromatosis", individual, None
    if individual in COHORT:
        return COHORT[individual], individual, None
    if project == "PRJNA721828":
        return None, individual, "non-UK continental sample in PRJNA721828 outside UK historical baseline"
    if project == "PRJNA1021938":
        return None, individual, "un-enriched shotgun screening sample in PRJNA1021938 (<1x M. leprae coverage)"
    if project == "PRJNA325727":
        if not alias.startswith("Brw15"):
            return None, individual, "squirrel M. leprae cohort is Brownsea 2015 survey only"
        return "modern_uk_squirrel", individual, None
    if project == "PRJNA317287":
        pinfo = passage_map.get(individual)
        if pinfo is None:
            return "modern_global_human", individual, None
        if pinfo.get("extraction") != "direct":
            return None, individual, f"excluded laboratory-passaged isolate ({pinfo.get('extraction')}; {pinfo.get('source', '')})"
        if pinfo.get("nth_status") == "hypermutator":
            return None, individual, f"excluded nth excision-repair hypermutator ({pinfo.get('nth_mutation')}; Benjak 2018)"
        return "modern_global_human", individual, None
    return None, individual, "not assigned to a declared cohort"


def main():
    cfg.mkdirs()
    here = os.path.dirname(os.path.abspath(__file__))
    ind_map = read_required(f"{here}/inputs/individuals.tsv", "sample_alias")
    dates = read_required(f"{here}/inputs/tipdates.tsv", "individual")
    passage = read_required(f"{here}/inputs/passage.tsv", "individual")

    kept, dropped = [], []
    for project in cfg.PROJECTS:
        for row in fetch(project):
            if not row.get("run_accession"):
                continue
            cohort, individual, reason = classify(row, project, ind_map, passage)
            is_ancient = cohort in ANCIENT_COHORTS
            lib_lower = (row.get("library_name") or "").lower()
            udg = is_ancient and (individual in UDG_TREATED_INDIVIDUALS or "udg" in lib_lower)
            rec = dict(
                row,
                project=project,
                cohort=cohort or "",
                individual=individual,
                is_ancient=str(is_ancient),
                udg_treated=str(udg),
            )
            if cohort is None:
                dropped.append(dict(rec, exclusion_reason=reason or ""))
            else:
                kept.append(dict(rec, exclusion_reason=""))

    extra_path = f"{here}/inputs/extra_samples.tsv"
    if os.path.exists(extra_path):
        with open(extra_path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if not r.get("run_accession") or r["run_accession"].startswith("#"):
                    continue
                kept.append({
                    "run_accession": r["run_accession"],
                    "individual": r["individual"],
                    "sample_accession": r.get("run_accession", ""),
                    "sample_alias": r["individual"],
                    "project": "LOCAL_EXTRA",
                    "cohort": r["cohort"],
                    "is_ancient": r.get("is_ancient", "False"),
                    "udg_treated": r.get("udg_treated", "False"),
                    "library_layout": r.get("library_layout", "PAIRED"),
                    "instrument_platform": "ILLUMINA",
                    "read_count": r.get("read_count", "0"),
                    "scientific_name": r.get("scientific_name", "Mycobacterium leprae"),
                    "collection_date": r.get("date_min", ""),
                    "fastq_ftp": "",
                    "date_min": r["date_min"],
                    "date_max": r["date_max"],
                    "date_source": r.get("date_source", "extra_samples.tsv"),
                })

    if not kept:
        cfg.die("no runs survived cohort assignment")

    resolved, undated = {}, set()
    for r in kept:
        ind = r["individual"]
        if r.get("date_min") and r.get("date_max"):
            resolved[ind] = (r["date_min"], r["date_max"], r.get("date_source", "extra_samples.tsv"))
            continue
        if r["cohort"] == "outgroup_lepromatosis" or ind in resolved:
            continue
        manual = dates.get(ind, {})
        if manual.get("date_min") and manual.get("date_max"):
            resolved[ind] = (manual["date_min"], manual["date_max"], manual.get("source", ""))
            continue
        m = re.match(r"(\d{4})", r.get("collection_date") or "")
        if m and r["is_ancient"] == "False":
            resolved[ind] = (m.group(1), m.group(1), "ENA collection_date")
        else:
            undated.add(ind)

    for r in kept:
        r["date_min"], r["date_max"], r["date_source"] = resolved.get(r["individual"], ("", "", ""))

    cols = [
        "run_accession", "individual", "sample_accession", "sample_alias", "project",
        "cohort", "is_ancient", "udg_treated", "library_layout", "instrument_platform",
        "read_count", "scientific_name", "collection_date", "date_min", "date_max",
        "date_source", "fastq_ftp",
    ]
    out = f"{cfg.DIRS['metadata']}/cohorts.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(kept, key=lambda r: (r["cohort"], r["individual"], r["run_accession"])))

    exc = f"{cfg.DIRS['metadata']}/excluded.tsv"
    with open(exc, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["run_accession", "sample_alias", "project", "exclusion_reason"],
                           delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(dropped, key=lambda r: (r["project"], r["sample_alias"], r["run_accession"])))

    stems = {}
    for r in kept:
        stems.setdefault(re.sub(r"_\d+$", "", r["individual"]), set()).add(r["individual"])
    collisions = {}
    for r in dropped:
        alias = r["sample_alias"]
        if alias in ind_map or alias in EXCLUDE or alias in EXCLUDE_MODERN_IN_200950:
            continue
        s = re.sub(r"_\d+$", "", alias)
        if s in stems and alias not in stems[s]:
            collisions.setdefault(s, set()).add(alias)

    dl = f"{cfg.DIRS['metadata']}/download_list.tsv"
    with open(dl, "w", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["run_accession", "individual", "project", "library_layout", "fastq_ftp", "why"],
            delimiter="\t",
            extrasaction="ignore",
        )
        w.writeheader()
        for r in sorted(kept, key=lambda r: (r["individual"], r["run_accession"])):
            w.writerow(dict(r, why="cohort"))

    unknown_passage = sorted({
        r["individual"] for r in kept
        if r["cohort"] == "modern_global_human"
        and passage.get(r["individual"], {}).get("extraction") != "direct"
    })
    bad_ids = sorted({
        r["individual"] for r in kept
        if "/" in r["individual"] or " " in r["individual"] or "(" in r["individual"] or ")" in r["individual"]
    })

    by_cohort, by_individual = {}, {}
    for r in kept:
        by_cohort.setdefault(r["cohort"], set()).add(r["individual"])
        by_individual.setdefault(r["individual"], []).append(r["run_accession"])

    blockers = []
    if bad_ids:
        blockers.append("unsafe_individual_ids: " + ", ".join(bad_ids))
    if collisions:
        blockers.append("stem_collisions: " + "; ".join(
            f"{k} -> {sorted(v)}" for k, v in sorted(collisions.items())))
    if undated:
        blockers.append(f"undated_tips ({len(undated)}): " + ", ".join(sorted(undated)))
    if unknown_passage:
        blockers.append(f"non_direct_or_unknown_passage ({len(unknown_passage)}): " + ", ".join(unknown_passage[:8]))

    cfg.write_json("01_cohorts.json", {
        "runs_kept": len(kept),
        "runs_excluded": len(dropped),
        "unique_genomes_total": len(by_individual),
        "unique_leprae_genomes": sum(len(v) for k, v in by_cohort.items() if k != "outgroup_lepromatosis"),
        "genomes_per_cohort": {k: len(v) for k, v in sorted(by_cohort.items())},
        "runs_per_project_kept": {
            p: sum(1 for r in kept if r["project"] == p) for p in cfg.PROJECTS
        },
        "runs_per_genome": {k: sorted(v) for k, v in sorted(by_individual.items())},
        "multi_run_genomes": {k: sorted(v) for k, v in sorted(by_individual.items()) if len(v) > 1},
        "cohorts_tsv": out,
        "excluded_tsv": exc,
        "download_list_tsv": dl,
    })
    cfg.write_json("01_validation.json", {"passed": not blockers, "blockers": blockers})
    if blockers:
        cfg.die("01_metadata.py blocked:\n  - " + "\n  - ".join(blockers))


if __name__ == "__main__":
    main()

# Comparative phylogenomics of medieval human and contemporary red squirrel *Mycobacterium leprae* in Britain

## Abstract

Leprosy, caused primarily by *Mycobacterium leprae*, accounts for over 180,000 new human cases annually despite decades of multidrug therapy. Genomic recovery of *M. leprae* from contemporary British red squirrels (*Sciurus vulgaris*) and medieval Winchester remains demonstrated historical interspecies infection. However, how surviving island wildlife strains descend from medieval British lineages and whether sciurid maintenance relaxes purifying selection remained uncertain. We curated 506 archived sequencing runs across 6 BioProjects into 126 unique biological genomes (161 retained runs) mapped across a 3,123,316 bp (95.57%) single-copy callable reference. Our dataset spans 12 British and Scottish historical human genomes (415-1384 cal CE), 1 twelfth-century Winchester squirrel genome (1050-1225 CE), 3 continental medieval human genomes, 9 Brownsea Island squirrel *M. leprae* genomes (2010-2015), 94 directly extracted clinical isolates, and 7 squirrel *Mycobacterium lepromatosis* outgroup genomes. Outgroup-rooted maximum-likelihood phylogenetics groups all 9 Brownsea Island genomes into a monophyletic Branch 3I clade (100/100 SH-aLRT/UFBoot2) immediately sister to medieval Winchester burial MMW_H80. Canonical parsimony-informative SNP matching likewise places medieval Winchester squirrel SGW_S3_1 closest to medieval British Branch 3I burials (1.87% mismatch). Relaxed-clock Bayesian dating outperforms a strict molecular clock (Delta-AICM = 946.29) and dates the Brownsea squirrel clade common ancestor to 1844.79 CE (95% HPD 1595.22-1971.89 CE), indicating an island founder bottleneck separated by an unsampled post-medieval stem from mainland Britain. Posterior squirrel-to-modern-human substitution rate ratios (0.64, 95% HPD 0.37-0.95), intact-coding *dN/dS* (0.46 versus 0.61, *p* = 0.4316), and HyPhy RELAX testing (*K* = 1.21, *p* = 0.0903) show no detectable relaxation of purifying constraint in red squirrels. Decomposing archaeological terminal branches further separates genuine coding conservation from third-codon-position housekeeping cross-mapping in burial extracts, establishing a generalisable framework for wildlife reservoir phylogenomics.

**Keywords:** *Mycobacterium leprae*, Phylogenomics, Zoonotic reservoir, *Sciurus vulgaris*, Ancient DNA, Molecular clock, One Health

## Repository layout

```
Supplementary_Information.pdf   Supplementary Tables S1 to S5 and Supplementary Figures S1 to S3
code/                           Sequential analysis and figure scripts (00_config.py to 12_figures.py)
  colab/                        Google Colab execution notebooks (01_setup_and_download.ipynb to 03_trees_and_dating.ipynb)
  inputs/                       Curated individual map, radiocarbon tip-date bounds, passage screen, and 1:10m coastline polygons
metadata/                       Retained cohort table (161 runs, 126 genomes), ENA download links, and excluded-run audit (345 runs)
mask/                           Single-copy callable genome exclusion BED (437 intervals, 144,887 bp masked)
matrix/                         Filtered variable-site FASTA alignments (116 and 117 taxa) and coordinate index
tree/                           Outgroup-rooted ML phylogenies (123 and 124 taxa) and HyPhy RELAX labelled tree
beast/                          BEAST 2.7.7 XML specifications, MCC dated chronograms, and 20-replicate DRT trace logs
results/                        Structured stage JSON outputs, posterior clade rate cache, and genomic summary metrics
figures/                        Figures 1 to 5 and Supplementary Figures S1 to S3 (PNG and vector SVG)
```

## Dataset summary

| Path | Scope | Description |
|---|---|---|
| `metadata/cohorts.tsv` | 161 runs (126 genomes) | Retained sequencing runs across 6 BioProjects with biological individual, cohort, and tip-date bounds |
| `metadata/download_list.tsv` | 161 runs | Direct ENA FTP FASTQ archive links and library layouts for all retained runs |
| `metadata/excluded.tsv` | 345 runs | Audit log of runs excluded from the 506 retrieved archives (animal-passaged, culture/non-*leprae*, duplicate, or sub-threshold) |
| `mask/excluded.bed` | 437 intervals (144,887 bp) | Masked rRNA/tRNA operons, RLEP/RepLep/LEPREP/LEPRPT repeats, PE/PPE loci, non-unique 35-mers, and low-complexity tracts across the 3,268,203 bp reference (`3,123,316` bp callable, `95.57%`) |
| `matrix/beast_leprae.fasta` | 116 taxa, 2,008 sites | Primary *M. leprae* variable-site alignment (3x depth, >=50% callable breadth, <=20% per-site missingness) |
| `matrix/beast_leprae_sites.tsv` | 2,008 sites | 1-based `NC_002677.1` coordinate and reference allele for each variable column in `beast_leprae.fasta` |
| `matrix/beast_leprae_with_lowcov.fasta` | 117 taxa, 3,332 sites | Sensitivity alignment adding medieval Winchester red squirrel `SGW_S3_1` at relaxed 2x depth |
| `tree/leprae_ml.rooted.nwk` | 123 taxa (233,897 variable sites) | Outgroup-rooted IQ-TREE GTR+F+G4+ASC/+fconst maximum-likelihood phylogeny (1,000 UFBoot and 1,000 SH-aLRT replicates) |
| `beast/leprae_*.xml` | 4 XML models | BEAST 2.7.7 + ORC 1.2.1 XML specifications (`leprae_ucld.xml`, `leprae_strict.xml`, `leprae_ucld_skyline.xml`, `leprae_with_lowcov_ucld.xml`) |
| `beast/leprae_*_mcc.tree` | 4 MCC chronograms | TreeAnnotator median-height maximum-clade-credibility dated trees and 95% HPD node intervals |
| `beast/drt_00.log`..`drt_19.log` | 20 DRT replicates | Clustered tip-date randomisation MCMC trace logs |
| `results/10_posterior_clade_rate_samples.npz` | 16,002 post-burn-in trees | Branch-length-weighted host-clade substitution rate samples and rate ratios from the combined UCLD posterior |
| `results/11_summary_receipts.json` | Consolidated metrics | Complete stage-by-stage phylogenetic, molecular-clock, selection, and `SGW_S3_1` canonical SNP placement metrics |

## Reproducing the analysis

Regenerate all publication figures (`Figures 1 to 5` and `Supplementary Figures S1 to S3`) and genomic summary metrics directly from the shipped alignments, phylogenies, BEAST trace logs, MCC chronograms, and posterior clade-rate samples:

```bash
python code/12_figures.py
```

Run the full raw-read to phylodynamic pipeline end-to-end from public ENA/SRA FASTQ archives (`LEPROSY_V2_ROOT` defaults to the repository root when unset):

```bash
export LEPROSY_V2_ROOT="$(pwd)"
python code/01_metadata.py
python code/02_fetch.py
python code/03_align.py
python code/04_mask.py
python code/05_call.py
python code/06_matrix.py
python code/07_tree.py
python code/08_beast.py
python code/09_clock.py --stage-only
for xml in beast/*.xml; do (cd beast && beast -overwrite "$(basename "$xml")"); done
python code/09_clock.py
python code/10_regime.py
python code/11_summary.py
python code/12_figures.py
```

For cloud execution on Google Colab, run `code/colab/01_setup_and_download.ipynb`, `code/colab/02_align_and_call.ipynb`, and `code/colab/03_trees_and_dating.ipynb` sequentially.

## Software dependencies

| Domain | Packages and tools |
|---|---|
| Python | `numpy`, `scipy`, `biopython`, `matplotlib` |
| Read trimming, mapping, and variant calling | `AdapterRemoval`, `bwa`, `samtools`, `bcftools`, `sra-tools` |
| Maximum-likelihood phylogenetics | `IQ-TREE` (GTR+F+G4 with `+fconst` invariant-site weights) |
| Bayesian tip-dating and clock testing | `BEAST` (`v2.7.7` with `ORC v1.2.1` and `BICEPS`), `BEAGLE` (`v4.0.1`), `TreeAnnotator` |
| Codon selection regime testing | `HyPhy` (`RELAX` hypothesis test) |

## Data availability

- **PRJNA200950**: Medieval Winchester and continental European human *M. leprae* archives (Schuenemann et al., 2013; Mendum et al., 2014).
- **PRJNA325727**: Contemporary British and Irish red squirrel *M. leprae* and *M. lepromatosis* archives (Avanzi et al., 2016).
- **PRJNA317287**: Modern global clinical *M. leprae* isolates (Benjak et al., 2018).
- **PRJNA1021938**: Medieval Winchester human and red squirrel *M. leprae* archives (Urban et al., 2024).
- **PRJNA417381**: Early medieval Great Chesterford UK human *M. leprae* archive `GC96` (Schuenemann et al., 2018).
- **PRJNA721828**: Medieval English and Scottish human *M. leprae* archives (Pfrengle et al., 2021).
- **NCBI RefSeq `NC_002677.1`**: *Mycobacterium leprae* strain TN reference chromosome (3,268,203 bp; fetched automatically by `code/02_fetch.py`, `code/04_mask.py`, and `code/12_figures.py`).
- **Natural Earth `1:10m` land vectors**: Public-domain northwestern European coastline geometry (`code/inputs/nw_europe_coastline_10m.json`).

## Citation

Companion article in preparation. If you use this pipeline or curated dataset, please cite this repository (`https://github.com/karagol-taner/leprae-phylodynamics`); full bibliographic details will be added upon publication.

## Contact

For questions regarding the pipeline or curated datasets, please open an issue on this repository.

## License

Code in this repository is released under the MIT License. Curated datasets and figures are released under Creative Commons Attribution 4.0 International (CC-BY 4.0).

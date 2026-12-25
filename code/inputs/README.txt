tipdates.tsv       individual, date_min, date_max, source. Sourced 95% calibrated 14C or
                   archaeological phase windows for ancient genomes, plus Brownsea necropsy
                   years. Modern clinical tips use ENA collection_date unless overridden here.
passage.tsv        individual, extraction, nth_status, nth_mutation, source. Derived from
                   Benjak 2018 Supplementary Data 1 for all 122 PRJNA317287 runs. Only
                   extraction=direct and nth_status=wt enter modern_global_human.
individuals.tsv    sample_alias, individual, action, decision_source. Maps multi-tissue
                   squirrel extracts, multi-library ancient skeletons, slash-containing aliases,
                   and un-enriched screening extracts (action=exclude_screen).
extra_samples.tsv  Optional drop-in table for local/unpublished FASTQs (e.g. additional
                   red squirrel M. leprae genomes placed in v2/fastq/<individual>/).

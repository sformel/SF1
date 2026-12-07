# SF1: oil × soil microbiome × *Spartina alterniflora* root transcriptome

Analysis code for SF1, a growth-chamber experiment in the Van Bael Lab, Tulane University
(Formel & Van Bael), testing how weathered Deepwater Horizon oil and soil autoclaving
affect the *Spartina alterniflora* root transcriptome, the salt marsh soil microbiome and
plant growth. Full 2 × 2 factorial (live vs. autoclaved soil × oil vs. no oil), 48
mesocosms, 126 days, 2018. The experiment is Chapter 2 of:

> Formel, S. K. (2021). *The influence of salt marsh microbial communities on the
> foundational species, Spartina alterniflora, in an oiled environment* [Doctoral
> dissertation, Tulane University].

**This repository holds code only. The data are archived elsewhere:**

| What | Where |
|---|---|
| Processed data, dissertation chapter, lab notebooks, pilot study, Darwin Core Archive | Zenodo: *DOI to be added at publication* |
| Raw reads (16S, ITS, RNA-seq; 32 BioSamples, 52 SRA runs) | NCBI BioProject [PRJNA745438](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA745438) |
| The other half of the shared ITS MiSeq run, including 5 of the 6 negative controls | NCBI BioProject [PRJNA599388](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA599388) |

The project is complete and is not being developed further.

## Layout

| Path | What |
|---|---|
| `scripts/manuscript_figs/` | The R Markdown analyses behind the chapter's results and figures, with knitted HTML for some |
| `scripts/zenodo/` | Scripts that built the Zenodo record's files from the analysis objects |
| `scripts/seq_processing/`, `scripts/transcriptome/`, `scripts/metagenome/` | Read trimming and QC, Trinity / Salmon on the Tulane Cypress cluster, amplicon processing |
| `scripts/plant/`, `scripts/soil_chem/`, `scripts/Other/` | Earlier and exploratory analyses (plant growth, soil chemistry, block randomization, power analysis) |
| `ncbi_submission/` | NCBI BioSample and SRA sheets, the script that generated them, and the submission record (see its README) |
| `test_for_aldex_issue/` | Figures from an ALDEx2 check referenced by the ALDEx2 analyses |

The scripts use `here()` relative to `SF1.Rproj` and expect a `data/` folder that is not in
this repository. Its contents are in the Zenodo record, though under that record's file
names; `scripts/zenodo/` shows how each archived file was made from the original.

## Known issue

`scripts/manuscript_figs/SF1_microbe_beta_div.Rmd` removes chloroplasts and mitochondria
with `subset_taxa(Family != "Mitochondria" & Order != "Chloroplast")`, which also drops
every ASV with no Order or Family assignment (31% of 16S reads). This was found in 2026,
several years after the dissertation was published; the analysis has not been rerun. See
the Zenodo record's README.

## License

CC BY 4.0, as for the Zenodo record.

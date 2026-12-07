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
| Processed data, dissertation chapter, lab notebooks, pilot study, Darwin Core Archive, and a snapshot of this code | Zenodo: [10.5281/zenodo.24953166](https://doi.org/10.5281/zenodo.24953166) (all versions) |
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

## How each result was produced

| Step | Code | Notes |
|---|---|---|
| RNA-seq trimming and decontamination | `scripts/seq_processing/trimming/SF1_batch_trim.sh`, `scripts/seq_processing/bbduk_bac_contam.sh` | Trimmomatic, then BBDuk (bacterial and human reads) |
| Trinity assembly | `scripts/transcriptome/Trinity/SF1_Trinity_24Mar2019.sh`, `SF1_Trinity_samples_list_24Mar2019.txt` | Trinity 2.8.4 on Cypress; script restored verbatim from the lab notebook |
| Assembly statistics | `scripts/transcriptome/Trinity/SF1_N50.sh`, `SF1_Ex90N50.sh` | |
| Salmon quantification and matrices | `scripts/transcriptome/Trinity/SF1_align_est_abun_salmon.sh`, `SF1_salmon_abund_matrix.sh`, `salmon_Mar24_quant_files.txt` | Trinity's wrapper scripts, Salmon 0.11.4 |
| ALDEx2 differential expression | `scripts/transcriptome/aldex_cypress/` | Three runs × 500 Monte Carlo instances per contrast, on Cypress. No random seed was set, so reruns differ slightly. The script for soil-effect run 1 was not kept; it matches runs 2 and 3 apart from the run number |
| Averaging the runs, oil-responsive lists | `scripts/manuscript_figs/SF1_aldex.Rmd`, `SF1_aldex_autoclave_effect.Rmd`, `scripts/zenodo/export_transcriptome_tables.R` | |
| Functional annotation | `scripts/transcriptome/TOA/{upreg,downreg}/` | TOA pipeline scripts and logs; the logs record the settings (databases, e-values). agriGO and REVIGO were run on the web |
| GO figures | `scripts/manuscript_figs/SF1_GO_analysis.Rmd`, `SF1_annotation.Rmd` | |
| 16S trimming and QC | `scripts/metagenome/16S/seq_processing/` | |
| 16S DADA2 and taxonomy | Lab notebook (Zenodo, `lab_notebooks/SF1_metagenome_notebook.md`, section "DADA2") | Run interactively in R (DADA2 1.12.1); the notebook records every command and parameter. SILVA 132, with species from `silva_species_assignment_v132` |
| ITS cutadapt, DADA2, taxonomy and decontam | `scripts/metagenome/ITS/ITS_seqs_BI.R` | Processed the whole shared MiSeq run (SF1 and PRJNA599388). Its sample sheet, `ITS_seqs_exp_data.xlsx`, is in the Zenodo record under `amplicon_ITS/` |
| Microbial diversity, soil chemistry, plant growth | `scripts/manuscript_figs/*.Rmd` | |
| Zenodo files from the analysis objects | `scripts/zenodo/` | |

Paths in the cluster scripts point to the original Cypress and lab-computer folders.

## Known issue

`scripts/manuscript_figs/SF1_microbe_beta_div.Rmd` removes chloroplasts and mitochondria
with `subset_taxa(Family != "Mitochondria" & Order != "Chloroplast")`, which also drops
every ASV with no Order or Family assignment (31% of 16S reads). This was found in 2026,
several years after the dissertation was published; the analysis has not been rerun. See
the Zenodo record's README.

## License

CC BY 4.0, as for the Zenodo record.

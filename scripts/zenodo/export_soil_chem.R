# Export the soil chemistry used in chapter 2 (SF1_soil_chem.Rmd, SF1_microbe_*_div.Rmd)
# as a tidy CSV for the Zenodo archive. Run from the project root:
#   Rscript scripts/zenodo/export_soil_chem.R
#
# Source: data/soil_chem/SF1_soil_chem_all_data.xls
#   orig_CN_data, orig_pH_elemental_data : LSU AgCenter reports, as received
#   data_cleaned                         : the sheet the analysis reads
# Every value in data_cleaned is checked against the two original report sheets, and
# every treatment label against ncbi_submission/SF1_sample_crosswalk.tsv.

suppressMessages({library(here); library(readxl)})
f <- here("data", "soil_chem", "SF1_soil_chem_all_data.xls")

clean <- as.data.frame(read_excel(f, "data_cleaned"))
cn    <- suppressMessages(as.data.frame(read_excel(f, "orig_CN_data")))
el    <- suppressMessages(as.data.frame(read_excel(f, "orig_pH_elemental_data")))
cn <- cn[!is.na(cn[[4]]), ]; el <- el[!is.na(el[[4]]), ]       # drop the footnote row
cn$sampleID <- sub(" ", "_", cn[[4]]); el$sampleID <- sub(" ", "_", el[[4]])
stopifnot(setequal(clean$sampleID, cn$sampleID), setequal(clean$sampleID, el$sampleID))
cn <- cn[match(clean$sampleID, cn$sampleID), ]; el <- el[match(clean$sampleID, el$sampleID), ]

elem_cols <- c("Calcium, ppm", "Copper, ppm", "Magnesium, ppm", "pH (1:1 Water)",
               "Phosphorus, ppm", "Potassium, ppm", "Sodium, ppm", "Sulfur, ppm", "Zinc, ppm")
for (k in elem_cols) stopifnot(isTRUE(all.equal(clean[[k]], el[[k]])))
stopifnot(isTRUE(all.equal(clean[[14]], cn[["Carbon %"]])),
          isTRUE(all.equal(clean[[15]], cn[["Nitrogen %"]])))
message("data_cleaned matches the LSU report sheets for all ", nrow(clean), " samples")

# Treatment labels vs the NCBI crosswalk (built independently from the block design)
xw <- read.delim(here("ncbi_submission", "SF1_sample_crosswalk.tsv"))
xw <- unique(xw[xw$assay == "ITS", c("biosample_sample_name", "read1", "mesocosm_id",
                                     "experimental_block", "soil_treatment",
                                     "oil_treatment", "experiment_phase", "collection_date")])
bios <- read.delim(here("ncbi_submission", "biosample_accessions.tsv"))

code_to_name <- function(code) {
  code <- sub("^SF1_", "", code)
  ifelse(grepl("^S[0-9]{2}$", code), paste0("SF1_soil_", substr(code, 2, 3)),
         paste0("SF1_soil_t0_", substring(code, 2)))
}
clean$biosample_sample_name <- code_to_name(clean$sampleID)
m <- xw[match(clean$biosample_sample_name, xw$biosample_sample_name), ]
stopifnot(!anyNA(m$biosample_sample_name),
          all(ifelse(clean$soil == "L", "live", "autoclaved") == m$soil_treatment),
          all(ifelse(clean$oil == "Y", "yes", "no") == m$oil_treatment),
          all(ifelse(clean$time == "pre-exp", "baseline", "harvest") == m$experiment_phase))
message("treatment labels agree with the NCBI crosswalk for all ", nrow(clean), " samples")

acc_col <- grep("accession", names(bios), value = TRUE)[1]
name_col <- grep("sample_name", names(bios), value = TRUE)[1]

out <- data.frame(
  biosample_sample_name = clean$biosample_sample_name,
  biosample_accession   = bios[[acc_col]][match(clean$biosample_sample_name, bios[[name_col]])],
  lab_sample_code       = clean$sampleID,
  lsu_lab_id_elemental  = format(el[[1]], scientific = FALSE),
  lsu_lab_id_CN         = format(cn[[1]], scientific = FALSE),
  mesocosm_id           = m$mesocosm_id,
  experimental_block    = m$experimental_block,
  soil_treatment        = m$soil_treatment,
  oil_treatment         = m$oil_treatment,
  experiment_phase      = m$experiment_phase,
  collection_date       = m$collection_date,
  pH_1to1_water         = clean[["pH (1:1 Water)"]],
  total_C_pct           = clean[[14]],
  total_N_pct           = clean[[15]],
  Ca_mehlich3_mg_per_kg = clean[["Calcium, ppm"]],
  Cu_mehlich3_mg_per_kg = clean[["Copper, ppm"]],
  K_mehlich3_mg_per_kg  = clean[["Potassium, ppm"]],
  Mg_mehlich3_mg_per_kg = clean[["Magnesium, ppm"]],
  Na_mehlich3_mg_per_kg = clean[["Sodium, ppm"]],
  P_mehlich3_mg_per_kg  = clean[["Phosphorus, ppm"]],
  S_mehlich3_mg_per_kg  = clean[["Sulfur, ppm"]],
  Zn_mehlich3_mg_per_kg = clean[["Zinc, ppm"]],
  check.names = FALSE)
stopifnot(!anyNA(out$biosample_accession))
out <- out[order(out$experiment_phase != "baseline", out$biosample_sample_name), ]
dir.create(here("zenodo_archive", "tabular", "data"), recursive = TRUE, showWarnings = FALSE)
write.csv(out, here("zenodo_archive", "tabular", "data", "soil_chemistry.csv"),
          row.names = FALSE, na = "")
message("wrote ", nrow(out), " rows")

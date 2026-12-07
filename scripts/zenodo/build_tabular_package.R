# Build the tabular Frictionless Data Package (soil chemistry + plant measurements) for
# the Zenodo archive. Run from the project root, after export_soil_chem.R:
#   Rscript scripts/zenodo/build_tabular_package.R
# Validate:  uvx frictionless validate zenodo_archive/tabular/datapackage.json
#
# Sources
#   data/plant/SF1_GC_data.xlsx              cleaned plant data the chapter's Rmds read;
#                                            its "metadata" sheet is the data dictionary
#   zenodo_archive/tabular/data/soil_chemistry.csv  written by export_soil_chem.R (read for checks)
#   ncbi_submission/SF1_sample_crosswalk.tsv treatments of the sequenced mesocosms
#
# Values are written as recorded. The only changes are formatting: dates as ISO
# YYYY-MM-DD, missing values as empty cells, "." (missing) in leaf_stem_mass made
# empty, and two column names (PlantID -> plantID, an unnamed notes column ->
# notes_2). collected_by is written as full names: morphology's initials expanded and
# one misspelling in germination corrected, both confirmed by the author (2026-12-07). Discrepancies between the data dictionary and the data are stated in the
# field descriptions rather than corrected.

suppressMessages({library(here); library(readxl); library(jsonlite)})
xl  <- here("data", "plant", "SF1_GC_data.xlsx")
dst <- here("zenodo_archive", "tabular")
dir.create(file.path(dst, "data"), recursive = TRUE, showWarnings = FALSE)
rd  <- function(s) as.data.frame(read_excel(xl, s, na = c("", "NA")))
iso <- function(x) format(as.Date(x), "%Y-%m-%d")

germ <- rd("germination");            germ$date <- iso(germ$date)
morph <- rd("morphology");            morph$date <- iso(morph$date)
# Collectors: initials as in the original biomass workbook's full names, confirmed by the author
who <- c(MC = "Maggie Conrad", AM = "Allyson Martin Ewert", SF = "Steve Formel",
         GR = "George Richards")
stopifnot(all(morph$collected_by %in% names(who)),
          all(germ$collected_by %in% c("Steve Formel", "Stever Formel", "Maggie Conrad")))
morph$collected_by <- unname(who[morph$collected_by])
germ$collected_by[germ$collected_by == "Stever Formel"] <- "Steve Formel"
bm   <- rd("biomass")
slm  <- suppressMessages(rd("seedling_length_mass"))
names(slm)[names(slm) == "PlantID"] <- "plantID"
names(slm)[grepl("^\\.\\.\\.", names(slm))] <- "notes_2"
stopifnot(all(is.na(slm$leaf_stem_mass) | slm$leaf_stem_mass == "." |
              !is.na(suppressWarnings(as.numeric(slm$leaf_stem_mass)))))
slm$leaf_stem_mass[slm$leaf_stem_mass %in% "."] <- NA
slm$leaf_stem_mass <- as.numeric(slm$leaf_stem_mass)
surv <- rd("seedling_survival_data")
surv$date_planted <- iso(surv$date_planted); surv$date_harvested <- iso(surv$date_harvested)
cham <- rd("chamber_conditions");     cham$date <- iso(cham$date)

# Mesocosm key table: every sheet must agree on each mesocosm's block and treatments
des <- unique(rbind(germ[c("plantID", "block", "soil", "oil")],
                    morph[c("plantID", "block", "soil", "oil")],
                    surv[c("plantID", "block", "soil", "oil")]))
stopifnot(nrow(des) == 48, !anyDuplicated(des$plantID), setequal(des$plantID, 1:48))
bm_des <- unique(bm[c("plantID", "soil", "oil")])
stopifnot(all(paste(bm_des$plantID, bm_des$soil, bm_des$oil) %in%
              paste(des$plantID, des$soil, des$oil)), all(slm$plantID %in% des$plantID))
des <- des[order(des$plantID), ]
meso <- data.frame(mesocosm_id = des$plantID, block = des$block, soil = des$soil,
                   oil = des$oil,
                   soil_treatment = ifelse(des$soil == "L", "live", "autoclaved"),
                   oil_treatment  = ifelse(des$oil == "Y", "yes", "no"))
xw <- read.delim(here("ncbi_submission", "SF1_sample_crosswalk.tsv"))
xw <- unique(xw[grepl("^[0-9]+$", xw$mesocosm_id),
                c("mesocosm_id", "experimental_block", "soil_treatment", "oil_treatment")])
xw$mesocosm_id <- as.integer(xw$mesocosm_id)
m <- meso[match(xw$mesocosm_id, meso$mesocosm_id), ]
stopifnot(all(m$block == as.integer(xw$experimental_block)),
          all(m$soil_treatment == xw$soil_treatment), all(m$oil_treatment == xw$oil_treatment))
meso$sequenced <- meso$mesocosm_id %in% xw$mesocosm_id
message("mesocosm design agrees across sheets and with the NCBI crosswalk (",
        sum(meso$sequenced), " sequenced)")

chem <- read.csv(file.path(dst, "data", "soil_chemistry.csv"),
                 colClasses = "character")
stopifnot(all(chem$mesocosm_id[chem$mesocosm_id != ""] %in% meso$mesocosm_id))

wr <- function(d, f) write.csv(d, file.path(dst, "data", f), row.names = FALSE, na = "")
wr(meso, "mesocosms.csv"); wr(germ, "germination.csv")
wr(morph, "morphology.csv"); wr(bm, "biomass.csv"); wr(slm, "seedling_length_mass.csv")
wr(surv, "seedling_survival.csv"); wr(cham, "chamber_conditions.csv")

# ---------------------------------------------------------------- datapackage.json
f <- function(name, type, description, unit = NULL, constraints = NULL, format = NULL) {
  x <- list(name = name, type = type, description = description)
  if (!is.null(format)) x$format <- format
  if (!is.null(unit)) x$unit <- unit
  if (!is.null(constraints)) x$constraints <- constraints
  x
}
PID   <- f("plantID", "integer", "Mesocosm number (1-48); see mesocosms.csv.",
           constraints = list(required = TRUE, minimum = 1, maximum = 48))
BLOCK <- f("block", "integer", "Randomized block (1-4).", constraints = list(minimum = 1, maximum = 4))
SOIL  <- f("soil", "string", "Soil treatment: L = live (non-sterile), S = sterilized (autoclaved).",
           constraints = list(enum = c("L", "S")))
OIL   <- f("oil", "string", "Oil treatment: Y = weathered oil added, N = no oil.",
           constraints = list(enum = c("Y", "N")))
DATE  <- f("date", "date", "Date collected.")
BY    <- f("collected_by", "string", "Person who collected the data. One misspelling of Steve Formel in the source was corrected.")
NOTES <- f("notes", "string", "Anything noteworthy, as recorded.")
fk    <- function(field = "plantID") list(list(fields = field,
                                               reference = list(resource = "mesocosms", fields = "mesocosm_id")))
res <- function(name, title, description, fields, pk = NULL, fks = NULL) {
  s <- list(fields = fields, missingValues = list(""))
  if (!is.null(pk)) s$primaryKey <- pk
  if (!is.null(fks)) s$foreignKeys <- fks
  list(name = name, path = paste0("data/", name, ".csv"), profile = "tabular-data-resource",
       title = title, description = description, format = "csv", mediatype = "text/csv",
       encoding = "utf-8", schema = s)
}
chem_unit <- function(col) if (grepl("_pct$", col)) "% dry mass" else if (grepl("mg_per_kg$", col)) "mg/kg" else NULL
chem_fields <- lapply(names(chem), function(k) {
  d <- switch(k,
    biosample_sample_name = "NCBI BioSample sample name (PRJNA745438).",
    biosample_accession   = "NCBI BioSample accession.",
    lab_sample_code       = "Sample code used in the lab and the ITS analysis.",
    lsu_lab_id_elemental  = "LSU AgCenter lab ID, pH and Mehlich-3 report.",
    lsu_lab_id_CN         = "LSU AgCenter lab ID, total C and N report.",
    mesocosm_id           = "Mesocosm number; empty for t=0 soils, which were sampled from each treatment's soil before mesocosm assignment.",
    experimental_block    = "Randomized block; 'not applicable' for t=0 soils.",
    soil_treatment        = "live or autoclaved.",
    oil_treatment         = "yes or no (weathered oil added).",
    experiment_phase      = "baseline = t=0, sampled at assembly after treatments were applied and before planting; harvest = root-zone soil after 126 days.",
    collection_date       = "Date sampled.",
    pH_1to1_water         = "pH, 1:1 soil:water (McLean 1983).",
    total_C_pct           = "Total carbon by dry combustion, including any carbonate C.",
    total_N_pct           = "Total nitrogen by dry combustion.",
    paste0("Mehlich-3 extractable ", sub("_mehlich3_mg_per_kg", "", k),
           " (Mehlich 1984); the lab reported ppm, which it states is mg/kg for soil."))
  type <- if (k %in% c("pH_1to1_water", "total_C_pct", "total_N_pct") || grepl("mehlich3", k)) "number"
          else if (k == "collection_date") "date"
          else if (k == "mesocosm_id") "integer" else "string"
  cons <- switch(k, soil_treatment = list(enum = c("live", "autoclaved")),
                 oil_treatment = list(enum = c("yes", "no")),
                 experiment_phase = list(enum = c("baseline", "harvest")), NULL)
  f(k, type, d, unit = chem_unit(k), constraints = cons)
})

resources <- list(
  res("mesocosms", "Mesocosms",
      "The 48 mesocosms of the 2 x 2 factorial (12 per treatment, 3 per treatment per block), with the codes used in the plant sheets and the words used in the soil and NCBI tables. Derived from the plant data sheets, which agree with each other, and checked against the NCBI sample crosswalk.",
      list(f("mesocosm_id", "integer", "Mesocosm number (= plantID in the plant tables).",
             constraints = list(required = TRUE, unique = TRUE, minimum = 1, maximum = 48)),
           BLOCK, SOIL, OIL,
           f("soil_treatment", "string", "live or autoclaved.", constraints = list(enum = c("live", "autoclaved"))),
           f("oil_treatment", "string", "yes or no.", constraints = list(enum = c("yes", "no"))),
           f("sequenced", "boolean", "TRUE for the 12 mesocosms whose roots (RNA-seq) and harvest soil (16S, ITS) were sequenced.")),
      pk = "mesocosm_id"),
  res("soil_chemistry", "Soil chemistry",
      "pH, total C and N, and Mehlich-3 extractable elements for the 20 sequenced soils (12 harvest, 8 t=0), from LSU AgCenter reports. Every value was checked against the original reports.",
      chem_fields, pk = "biosample_sample_name", fks = fk("mesocosm_id")),
  res("germination", "Germination",
      "Germination and early development of the 12 seeds planted per mesocosm, counted on day 0-28 after planting.",
      list(PID, DATE, BLOCK, SOIL, OIL,
           f("day_number", "integer", "Days since the seeds were planted. The data dictionary gives 1-28 and says day 1 was omitted from analysis; the data include day 0.", unit = "days"),
           f("not_germinated", "integer", "Number of planted seeds that had not germinated (of 12)."),
           f("one_leaf", "integer", "Number of plants with only one leaf."),
           f("two_leaf", "integer", "Number of plants with exactly two leaves."),
           f("three_leaf", "integer", "Number of plants with exactly three leaves."),
           f("four_leaf", "integer", "Number of plants with exactly four leaves."),
           f("five_leaf", "integer", "Number of plants with exactly five leaves."),
           f("dead", "integer", "Number of plants that germinated, then stopped developing and died."),
           BY, NOTES),
      fks = fk()),
  res("morphology", "Stem morphology",
      "Weekly stem measurements (weeks 1-13) of the one plant kept per mesocosm after thinning.",
      list(PID, BLOCK, SOIL, OIL, DATE,
           f("collected_by", "string", "Person who measured. The source records initials (MC, AM, SF, GR), expanded here to full names."),
           f("week", "integer", "Week of the experiment (1-13)."),
           f("stem_number", "integer", "Stem identification number within the plant."),
           f("number_of_stems", "integer", "Number of stems on the plant."),
           f("stem_ht", "number", "Stem height from the soil surface to the auricle of the highest furled leaf, to the nearest 0.5 cm. The data dictionary says NA on the paper sheet was entered as 0; this sheet has no zeros and 66 empty values.", unit = "cm"),
           f("stem_diam", "number", "Stem diameter at the level of the top rim of the pot, with calipers, to the nearest 0.1 mm; empty if the stem did not reach that level.", unit = "mm"),
           f("num_leaves", "integer", "Number of live leaves on the stem, including the unfurled leaf at the tip."),
           NOTES),
      fks = fk()),
  res("biomass", "Biomass at harvest",
      "Dry mass of plant tissue per mesocosm at harvest.",
      list(PID,
           f("Tissue", "string", "Tissue or compartment: AG = above ground inside the pot, IR = roots inside the pot, OT-AG / OT-BG = tissue outside the pot, above / below ground. (The data dictionary lists OT only.)",
             constraints = list(enum = c("AG", "IR", "OT-AG", "OT-BG"))),
           SOIL, OIL,
           f("dry_mass", "number", "Dry mass of the tissue.", unit = "g")),
      fks = fk()),
  res("seedling_length_mass", "Thinned seedlings: length and mass",
      "Seedlings removed when mesocosms were thinned to one plant (about one month after planting), measured from photos in ImageJ.",
      list(PID,
           f("photo", "string", "File name of the photo used to measure the plant (photos not included). A name ending in -0 is a plant that was not harvested."),
           f("leaf_stem_length", "number", "Cumulative length of the plant's stem and leaves, measured in ImageJ.", unit = "cm"),
           f("leaf_stem_mass", "number", "Cumulative mass of the plant's stem and leaves; measured only for harvested plants.", unit = "g"),
           NOTES,
           f("notes_2", "string", "A second, unnamed notes column in the source sheet.")),
      fks = fk()),
  res("seedling_survival", "Seedling survival at thinning",
      "Seedlings germinated and harvested per mesocosm at thinning.",
      list(PID, BLOCK, SOIL, OIL,
           f("date_planted", "date", "Date the seeds were planted."),
           f("date_harvested", "date", "Date the extra seedlings were harvested (thinning)."),
           f("number_harvested", "integer", "Number of plants harvested from the mesocosm."),
           f("number_survived", "integer", "Number of germinated plants.")),
      pk = "plantID", fks = fk()),
  res("chamber_conditions", "Growth-chamber conditions",
      "Spot readings of the Conviron GR48 walk-in growth chamber, May-June 2018.",
      list(DATE,
           f("time", "string", "Time of the reading, as recorded."),
           f("temperature", "number", "Air temperature.", unit = "degrees Celsius"),
           f("humidity", "number", "Relative humidity.", unit = "%"),
           f("light", "number", "Light (photosynthetic photon flux density).", unit = "umol/m2/s")))
)

pkg <- list(
  profile = "tabular-data-package",
  name = "sf1-soil-chemistry-and-plant-measurements",
  title = "SF1 growth-chamber experiment: soil chemistry and Spartina alterniflora plant measurements",
  description = paste(
    "Soil chemistry and plant germination, growth, biomass and chamber-condition data from a",
    "growth-chamber experiment testing weathered Deepwater Horizon oil and soil autoclaving on",
    "Spartina alterniflora (2 x 2 factorial, 48 mesocosms, Tulane University, 2018).",
    "Experimental laboratory data. Methods: Formel (2021), doctoral dissertation, Tulane",
    "University, Chapter 2. Units are given in each field's 'unit' property and description."),
  licenses = list(list(name = "CC-BY-4.0", path = "https://creativecommons.org/licenses/by/4.0/",
                       title = "Creative Commons Attribution 4.0")),
  contributors = list(
    list(title = "Stephen K. Formel", role = "author", path = "https://orcid.org/0000-0001-7418-1244",
         email = "steve@thedatapatch.com",
         organization = "Tulane University, Department of Ecology and Evolutionary Biology"),
    list(title = "Sunshine Van Bael", role = "author", path = "https://orcid.org/0000-0001-7317-3533",
         organization = "Tulane University, Department of Ecology and Evolutionary Biology"),
    list(title = "Allyson Martin Ewert", role = "contributor", path = "https://orcid.org/0000-0003-3365-4310",
         organization = "Tulane University (undergraduate research assistant)"),
    list(title = "Maggie Conrad", role = "contributor",
         organization = "Tulane University (undergraduate research assistant)"),
    list(title = "George Richards", role = "contributor",
         organization = "Tulane University (undergraduate research assistant)")),
  sources = list(list(title = "NCBI BioProject PRJNA745438",
                      path = "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA745438")),
  resources = resources)
writeLines(toJSON(pkg, auto_unbox = TRUE, pretty = TRUE, null = "null"),
           file.path(dst, "datapackage.json"))
message("wrote ", length(resources), " resources to ", dst)

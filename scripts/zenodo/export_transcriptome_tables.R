# Average the three ALDEx2 runs per contrast (as SF1_aldex.Rmd and
# SF1_aldex_autoclave_effect.Rmd do) and write full result tables for the Zenodo archive.
# Run from the project root:  Rscript scripts/zenodo/export_transcriptome_tables.R
#
# Each run used 500 Monte Carlo samples on the salmon isoform counts (Trinity 24 Mar 2019
# assembly); averaging three runs follows the ALDEx2 author's advice (chapter 2 methods).
# Check: transcripts with |effect| > 2 in BOTH oil contrasts must reproduce the up/down
# DEG lists that were annotated with TOA (data/transcriptome/TOA/jointaldex_oil_*).

suppressMessages(library(here))
src <- here("data", "transcriptome", "aldex_runs_on_cypress")
dst <- here("zenodo_archive", "transcriptome", "differential_expression")
dir.create(dst, recursive = TRUE, showWarnings = FALSE)

avg_runs <- function(stem) {
  runs <- lapply(1:3, function(i) readRDS(file.path(src, sprintf(stem, i))))
  stopifnot(all(sapply(runs, function(r) identical(rownames(r), rownames(runs[[1]])))),
            all(sapply(runs, function(r) identical(names(r), names(runs[[1]])))))
  (runs[[1]] + runs[[2]] + runs[[3]]) / 3
}

contrasts <- list(
  oil_effect_in_live_soil       = "SF1_aldex_oil_MC500_run%d.Live.rds",
  oil_effect_in_autoclaved_soil = "SF1_aldex_oil_MC500_run%d.Autoclave.rds",
  soil_effect_without_oil       = "SF1_aldex_soil_MC500_run%d.noOil.rds",
  soil_effect_with_oil          = "SF1_aldex_soil_MC500_run%d.Oil.rds")

res <- list()
for (nm in names(contrasts)) {
  d <- avg_runs(contrasts[[nm]])
  res[[nm]] <- d
  out <- data.frame(transcript_id = rownames(d), d, abs_effect_gt_2 = abs(d$effect) > 2,
                    check.names = FALSE)
  con <- gzfile(file.path(dst, sprintf("SF1_ALDEx2_%s.tsv.gz", nm)), "w")
  write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  message(sprintf("%-31s %8d transcripts, %6d with |effect| > 2", nm, nrow(d),
                  sum(abs(d$effect) > 2)))
}

# Reproduce the joint oil-responsive DEG lists annotated with TOA
live <- res$oil_effect_in_live_soil; auto <- res$oil_effect_in_autoclaved_soil
both <- intersect(rownames(live)[abs(live$effect) > 2], rownames(auto)[abs(auto$effect) > 2])
toa <- here("data", "transcriptome", "TOA")
up   <- readLines(file.path(toa, "jointaldex_oil_upreg_DEG_list.txt"))
down <- readLines(file.path(toa, "jointaldex_oil_downreg_DEG_list.txt"))
up <- up[nzchar(up)]; down <- down[nzchar(down)]
# SF1_aldex.Rmd keeps only transcripts whose sign agrees in both soils
up_calc   <- both[live[both, "effect"] > 0 & auto[both, "effect"] > 0]
down_calc <- both[live[both, "effect"] < 0 & auto[both, "effect"] < 0]
message("|effect| > 2 in both soils: ", length(both), " (", length(up_calc), " up, ",
        length(down_calc), " down, ", length(both) - length(up_calc) - length(down_calc),
        " opposite signs); TOA lists: ", length(up), " up + ", length(down), " down")
stopifnot(setequal(up_calc, up), setequal(down_calc, down))
writeLines(up_calc,   file.path(dst, "SF1_oil_upregulated_both_soils.txt"))
writeLines(down_calc, file.path(dst, "SF1_oil_downregulated_both_soils.txt"))
message("averaged ALDEx2 results reproduce the TOA DEG lists exactly")

# Export the 16S and ITS ASV tables used in the dissertation (chapter 2) as plain
# text for the Zenodo archive. Run from the project root:
#   Rscript scripts/zenodo/export_amplicon_tables.R
#
# Inputs are exactly the objects the manuscript Rmds load:
#   16S: data/metagenome/16S/dada2/16S_soil_{otu,taxa}.rds   (SF1_microbe_*_div.Rmd)
#   ITS: S5_SF1_ITS_seqs_BI/SF1_ITS_ps.rds                     (SF1_microbe_*_div.Rmd)
# ITS sequences are recovered from ITS_SVtab_done.rds: ITS_seqs_BI.R named features
# Seq<i> after their column i in that table, before decontam pruned 10 of them.
#
# Samples are renamed to their NCBI BioSample sample_name (SF1_soil_01, SF1_soil_t0_LN1);
# the original 16S/ITS codes are kept in samples.tsv.

suppressMessages({library(here); library(phyloseq)})
out <- here("zenodo_archive")

bios_name <- function(code) {          # S01 / SF1_S01 / LN1 / SF1_SLN1 -> BioSample name
  code <- sub("^SF1_", "", code)
  ifelse(grepl("^S[0-9]{2}$", code), paste0("SF1_soil_", substr(code, 2, 3)),
         paste0("SF1_soil_t0_", sub("^S(?=[LS][NY][0-9]$)", "", code, perl = TRUE)))
}

write_marker <- function(counts, tax, seqs, ids, analysis_ids, marker, dir) {
  # counts: samples x features; tax: features x 7; seqs: character, same order
  dir.create(file.path(out, dir), showWarnings = FALSE, recursive = TRUE)
  stopifnot(nrow(tax) == ncol(counts), length(seqs) == ncol(counts))
  ct <- t(counts); rownames(ct) <- ids
  colnames(ct) <- bios_name(rownames(counts))
  ct <- ct[, order(colnames(ct))]
  write.table(data.frame(asv_id = ids, ct, check.names = FALSE),
              file.path(out, dir, sprintf("SF1_%s_ASV_counts.tsv", marker)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  tx <- as.data.frame(unclass(tax), stringsAsFactors = FALSE)
  rownames(tx) <- NULL
  tx <- data.frame(asv_id = ids, analysis_id = analysis_ids, tx,
                   total_reads = colSums(counts), sequence = seqs,
                   check.names = FALSE)
  if (marker == "16S")
    tx$chloroplast_or_mitochondria <- (tx$Order %in% "Chloroplast") | (tx$Family %in% "Mitochondria")
  write.table(tx, file.path(out, dir, sprintf("SF1_%s_ASV_taxonomy.tsv", marker)),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  writeLines(paste0(">", ids, "\n", seqs),
             file.path(out, dir, sprintf("SF1_%s_ASV_sequences.fasta", marker)))
  message(marker, ": ", nrow(counts), " samples, ", ncol(counts), " ASVs, ",
          sum(counts), " reads")
}

## 16S -------------------------------------------------------------------
otu <- readRDS(here("data", "metagenome", "16S", "dada2", "16S_soil_otu.rds"))
tax <- readRDS(here("data", "metagenome", "16S", "dada2", "16S_soil_taxa.rds"))
stopifnot(identical(colnames(otu), rownames(tax)), all(colSums(otu) > 0))
n <- ncol(otu)
write_marker(otu, tax, colnames(otu),
             ids = sprintf("16S_ASV_%05d", seq_len(n)),
             analysis_ids = paste0("Seq", seq_len(n)),   # names given in SF1_microbe_*_div.Rmd
             marker = "16S", dir = "amplicon_16S")

## ITS -------------------------------------------------------------------
ps  <- readRDS(here("S5_SF1_ITS_seqs_BI", "SF1_ITS_ps.rds"))
st  <- readRDS(here("S5_SF1_ITS_seqs_BI", "ITS_SVtab_done.rds"))
txa <- readRDS(here("S5_SF1_ITS_seqs_BI", "ITS_TAXtab_done.rds"))
ps  <- prune_taxa(taxa_sums(ps) > 0, ps)               # as in SF1_microbe_*_div.Rmd
idx <- as.integer(sub("^Seq", "", taxa_names(ps)))
seqs <- colnames(st)[idx]

# Verify the Seq<i> -> column i mapping: taxonomy must agree row for row, and every
# SF1 sample's counts must equal some row of the full table on those columns.
tt  <- unclass(tax_table(ps))
ref <- txa[idx, , drop = FALSE]
same <- (tt == ref) | (is.na(tt) & is.na(ref)); same[is.na(same)] <- FALSE
stopifnot(all(same))
cnt <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) cnt <- t(cnt)
sub_st <- st[, idx]
matched <- apply(cnt, 1, function(r) any(apply(sub_st, 1, function(s) all(s == r))))
stopifnot(all(matched))
message("ITS: Seq<i> -> sequence mapping verified for ", length(idx), " ASVs, all ",
        nrow(cnt), " samples")

write_marker(cnt, tax_table(ps), seqs,
             ids = sprintf("ITS_ASV_%05d", idx),
             analysis_ids = taxa_names(ps),
             marker = "ITS", dir = "amplicon_ITS")

#!/usr/bin/env bash
# Build the chapter-2 extract of the dissertation for the Zenodo archive:
# generated cover page + chapter 2 (PDF pp. 59-101) + full reference list (pp. 140-166).
# The signed title/approval page is deliberately left out. Run from the project root.
set -euo pipefail
SRC="The influence of salt marsh microbial communities on the foundational species, Spartina alterniflora, in an oiled environment.pdf"
OUT=zenodo_archive/dissertation/Formel_2021_dissertation_chapter2.pdf
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
mkdir -p "$(dirname "$OUT")"

Rscript - "$TMP/cover.pdf" <<'R'
out <- commandArgs(TRUE)[1]
pdf(out, width = 8.5, height = 11, family = "Times")
par(mar = c(0, 0, 0, 0)); plot.new()
y <- 0.86; line <- function(txt, cex = 1, font = 1, gap = 0.032) {
  text(0.5, y, txt, cex = cex, font = font); y <<- y - gap * cex }
line("Chapter 2 of the doctoral dissertation", 1.1)
y <- y - 0.02
line("The influence of salt marsh microbial communities on the", 1.25, 2)
line("foundational species, Spartina alterniflora, in an oiled environment", 1.25, 2)
y <- y - 0.02
line("Stephen K. Formel", 1.15)
line("Department of Ecology and Evolutionary Biology", 1)
line("School of Science and Engineering, Tulane University, 2021", 1)
line("Advisor: Dr. Sunshine Van Bael", 1)
y <- y - 0.05
line("CHAPTER 2", 1.15, 2)
line("Measuring the effects of oil on the Spartina alterniflora", 1.15, 2)
line("root transcriptome and soil microbiome", 1.15, 2)
y <- y - 0.05
txt <- c(
 "This file reproduces, unchanged, the pages of the dissertation that contain Chapter 2",
 "(dissertation pages 46-88: text, figures and tables) followed by the dissertation's",
 "complete List of References (pages 127-153), which serves all chapters.",
 "Page numbers printed on the pages are those of the full dissertation.",
 "",
 "Data: NCBI BioProject PRJNA745438 (raw reads) and the Zenodo record this file accompanies.")
for (t in txt) line(t, 0.95, gap = 0.028)
dev.off()
R

python3 -I - "$SRC" "$TMP/cover.pdf" "$OUT" <<'PY'
import sys, pypdf
src, cover, out = sys.argv[1:]
r = pypdf.PdfReader(src); w = pypdf.PdfWriter()
w.append(cover)
for p in list(range(58, 101)) + list(range(139, 166)):   # 0-based: pp. 59-101, 140-166
    w.add_page(r.pages[p])
w.add_metadata({"/Title": "Formel (2021) dissertation, Chapter 2: Measuring the effects of oil "
                "on the Spartina alterniflora root transcriptome and soil microbiome",
                "/Author": "Stephen K. Formel"})
w.write(out)
print(out, len(w.pages), "pages")
PY

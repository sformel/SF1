#!/usr/bin/env bash
# Copy (gzipped) the transcriptome files used in chapter 2 into zenodo_archive/.
# Sources are read only; nothing under data/ is modified. Run from the project root.
set -euo pipefail
T=data/transcriptome
A=$T/SF1_Trinity_24Mar2019_output
D=zenodo_archive/transcriptome
mkdir -p "$D/assembly" "$D/expression" "$D/annotation"

gz() { gzip -9 -c "$1" > "$2.tmp" && mv "$2.tmp" "$2"; echo "  $2"; }

# Assembly: Trinity 2.8.4 de novo assembly (1,639,719 isoforms / 1,084,620 genes).
# Full gene_trans_map, not the .cleaned variant, which omits one transcript present in
# Trinity.fasta (TRINITY_DN79378_c0_g1_i9).
gz "$A/Trinity.fasta"                    "$D/assembly/SF1_Trinity_assembly.fasta.gz"
gz "$A/Trinity.fasta.gene_trans_map"     "$D/assembly/SF1_Trinity_assembly.gene_trans_map.gz"
cp "$A/assembly_stats/Ex90N50.stats"     "$D/assembly/SF1_Trinity_ExN50.stats.txt"
cp "$A/assembly_stats/N50.txt"           "$D/assembly/SF1_Trinity_N50.txt"

# Salmon 0.11.4 estimates, aggregated with Trinity's abundance_estimates_to_matrix.pl
S=$A/salmon_output
for m in salmon.isoform.counts.matrix salmon.gene.counts.matrix \
         salmon.isoform.TPM.not_cross_norm salmon.gene.TPM.not_cross_norm \
         salmon.isoform.TMM.EXPR.matrix salmon.gene.TMM.EXPR.matrix; do
  gz "$S/$m" "$D/expression/SF1_$m.tsv.gz"
done

# TOA functional annotation of the joint oil-responsive transcripts, plus agriGO/REVIGO
for dir in upreg:toapipelineaa-210124-141818_SF1_aldex_join_upreg \
           downreg:toapipelineaa-210124-145237_SF1_aldex_join_downreg; do
  k=${dir%%:*}; src=$T/TOA/${dir#*:}; out=$D/annotation/$k
  mkdir -p "$out/agriGO-REVIGO"
  cp "$src/plant-annotation.csv" "$out/SF1_${k}_TOA_plant-annotation.csv"
  cp "$src/stats/go-stats.csv"   "$out/SF1_${k}_TOA_go-stats.csv"
  cp "$T/TOA/SF1_aldex_join_${k}.fasta" "$out/SF1_${k}_transcripts.fasta"
  cp "$src"/agriGO-REVIGO/* "$out/agriGO-REVIGO/"
done
echo done

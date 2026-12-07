#!/bin/bash
#-------------------------------------------------------------------------------
# transcriptome file
TRANSCRIPTOME_FILE=/Users/stephenformel/Documents/SF1_TOA/SF1_aldex_join_downreg.fasta

# pipeline parameters
THREADS=4

# BLAST+ parameters
BLASTPLUS_EVALUE=1E-6
BLASTPLUS_MAX_TARGET_SEQS=20
BLASTPLUS_MAX_HSPS=999999
BLASTPLUS_QCOV_HSP_PERC=0.0
BLASTPLUS_OTHER_PARAMETERS_BLASTP="NONE"

# DIAMOND parameters
DIAMOND_EVALUE=1E-6
DIAMOND_MAX_TARGET_SEQS=20
DIAMOND_MAX_HSPS=999999
DIAMOND_OTHER_PARAMETERS_BLASTP="NONE"

# output directory
OUTPUT_DIR=/Users/stephenformel/TOA-results/pipeline/toapipelineaa-210124-145237
#-------------------------------------------------------------------------------
# environment
TOA_DIR=/Users/stephenformel/Documents/TOA-master/Package
MINICONDA3_DIR=/Users/stephenformel/Miniconda3
MINICONDA3_BIN_DIR=/Users/stephenformel/Miniconda3/bin
MINICONDA3_ENVS_DIR=/Users/stephenformel/Miniconda3/envs
RESULT_DIR=/Users/stephenformel/TOA-results
DB_DIR=/Users/stephenformel/TOA-databases
TOA_DB_DIR=/Users/stephenformel/TOA-databases/TOA
DATA_DIR=/Users/stephenformel/TOA-databases/data
PLAZA_DIR=/Users/stephenformel/TOA-databases/PLAZA
NCBI_DIR=/Users/stephenformel/TOA-databases/NCBI
INTERPRO_DIR=/Users/stephenformel/TOA-databases/InterPro
GO_DIR=/Users/stephenformel/TOA-databases/GO
EC_DIR=/Users/stephenformel/TOA-databases/EC
KEGG_DIR=/Users/stephenformel/TOA-databases/KEGG

# TOA database
TOA_DB=/Users/stephenformel/TOA-databases/TOA/toa.db

# basic data
DATASET_FILE=/Users/stephenformel/TOA-databases/data/datasets.txt
SPECIES_FILE=/Users/stephenformel/TOA-databases/data/species.txt

# other basic data
#EC_IDS_FTP=https://www.enzyme-database.org/downloads/enzyme-data.sql.gz
#EC_IDS_FILE=/Users/stephenformel/TOA-databases/EC/enzyme-data.sql.gz
EC_IDS_FTP=ftp://ftp.expasy.org/databases/enzyme/enzyme.dat
EC_IDS_FILE=/Users/stephenformel/TOA-databases/EC/enzyme.dat
KEGG_IDS_FTP=ftp://ftp.genome.jp/pub/db/kofam/ko_list.gz
KEGG_IDS_FILE=/Users/stephenformel/TOA-databases/KEGG/ko_list.gz

# Gymno PLAZA 1.0
GYMNO_01_CDS_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/Fasta/cds.csv.gz
GYMNO_01_CDS_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-cds.fasta.gz
GYMNO_01_PROTEOME_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/Fasta/proteome.csv.gz
GYMNO_01_PROTEOME_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-proteome.fasta.gz
GYMNO_01_GENEDESC_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/Descriptions
GYMNO_01_GENEDESC_DIR=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-descriptions
GYMNO_01_GENEDESC_FILE_PATTERN="gene_description.*.csv.gz"
GYMNO_01_INTERPRO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/InterPro/interpro.csv.gz
GYMNO_01_INTERPRO_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-interpro.csv.gz
GYMNO_01_GO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/GO/go.csv.gz
GYMNO_01_GO_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-go.csv.gz
GYMNO_01_MAPMAN_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_gymno_01/MapMan/mapman.csv.gz
GYMNO_01_MAPMAN_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-mapman.csv.gz
GYMNO_01_BLASTPLUS_DB_NAME=gymno_01
GYMNO_01_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-blastplus-db
GYMNO_01_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-blastplus-db/gymno_01
GYMNO_01_DIAMOND_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-diamond-db
GYMNO_01_DIAMOND_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/gymno_01-diamond-db/gymno_01
GYMNO_01_BLAST_XML=$OUTPUT_DIR/gymno_01-alignment.xml
GYMNO_01_ANNOTATION_FILE=$OUTPUT_DIR/gymno_01-annotation.csv
GYMNO_01_NON_ANNOTATED_TRANSCRIPT_FILE=$OUTPUT_DIR/gymno_01-nonann-transcripts.fasta
GYMNO_01_NON_ANNOTATED_PEPTIDE_FILE=$OUTPUT_DIR/gymno_01-nonann-peptides.fasta

# Dicots PLAZA 4.0
DICOTS_04_CDS_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/Fasta/cds.all_transcripts.fasta.gz
DICOTS_04_CDS_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-cds.fasta.gz
DICOTS_04_PROTEOME_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/Fasta/proteome.all_transcripts.fasta.gz
DICOTS_04_PROTEOME_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-proteome.fasta.gz
DICOTS_04_GENEDESC_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/Descriptions
DICOTS_04_GENEDESC_DIR=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-descriptions
DICOTS_04_GENEDESC_FILE_PATTERN="gene_description.*.csv.gz"
DICOTS_04_INTERPRO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/InterPro/interpro.csv.gz
DICOTS_04_INTERPRO_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-interpro.csv.gz
DICOTS_04_GO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/GO/go.csv.gz
DICOTS_04_GO_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-go.csv.gz
DICOTS_04_MAPMAN_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_dicots_04/MapMan/mapman.csv.gz
DICOTS_04_MAPMAN_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-mapman.csv.gz
DICOTS_04_BLASTPLUS_DB_NAME=dicots_04
DICOTS_04_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-blastplus-db
DICOTS_04_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-blastplus-db/dicots_04
DICOTS_04_DIAMOND_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-diamond-db
DICOTS_04_DIAMOND_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/dicots_04-diamond-db/dicots_04
DICOTS_04_BLAST_XML=$OUTPUT_DIR/dicots_04-alignment.xml
DICOTS_04_ANNOTATION_FILE=$OUTPUT_DIR/dicots_04-annotation.csv
DICOTS_04_NON_ANNOTATED_TRANSCRIPT_FILE=$OUTPUT_DIR/dicots_04-nonann-transcripts.fasta
DICOTS_04_NON_ANNOTATED_PEPTIDE_FILE=$OUTPUT_DIR/dicots_04-nonann-peptides.fasta

# Monocots PLAZA 4.0
MONOCOTS_04_CDS_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/Fasta/cds.all_transcripts.fasta.gz
MONOCOTS_04_CDS_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-cds.fasta.gz
MONOCOTS_04_PROTEOME_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/Fasta/proteome.all_transcripts.fasta.gz
MONOCOTS_04_PROTEOME_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-proteome.fasta.gz
MONOCOTS_04_GENEDESC_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/Descriptions
MONOCOTS_04_GENEDESC_DIR=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-descriptions
MONOCOTS_04_GENEDESC_FILE_PATTERN="gene_description.*.csv.gz"
MONOCOTS_04_INTERPRO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/InterPro/interpro.csv.gz
MONOCOTS_04_INTERPRO_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-interpro.csv.gz
MONOCOTS_04_GO_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/GO/go.csv.gz
MONOCOTS_04_GO_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-go.csv.gz
MONOCOTS_04_MAPMAN_FTP=ftp://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_04/MapMan/mapman.csv.gz
MONOCOTS_04_MAPMAN_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-mapman.csv.gz
MONOCOTS_04_BLASTPLUS_DB_NAME=monocots_04
MONOCOTS_04_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-blasplus-db
MONOCOTS_04_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-blasplus-db/monocots_04
MONOCOTS_04_DIAMOND_DB_DIR=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-diamond-db
MONOCOTS_04_DIAMOND_DB_FILE=/Users/stephenformel/TOA-databases/PLAZA/monocots_04-diamond-db/monocots_04
MONOCOTS_04_BLAST_XML=$OUTPUT_DIR/monocots_04-alignment.xml
MONOCOTS_04_ANNOTATION_FILE=$OUTPUT_DIR/monocots_04-annotation.csv
MONOCOTS_04_NON_ANNOTATED_TRANSCRIPT_FILE=$OUTPUT_DIR/monocots_04-nonann-transcripts.fasta
MONOCOTS_04_NON_ANNOTATED_PEPTIDE_FILE=$OUTPUT_DIR/monocots_04-nonann-peptides.fasta

# NCBI RefSeq Plant
REFSEQ_PLANT_FTP=ftp://ftp.ncbi.nlm.nih.gov/refseq/release/plant/
REFSEQ_PLANT_LOCAL=/Users/stephenformel/TOA-databases/NCBI/ftp.ncbi.nlm.nih.gov/refseq/release/plant/
REFSEQ_PROTEIN_FILE_PATTERN=".protein.faa.gz"
REFSEQ_PLANT_PROTEOME_FILE=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-proteome.fasta
REFSEQ_PLANT_BLASTPLUS_DB_NAME=refseq_plant
REFSEQ_PLANT_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-blastplus-db
REFSEQ_PLANT_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-blastplus-db/refseq_plant
REFSEQ_PLANT_DIAMOND_DB_DIR=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-diamond-db
REFSEQ_PLANT_DIAMOND_DB_FILE=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-diamond-db/refseq_plant
REFSEQ_PLANT_FILE_LIST=/Users/stephenformel/TOA-databases/NCBI/refseq_plant-file-list.txt
REFSEQ_PLANT_BLAST_XML=$OUTPUT_DIR/refseq_plant-alignment.xml
REFSEQ_PLANT_ANNOTATION_FILE=$OUTPUT_DIR/refseq_plant-annotation.csv
REFSEQ_PLANT_NON_ANNOTATED_TRANSCRIPT_FILE=$OUTPUT_DIR/refseq_plant-nonann-transcripts.fasta
REFSEQ_PLANT_NON_ANNOTATED_PEPTIDE_FILE=$OUTPUT_DIR/refseq_plant-nonann-peptides.fasta

# NCBI Taxonomy
TAXONOMY_TAXDMP_FTP=ftp://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip
TAXONOMY_TAXDMP_FILE=/Users/stephenformel/TOA-databases/NCBI/taxdmp.zip
TAXONOMY_TAXONNODES_FILE=/Users/stephenformel/TOA-databases/NCBI/nodes.dmp
TAXONOMY_TAXONNAMES_FILE=/Users/stephenformel/TOA-databases/NCBI/names.dmp
TAXONOMY_PROTACCESSION_2_TAXID_FTP=ftp://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.gz
TAXONOMY_PROTACCESSION_2_TAXID_FILE=/Users/stephenformel/TOA-databases/NCBI/prot.accession2taxid.gz
VIRIDIPLANTAE_TAXID=33090
VIRIDIPLANTAE_TAXID_LIST_FILE=/Users/stephenformel/TOA-databases/NCBI/taxids_$VIRIDIPLANTAE_TAXID.txt

# NCBI BLAST database
BLAST_DATABASES_FTP=ftp://ftp.ncbi.nlm.nih.gov/blast/db/
BLAST_DATABASES_LOCAL=/Users/stephenformel/TOA-databases/NCBI/ftp.ncbi.nlm.nih.gov/blast/db/

# NCBI BLAST database NT
NT_FILE_PATTERN="nt.*.tar.gz"
NT_FILE_LIST=/Users/stephenformel/TOA-databases/NCBI/nt-file-list.txt
NT_BLASTPLUS_DB_NAME=nt
NT_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/NCBI/nt-blastplus-db
NT_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/NCBI/nt-blastplus-db/nt
NT_BLAST_XML=$OUTPUT_DIR/nt-alignment.xml
NT_VIRIDIPLANTAE_ANNOTATION_FILE=$OUTPUT_DIR/nt-viridiplantae-annotation.csv
NT_CONTAMINATION_ANNOTATION_FILE=$OUTPUT_DIR/nt-contamination-annotation.csv
NT_NON_ANNOTATED_TRANSCRIPT_FILE=$OUTPUT_DIR/nt-nonann-transcripts.fasta

# NCBI Nucleotide GenInfo identifier lists
NUCLEOTIDE_VIRIDIPLANTAE_GI_LIST=/Users/stephenformel/TOA-databases/NCBI/nucleotide_viridiplantae.gi

# NCBI BLAST database NR
NR_PROTEOME_FTP=ftp://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz
NR_PROTEOME_FILE=/Users/stephenformel/TOA-databases/NCBI/nr.gz
NR_FILE_PATTERN="nr.*.tar.gz"
NR_FILE_LIST=/Users/stephenformel/TOA-databases/NCBI/nr-file-list.txt
NR_BLASTPLUS_DB_NAME=nr
NR_BLASTPLUS_DB_DIR=/Users/stephenformel/TOA-databases/NCBI/nr-blastplus-db
NR_BLASTPLUS_DB_FILE=/Users/stephenformel/TOA-databases/NCBI/nr-blastplus-db/nr
NR_DIAMOND_DB_DIR=/Users/stephenformel/TOA-databases/NCBI/nr-diamond-db
NR_DIAMOND_DB_FILE=/Users/stephenformel/TOA-databases/NCBI/nr-diamond-db/nr
NR_BLAST_XML=$OUTPUT_DIR/nr-alignment.xml
NR_VIRIDIPLANTAE_ANNOTATION_FILE=$OUTPUT_DIR/nr-viridiplantae-annotation.csv
NR_CONTAMINATION_ANNOTATION_FILE=$OUTPUT_DIR/nr-contamination-annotation.csv
NR_NON_ANNOTATED_PEPTIDE_FILE=$OUTPUT_DIR/nr-nonann-peptides.fasta

# NCBI Protein GenInfo identifier lists
PROTEIN_VIRIDIPLANTAE_GI_LIST=/Users/stephenformel/TOA-databases/NCBI/protein_viridiplantae.gi

# NCBI Gene
GENE_GENE2GO_FTP=ftp://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
GENE_GENE2GO_FILE=/Users/stephenformel/TOA-databases/NCBI/gene-gene2go.gz
GENE_GENE2REFSEQ_FTP=ftp://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2refseq.gz
GENE_GENE2REFSEQ_FILE=/Users/stephenformel/TOA-databases/NCBI/gene-gene2refseq.gz

# InterPro
INTERPRO_INTERPRO2GO_FTP=ftp://ftp.ebi.ac.uk/pub/databases/interpro/interpro2go
INTERPRO_INTERPRO2GO_FILE=/Users/stephenformel/TOA-databases/InterPro/interpro2go

# Gene Onlogolgy
GO_ONTOLOGY_FTP=http://purl.obolibrary.org/obo/go.obo
GO_ONTOLOGY_FILE=/Users/stephenformel/TOA-databases/GO/go.obo
GO_EC2GO_FTP=http://geneontology.org/external2go/ec2go
#GO_EC2GO_FTP=https://build.berkeleybop.org/view/GO/job/Update%20external2go/lastSuccessfulBuild/artifact/external2go/ec2go
GO_EC2GO_FILE=/Users/stephenformel/TOA-databases/GO/ec2go.txt
GO_KEGG2GO_FTP=http://geneontology.org/external2go/kegg2go
#GO_KEGG2GO_FTP=https://build.berkeleybop.org/view/GO/job/Update%20external2go/lastSuccessfulBuild/artifact/external2go/kegg2go
GO_KEGG2GO_FILE=/Users/stephenformel/TOA-databases/GO/kegg2go.txt
GO_METACYC2GO_FTP=http://geneontology.org/external2go/metacyc2go
#GO_METACYC2GO_FTP=https://build.berkeleybop.org/view/GO/job/Update%20external2go/lastSuccessfulBuild/artifact/external2go/metacyc2go
GO_METACYC2GO_FILE=/Users/stephenformel/TOA-databases/GO/metacyc2go.txt
GO_INTERPRO2GO_FTP=http://geneontology.org/external2go/interpro2go
#GO_INTERPRO2GO_FTP=https://build.berkeleybop.org/view/GO/job/Update%20external2go/lastSuccessfulBuild/artifact/external2go/interpro2go
GO_INTERPRO2GO_FILE=/Users/stephenformel/TOA-databases/GO/interpro2go.txt

# other transcriptome files
REIDENTIFIED_TRANSCRIPTOME_FILE=$OUTPUT_DIR/reidentified-transcriptome.fasta
TOA_TRANSCRIPTOME_RELATIONSHIP_FILE=$OUTPUT_DIR/toa_transcriptome_relationships.csv
PURGED_TRANSCRIPTOME_FILE=$OUTPUT_DIR/purged-transcriptome.fasta

# peptide sequence files
TRANSDECODER_OUTPUT_DIR=$OUTPUT_DIR/transdecoder
ORF_FILE=$TRANSDECODER_OUTPUT_DIR/longest_orfs.pep
PEPTIDE_FILE=$OUTPUT_DIR/`basename "$REIDENTIFIED_TRANSCRIPTOME_FILE"`.transdecoder.pep
REIDENTIFIED_PEPTIDE_FILE=$OUTPUT_DIR/reidentified-peptides.fasta
TOA_TRANSDECODER_RELATIONSHIP_FILE=$OUTPUT_DIR/toa_transdecoder_relationships.csv

# merger files
MERGED_ANNOTATION_FILE=$OUTPUT_DIR/merged-annotation.csv
PLANT_ANNOTATION_FILE=$OUTPUT_DIR/plant-annotation.csv
MERGED_BLAST_XML=$OUTPUT_DIR/merged-alignment.xml

# statistics
STATS_SUBDIR_NAME=stats
STATS_DIR=$OUTPUT_DIR/stats
STATS_BASE_NAME=stats
ANNOTATION_STATS_FILE=$OUTPUT_DIR/stats/stats.csv
#-------------------------------------------------------------------------------
MINICONDA_BIN_DIR=/Users/stephenformel/Miniconda3/bin
TOA_DIR=/Users/stephenformel/Documents/TOA-master/Package
export PATH=$MINICONDA_BIN_DIR:$TOA_DIR:$PATH
SEP="#########################################"
#-------------------------------------------------------------------------------
STATUS_DIR=/Users/stephenformel/TOA-results/pipeline/toapipelineaa-210124-145237/status
SCRIPT_STATUS_OK=/Users/stephenformel/TOA-results/pipeline/toapipelineaa-210124-145237/status/script.ok
SCRIPT_STATUS_WRONG=/Users/stephenformel/TOA-results/pipeline/toapipelineaa-210124-145237/status/script.wrong
mkdir -p $STATUS_DIR
if [ -f $SCRIPT_STATUS_OK ]; then rm $SCRIPT_STATUS_OK; fi
if [ -f $SCRIPT_STATUS_WRONG ]; then rm $SCRIPT_STATUS_WRONG; fi
#-------------------------------------------------------------------------------
mkdir -p $STATS_DIR
#-------------------------------------------------------------------------------
function init
{
    INIT_DATETIME=`date +%s`
    FORMATTED_INIT_DATETIME=`date "+%Y-%m-%d %H:%M:%S"`
    echo "$SEP"
    echo "Script started at $FORMATTED_INIT_DATETIME."
    echo "$SEP"
    echo "TRANSCRIPTOME FILE: $TRANSCRIPTOME_FILE"
    echo "$SEP"
    echo "ALIGNMENT DATASETS: monocots_04,dicots_04,refseq_plant,gymno_01,nr"
    echo "$SEP"
    echo "ALIGNMENT TOOLS (blastp): BLAST+"
    echo "THREADS: $THREADS"
    echo "$SEP"
    echo "BLAST+ EVALUE: $BLASTPLUS_EVALUE"
    echo "BLAST+ MAX_TARGET_SEQS: $BLASTPLUS_MAX_TARGET_SEQS"
    echo "BLAST+ MAX_HSPS: $BLASTPLUS_MAX_HSPS"
    echo "BLAST+ QCOV_HSP_PERC: $BLASTPLUS_QCOV_HSP_PERC"
    echo "BLAST+ BLASTP OTHER PARAMETERS: $BLASTPLUS_OTHER_PARAMETERS_BLASTP"
    echo "$SEP"
    echo "DIAMOND EVALUE: $DIAMOND_EVALUE"
    echo "DIAMOND MAX_TARGET_SEQS: $DIAMOND_MAX_TARGET_SEQS"
    echo "DIAMOND MAX_HSPS: $DIAMOND_MAX_HSPS"
    echo "DIAMOND BLASTP OTHER PARAMETERS: $DIAMOND_OTHER_PARAMETERS_BLASTP"
}
#-------------------------------------------------------------------------------
function reidentify_transcript_sequences
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/reidentify_transcript_sequences.ok
    echo "$SEP"
    echo "RE-INDENTIFY SEQUENCES OF THE TRANSCRIPTOME FILE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Re-identifing sequences ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/reid-fasta-file.py \
                --fasta=$TRANSCRIPTOME_FILE \
                --type=NT \
                --out=$REIDENTIFIED_TRANSCRIPTOME_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error reid-fasta-file.py $RC; fi
        echo "Sequences are re-identified."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function extract_orfs
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/extract_orfs.ok
    echo "$SEP"
    echo "EXTRACT THE LONG OPEN READING FRAMES"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate transdecoder
        echo "Extracting ORFs ..."
        /usr/bin/time \
            TransDecoder.LongOrfs \
                -t $REIDENTIFIED_TRANSCRIPTOME_FILE \
                -m 100 \
                --output_dir $TRANSDECODER_OUTPUT_DIR
        RC=$?
        if [ $RC -ne 0 ]; then manage_error TransDecoder.LongOrfs $RC; fi
        echo "ORFs are extracted."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function predict_coding_regions
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/predict_coding_regions.ok
    echo "$SEP"
    echo "PREDICT THE LIKELY CODING REGIONS"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate transdecoder
        echo "Predicting codign regions ..."
        /usr/bin/time \
            TransDecoder.Predict \
                -t $REIDENTIFIED_TRANSCRIPTOME_FILE \
                --output_dir $TRANSDECODER_OUTPUT_DIR
        RC=$?
        if [ $RC -ne 0 ]; then manage_error TransDecoder.Predict $RC; fi
        echo "Coding regions are predicted."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function reidentify_peptide_sequences
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/reidentify_peptide_sequences.ok
    echo "$SEP"
    echo "RE-INDENTIFY SEQUENCES OF THE PEPTIDE FILE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Re-identifing sequences ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/reid-fasta-file.py \
                --fasta=$PEPTIDE_FILE \
                --type=AA \
                --out=$REIDENTIFIED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error reid-fasta-file.py $RC; fi
        echo "Sequences are re-identified."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function align_peptides_monocots_04_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/align_peptides_monocots_04_proteome.ok
    echo "$SEP"
    echo "ALIGNMENT OF PEPTIDES TO MONOCOTS_04 PROTEOME"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate blast
        echo "Aligning peptides ..."
        export BLASTDB=$MONOCOTS_04_BLASTPLUS_DB_DIR
        /usr/bin/time \
            blastp \
                -num_threads $THREADS \
                -db $MONOCOTS_04_BLASTPLUS_DB_NAME \
                -query $REIDENTIFIED_PEPTIDE_FILE \
                -evalue $BLASTPLUS_EVALUE \
                -max_target_seqs $BLASTPLUS_MAX_TARGET_SEQS \
                -max_hsps $BLASTPLUS_MAX_HSPS \
                -qcov_hsp_perc $BLASTPLUS_QCOV_HSP_PERC \
                -outfmt 5 \
                -out $MONOCOTS_04_BLAST_XML
        RC=$?
        if [ $RC -ne 0 ]; then manage_error blastp $RC; fi
        echo "Alignment is done."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function load_alignment_monocots_04_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/load_alignment_monocots_04_proteome.ok
    echo "$SEP"
    echo "LOAD OF PEPTIDE ALIGNMENT TO MONOCOTS_04 PROTEOME INTO TOA DATABASE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Loading alignmnet data ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/load-blast-data.py \
                --db=$TOA_DB \
                --dataset=monocots_04 \
                --format=5 \
                --blast=$MONOCOTS_04_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error load-blast-data.py $RC; fi
        echo "Data are loaded."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function annotate_peptides_monocots_04
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/annotate_peptides_monocots_04.ok
    echo "$SEP"
    echo "ANNOTATION OF PEPTIDES WITH MONOCOTS_04"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Annotating peptides ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/annotate-sequences.py \
                --db=$TOA_DB \
                --dataset=monocots_04 \
                --aligner=BLAST+ \
                --seqs=$REIDENTIFIED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --annotation=$MONOCOTS_04_ANNOTATION_FILE \
                --annotation2=NONE \
                --nonann=$MONOCOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error annotate-sequences.py $RC; fi
        echo "Annotation is done."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function align_peptides_dicots_04_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/align_peptides_dicots_04_proteome.ok
    echo "$SEP"
    echo "ALIGNMENT OF PEPTIDES TO DICOTS_04 PROTEOME"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate blast
        echo "Aligning peptides ..."
        export BLASTDB=$DICOTS_04_BLASTPLUS_DB_DIR
        /usr/bin/time \
            blastp \
                -num_threads $THREADS \
                -db $DICOTS_04_BLASTPLUS_DB_NAME \
                -query $MONOCOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                -evalue $BLASTPLUS_EVALUE \
                -max_target_seqs $BLASTPLUS_MAX_TARGET_SEQS \
                -max_hsps $BLASTPLUS_MAX_HSPS \
                -qcov_hsp_perc $BLASTPLUS_QCOV_HSP_PERC \
                -outfmt 5 \
                -out $DICOTS_04_BLAST_XML
        RC=$?
        if [ $RC -ne 0 ]; then manage_error blastp $RC; fi
        echo "Alignment is done."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function load_alignment_dicots_04_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/load_alignment_dicots_04_proteome.ok
    echo "$SEP"
    echo "LOAD OF PEPTIDE ALIGNMENT TO DICOTS_04 PROTEOME INTO TOA DATABASE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Loading alignmnet data ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/load-blast-data.py \
                --db=$TOA_DB \
                --dataset=dicots_04 \
                --format=5 \
                --blast=$DICOTS_04_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error load-blast-data.py $RC; fi
        echo "Data are loaded."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function annotate_peptides_dicots_04
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/annotate_peptides_dicots_04.ok
    echo "$SEP"
    echo "ANNOTATION OF PEPTIDES WITH DICOTS_04"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Annotating peptides ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/annotate-sequences.py \
                --db=$TOA_DB \
                --dataset=dicots_04 \
                --aligner=BLAST+ \
                --seqs=$MONOCOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --annotation=$DICOTS_04_ANNOTATION_FILE \
                --annotation2=NONE \
                --nonann=$DICOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error annotate-sequences.py $RC; fi
        echo "Annotation is done."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function align_peptides_refseq_plant_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/align_peptides_refseq_plant_proteome.ok
    echo "$SEP"
    echo "ALIGNMENT OF PEPTIDES TO REFSEQ_PLANT PROTEOME"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate blast
        echo "Aligning peptides ..."
        export BLASTDB=$REFSEQ_PLANT_BLASTPLUS_DB_DIR
        /usr/bin/time \
            blastp \
                -num_threads $THREADS \
                -db $REFSEQ_PLANT_BLASTPLUS_DB_NAME \
                -query $DICOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                -evalue $BLASTPLUS_EVALUE \
                -max_target_seqs $BLASTPLUS_MAX_TARGET_SEQS \
                -max_hsps $BLASTPLUS_MAX_HSPS \
                -qcov_hsp_perc $BLASTPLUS_QCOV_HSP_PERC \
                -outfmt 5 \
                -out $REFSEQ_PLANT_BLAST_XML
        RC=$?
        if [ $RC -ne 0 ]; then manage_error blastp $RC; fi
        echo "Alignment is done."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function load_alignment_refseq_plant_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/load_alignment_refseq_plant_proteome.ok
    echo "$SEP"
    echo "LOAD OF PEPTIDE ALIGNMENT TO REFSEQ_PLANT PROTEOME INTO TOA DATABASE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Loading alignmnet data ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/load-blast-data.py \
                --db=$TOA_DB \
                --dataset=refseq_plant \
                --format=5 \
                --blast=$REFSEQ_PLANT_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error load-blast-data.py $RC; fi
        echo "Data are loaded."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function annotate_peptides_refseq_plant
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/annotate_peptides_refseq_plant.ok
    echo "$SEP"
    echo "ANNOTATION OF PEPTIDES WITH REFSEQ_PLANT"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Annotating peptides ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/annotate-sequences.py \
                --db=$TOA_DB \
                --dataset=refseq_plant \
                --aligner=BLAST+ \
                --seqs=$DICOTS_04_NON_ANNOTATED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --annotation=$REFSEQ_PLANT_ANNOTATION_FILE \
                --annotation2=NONE \
                --nonann=$REFSEQ_PLANT_NON_ANNOTATED_PEPTIDE_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error annotate-sequences.py $RC; fi
        echo "Annotation is done."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function align_peptides_gymno_01_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/align_peptides_gymno_01_proteome.ok
    echo "$SEP"
    echo "ALIGNMENT OF PEPTIDES TO GYMNO_01 PROTEOME"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate blast
        echo "Aligning peptides ..."
        export BLASTDB=$GYMNO_01_BLASTPLUS_DB_DIR
        /usr/bin/time \
            blastp \
                -num_threads $THREADS \
                -db $GYMNO_01_BLASTPLUS_DB_NAME \
                -query $REFSEQ_PLANT_NON_ANNOTATED_PEPTIDE_FILE \
                -evalue $BLASTPLUS_EVALUE \
                -max_target_seqs $BLASTPLUS_MAX_TARGET_SEQS \
                -max_hsps $BLASTPLUS_MAX_HSPS \
                -qcov_hsp_perc $BLASTPLUS_QCOV_HSP_PERC \
                -outfmt 5 \
                -out $GYMNO_01_BLAST_XML
        RC=$?
        if [ $RC -ne 0 ]; then manage_error blastp $RC; fi
        echo "Alignment is done."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function load_alignment_gymno_01_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/load_alignment_gymno_01_proteome.ok
    echo "$SEP"
    echo "LOAD OF PEPTIDE ALIGNMENT TO GYMNO_01 PROTEOME INTO TOA DATABASE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Loading alignmnet data ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/load-blast-data.py \
                --db=$TOA_DB \
                --dataset=gymno_01 \
                --format=5 \
                --blast=$GYMNO_01_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error load-blast-data.py $RC; fi
        echo "Data are loaded."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function annotate_peptides_gymno_01
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/annotate_peptides_gymno_01.ok
    echo "$SEP"
    echo "ANNOTATION OF PEPTIDES WITH GYMNO_01"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Annotating peptides ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/annotate-sequences.py \
                --db=$TOA_DB \
                --dataset=gymno_01 \
                --aligner=BLAST+ \
                --seqs=$REFSEQ_PLANT_NON_ANNOTATED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --annotation=$GYMNO_01_ANNOTATION_FILE \
                --annotation2=NONE \
                --nonann=$GYMNO_01_NON_ANNOTATED_PEPTIDE_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error annotate-sequences.py $RC; fi
        echo "Annotation is done."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function align_peptides_nr_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/align_peptides_nr_proteome.ok
    echo "$SEP"
    echo "ALIGNMENT OF PEPTIDES TO NR PROTEOME"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        source activate blast
        echo "Aligning peptides ..."
        export BLASTDB=$NR_BLASTPLUS_DB_DIR
        /usr/bin/time \
            blastp \
                -num_threads $THREADS \
                -db $NR_BLASTPLUS_DB_NAME \
                -query $GYMNO_01_NON_ANNOTATED_PEPTIDE_FILE \
                -evalue $BLASTPLUS_EVALUE \
                -max_target_seqs $BLASTPLUS_MAX_TARGET_SEQS \
                -max_hsps $BLASTPLUS_MAX_HSPS \
                -qcov_hsp_perc $BLASTPLUS_QCOV_HSP_PERC \
                -outfmt 5 \
                -out $NR_BLAST_XML
        RC=$?
        if [ $RC -ne 0 ]; then manage_error blastp $RC; fi
        echo "Alignment is done."
        conda deactivate
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function load_alignment_nr_proteome
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/load_alignment_nr_proteome.ok
    echo "$SEP"
    echo "LOAD OF PEPTIDE ALIGNMENT TO NR PROTEOME INTO TOA DATABASE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Loading alignmnet data ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/load-blast-data.py \
                --db=$TOA_DB \
                --dataset=nr \
                --format=5 \
                --blast=$NR_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error load-blast-data.py $RC; fi
        echo "Data are loaded."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function annotate_peptides_nr
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/annotate_peptides_nr.ok
    echo "$SEP"
    echo "ANNOTATION OF PEPTIDES WITH NR"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Annotating peptides ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/annotate-sequences.py \
                --db=$TOA_DB \
                --dataset=nr \
                --aligner=BLAST+ \
                --seqs=$GYMNO_01_NON_ANNOTATED_PEPTIDE_FILE \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --annotation=$NR_VIRIDIPLANTAE_ANNOTATION_FILE \
                --annotation2=$NR_CONTAMINATION_ANNOTATION_FILE \
                --nonann=$NR_NON_ANNOTATED_PEPTIDE_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error annotate-sequences.py $RC; fi
        echo "Annotation is done."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function merge_alignment_files
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/merge_alignment_files.ok
    echo "$SEP"
    echo "MERGER OF ALIGNMENT FILES"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Merging alignment files ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/merge-xml-files.py \
                --list=$MONOCOTS_04_BLAST_XML,$DICOTS_04_BLAST_XML,$REFSEQ_PLANT_BLAST_XML,$GYMNO_01_BLAST_XML,$NR_BLAST_XML \
                --relationships=$TOA_TRANSCRIPTOME_RELATIONSHIP_FILE \
                --relationships2=$TOA_TRANSDECODER_RELATIONSHIP_FILE \
                --mfile=$MERGED_BLAST_XML \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error merge-xml-files.py $RC; fi
        echo "Files are merged."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function merge_annotation_files
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/merge_annotation_files.ok
    echo "$SEP"
    echo "MERGER OF PLANT ANNOTATION FILES"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        MONOCOTS_04_ANNOTATION_FILE_TMP=$MONOCOTS_04_ANNOTATION_FILE".tmp"
        MONOCOTS_04_ANNOTATION_FILE_SORTED=$MONOCOTS_04_ANNOTATION_FILE".sorted"
        DICOTS_04_ANNOTATION_FILE_TMP=$DICOTS_04_ANNOTATION_FILE".tmp"
        DICOTS_04_ANNOTATION_FILE_SORTED=$DICOTS_04_ANNOTATION_FILE".sorted"
        REFSEQ_PLANT_ANNOTATION_FILE_TMP=$REFSEQ_PLANT_ANNOTATION_FILE".tmp"
        REFSEQ_PLANT_ANNOTATION_FILE_SORTED=$REFSEQ_PLANT_ANNOTATION_FILE".sorted"
        GYMNO_01_ANNOTATION_FILE_TMP=$GYMNO_01_ANNOTATION_FILE".tmp"
        GYMNO_01_ANNOTATION_FILE_SORTED=$GYMNO_01_ANNOTATION_FILE".sorted"
        NR_VIRIDIPLANTAE_ANNOTATION_FILE_TMP=$NR_VIRIDIPLANTAE_ANNOTATION_FILE".tmp"
        NR_VIRIDIPLANTAE_ANNOTATION_FILE_SORTED=$NR_VIRIDIPLANTAE_ANNOTATION_FILE".sorted"
        MERGED_ANNOTATION_FILE_TMP1=$MERGED_ANNOTATION_FILE".tmp1"
        MERGED_ANNOTATION_FILE_TMP2=$MERGED_ANNOTATION_FILE".tmp2"
        MERGED_ANNOTATION_FILE_TMP3=$MERGED_ANNOTATION_FILE".tmp3"
        echo "Deleting the header record of `basename $MONOCOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            tail -n +2 $MONOCOTS_04_ANNOTATION_FILE > $MONOCOTS_04_ANNOTATION_FILE_TMP
        RC=$?
        if [ $RC -ne 0 ]; then manage_error tail $RC; fi
        echo "Record is deleted."
        echo "Sorting data records of `basename $MONOCOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            sort --field-separator=";" --key=2,5 < $MONOCOTS_04_ANNOTATION_FILE_TMP > $MONOCOTS_04_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error sort $RC; fi
        echo "Records are sorted."
        echo "Deleting the header record of `basename $DICOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            tail -n +2 $DICOTS_04_ANNOTATION_FILE > $DICOTS_04_ANNOTATION_FILE_TMP
        RC=$?
        echo "Record is deleted."
        if [ $RC -ne 0 ]; then manage_error tail $RC; fi
        echo "Sorting data records of `basename $DICOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            sort --field-separator=";" --key=2,5 < $DICOTS_04_ANNOTATION_FILE_TMP > $DICOTS_04_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error sort $RC; fi
        echo "Records are sorted."
        echo "Merging `basename $MONOCOTS_04_ANNOTATION_FILE` and `basename $DICOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/merge-annotation-files.py \
                --file1=$MONOCOTS_04_ANNOTATION_FILE_SORTED \
                --type1=PLAZA \
                --file2=$DICOTS_04_ANNOTATION_FILE_SORTED \
                --type2=PLAZA \
                --operation=1AND2 \
                --mfile=$MERGED_ANNOTATION_FILE_TMP1 \
                --header=N \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error merge-annotation-files.py $RC; fi
        echo "Files are merged."
        echo "Deleting temporal files of `basename $MONOCOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            rm $MONOCOTS_04_ANNOTATION_FILE_TMP $MONOCOTS_04_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        echo "Deleting temporal files of `basename $DICOTS_04_ANNOTATION_FILE` ..."
        /usr/bin/time \
            rm $DICOTS_04_ANNOTATION_FILE_TMP $DICOTS_04_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        echo "Deleting the header record of `basename $REFSEQ_PLANT_ANNOTATION_FILE` ..."
        /usr/bin/time \
            tail -n +2 $REFSEQ_PLANT_ANNOTATION_FILE > $REFSEQ_PLANT_ANNOTATION_FILE_TMP
        RC=$?
        echo "Record is deleted."
        if [ $RC -ne 0 ]; then manage_error tail $RC; fi
        echo "Sorting data records of `basename $REFSEQ_PLANT_ANNOTATION_FILE` ..."
        /usr/bin/time \
            sort --field-separator=";" --key=2,5 < $REFSEQ_PLANT_ANNOTATION_FILE_TMP > $REFSEQ_PLANT_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error sort $RC; fi
        echo "Records are sorted."
        echo "Adding annotation of `basename $REFSEQ_PLANT_ANNOTATION_FILE` to the merged annotation file ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/merge-annotation-files.py \
                --file1=$MERGED_ANNOTATION_FILE_TMP1 \
                --type1=MERGER \
                --file2=$REFSEQ_PLANT_ANNOTATION_FILE_SORTED \
                --type2=REFSEQ \
                --operation=1AND2 \
                --mfile=$MERGED_ANNOTATION_FILE_TMP2 \
                --header=N \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error merge-annotation-files.py $RC; fi
        echo "Files are merged."
        echo "Deleting temporal files of `basename $REFSEQ_PLANT_ANNOTATION_FILE` ..."
        /usr/bin/time \
            rm $REFSEQ_PLANT_ANNOTATION_FILE_TMP $REFSEQ_PLANT_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        echo "Deleting the header record of `basename $GYMNO_01_ANNOTATION_FILE` ..."
        /usr/bin/time \
            tail -n +2 $GYMNO_01_ANNOTATION_FILE > $GYMNO_01_ANNOTATION_FILE_TMP
        RC=$?
        echo "Record is deleted."
        if [ $RC -ne 0 ]; then manage_error tail $RC; fi
        echo "Sorting data records of `basename $GYMNO_01_ANNOTATION_FILE` ..."
        /usr/bin/time \
            sort --field-separator=";" --key=2,5 < $GYMNO_01_ANNOTATION_FILE_TMP > $GYMNO_01_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error sort $RC; fi
        echo "Records are sorted."
        echo "Adding annotation of `basename $GYMNO_01_ANNOTATION_FILE` to the merged annotation file ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/merge-annotation-files.py \
                --file1=$MERGED_ANNOTATION_FILE_TMP2 \
                --type1=MERGER \
                --file2=$GYMNO_01_ANNOTATION_FILE_SORTED \
                --type2=PLAZA \
                --operation=1AND2 \
                --mfile=$MERGED_ANNOTATION_FILE_TMP3 \
                --header=N \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error merge-annotation-files.py $RC; fi
        echo "Files are merged."
        echo "Deleting temporal files of `basename $GYMNO_01_ANNOTATION_FILE` ..."
        /usr/bin/time \
            rm $GYMNO_01_ANNOTATION_FILE_TMP $GYMNO_01_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        echo "Deleting the header record of `basename $NR_VIRIDIPLANTAE_ANNOTATION_FILE` ..."
        /usr/bin/time \
            tail -n +2 $NR_VIRIDIPLANTAE_ANNOTATION_FILE > $NR_VIRIDIPLANTAE_ANNOTATION_FILE_TMP
        RC=$?
        echo "Record is deleted."
        if [ $RC -ne 0 ]; then manage_error tail $RC; fi
        echo "Sorting data records of `basename $NR_VIRIDIPLANTAE_ANNOTATION_FILE` ..."
        /usr/bin/time \
            sort --field-separator=";" --key=2,5 < $NR_VIRIDIPLANTAE_ANNOTATION_FILE_TMP > $NR_VIRIDIPLANTAE_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error sort $RC; fi
        echo "Records are sorted."
        echo "Adding annotation of `basename $NR_VIRIDIPLANTAE_ANNOTATION_FILE` to the merged annotation file ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/merge-annotation-files.py \
                --file1=$MERGED_ANNOTATION_FILE_TMP3 \
                --type1=MERGER \
                --file2=$NR_VIRIDIPLANTAE_ANNOTATION_FILE_SORTED \
                --type2=NR \
                --operation=1AND2 \
                --mfile=$PLANT_ANNOTATION_FILE \
                --header=Y \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error merge-annotation-files.py $RC; fi
        echo "Files are merged."
        echo "Deleting temporal files of `basename $NR_VIRIDIPLANTAE_ANNOTATION_FILE` ..."
        /usr/bin/time \
            rm $NR_VIRIDIPLANTAE_ANNOTATION_FILE_TMP $NR_VIRIDIPLANTAE_ANNOTATION_FILE_SORTED
        RC=$?
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        echo "Deleting temporal annotation files ..."
        /usr/bin/time \
            rm $MERGED_ANNOTATION_FILE_TMP1 $MERGED_ANNOTATION_FILE_TMP2 $MERGED_ANNOTATION_FILE_TMP3
        if [ $RC -ne 0 ]; then manage_error rm $RC; fi
        echo "Files are deleted."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function split_merged_plant_annotation_file
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/split_merged_plant_annotation_file.ok
    echo "$SEP"
    echo "SPLIT OF MERGED PLANT ANNOTATION FILE"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Splitting merged file `basename $PLANT_ANNOTATION_FILE` ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/split-annotation-file.py \
                --annotation=$PLANT_ANNOTATION_FILE \
                --type=MERGER \
                --header=Y \
                --rnum=250000 \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error split-annotation-file.py $RC; fi
        echo "File is splitted."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function calculate_annotation_stats
{
    cd $OUTPUT_DIR
    STEP_STATUS=$STATUS_DIR/calculate_annotation_stats.ok
    echo "$SEP"
    echo "CALCULATE ANNOTATION STATISTICS"
    if [ -f $STEP_STATUS ]; then
        echo "This step was previously run."
    else
        echo "Calculating stats ..."
        /usr/bin/time \
            $MINICONDA_BIN_DIR/python3 $TOA_DIR/calculate-annotation-stats.py \
                --db=$TOA_DB \
                --transcriptome=$TRANSCRIPTOME_FILE \
                --peptides=$PEPTIDE_FILE \
                --dslist=monocots_04,dicots_04,refseq_plant,gymno_01,nr \
                --nonannlist=$MONOCOTS_04_NON_ANNOTATED_PEPTIDE_FILE,$DICOTS_04_NON_ANNOTATED_PEPTIDE_FILE,$REFSEQ_PLANT_NON_ANNOTATED_PEPTIDE_FILE,$GYMNO_01_NON_ANNOTATED_PEPTIDE_FILE,$NR_NON_ANNOTATED_PEPTIDE_FILE \
                --annotation=$PLANT_ANNOTATION_FILE \
                --type=MERGER \
                --stats=$ANNOTATION_STATS_FILE \
                --verbose=N \
                --trace=N
        RC=$?
        if [ $RC -ne 0 ]; then manage_error calculate-annotation-stats.py $RC; fi
        echo "Stats are calculated."
        touch $STEP_STATUS
    fi
}
#-------------------------------------------------------------------------------
function end
{
    END_DATETIME=`date --utc +%s`
    FORMATTED_END_DATETIME=`date "+%Y-%m-%d %H:%M:%S"`
    calculate_duration
    echo "$SEP"
    echo "Script ended OK at $FORMATTED_END_DATETIME with a run duration of $DURATION s ($FORMATTED_DURATION)."
    echo "$SEP"
    touch $SCRIPT_STATUS_OK
    exit 0
}
#-------------------------------------------------------------------------------
function manage_error
{
    END_DATETIME=`date --utc +%s`
    FORMATTED_END_DATETIME=`date "+%Y-%m-%d %H:%M:%S"`
    calculate_duration
    echo "$SEP"
    echo "ERROR: $1 returned error $2"
    echo "Script ended WRONG at $FORMATTED_END_DATETIME with a run duration of $DURATION s ($FORMATTED_DURATION)."
    echo "$SEP"
    touch $SCRIPT_STATUS_WRONG
    exit 3
}
#-------------------------------------------------------------------------------
function calculate_duration
{
    DURATION=`expr $END_DATETIME - $INIT_DATETIME`
    HH=`expr $DURATION / 3600`
    MM=`expr $DURATION % 3600 / 60`
    SS=`expr $DURATION % 60`
    FORMATTED_DURATION=`printf "%03d:%02d:%02d\n" $HH $MM $SS`
}
#-------------------------------------------------------------------------------
init

# re-identify sequences of the transcriptome file
reidentify_transcript_sequences

# extract the long open reading frames and predict coding regions
extract_orfs
predict_coding_regions

# re-identify sequences of the peptide file
reidentify_peptide_sequences

# complete peptide sequences -> monocots_04
align_peptides_monocots_04_proteome
load_alignment_monocots_04_proteome
annotate_peptides_monocots_04

# peptide sequences not annotated with monocots_04 -> dicots_04
align_peptides_dicots_04_proteome
load_alignment_dicots_04_proteome
annotate_peptides_dicots_04

# peptide sequences not annotated with dicots_04 -> refseq_plant
align_peptides_refseq_plant_proteome
load_alignment_refseq_plant_proteome
annotate_peptides_refseq_plant

# peptide sequences not annotated with refseq_plant -> gymno_01
align_peptides_gymno_01_proteome
load_alignment_gymno_01_proteome
annotate_peptides_gymno_01

# peptide sequences not annotated with gymno_01 -> nr
align_peptides_nr_proteome
load_alignment_nr_proteome
annotate_peptides_nr

# merged files
merge_alignment_files
merge_annotation_files
# -- split_merged_plant_annotation_file

# annotation statistics
calculate_annotation_stats

end

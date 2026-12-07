#!/bin/bash
# Final Trinity 2.8.4 assembly (24 Mar 2019) on the Tulane Cypress cluster. Restored verbatim
# from lab_notebooks/SF1_notebook.md ("Rerun Trinity assembly with output from bbduk");
# the original file was not kept. Input reads: trimmed (Trimmomatic) and BBDuk-cleaned.

#SBATCH --qos=long
#SBATCH --job-name SF1_Trinity_24Mar2019
#SBATCH --error job_reports/SF1_Trinity_24Mar2019.error
#SBATCH --output job_reports/SF1_Trinity_24Mar2019.output
#SBATCH --time=6-23:00:00
#SBATCH --nodes=1
#SBATCH --mem=256000
#SBATCH --cpus-per-task=20
#SBATCH --mail-type=ALL
#SBATCH --mail-user=sformel@tulane.edu

module load trinity/2.8.4

#output folder
O='/lustre/project/svanbael/steve/SF1/SF1_Trinity_24Mar2019_output'

#sample list
S='/lustre/project/svanbael/steve/SF1/sample_lists/SF1_Trinity_samples_list_24Mar2019.txt'

#gridrunner conf file
GR='/lustre/project/svanbael/steve/software/HPC_grid_runner/HpcGridRunner-1.0.2/hpc_conf/SLURM.Cypress.SF1.conf'

Trinity --seqType fq\
 --SS_lib_type RF\
 --max_memory 225G\
 --min_kmer_cov 1\
 --CPU 20\
 --bflyCalculateCPU\
 --samples_file $S\
 --output $O\
 --verbose\
 --grid_exec "hpc_cmds_GridRunner.pl\
 --grid_conf $GR -c"\

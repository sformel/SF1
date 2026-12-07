#!/bin/bash
#SBATCH --qos=normal            # Quality of Service
#SBATCH --job-name=SF1_aldex_oil_MC500_run3       # Job Name
#SBATCH --time=23:00:00         # WallTime
#SBATCH --error SF1_aldex_oil_MC500_run3.error
#SBATCH --output SF1_aldex_oil_MC500_run3.output
#SBATCH --nodes=1
#SBATCH --mem=256000


module load anaconda3/5.1.0

source activate aldex

Rscript SF1_aldex_oil_MC500_run3.R

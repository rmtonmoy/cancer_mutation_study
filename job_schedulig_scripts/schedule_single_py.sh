#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=gene_analysis_run
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --time=11:00:00
#SBATCH --mem=20G
#SBATCH --output=gene_analysis_run.%j.out    # Standard output log
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=rm54254@uga.edu  # Where to send mail (change username@uga.edu to your email address)

cd /scratch/rm54254/BioInfo/phosformer/cancer_mutation_study

ml Anaconda3/2024.02-1
source ~/miniconda3/etc/profile.d/conda.sh
source activate phosformer_st

python gene_analysis.py


#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name=schedule_single
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --time=11:00:00
#SBATCH --mem=20G
#SBATCH --output=schedule_single.%j.out    # Standard output log
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=rm54254@uga.edu  # Where to send mail (change username@uga.edu to your email address)

cd /scratch/rm54254/BioInfo/phosformer/cancer_mutation_study

# Explicitly source the user-level Conda script
source ~/miniconda3/etc/profile.d/conda.sh

# Activate the environment
conda activate phosformer_st

python "$1"



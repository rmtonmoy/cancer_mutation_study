#!/bin/bash
#SBATCH --partition=gpu_p
#SBATCH --job-name=phosfo_run
#SBATCH --gres=gpu:A100:1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --time=96:00:00
#SBATCH --mem=10G
#SBATCH --output=phosfo_run.%j.out    # Standard output log
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=rm54254@uga.edu  # Where to send mail (change username@uga.edu to your email address)

cd /scratch/rm54254/BioInfo/phosformer/cancer_mutation_study

ml Anaconda3/2024.02-1
source ~/miniconda3/etc/profile.d/conda.sh
source activate phosformer

python main.py


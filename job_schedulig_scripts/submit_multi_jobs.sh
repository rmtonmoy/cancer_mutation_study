#!/bin/bash

for arg1 in {0..19}
do
  # Submit the job with the argument $arg1
  sbatch <<EOF
#!/bin/bash
#SBATCH --partition=gpu_p
#SBATCH --job-name=multi_phosfo_st_run_${arg1}
#SBATCH --gres=gpu:A100:4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --time=144:00:00
#SBATCH --mem=12G
#SBATCH --output=job_output/multi_phosfo_st_run_${arg1}.%j.out
#SBATCH --mail-type=END
#SBATCH --mail-user=rm54254@uga.edu

cd /scratch/rm54254/BioInfo/phosformer/cancer_mutation_study

# Explicitly source the user-level Conda script
source ~/miniconda3/etc/profile.d/conda.sh

# Activate the environment
conda activate phosformer_st

# Check if transformers is installed and available
python -c "import transformers; print('Transformers package is available')"

# Run the main Python script
time python main.py ${arg1}
EOF
done

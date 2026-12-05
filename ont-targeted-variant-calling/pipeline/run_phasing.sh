#!/bin/bash

#SBATCH --job-name=targeted_phasing
#SBATCH --output=logs/targeted_phasing.out
#SBATCH --error=logs/targeted_phasing.err
#SBATCH --time=4-0:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=16
#SBATCH --partition=low

# Execute the main script (create the logs/ folder before submitting)
bash 03_phasing.sh

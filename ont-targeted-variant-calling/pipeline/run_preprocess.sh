#!/bin/bash

#SBATCH --job-name=targeted_preprocess
#SBATCH --output=logs/targeted_preprocess.out
#SBATCH --error=logs/targeted_preprocess.err
#SBATCH --time=4-0:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=16
#SBATCH --partition=low

# Execute the main script (create the logs/ folder before submitting)
bash 00_preprocess.sh

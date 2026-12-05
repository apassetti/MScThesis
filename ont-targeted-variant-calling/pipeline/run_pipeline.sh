#!/bin/bash

#SBATCH --job-name=targeted_pipeline
#SBATCH --output=logs/targeted_pipeline.out
#SBATCH --error=logs/targeted_pipeline.err
#SBATCH --time=1-0:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=48
#SBATCH --partition=medium

# Execute the main script (create the logs/ folder before submitting)
bash 01_pipeline.sh

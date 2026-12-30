#!/bin/bash -l

#SBATCH --job-name=test_fast
#SBATCH --time=0-12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=50G
#SBATCH --mail-user=ftsiboe@hotmail.com
#SBATCH --mail-type=ALL
#SBATCH --output=output/test_fast.log

module purge
module load RStudio-Server/2023.09.1+494-foss-2023a-Java-11-R-4.3.2
Rscript scripts/fast/test_fast.R

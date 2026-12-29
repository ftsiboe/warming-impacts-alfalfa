#!/bin/bash -l

#SBATCH --job-name=alf_knots
#SBATCH --time=0-04:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=28G
#SBATCH --mail-user=ftsiboe@hotmail.com
#SBATCH --mail-type=ALL
#SBATCH --output=output/knots.log

module purge
module load RStudio-Server/2023.09.1+494-foss-2023a-Java-11-R-4.3.2
R --no-save -q < scripts/004_WarmingImpactsAlfalfa_knots.R &&
R --no-save -q < scripts/005_WarmingImpactsAlfalfa_knots_cluster.R

#!/bin/bash -l

#SBATCH --job-name=prism_climate1
#SBATCH --time=0-30:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=50G
#SBATCH --array=1-22
#SBATCH --mail-user=ftsiboe@hotmail.com
#SBATCH --mail-type=ALL
#SBATCH --output=/dev/null

module purge
module load RStudio-Server/2023.09.1+494-foss-2023a-Java-11-R-4.3.2
R --no-save -q < scripts/003_WarmingImpactsAlfalfa_data_prism_climate.R

# the first task also queues the combine step, which starts once every task has ended
if [ "$SLURM_JOB_NAME" = "prism_climate1" ] && [ "$SLURM_ARRAY_TASK_ID" = "$SLURM_ARRAY_TASK_MIN" ]; then
  sbatch --job-name=prism_climate2 --array=1 --dependency=afterany:$SLURM_ARRAY_JOB_ID --output=output/climate_combine.log scripts/job003_climate.sbatch
fi

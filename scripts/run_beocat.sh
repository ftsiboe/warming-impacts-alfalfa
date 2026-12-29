#!/bin/bash
# Submit 002-006 on Beocat, each waiting for what it needs. Run from the project folder, after 001:
#   bash scripts/run_beocat.sh
# If the combine step finds missing counties, the jobs after it are cancelled. Run this again: it
# makes only the missing files and goes on from there.

# weather and climate: one file per year and state, then the combine step
W1=$(sbatch --parsable scripts/job002_weather.sbatch)
W2=$(sbatch --parsable --dependency=afterany:$W1 --job-name=prism_wther2 --array=1 --output=output/weather_combine.log scripts/job002_weather.sbatch)
C1=$(sbatch --parsable scripts/job003_climate.sbatch)
C2=$(sbatch --parsable --dependency=afterany:$C1 --job-name=prism_climate2 --array=1 --output=output/climate_combine.log scripts/job003_climate.sbatch)

# knots need the weather; estimation needs the knots and the climate
K=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$W2 scripts/job004_knots.sbatch)
E=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:$K:$C2 scripts/job006_estimation.sbatch)

echo "weather $W1 $W2, climate $C1 $C2, knots $K, estimation $E"

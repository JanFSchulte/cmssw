#!/bin/bash
# Submit (or resubmit: finished chunks exit immediately) the retune scan array.
D=/depot/cms/private/users/schul105/VVV/deepntuples/production/CMSSW_16_1_0_pre4/src/ScoutingPuppiCalibration/Calibration/slurm/retune_v20
mkdir -p $D/logs $D/out
sbatch --account=cms-express --partition=hammer-nodes --exclude=hammer-f001,hammer-f006,hammer-f008 \
    --cpus-per-task=1 --mem=6G --time=06:00:00 --job-name=retune_v20 \
    --array="${1:-1-$(grep -vc '^#' $D/manifest.txt)}" --output=$D/logs/slurm_%A_%a.out "$D/run_chunk.sh"

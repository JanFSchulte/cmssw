#!/bin/bash
# One Slurm array task of the post-vertex-fix PUPPI retune scan: manifest line
# $SLURM_ARRAY_TASK_ID -> analysis/results/scan_v20_retune_chunk.py. Output npz in out/,
# merged by analysis/results/scan_v20_retune_merge.py. Submit with submit.sh.
SRC=/depot/cms/private/users/schul105/VVV/deepntuples/production/CMSSW_16_1_0_pre4/src
D=$SRC/ScoutingPuppiCalibration/Calibration/slurm/retune_v20
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd $SRC && eval "$(scram runtime -sh)" || exit 2
python3 -u $SRC/ScoutingPuppiCalibration/Calibration/analysis/results/scan_v20_retune_chunk.py \
    $D/manifest.txt "$SLURM_ARRAY_TASK_ID" $D/out

#!/bin/bash
# Submit the scouting-PUPPI calibration production as a Slurm array on
# hammer-nodes (stand-in for CRAB, see run_calib_job.sh). Usage:
#   slurm/submit_calib.sh [array spec, default: all manifest lines] [extra sbatch args]
# Tasks whose output already exists exit immediately, so resubmitting the full
# array only reruns the missing ones. Refresh the shared proxy first:
#   cp $(voms-proxy-info -path) .scratch/x509up
CALIB=/depot/cms/private/users/schul105/VVV/deepntuples/production/CMSSW_16_1_0_pre4/src/ScoutingPuppiCalibration/Calibration
MANIFEST=${MANIFEST:-$CALIB/slurm/manifest_v20.txt}
VERSION=${VERSION:-v20}
LOGDIR=${LOGDIR:-$CALIB/slurm/logs_$VERSION}
ARRAY=${1:-1-$(grep -vc '^#' "$MANIFEST")}
shift
mkdir -p "$LOGDIR"
# hammer-f001/f006/f008 hung tasks indefinitely in Aug 2026. The nodes are shared
# with CMS pilots (cms-prod) and typically have only ~15 GB unallocated, so
# 16G requests stay pending; peak RSS is ~2-4 GB.
sbatch --account=cms-express --partition=hammer-nodes --exclude=hammer-f001,hammer-f006,hammer-f008 \
    --cpus-per-task=8 --mem=12G --time=24:00:00 --job-name="calib_$VERSION" \
    --array="$ARRAY" --output="$LOGDIR/slurm_%A_%a.out" \
    --export=ALL,MANIFEST="$MANIFEST",VERSION="$VERSION",LOGDIR="$LOGDIR" \
    "$@" "$CALIB/slurm/run_calib_job.sh"

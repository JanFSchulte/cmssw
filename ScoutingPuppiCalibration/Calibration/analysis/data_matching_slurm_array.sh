#!/bin/bash
# Per-task worker for the Slurm array submitted by submit_data_matching_slurm.py.
# One line of $WORK/manifest.txt (the staged scout_file path) per array task.
#
# Two gotchas this follows (see ScoutingPuppiCalibration/Calibration/
# analysis/results/full_stats_work/ and memory/scouting_puppi_recalibration.md
# for how these were found):
#   1. /eos/purdue is NOT mounted on hammer-nodes compute nodes -- $WORK/manifest.txt
#      must list already-staged /depot paths (submit_data_matching_slurm.py
#      stages them via cp before submitting), never /eos/purdue/... paths.
#   2. The default $X509_USER_PROXY (/tmp/x509up_u<uid>) lives on the login
#      node's node-local /tmp, invisible to compute nodes -- the driver
#      copies the proxy to $WORK/proxy/ and this script points at that copy.
set -e

SRC=/depot/cms/private/users/schul105/VVV/deepntuples/production/CMSSW_16_1_0_pre4/src
WORK="$1"
# MANIFEST_FILE/CHUNKS_DIR let a caller shard a DIFFERENT Stage-3 variant
# (different scout_collection/offline_prefix/fields, e.g. adding tagger-score
# branches) against the SAME cached matches.npz without colliding with
# another variant's manifest.txt/chunks/ already sitting in this work-dir --
# both default to the original submit_data_matching_slurm.py paths so this
# script is unchanged for that caller.
MANIFEST="${MANIFEST_FILE:-$WORK/manifest.txt}"
CHUNKS_DIR="${CHUNKS_DIR:-$WORK/chunks}"

LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$MANIFEST")
SCOUT_FILE="$LINE"

source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$SRC"
eval `scram runtime -sh`

export X509_USER_PROXY="$WORK/proxy/x509up"

BASE=$(basename "$SCOUT_FILE" .root)
mkdir -p "$CHUNKS_DIR"
OUT="$CHUNKS_DIR/${BASE}.npz"

python3 ScoutingPuppiCalibration/Calibration/analysis/data_matching_stage3_chunk.py \
  --matches "$WORK/matches.npz" \
  --scout-file "$SCOUT_FILE" \
  --scout-collection "$SCOUT_COLLECTION" \
  --offline-prefix "${OFFLINE_PREFIX:-Jet}" \
  ${FIELDS:+--fields $FIELDS} \
  ${OFF_FIELDS:+--off-fields $OFF_FIELDS} \
  --max-dr "$MAX_DR" \
  --outfile "$OUT"

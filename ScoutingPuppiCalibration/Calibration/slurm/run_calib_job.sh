#!/bin/bash
# One Slurm array task = one CRAB-equivalent job of the scouting-PUPPI
# calibration production: line $SLURM_ARRAY_TASK_ID of $MANIFEST (comment lines
# excluded), "<sample> <job id> <expected events> <lfn1,lfn2,...>". Runs
# test/scoutingPuppiCalib_mc_cfg.py with the same options as
# crab/submit_scoutingPuppiCalib.py and writes
#   $OUTBASE/<primary dataset>/ScoutingPuppiCalib_<sample>_<VERSION>/slurm/0000/scouting_puppi_calib_numEvent100_<job>.root
# i.e. the CRAB output layout, so the analysis scripts' */0000/*.root globs work
# unchanged. Inputs are staged to node-local disk first (remote reads of some
# dCache/DPM replicas fail mid-job), trying several redirectors.
#
# Submit with slurm/submit_calib.sh. Environment overrides: MANIFEST, OUTBASE,
# VERSION, PYCFGPARAMS, MAXEVENTS (canary runs), LOGDIR.
set -o pipefail

SRC=/depot/cms/private/users/schul105/VVV/deepntuples/production/CMSSW_16_1_0_pre4/src
CALIB=$SRC/ScoutingPuppiCalibration/Calibration
MANIFEST=${MANIFEST:-$CALIB/slurm/manifest_v20.txt}
OUTBASE=${OUTBASE:-/depot/cms/private/users/schul105/VVV/deepntuples/production/ScoutingPuppiCalibration_slurm}
VERSION=${VERSION:-v20}
PYCFGPARAMS=${PYCFGPARAMS:-"referenceVariant=ptMax4 offlineProcessName=PAT addSortedPV=True"}
MAXEVENTS=${MAXEVENTS:--1}
LOGDIR=${LOGDIR:-$CALIB/slurm/logs_$VERSION}
NTHREADS=${SLURM_CPUS_PER_TASK:-8}
REDIRECTORS="root://cms-xrd-global.cern.ch/ root://cmsxrootd.fnal.gov/ root://xrootd-cms.infn.it/"
export X509_USER_PROXY=$CALIB/.scratch/x509up

declare -A DATASET=(
    [QCD_HT-100to200]=QCD-4Jets_Bin-HT-100to200_TuneCP5_13p6TeV_madgraphMLM-pythia8
    [QCD_HT-400to600]=QCD-4Jets_Bin-HT-400to600_TuneCP5_13p6TeV_madgraphMLM-pythia8
    [QCD_HT-1000to1200]=QCD-4Jets_Bin-HT-1000to1200_TuneCP5_13p6TeV_madgraphMLM-pythia8
    [QCD_HT-2000]=QCD-4Jets_Bin-HT-2000_TuneCP5_13p6TeV_madgraphMLM-pythia8
    [DY_MLL-50]=DYto2Mu-2Jets_Bin-MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8
    [WWW_4F]=WWW-4F_TuneCP5_13p6TeV_amcatnlo-pythia8
    [HHBBTauTau]=GluGluHHto2B2Tau_Par-c2-0p00-kl-1p00-kt-1p00_TuneCP5_13p6TeV_powheg-pythia8
)

read -r sample job nexpected lfns <<< "$(grep -v '^#' "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")"
[ -n "$lfns" ] || { echo "no manifest line $SLURM_ARRAY_TASK_ID"; exit 2; }
tag=${sample}_${job}
OUTDIR=$OUTBASE/${DATASET[$sample]}/ScoutingPuppiCalib_${sample}_${VERSION}/slurm/0000
OUT=$OUTDIR/scouting_puppi_calib_numEvent100_${job}.root
mkdir -p "$OUTDIR" "$LOGDIR"
echo "$(date -u) task $SLURM_ARRAY_TASK_ID on $(hostname): $tag, $NTHREADS threads, expect $nexpected events -> $OUT"
if [ -s "$OUT" ]; then echo "output exists, nothing to do"; exit 0; fi

WORK=/tmp/$USER/scoutingPuppiCalib_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
rm -rf "$WORK"; mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK" || exit 2
df -h /tmp | tail -1

source /cvmfs/cms.cern.ch/cmsset_default.sh
pushd "$SRC" >/dev/null && eval "$(scram runtime -sh)" && popd >/dev/null || exit 2

inputs=""
for lfn in ${lfns//,/ }; do
    f=$WORK/$(basename "$lfn")
    for r in $REDIRECTORS; do
        t0=$(date +%s)
        if xrdcp -f --nopbar "$r$lfn" "$f"; then
            echo "staged $(basename "$lfn") from $r: $(du -m "$f" | cut -f1) MB in $(( $(date +%s) - t0 )) s"
            break
        fi
        echo "xrdcp of $lfn via $r failed"; rm -f "$f"
    done
    [ -s "$f" ] || { echo "cannot stage $lfn"; exit 3; }
    inputs="$inputs inputFiles=file:$f"
done

t0=$(date +%s)
# shellcheck disable=SC2086
cmsRun -j "$WORK/fjr.xml" -n "$NTHREADS" "$CALIB/test/scoutingPuppiCalib_mc_cfg.py" maxEvents="$MAXEVENTS" \
    $inputs outputFile="$WORK/out.root" $PYCFGPARAMS > "$LOGDIR/$tag.cmsRun.log" 2>&1
rc=$?
echo "cmsRun exit $rc after $(( $(date +%s) - t0 )) s"
cp "$WORK/fjr.xml" "$LOGDIR/$tag.fjr.xml" 2>/dev/null
gzip -f "$LOGDIR/$tag.cmsRun.log"
[ $rc -eq 0 ] || exit $rc

read_ev=$(awk -F'[<>]' '/<EventsRead>/ {s += $3} END {print s + 0}' "$WORK/fjr.xml")
echo "events read $read_ev (v19 job: $nexpected)"
if [ "$MAXEVENTS" = "-1" ] && [ "$nexpected" != "0" ] && [ "$read_ev" != "$nexpected" ]; then
    echo "WARNING: event count differs from the v19 job"
fi

out=$(ls "$WORK"/out*.root | head -1)
cp "$out" "$OUT.part" && mv "$OUT.part" "$OUT" || { echo "copy to $OUT failed"; rm -f "$OUT.part"; exit 4; }
echo "$(date -u) wrote $OUT ($(du -m "$OUT" | cut -f1) MB)"

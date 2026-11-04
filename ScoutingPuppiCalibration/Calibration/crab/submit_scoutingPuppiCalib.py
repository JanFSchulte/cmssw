"""CRAB submission for the scouting-PUPPI calibration study.

Patterned on ScoutingNanoProduction/submit_scoutingNano.py's MC CRAB block,
but: (a) only a representative subset of the QCD HT bins (low/mid/high,
enough to span the pt/pileup regimes needed for response/resolution tuning,
not the full bin list), and (b) capped statistics per bin (Data.totalUnits)
since this is a calibration study, not a full-dataset production -- O(10-50k)
events per bin is enough.

Dataset names copied locally from ScoutingNanoProduction/submit_scoutingNano.py
(not imported cross-package, to keep this package genuinely standalone).

Usage:
    python submit_scoutingPuppiCalib.py --submit
    python submit_scoutingPuppiCalib.py --resubmit
    python submit_scoutingPuppiCalib.py --report
"""

import argparse
import glob
import os

from CRABClient.UserUtilities import config
from CRABAPI.RawCommand import crabCommand

parser = argparse.ArgumentParser()
parser.add_argument('--submit', '-s', action='store_true', help='submit new CRAB tasks')
parser.add_argument('--resubmit', '-r', action='store_true', help='resubmit failed jobs in existing tasks')
parser.add_argument('--report', action='store_true', help='report events processed for existing tasks')
args = parser.parse_args()

# Representative low/mid/high-HT subset of the QCD_HT-binned MINIAODSIM
# samples (full bin list in ScoutingNanoProduction/submit_scoutingNano.py) --
# spans the pt/pileup regimes response/resolution tuning needs without
# processing every bin.
mc_samples = {
    'QCD_HT-100to200': '/QCD-4Jets_Bin-HT-100to200_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM',
    'QCD_HT-400to600': '/QCD-4Jets_Bin-HT-400to600_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM',
    'QCD_HT-1000to1200': '/QCD-4Jets_Bin-HT-1000to1200_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM',
    'QCD_HT-2000': '/QCD-4Jets_Bin-HT-2000_TuneCP5_13p6TeV_madgraphMLM-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM',
    # Z(mumu)+jets -- QCD has no real leptonically-decaying boson, so it
    # can't support the standard hadronic-recoil-vs-boson-pT calibration
    # technique (recoil = -(MET + Z pT vector), binned in true Z pT) no
    # matter what columns get added to the QCD production; this sample is
    # what actually makes that analysis possible. Run through the same
    # calibration nano config as the QCD bins (same jet/candidate/MET
    # columns), so recoil can be studied against the same PUPPI variants.
    'DY_MLL-50': '/DYto2Mu-2Jets_Bin-MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v6/MINIAODSIM',
    # WWW (triple-W, 4-flavor) -- genuinely boosted hadronic W decays (unlike
    # QCD/DY, where an AK8 jet is mostly wide-angle QCD radiation, not a
    # single boosted resonance), needed to test the impact of the PUPPI
    # recalibration on softdrop mass (_addSoftDropTable, scoutingPuppiCalibration_cff.py)
    # against a real W->qq mass peak rather than a falling QCD spectrum.
    'WWW_4F': '/WWW-4F_TuneCP5_13p6TeV_amcatnlo-pythia8/RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-v2/MINIAODSIM',
    'HHBBTauTau' : '/GluGluHHto2B2Tau_Par-c2-0p00-kl-1p00-kt-1p00_TuneCP5_13p6TeV_powheg-pythia8/RunIII2024Summer24MiniAODv6-PowhegBugFix_150X_mcRun3_2024_realistic_v2_ext1-v2/MINIAODSIM'
}

# Calibration-scale statistics per bin: FileBased splitting with a small
# unitsPerJob, capped by totalUnits (~O(10-50k) events/bin, not the full
# dataset). Tune totalUnits after checking events/file for these samples.
UNITS_PER_JOB = 2
TOTAL_UNITS = 40  # -> up to UNITS_PER_JOB*TOTAL_UNITS files processed per sample

# v1 (crab_projects/crab_scoutingPuppiCalib_*, no trailing _v2) predates the
# vtxAssocOff variant (useVertexAssociation=False + UseFromPVLooseTight=True,
# see variants.py). v2 predates vtxAssocImproved (useImprovedVertexAssociation
# in Run3ScoutingParticleToPackedCandidateProducer.cc -- redoes the LV/PU
# split from a real per-vertex dz scan instead of trusting particle.vertex(),
# which is unusable for charged candidates -- see the long comment on
# vtxAssocImproved in variants.py). v3 predates vtxAssocTrackMatched
# (useTrackMatchedVertexAssociation -- refines vtxAssocImproved's linear-
# z-shift dz approximation into a genuine track.dz(Point) using the same
# kinematically-matched reco::Track already used to embed track details) and
# the PuppiRawAlphaToValueMapProducer diagnostic columns (puppiRawAlpha/
# puppiAlphaMed/puppiAlphaRms on the reference variant's candidate table, for
# offline MedEtaSF/RMSEtaSF/MinNeutralPt/MinNeutralPtSlope recalibration --
# see variants.py and _addPuppiAlphaDiagnostics in
# scoutingPuppiCalibration_cff.py). v4's diagnostic columns turned out to be
# corrupted by a real bug in PuppiRawAlphaToValueMapProducer (PuppiAlphasMed/
# PuppiAlphasRms are per-candidate arrays, not [algoBlock][candidate]-flattened
# like PuppiRawAlphas genuinely is -- the plugin was broadcasting one arbitrary
# candidate's value across the whole event). v5 fixes that, adds the new rho
# table (fixedGridRhoFastjetAll, needed for JEC in the offline FastJet
# recalibration pipeline -- see analysis/puppi_refit.py + analysis/jec.py),
# and is the first version whose output can actually support a real offline
# PUPPI-parameter recalibration scan (the whole pipeline -- weight formula,
# reclustering, JEC, gen-matching -- was validated to reproduce production's
# actual nominal PUPPI jets essentially exactly, see the scouting-vertex-
# association-bug memory for the full derivation). Bump to v5 so this
# resubmission gets fresh request names/output areas instead of colliding
# with the completed v1/v2/v3/v4 tasks, whose results are kept for reference.
# v6 adds: (a) a fix to PuppiRawAlphaToValueMapProducer's raw-alpha block
# selection -- it used to hardcode the central block for every candidate,
# silently wrong for the ~14% of candidates in the forward (|eta|>=2.5)
# region, needed to calibrate MedEtaSF/RMSEtaSF there too, not just central;
# (b) AK8 validation -- plain AK8 (customizeForScoutingAK8ReclusteredJets,
# already in PhysicsTools/PatFromScouting but never wired into this package
# before) plus a new PUPPI-weighted AK8 collection per variant, reusing the
# same per-candidate PUPPI weights AK4 already computes; (c) PF MET + GenMET
# NanoAOD tables (previously entirely absent from this package's output),
# for MET/hadronic-recoil validation; (d) the new DY_MLL-50 sample above,
# since hadronic recoil needs a real leptonically-decaying boson QCD can't
# provide. See _addAK8Jets/_addMETTables in scoutingPuppiCalibration_cff.py
# and the etaBoundaries comment in PuppiRawAlphaToValueMapProducer.cc.
# v7 adds: (a) genJetAK8Idx/GenJetAK8Table (fatJetMCTable, gated at pt>100
# to match GenJetAK8Table's own cut) replacing an AK8 MC-table bug where
# v6 silently reused AK4's jetMCTable/pt>10 convention with no GenJetAK8
# table behind it -- v6's AK8 gen-matching indices are unusable, this is
# what actually makes AK8 response/resolution/efficiency analysis possible;
# (b) the "optimized" variant (central_MedEtaSF=0.5, central_MinNeutralPtSlope
# =0.01, the recalibrated operating point validated at full v5/v6 statistics
# this session) is now the DEFAULT referenceVariant, i.e. what
# scoutingPuppiCalib_mc_cfg.py builds unless overridden -- "nominal" (true
# PF/stock defaults) and "vtxAssocTrackMatched" are kept alongside it for
# continued baseline comparison, see variants.py; (c) a minimal muon table
# (_addMuonTable, off slimmedMuons) for dimuon Z reconstruction, needed for
# the hadronic-recoil-vs-boson-pT technique the DY sample was added for in
# v6 but couldn't yet use; (d) soft-drop-groomed mass companion collections
# per AK8 flavor (_addSoftDropTable, standard zcut=0.1/beta=0.0/R0=0.8 CMS
# Run3 working point, own pt/eta/phi/mass table, match to the ungroomed AK8
# jets by deltaR offline -- see its own comment for why not index-embedded
# at production time); (e) the new WWW_4F sample above, for a real boosted
# hadronic-W mass peak to validate softdrop mass against (QCD/DY's AK8 jets
# are mostly wide-angle radiation, not a single boosted resonance).
# v8 ports PUPPI v15's (CMS DP-2021/001) charged-particle handling into the
# scouting setup. Root cause (traced this session, cross-checking DP-2021/001
# against CommonTools/PileupAlgos/plugins/PuppiProducer.cc in this release):
# the release's stock `puppi` config (Puppi_cff.py) already IS v15 -- neutral
# high-pT weight floor (PtMaxNeutralsStartSlope/PtMaxNeutrals), FromPV2Recovery,
# etc. are already its defaults -- but every scouting variant here sets
# useVertexAssociation=True (required, see vtxAssocOff's comment in
# variants.py for why the alternative is broken for scouting), which routes
# PuppiProducer.cc through a *different*, much simpler charged-particle-
# categorization branch (~L200-224 pre-patch) that implements NONE of v15's
# charged-particle protections (PtMaxCharged, UseFromPV2Recovery/
# PtMinForFromPV2Recovery) -- those lived only in the offline dz-based branch,
# structurally unreachable when useVertexAssociation=True. Measured impact on
# the v7 DY sample: 65% of ALL charged scouting candidates (still 13-16%
# above 20-50 GeV) have pvAssocQuality=NotReconstructedPrimary (no vertex
# association at all, mostly a scouting HLT-tracking-coarseness artifact, not
# genuine pileup) and were falling straight through to id=0 (neutral),
# getting PUPPI-suppressed (mean weight 0.43-0.56) with zero recovery.
# PuppiProducer.cc's fUseVertexAssociation branch was patched this session to
# apply the same two v15 protections there, reusing the existing PtMaxCharged/
# UseFromPV2Recovery/PtMinForFromPV2Recovery knobs (no new C++ parameters):
# unconditionally keep high-pT (PtMaxCharged) charged candidates as LV
# regardless of PU/unassociated categorization, and apply a softer pT floor
# (UseFromPV2Recovery, already True/4.GeV by default on _stockPuppi) to
# unassociated candidates specifically. UseFromPV2Recovery's floor is now
# live for EVERY variant below once rebuilt (it was always inherited from
# Puppi_cff.py, just previously dead code on this branch); the new
# "chargedV15" variant additionally sets ptMaxCharged=20 on top of
# "optimized"'s MedEtaSF/slope, to isolate that knob's incremental effect.
# See scoutingPuppiCalibration_cff.py's puppiClone PtMaxCharged comment and
# variants.py's chargedV15 comment for the full derivation.
# v9 adds "chargedV15TrackMatched": the corrected follow-up to v8's
# "chargedV15" variant. v8's validation (full CRAB stats) found the naive
# v15-style charged-particle patch actually made hadronic recoil response
# WORSE than "optimized", not better (e.g. u_par/z_pt at low Z pT: 0.314 ->
# 0.231), while leaving AK8 jet response/softdrop mass essentially
# unchanged. Root cause, found by checking WHY: "chargedV15" (like
# "optimized"/"nominal") uses the base, still-broken vertex association
# (candSrcMod="packedPFCandidates") -- 65% of ALL charged candidates are
# "unassociated" there, but that's overwhelmingly the SAME particle.vertex()
# mislabeling bug vtxAssocTrackMatched/vtxAssocImproved (variants.py) were
# built to fix, not genuine ambiguity. Checked directly on a v8 DY file:
# packedPFCandidatesTrackMatchedVtxAssoc's pvAssocQuality distribution has
# only 6.2% unassociated (vs 65.2% for the base association) -- v15's
# PtMinForFromPV2Recovery=4GeV/PtMaxCharged=20GeV thresholds were tuned
# offline against an "unassociated is rare" assumption that only holds once
# the vertex-association bug is fixed. "chargedV15TrackMatched" combines the
# SAME charged-particle patch with vtxAssocTrackMatched's fixed association
# instead, to test whether v15-style handling actually helps once it's no
# longer confounded by the upstream bug. Required a real fix in
# scoutingPuppiCalibration_cff.py too: _addTrackMatchedCandidateTable/
# _addImprovedCandidateTable used to be called once per matching variant and
# unconditionally overwrite their shared table, so a second
# trackMatchedVertexAssociation variant would have silently dropped
# "vtxAssocTrackMatched"'s own puppiWeight column -- now both are built into
# one table with one column each. See variants.py's chargedV15/
# chargedV15TrackMatched comments for the full derivation.
#
# Also adds HHBBTauTau (GluGluHHto2B2Tau) per user request, to test b/tau jet
# performance -- unrelated to the charged-particle-handling validation above,
# just riding along in the same production round.
#
# v10: while v9 was in flight, derived an actual data-driven calibration for
# the v15-style recovery thresholds instead of reusing v15's offline values.
# No MC-truth vertex-origin link exists for scouting, but the track-matched
# (fixed) association is index-aligned with the base association (verified:
# pt/eta/phi allclose per-candidate) and was already validated as a real fix
# -- so for any candidate the base method calls ambiguous, checking what the
# FIXED method says it actually is gives a solid proxy-truth signal. Result
# (v8 DY sample, ~45M charged candidates): candidates dz-matched to a
# specific PU vertex are ~99.9-100% genuinely PU at every pT up to >100 GeV
# (v15's "high-pT PU tag is a mismeasured LV track" assumption doesn't hold
# for scouting); candidates with NO vertex association at all are a genuine
# pT-dependent mix, ~28% LV at low pT, ~42% at v15's own 4 GeV recovery
# threshold (worse than a coin flip), only reaching ~68-78% purity in the
# 30-100 GeV range. PuppiProducer.cc's fUseVertexAssociation branch was
# patched again accordingly: the PU-associated rescue is removed entirely
# (never justified for scouting), and the separate 4 GeV
# UseFromPV2Recovery/PtMinForFromPV2Recovery floor (which was unconditionally
# inherited by EVERY variant, silently regressing "nominal"/"optimized" too)
# is removed in favor of PtMaxCharged as the sole, per-variant-configurable
# recovery knob. New variants "chargedV15Calibrated"/
# "chargedV15TrackMatchedCalibrated" set ptMaxCharged=35 (the calibrated
# value) against both vertex-association methods; "chargedV15"/
# "chargedV15TrackMatched" are kept at their original ptMaxCharged=20 as an
# in-between data point under the same code fix; "nominal"/"optimized"/
# "vtxAssocTrackMatched" (ptMaxCharged defaults to -1/off) now get NO
# charged-particle recovery at all, reverting to their pre-v8-patch
# behavior since the regression-causing floor is gone. See variants.py's
# chargedV15Calibrated comment and PuppiProducer.cc's PU-associated/
# unassociated case comments for the full derivation.
# v11: HHBBTauTau ONLY -- adds a genVisTaus/GenVisTauTable branch
# (_addGenVisTauTable, scoutingPuppiCalibration_cff.py; standard NanoAOD
# hadronic-tau gen truth, needs only finalGenParticles which the scouting
# nano customisation already builds) so AK4/AK8 jets can be dR-matched to
# genuine hadronic-tau decays for the b/tau-jet-specific response study.
# hadronFlavour==5 (already present on every jet table since v1) already
# identifies b-jets robustly with no reprocessing needed; GenVisTau is what
# was actually missing -- there is no other tau-decay truth anywhere in this
# workflow (GenJet/GenJetAK8 are flavour-blind, and patJetFlavourAssociation's
# hadronFlavour/partonFlavour only ever tag b/c hadrons or quark/gluon
# partons, never a lepton -- a hadronic-tau jet and a light-quark/gluon jet
# both read as flavour=0, confirmed by inspecting the v9/v10 HHBBTauTau
# branch list). No PUPPI/physics changes vs v10 -- same variant grid -- so
# only HHBBTauTau needs reprocessing; QCD/DY/WWW v10 output is reused
# unchanged for the AK4 comparison plots.
# v12: HHBBTauTau ONLY -- adds a genJetCalibFlavourTable branch
# (_addGenJetFlavourTable, scoutingPuppiCalibration_cff.py; GenJet_hadronFlavour/
# GenJet_partonFlavour from JetFlavourClustering run directly on slimmedGenJets,
# reusing the same patJetPartonsNano bHadrons/cHadrons/physicsPartons/leptons
# already computed for the per-collection RECO hadronFlavour). Needed for a
# true b-jet EFFICIENCY: v9-v11's b-jet response study selected b-jets via
# the RECO jet's own hadronFlavour, which by construction only exists for
# jets that got reconstructed -- fine for a response bias/resolution study,
# but unusable for efficiency (denominator = ALL true b-jets, matched or
# not). No PUPPI/physics changes vs v10/v11 -- same variant grid -- so only
# HHBBTauTau needs reprocessing; QCD/DY/WWW v10 output and HHBBTauTau's own
# v11 GenVisTau output are both reused unchanged.
# v13: the 4 QCD HT bins ONLY (same bins the v5 offline recalibration scan
# used), with referenceVariant overridden to chargedV15TrackMatchedCalibrated
# (via scoutingPuppiCalib_mc_cfg.py's new referenceVariant VarParsing option,
# passed through cfg.JobType.pyCfgParams below) so puppiDiagnostics=True --
# and therefore the puppiRawAlpha/puppiAlphaMed/puppiAlphaRms columns
# _addPuppiAlphaDiagnostics attaches -- is captured under the CORRECTED
# charged-particle treatment instead of "optimized" (every prior round's
# default). This matters because variants.py shows "optimized"'s
# MedEtaSF=0.5/MinNeutralPtSlope=0.01 (derived in the v5/v6 scan) was just
# carried over unchanged into chargedV15Calibrated/chargedV15TrackMatchedCalibrated
# -- it was never rescanned against the fixed vertex association + calibrated
# ptMaxCharged=35 recovery threshold, even though both materially change
# which candidates get tagged LV vs PU, i.e. the very alpha-shape
# distribution MedEtaSF rescales. Once this lands, rerun the same offline
# puppi_refit.py/puppi_recompute.py MedEtaSF x MinNeutralPtSlope joint-scan
# pipeline used for v5/v6 (see the scouting-puppi-recalibration memory), this
# time on top of chargedV15TrackMatchedCalibrated's charged handling instead
# of the original buggy base association.
# v14: locks in the final production PUPPI operating point (MedEtaSF=0.6,
# MinNeutralPtSlope=0.015 on top of chargedV15TrackMatchedCalibrated's fixed
# vertex association + ptMaxCharged=35, see variants.py's "final" comment and
# the scouting_puppi_recalibration memory for the full scan derivation).
# variants.py's DEFAULT_VARIANTS grid is trimmed down to just "nominal" (true
# PF/stock defaults, kept as the un-recalibrated baseline) + "final" -- every
# other historical variant (optimized/chargedV15*/vtxAssocTrackMatched) is
# commented out, not deleted, so this production only builds the 4 collections
# actually needed for the final comparison (plain/CHS always built regardless
# of this grid + nominal/final PUPPI), for both AK4 and AK8 (_addAK8Jets
# iterates the same variants dict as AK4 -- see scoutingPuppiCalibration_cff.py).
# Same 4 QCD HT bins as v13 (AK4/AK8 jet performance) PLUS DY_MLL-50 for
# MET/recoil -- checked v10's existing DY output directly: its track-matched
# candidate table (ScoutingPuppiCalibTrackMatchedVtxAssocCand) has NO raw
# alpha diagnostics (puppiRawAlpha/puppiAlphaMed/puppiAlphaRms), since
# referenceVariant was only ever overridden away from "optimized" starting at
# v13, and v13 is QCD-only -- so there is no existing DY sample this offline
# recompute pipeline could use for the final-tune MET/recoil comparison.
# Simpler fix: with referenceVariant=final, "final"'s OWN stored
# puppiWeight_final column on DY events gives the exact production PUPPI MET
# directly, no offline recompute needed at all (recompute is only for
# hypothetical points that were never actually produced).
# Also added WWW_4F (boosted hadronic W -> AK8 softdrop mass, _addSoftDropTable
# iterates the same trimmed variants dict as AK4/AK8 jets) and HHBBTauTau
# (b/tau jet efficiency -- GenVisTau/genJetCalibFlavourTable are built
# unconditionally in customiseForScoutingPuppiCalibration, not gated by which
# PUPPI variants exist, so the trimmed nominal+final grid doesn't affect them)
# under the same nominal+final variant grid, so the final AK8/b/tau studies
# use the locked-in operating point too.

# v15: HHBBTauTau ONLY -- follow-up to this session's low-pT b/tau-jet
# efficiency mitigation study (mitigation_scan_*.npz/plot_mitigation_scan.py,
# analysis/results/). That study found the "final" tune's efficiency loss
# vs plain jets is mostly (~90%) driven by neutral-candidate alpha weight
# collapse in dense jet cores (already addressed by the MedEtaSF/slope
# tune), but a real ~10% residual is charged candidates in the
# CompatibilityDz ("PU") tier getting hard-zeroed by assign_id with no
# awareness that a genuinely displaced b-hadron decay product can fail the
# dz window while still belonging to the hard-scatter jet. Two new,
# study-only diagnostics (no production PUPPI weight change) added to test
# this directly:
#   (a) ScoutingCandidateSVAssociationProducer (new plugin,
#       ScoutingPuppiCalibration/Calibration/plugins/) -- per-candidate
#       svIdx (is this candidate a daughter of a reconstructed, dlenSig>3
#       secondary vertex built from the same candidate collection PUPPI
#       runs over) + a ScoutingPuppiCalibSV table (pt/eta/phi/mass/dlen/
#       dlenSig/pAngle/dxy/dxySig/chi2/ndof/ntracks), reusing
#       inclusiveCandidateSecondaryVertices (already reconstructed by
#       customiseForScoutingSecondaryCandidateVertices, just never exposed
#       as NanoAOD columns before).
#   (b) Run3ScoutingParticleToPackedCandidateProducer.cc (shared production
#       plugin) now also exposes dzToPV/dzSigToPV/runnerUpDzSig per
#       candidate -- the nearest vertex's raw dz/significance found by the
#       improved-vertex-association search, BEFORE the maxDzForPrimary
#       Assignment/maxDzSigForPrimaryAssignment window decides pass/fail,
#       plus the SECOND-best vertex's significance. (runnerUpDzSig -
#       dzSigToPV) is a margin: small means a PU-tier classification was a
#       close call against the leading vertex, large means unambiguous.
# Both land on ScoutingPuppiCalibTrackMatchedVtxAssocCand (what "final"
# uses) alongside the existing pvAssocQuality/puppiWeight_final columns, so
# a single production round lets the true b/tau-jet candidates already
# identified as CompatibilityDz-tier be cross-tabulated against svIdx>=0
# and the dz-significance margin to see which pattern actually dominates.
# Verified locally via a real (not just static-config) cmsRun smoke test
# before this submission -- see this session's transcript. Same nominal+
# final variant grid as v14, same referenceVariant=final; QCD/DY/WWW v14
# output is reused unchanged (this study is HHBBTauTau-specific).
# v16: ALL samples (user request, 2026-08-14) -- three changes on top of v15:
#   (a) New production tune "finalEtaCalibrated" (variants.py): replaces
#       "final"'s single flat central_MedEtaSF=0.6 with a 5-bin |eta|
#       profile (derive_eta_calibration.py's bisection fit), addressing the
#       eta-dependence dome found this session (PUPPI efficiency drops
#       toward |eta|~2.5, flat for plain/CHS). Config-only change (PuppiAlgo
#       already supports N |eta| sub-bins) -- does NOT include the SV/dz-
#       margin PU-tier rescue (sv_or_margin in the offline recompute tool),
#       which only exists in puppi_recompute.py, not PuppiProducer.cc, and
#       so can't be part of a real production tune yet (explicit user
#       decision: ship the deployable eta-segmentation now, implement the
#       rescue in C++ separately later). referenceVariant switched to
#       finalEtaCalibrated so puppiDiagnostics/alpha are captured against
#       the tune actually being shipped.
#   (b) jetPtMin lowered 20->5 (was already 20->10 as an intermediate,
#       offline-validated step) for ALL AK4 collections -- plain and CHS
#       too (scoutingToMiniAODDerivedCollections_cff.py, the SHARED file
#       also used by the main VVV production), not just PUPPI. Filtering
#       back up to whatever pT threshold an analysis actually needs is left
#       for offline, per user request -- this just stops discarding
#       genuinely-reconstructable jets at the NanoAOD level. Offline recompute
#       testing this session found no measurable fake-rate cost from 20->10
#       at any pT, including scanned down to 10-15 GeV; not separately
#       re-validated at the new 5 GeV floor before this submission.
#   (c) offlineProcessName=PAT: adds a full, independent offline (non-
#       scouting) PUPPI comparison -- _addOfflinePuppiComparison in
#       scoutingPuppiCalibration_cff.py reruns a stock/PF-default
#       PuppiProducer (puppiDiagnostics=True) on the input MiniAOD's own
#       genuine packedPFCandidates + offlineSlimmedPrimaryVertices (NOT the
#       scouting-derived reproductions this process defines under the same
#       names -- offlineProcessName pins every InputTag to avoid that
#       collision), exposing offline AK4 PUPPI jets (jetPtMin=5, no stored
#       offline AK4 PUPPI collection exists in standard MiniAOD -- slimmedJets
#       is CHS), per-candidate PUPPI weight + alpha (OfflineCand table), and
#       offline vertices (OfflinePV table) -- on top of the offline CHS(AK4)/
#       PUPPI(AK8) jet tables customiseScoutingNanoWithOfflineJets already
#       added. Required generalizing PuppiRawAlphaToValueMapProducer.cc
#       (2026-08-14) from a hardcoded reco::PFCandidateCollection to
#       edm::View<reco::Candidate> so the same plugin works on offline
#       pat::PackedCandidate too.
# Verified locally via a real (not static-config) cmsRun smoke test, 30
# events, referenceVariant=finalEtaCalibrated + offlineProcessName=PAT --
# all new branches populated, sane finite ranges, no NaNs (see this
# session's transcript). NOT separately smoke-tested per-sample (QCD/DY/WWW
# reuse the same config as HHBBTauTau) or at full grid scale before this
# submission -- watch the first jobs to land closely.
#
# v17: ALL samples (user request, 2026-08-14) -- ONE addition on top of
# v16, otherwise identical: two new per-candidate ValueMap columns,
# dzToLV/dzSigToLV (Run3ScoutingParticleToPackedCandidateProducer.cc, both
# vertex-scan sub-branches), wired onto every candidate table via
# _dzDiagnosticExtVars alongside the existing dzToPV/dzSigToPV/
# runnerUpDzSig. These capture vertex 0's (the leading vertex's) own
# dz-significance UNCONDITIONALLY, regardless of whether it actually won
# the per-candidate vertex-assignment scan -- unlike runnerUpDzSig (whoever
# came second, identity untracked), this lets a PU-tier candidate be
# rescued specifically when the LV was a close SECOND, not just when the
# call was ambiguous in some identity-agnostic sense. Motivated by a
# candidate-level validation this session (validate_lv_close_second.py):
# against the same offline-ground-truth proxy used throughout, the new
# (dzSigToLV - dzSigToPV) gap has HIGHER genuine-offline-PV purity than
# the old (runnerUpDzSig - dzSigToPV) margin at EVERY gap bin (e.g. tau,
# smallest-gap bin: 84.5% vs 64.5%) -- on a small local test file (2500
# events) made specifically to prove this out, since dzToLV/dzSigToLV
# don't exist in any prior CRAB production. A jet-level efficiency
# comparison at that same small scale was inconclusive (differences within
# ~1 statistical SEM on ~400 jets/bin) -- this v17 submission is what's
# needed to test the jet-level impact at real (CRAB-scale) statistics.
#
# Diagnostic-only, like v15/v16's dz/dzSig/svIdx additions before it: does
# NOT change the production PUPPI weight or tune (still finalEtaCalibrated,
# same central_MedEtaSF/jetPtMin/offline-comparison setup as v16 unchanged)
# -- the "sv_or_lv_close_second" rescue mechanism this diagnostic enables
# still only exists in the offline puppi_recompute.py tool
# (pu_tier_rescue_weight_lv_close_second), not in PuppiProducer.cc, so
# there is still no production PUPPI weight change to make here.
# No new keep-list entries needed in scoutingPuppiCalib_mc_cfg.py -- these
# are ExternalVariables on candidate table modules ALREADY kept (same
# pattern as v15's dzToPV/dzSigToPV/runnerUpDzSig addition).
# Verified via the SAME local cmsRun test that produced the candidate-level
# validation data (.scratch/lv_second_test.sh, 2500 events, 2 files,
# referenceVariant=finalEtaCalibrated + offlineProcessName=PAT) -- C++
# sanity-checked (dzSigToLV==dzSigToPV exactly when quality==7, always
# >=dzSigToPV when quality==5) before this submission.
# v18 (2026-08-27): the sv_or_margin PU-tier rescue is now genuinely wired
# into PuppiProducer.cc/PuppiContainer.cc (RecoObj::puTierRescueWeight;
# PuppiProducer's new usePUTierRescue/puTierRescueMarginCap/puTierRescueSvIdx/
# puTierRescueDzSigToPV/puTierRescueRunnerUpDzSig options), not just the
# offline puppi_recompute.py prototype -- see the scouting_puppi_recalibration
# memory for why this was deferred until now (the earlier offline-only test
# found ~54% recovery of an idealized efficiency ceiling but never measured
# the fake-rate cost of loosening PU-tier suppression elsewhere; this
# production is what finally measures both sides at once). New variant
# "finalEtaCalibratedPUTierRescue" (variants.py) added to DEFAULT_VARIANTS --
# picked up automatically by both customiseScoutingPuppiCalibrationNano
# (defaults to DEFAULT_VARIANTS when no explicit variant list given) and
# scoutingPuppiCalib_mc_cfg.py's keep-list loop (generic over
# DEFAULT_VARIANTS.items(), no manual keep-list change needed). Does NOT
# change referenceVariant (stays finalEtaCalibrated) -- the new variant
# doesn't need puppiDiagnostics=True, since its rescue is now real C++, not
# something puppi_recompute.py needs to reconstruct offline from raw alpha.
# Otherwise identical to v17 (same finalEtaCalibrated tune/jetPtMin=5/
# offline-comparison setup for every other variant). Verified via a local
# cmsRun smoke test (500 events, referenceVariant=finalEtaCalibratedPUTierRescue
# + offlineProcessName=PAT) before this submission: no exceptions (after
# fixing a real ValueMap product-identity bug caught by that same test --
# svIdx needed its own SV-association producer instance keyed to the
# track-matched candidate collection, not the base one), weight range
# [0,1] with no NaNs, PU-tier candidates rescued selectively (~11% nonzero,
# mean 0.05) and every non-PU-tier candidate's weight byte-identical to
# finalEtaCalibrated (confirming the patch touches only what it should).
# v19 (2026-10-26): two fixes found in the October review.
#  (a) JEC: CHS and PUPPI jets used the plain-PF AK4PFHLT/AK8PFHLT L1 offset,
#      which over-subtracts them (median response falls with pileup);
#      dropping L1 under-subtracts them (scouting PUPPI jets keep pileup).
#      L1FastJet now gets the scouting rho scaled by 0.70 (CHS) / 0.65 (PUPPI,
#      all variants), the values that make the response pileup-independent
#      in v18 QCD (SCOUTING_*_L1_RHO_SCALE in scoutingToMiniAODDerivedCollections_cff.py).
#  (b) PtMaxCharged 35 -> 4 GeV ("ptMax4", new production tune), from the
#      purity of the no-vertex charged bucket against offline PF candidates;
#      plus "ptMax4PUTier10" (PuppiProducer's new PtMaxChargedPUTier=10) to
#      measure the jet-level effect of also keeping high-pT PU-tagged
#      candidates. "final"/"finalEtaCalibrated" dropped from the grid;
#      "nominal" and "finalEtaCalibratedPUTierRescue" (old 35 GeV) kept for
#      comparison. referenceVariant -> ptMax4. Local cmsRun smoke test (300
#      HH->bbtautau events) clean; stored CHS/PUPPI pt reproduced exactly
#      from raw pt with the scaled rho.
# v20 (2026-10-28): v19 + the re-sorted primary vertex variants
# (addSortedPV=True: ptMax4SortedPV, ptMax4PUTier10SortedPV, CHS on the
# re-sorted vertices; ScoutingPrimaryVertexSorter with the offline track-jet
# score, see SORTED_PV_PROTOTYPE_VARIANTS in variants.py) plus the
# ScoutingPVSortedPVTrackJets/GenVtx vertex-truth tables. Local 4000-event
# runs: online vertex 0 > 300 um from the generator vertex in 23% of QCD
# HT-100to200 events (12% after re-sorting, offline PV 11%); PUPPI efficiency
# at 20-30 GeV there 0.858 -> 0.931 with a lower fake rate.
# Sites: explicit whitelist while ASO/FTS transfers from many dCache sites
# fail ("SOURCE [112] curl error (56)", see the resubmit history of v19).
# (CRAB submission was disabled when v20 went in: only DY/WWW reached CRAB, the
# other five samples ran on Slurm, ../slurm/run_calib_job.sh.)
# v21 (2026-10-29): post-vertex-fix PUPPI changes after the offline rescan of
# v20 (analysis/results/scan_v20_retune_*.py): new production tune
# "ptMax4Slope03" (MinNeutralPtSlope 0.015 -> 0.03, PUPPI L1 rho scale 0.37)
# + sorted-PV twin; "ptMax4" kept with its own L1 scale 0.59 (0.65 was derived
# for PtMaxCharged=35); "ptMax4PUTier10" dropped; PuppiContainer now applies
# the PU-tier rescue also at 2.0<|eta|<2.5 (all rescue variants).
# referenceVariant -> ptMax4Slope03. Local 4x2000-event QCD run clean.
# v22 (2026-11-02): check of the production configuration of 2026-10-30 on
# its own jets. Same samples, variants and sorted-PV twins as v21; changed:
# L1 rho scales from the v21 stored-jet k-scan (analysis/results/
# jec_kscan_stored.py), i.e. production SCOUTING_PUPPI_L1_RHO_SCALE 0.67
# (ptMax4 and ptMax4SortedPV, AK4 and AK8) and SCOUTING_CHS_L1_RHO_SCALE
# 0.66 (CHS and CHS sorted), and ptMax4Slope03 at its own crossing 0.43.
# referenceVariant -> ptMax4 (production tune again). The calibration
# config keeps the online vertex order for its baseline chain
# (sortPrimaryVertices=False default), so production = the *SortedPV twins.
VERSION = 'v22'
SUBMIT_ONLY = None  # all 7 samples
PYCFGPARAMS = ['referenceVariant=ptMax4', 'offlineProcessName=PAT', 'addSortedPV=True']
SITE_WHITELIST = ['T2_CH_CERN', 'T2_US_Purdue', 'T2_US_MIT', 'T2_US_UCSD', 'T2_US_Vanderbilt',
                  'T2_EE_Estonia', 'T2_FR_GRIF', 'T2_ES_IFCA']

if not args.resubmit and not args.report:
    for sample, dataset in mc_samples.items():
        if SUBMIT_ONLY and sample not in SUBMIT_ONLY:
            continue
        task_name = f'scoutingPuppiCalib_{sample}_{VERSION}'
        print(f'Configuring task: {task_name}  ({dataset})')

        cfg = config()
        cfg.General.requestName = task_name
        cfg.General.workArea = 'crab_projects'
        cfg.General.transferLogs = True

        cfg.JobType.pluginName = 'Analysis'
        cfg.JobType.psetName = '../test/scoutingPuppiCalib_mc_cfg.py'
        cfg.JobType.allowUndistributedCMSSW = True
        cfg.JobType.maxMemoryMB = 5000
        cfg.JobType.numCores = 2
        cfg.JobType.maxJobRuntimeMin = 2750
        if PYCFGPARAMS:
            cfg.JobType.pyCfgParams = PYCFGPARAMS

        cfg.Debug.extraJDL = ['+CMS_ALLOW_OVERFLOW=False']

        cfg.Data.inputDataset = dataset
        cfg.Data.outputDatasetTag = f'ScoutingPuppiCalib_{sample}_{VERSION}'
        cfg.Data.outLFNDirBase = '/store/user/jschulte/ScoutingPuppiCalibration/'
        cfg.Data.splitting = 'FileBased'
        cfg.Data.unitsPerJob = UNITS_PER_JOB
        cfg.Data.totalUnits = TOTAL_UNITS
        cfg.Data.ignoreLocality = True
        cfg.Data.publication = False

        cfg.Site.storageSite = 'T2_US_Purdue'
        cfg.Site.whitelist = SITE_WHITELIST

        if args.submit:
            try:
                crabCommand('submit', config=cfg)
            except Exception as exc:
                print(f"  can't submit ({exc}); task may already exist")

if args.resubmit:
    project_dirs = sorted(glob.glob(os.path.join('crab_projects', 'crab_scoutingPuppiCalib_*')))
    if not project_dirs:
        print('No existing CRAB projects found to resubmit.')
    for d in project_dirs:
        print(f'Resubmitting {d} ...')
        try:
            crabCommand('resubmit', dir=d, siteblacklist='T2_BR_UERJ,T2_US_Florida,T2_US_Wisconsin,T2_US_Caltech,T2_US_Nebraska')
        except Exception:
            print('  failed to resubmit, most likely there are no failed jobs')

if args.report:
    print('Reporting events processed for scouting-PUPPI-calibration CRAB tasks:')
    total_events = 0
    for sample in mc_samples:
        task_name = f'scoutingPuppiCalib_{sample}_{VERSION}'
        d = os.path.join('crab_projects', f'crab_{task_name}')
        if not os.path.isdir(d):
            print(f'  [{sample}] no CRAB project directory found ({d})')
            continue
        try:
            res = crabCommand('report', dir=d)
            events = res.get('eventsRead', 0)
            total_events += events
            print(f'  [{sample}] {events} events read')
        except Exception as exc:
            print(f'  [{sample}] report failed: {exc}')
    print(f'Total events read (all samples): {total_events}')

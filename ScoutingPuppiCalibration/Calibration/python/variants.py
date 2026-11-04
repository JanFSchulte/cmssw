"""Pure-python PUPPI parameter-variant grid, kept free of any CMSSW/FWCore
import so the analysis scripts (which don't need or want a full CMSSW
environment just to read this dict) can import it cheaply.

scoutingPuppiCalibration_cff.py imports DEFAULT_VARIANTS from here and turns
each entry into a puppi.clone() + _applyVariantParams(...) call; see that
module for how each key is interpreted.
"""

DEFAULT_VARIANTS = {
    # "puppiL1RhoScale" (any variant): rho scale for the variant's own PUPPI
    # L1FastJet JEC, default SCOUTING_PUPPI_L1_RHO_SCALE (production). Set
    # explicitly where a variant's settings leave a different amount of
    # pileup in the jets (analysis/results/derive_puppi_l1_scale_v20.py).
    "nominal":        {"puppiL1RhoScale": 0.65},
    #"coneSmall":      {"central_cone": 0.2, "forward_cone": 0.2},
    #"coneLarge":      {"central_cone": 0.6, "forward_cone": 0.6},
    #"rmsPtMinLoose":  {"central_rmsPtMin": 0.2, "forward_rmsPtMin": 1.0},
    #"neutralPtLoose": {"fwd_MinNeutralPt": [1.0, 1.2], "fwd_MinNeutralPtSlope": [0.05, 0.05]},
    #"neutralPtTight": {"fwd_MinNeutralPt": [2.5, 3.0], "fwd_MinNeutralPtSlope": [0.12, 0.12]},
    # All variants above keep useVertexAssociation=True, i.e. PuppiProducer
    # trusts the scouting candidate's pre-computed 3-way vtxass quality flag
    # (PVUsedInFit/PU/unassociated) and never reads DeltaZCut/
    # NumOfPUVtxsForCharged/UseFromPV2Recovery -- see PuppiProducer.cc
    # (fUseVertexAssociation branch, ~L200-216) vs the dz-threshold branch
    # those PUPPI-v15-tune parameters actually live in (~L297+, only reached
    # when useVertexAssociation=False). "nominal" et al. therefore run v15's
    # cone/rmsPtMin/MinNeutralPt parameters but NOT v15's actual charged-
    # candidate categorization logic. vtxAssocOff switches that off so
    # PuppiProducer derives its own categorization from the packed
    # candidate's real dz()/fromPV(), which Run3ScoutingParticleToPacked
    # CandidateProducer already populates.
    #
    # useFromPVLooseTight=True is required alongside it, not optional: a
    # 300-event local smoke test with useVertexAssociation=False alone showed
    # charged PUPPI weights collapsing to ~1 for nearly everything (mean 0.95
    # vs nominal's 0.23) and jet multiplicity roughly doubling -- i.e. charged
    # pileup rejection was effectively disabled. Root cause, traced in
    # PuppiProducer.cc: the dz/pT gates that would normally catch PU-vertex-
    # associated charged candidates only engage at |eta|>=EtaMinUseDeltaZ=2.4
    # or pT>PtMaxCharged=20 GeV (Puppi_cff.py defaults) -- both essentially
    # never true for scouting's |eta|<2.5, mostly-soft constituents -- so
    # candidates fall through to the same default (id=0) as neutrals instead
    # of being hard-vetoed. UseFromPVLooseTight=True closes that gap: it maps
    # fromPV()==PVLoose (candidates associated to a PU vertex, i.e. vtxIdx>0
    # in Run3ScoutingParticleToPackedCandidateProducer.cc) to a hard PU veto
    # (id=2), and fromPV()==PVTight (unassociated candidates -- pvKey defaults
    # to 0 there, which is what makes them read as PVTight rather than PVLoose)
    # to a hard LV keep (id=1), independent of eta/pT. That's the closest
    # CHS-like binary categorization obtainable from the 3-tier vtxass flag
    # via the useVertexAssociation=False code path -- still coarser than
    # v15's real multi-tier |dz|<0.2/0.3cm thresholds (no ranked-PU-vertex
    # info exists upstream to support that), but no longer structurally
    # broken.
    #"vtxAssocOff":    {"useVertexAssociation": False, "useFromPVLooseTight": True},
    # vtxAssocImproved probes a *different* fix at a *different* layer than
    # vtxAssocOff: instead of changing which PuppiProducer branch reads the
    # existing (broken) vtxass quality flag, it changes what goes into that
    # flag in the first place. Traced in Run3ScoutingParticleToPackedCandidate
    # Producer.cc (useImprovedVertexAssociation flag, default off/unused by
    # every other variant and by the production CHS/plain jets): the raw
    # Run3ScoutingParticle::vertex() index that vtxass is built from
    # (HLTScoutingPFProducer.cc) is a 100-micron 3D position match between the
    # PF candidate's *stored* vertex point and the scouting vertex positions --
    # for charged candidates that stored point is the track's helix reference
    # point near the beamline (PFAlgo.cc), which essentially never coincides
    # with a reconstructed vertex position. Result, measured on the full v2
    # CRAB sample: 56% of ALL charged candidates (17.2M/30.7M) get dumped into
    # "unassociated" (NotReconstructedPrimary) by this accident, not because
    # they're actually incompatible with every vertex. useImprovedVertexAssoc
    # -iation redoes the LV/PU/unassociated split from a genuine per-vertex dz
    # scan (particle.dz()/dzsig(), which -unlike vertex()- really is a
    # trk->dz() against the leading vertex) using the same linear
    # dz(otherVertex)=dz(vertex0)-Delta_z approximation pat::PackedCandidate::
    # dz(ipv) itself relies on, mirroring CommonTools/RecoAlgos/
    # PrimaryVertexAssignment's dz+dzSig window test. Left at
    # useVertexAssociation's True default deliberately: the point of this
    # variant is to test whether PuppiProducer's simple, standard
    # useVertexAssociation=True branch (PuppiProducer.cc ~L200-216) works fine
    # for scouting once the vtxass flag it trusts is actually trustworthy, so
    # no useFromPVLooseTight workaround should be needed here.
    #"vtxAssocImproved": {"improvedVertexAssociation": True},
    # vtxAssocTrackMatched probes a refinement of the *same* fix
    # vtxAssocImproved applies, replacing its one remaining approximation.
    # vtxAssocImproved's nearest-vertex-in-dz scan still has to approximate
    # dz to any vertex other than 0 with a z-only linear shift, because
    # Run3ScoutingParticle only ever persists dz()/dzsig() against vertex 0 --
    # no per-vertex info survives to the converter for that value alone.
    # But Run3ScoutingParticleToPackedCandidateProducer.cc *already* consumes
    # a second collection ("tracks", reco::Track, built by
    # Run3ScoutingTrackToRecoTrackProducer from Run3ScoutingTrackCollection)
    # to embed track details (hasTrackDetails()/covariance/hit counts) via a
    # kinematic (eta/phi/pT) nearest-neighbor match -- confirmed traced to the
    # same underlying tracks (hltPFMuonMerging feeds both hltLightPFTracks,
    # source of the PF candidates behind Run3ScoutingParticle, and
    # hltScoutingTrackPacker, source of Run3ScoutingTrack, in the production
    # HLT menu). Those matched reco::Track objects are full, real tracks
    # (pat::makeRecoTrack sets reference point + momentum + covariance from
    # the persisted helix), so useTrackMatchedVertexAssociation reuses that
    # existing match (no new join) to call the track's own
    # dz(Point)/dxy(Point)/dzError() -- CMS's standard closest-approach
    # formula (DataFormats/TrackReco/TrackBase.h), honoring the vertex's full
    # (x,y,z) position -- for every candidate vertex in the same nearest-
    # vertex-in-dz scan vtxAssocImproved already does, instead of the z-only
    # shift. Falls back to vtxAssocImproved's linear-shift behavior whenever
    # no confident track match exists for a given candidate.
    #"vtxAssocTrackMatched": {"improvedVertexAssociation": True, "trackMatchedVertexAssociation": True},
    # "optimized": the recalibrated central-region operating point from the
    # v5/v6 offline recalibration scans (see the scouting_puppi_recalibration
    # memory / ScoutingPuppiCalibration/Calibration/analysis/results/
    # v5_detailed_scan_summary.md for the full derivation): MedEtaSF 1.0->0.5
    # recovers ~15% relative response bias and ~4% relative resolution for
    # only ~+6% relative fake-rate cost (confirmed at full v5 statistics,
    # 6.19M events); MinNeutralPtSlope 0.015->0.01 compounds additively on
    # top of that with no interaction. RMSEtaSF/MinNeutralPt are left at PF
    # defaults (1.0/0.2) -- neither was a useful lever in the scans. This is
    # now the production default (referenceVariant in
    # customiseScoutingPuppiCalibrationNano) -- "nominal" (true PF/stock
    # defaults) and "vtxAssocTrackMatched" are kept alongside it so future
    # validation can still compare against the un-recalibrated baseline.
    #"optimized": {"central_MedEtaSF": 0.5, "central_MinNeutralPtSlope": 0.01},
    # "chargedV15": ports PUPPI v15's (DP-2021/001) charged-particle
    # protections into PuppiProducer.cc's fUseVertexAssociation branch
    # (patched this session -- see the "v15-style protection" comments at
    # PuppiProducer.cc's PU-associated/unassociated cases), instead of
    # collapsing to id=0 (neutral) whenever scouting's coarser HLT
    # track-to-vertex matching produces no association at all -- measured on
    # the v7 DY sample: 65% of ALL charged candidates, still 13-16% above
    # 20-50 GeV, have pvAssocQuality=NotReconstructedPrimary and were getting
    # PUPPI-suppressed (mean weight 0.43-0.56) despite often being genuine LV
    # tracks, not pileup. Two knobs, both reused directly from v15's own
    # config surface (no new C++ parameters):
    #  - UseFromPV2Recovery/PtMinForFromPV2Recovery (True/4. GeV) are
    #    *already* inherited unconditionally from _stockPuppi (Puppi_cff.py)
    #    by every variant above once PuppiProducer.cc is rebuilt with the
    #    patch -- this is the soft pT floor for unassociated candidates.
    #  - ptMaxCharged=20 (-> PtMaxCharged) is NOT inherited (stock default is
    #    -1/disabled) and applied only here, to isolate its incremental
    #    effect on top of the FromPV2Recovery floor everyone else already
    #    gets: unconditionally keep any charged candidate above 20 GeV as LV
    #    regardless of what the (possibly wrong) vertex fit concluded, for
    #    both the PU-associated and fully-unassociated cases.
    # Combined with "optimized"'s MedEtaSF/slope recalibration since that's
    # the production default and the two fixes target independent failure
    # modes (neutral suppression vs. charged mis-categorization).
    #
    # RESULT (v8 CRAB validation, full stats): AK8 jet response/resolution/
    # efficiency and softdrop mass were essentially unchanged vs "optimized"
    # (jets are local pT sums, so mis-recovered candidates roughly average
    # out). But hadronic recoil response got measurably WORSE than
    # "optimized", not better -- e.g. u_par/z_pt at low Z pT dropped from
    # 0.314 (optimized) to 0.231 (chargedV15); even "optimized"/"nominal"
    # themselves got worse than their OWN v7 numbers, since UseFromPV2Recovery
    # is unconditionally inherited by every variant post-patch, not just this
    # one. Root cause: this variant (like "optimized") uses the UNFIXED base
    # vertex association (candSrcMod="packedPFCandidates", see
    # customiseForScoutingPuppiCalibration) -- 65% of ALL charged candidates
    # are "unassociated" there, mostly a mislabeling artifact of the same
    # particle.vertex()-based bug vtxAssocTrackMatched/vtxAssocImproved were
    # built to fix (see their comments below), NOT genuinely ambiguous
    # candidates. v15's PtMinForFromPV2Recovery=4GeV/PtMaxCharged=20GeV
    # thresholds were tuned offline for "unassociated" as a rare edge case;
    # applied here to a majority-population, bug-driven "unassociated"
    # bucket, they recover far more genuine pileup than genuine LV, net
    # negative for MET/recoil despite being neutral for jets. Kept for
    # reference/comparison; do not use as production default -- see
    # "chargedV15TrackMatched" below for the corrected combination.
    #"chargedV15": {"central_MedEtaSF": 0.5, "central_MinNeutralPtSlope": 0.01, "ptMaxCharged": 20.},
    # "chargedV15TrackMatched": the corrected follow-up to "chargedV15" --
    # combines the SAME v15-style charged-particle patch with
    # vtxAssocTrackMatched's fixed vertex association (improvedVertexAssociation
    # + trackMatchedVertexAssociation) instead of the base/broken one, so the
    # "unassociated" bucket the patch's FromPV2Recovery/PtMaxCharged knobs
    # operate on is the genuinely-ambiguous ~6% (measured on v8 DY, track-
    # matched packedPFCandidatesTrackMatchedVtxAssoc's pvAssocQuality
    # distribution) instead of the bug-driven ~65% "chargedV15" (base
    # association) operates on -- much closer to what v15's own thresholds
    # were actually tuned against offline. This is the real test of whether
    # v15-style charged-particle handling helps scouting recoil once the
    # upstream vertex-association bug is no longer confounding it.
    #"chargedV15TrackMatched": {
    #    "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
    #    "central_MedEtaSF": 0.5, "central_MinNeutralPtSlope": 0.01, "ptMaxCharged": 20.,
    #},
    # RESULT (v9 CRAB, in flight) + a second, deeper look this session:
    # PuppiProducer.cc's fUseVertexAssociation branch was patched again --
    # (a) the PU-associated (quality=5) rescue is REMOVED entirely: a
    # proxy-truth check (cross-referencing quality=0/5 candidates in the base
    # association against the SAME index-aligned candidates' categorization
    # in the track-matched/fixed association -- no MC-truth vertex-origin
    # link exists for scouting, but the two associations are built from the
    # identical recoCands collection/order, confirmed via pt/eta/phi
    # allclose, so this is a solid proxy) found quality=5 candidates are
    # ~99.9-100% genuinely PU at every pT tested up to >100 GeV -- v15's
    # underlying "high-pT PU tag is usually a mismeasured LV track"
    # assumption is simply false for scouting's dz-to-a-specific-vertex
    # signal, so there is no PtMaxCharged threshold that helps there; (b) the
    # separate UseFromPV2Recovery/PtMinForFromPV2Recovery=4GeV floor for the
    # unassociated case is REMOVED (it was unconditionally inherited by
    # EVERY variant, silently regressing "nominal"/"optimized"'s own recoil
    # response too, not just chargedV15's) -- PtMaxCharged is now the sole,
    # per-variant recovery knob for that case. Same proxy-truth method,
    # applied to the unassociated (quality=0) bucket specifically: purity
    # (P(genuinely LV)) is ~28% at low pT, ~42% at v15's own 4 GeV default
    # (worse than a coin flip), crosses 50% around 8-10 GeV, and only
    # reaches a reasonably safe ~68-78% in the 30-100 GeV range -- so
    # ptMaxCharged=35 below is a genuinely calibrated choice for scouting,
    # not a reused offline number. "chargedV15Calibrated"/
    # "chargedV15TrackMatchedCalibrated" test this threshold against both
    # vertex-association methods; "chargedV15"/"chargedV15TrackMatched"
    # above are kept unchanged (still ptMaxCharged=20) as their own
    # before/after data point under the same code fix -- and "nominal"/
    # "optimized"/"vtxAssocTrackMatched" (ptMaxCharged defaults to -1/off)
    # now get NO charged-particle recovery at all post-fix, i.e. they
    # revert to their original pre-v8-patch recoil behavior, since the
    # regression-causing "free" FromPV2Recovery floor is gone.
    #"chargedV15Calibrated": {"central_MedEtaSF": 0.5, "central_MinNeutralPtSlope": 0.01, "ptMaxCharged": 35.},
    #"chargedV15TrackMatchedCalibrated": {
    #    "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
    #    "central_MedEtaSF": 0.5, "central_MinNeutralPtSlope": 0.01, "ptMaxCharged": 35.,
    #},
    # "final": the locked-in production operating point (2026-08-12), chosen
    # from the v13 full-statistics joint MedEtaSF x MinNeutralPtSlope scan
    # (coarse {0.5-0.8}x{0.005-0.015} + a finer {0.30-0.60}x{0.0025-0.0075}
    # follow-up, see the scouting_puppi_recalibration memory) run on top of
    # chargedV15TrackMatchedCalibrated's fixed vertex association (trackMatched)
    # + calibrated ptMaxCharged=35 charged-candidate recovery. MedEtaSF=0.6/
    # slope=0.015 was picked over the scan's own MedEtaSF=0.5/slope=0.005-0.01
    # "best" point after inspecting the efficiency-vs-pT turn-on curves (most
    # informative in the 20-50 GeV range) -- same charged-candidate handling
    # as chargedV15TrackMatchedCalibrated, just the recalibrated MedEtaSF/slope
    # values. This is now the sole production PUPPI variant kept alongside
    # "nominal" (true PF/stock defaults, kept as the un-recalibrated baseline
    # for comparison) -- see submit_scoutingPuppiCalib.py's v14 changelog for
    # why every other variant above was trimmed from the production grid.
    # Dropped from the grid in v19 (superseded by the eta-calibrated tunes).
    #"final": {
    #    "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
    #    "central_MedEtaSF": 0.6, "central_MinNeutralPtSlope": 0.015, "ptMaxCharged": 35.,
    #},
    # "finalEtaCalibrated": v16 production tune (2026-08-14), on top of
    # "final"'s same vertex-association fix (trackMatched) + ptMaxCharged=35.
    # Replaces "final"'s single FLAT central_MedEtaSF=0.6 with a 5-bin |eta|
    # profile, data-derived via derive_eta_calibration.py (bisection: for
    # each 0.5-wide |eta| bin, find the MedEtaSF that brings that bin's mean
    # id==0 chi2-weight up to match the best-performing [0,0.5) bin's own
    # value under the flat 0.6 tune) -- see the eta-dependence dome found
    # this session (PUPPI efficiency drops toward |eta|~2.5, flat for
    # plain/CHS; only ~20% explained by forward-algo-boundary leakage).
    # The two outermost bins (|eta|>=1.5) were UNBRACKETED under pure
    # bisection -- even medEtaSF->0 couldn't fully reach the target there,
    # a genuine ceiling on this lever alone -- so they're clamped to 0.35,
    # the fake-rate-validated floor from the earlier full-stats MedEtaSF
    # scans (scouting_puppi_recalibration memory), not extrapolated to an
    # unvalidated near-zero SF. minNeutralPtSlope stays FLAT at 0.015
    # (unchanged from "final") -- only central_MedEtaSF was eta-segmented
    # in the offline validation this profile is based on.
    #
    # Does NOT include the SV-association/dz-margin PU-tier rescue
    # (sv_or_margin in the offline recompute tool) -- see
    # "finalEtaCalibratedPUTierRescue" below, which adds it on top of this
    # same eta-calibrated tune, now that the C++ side exists (2026-08-25).
    # Dropped from the grid in v19 (superseded by finalEtaCalibratedPUTierRescue).
    #"finalEtaCalibrated": {
    #    "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
    #    "central_eta_edges": [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
    #    "central_MedEtaSF": [0.60, 0.56, 0.36, 0.35, 0.35],
    #    "central_MinNeutralPtSlope": 0.015,
    #    "ptMaxCharged": 35.,
    #},
    # "finalEtaCalibratedPUTierRescue" (2026-08-25): "finalEtaCalibrated" +
    # the sv_or_margin PU-tier rescue, now genuinely wired into
    # PuppiProducer.cc/PuppiContainer.cc (RecoObj::puTierRescueWeight;
    # PuppiProducer's new usePUTierRescue/puTierRescueMarginCap/
    # puTierRescueSvIdx/puTierRescueDzSigToPV/puTierRescueRunnerUpDzSig
    # options), not just the offline puppi_recompute.py prototype it
    # mirrors. Blends id==2 (PU-tier, CompatibilityDz) charged candidates
    # toward the same continuous chi2-based weight id==0 candidates get,
    # per-candidate, by max(sv_rescue, margin_rescue): sv_rescue=1 if the
    # candidate is a genuine secondary-vertex daughter (svIdx>=0, from
    # ScoutingCandidateSVAssociationProducer); margin_rescue in [0,1] from
    # how ambiguous the dz-based vertex call was (runnerUpDzSig-dzSigToPV
    # vs puTierRescueMarginCap). See puppi_recompute.py's
    # pu_tier_rescue_weight_sv/_margin for the offline derivation and the
    # scouting_puppi_recalibration memory for why this was deferred until
    # now: the earlier offline-only test found ~54% recovery of an
    # idealized ceiling (jet efficiency side) but never measured the
    # fake-rate cost of loosening PU-tier suppression elsewhere -- this
    # variant exists so a real CRAB production can finally measure both
    # sides at once, not just the efficiency side.
    "finalEtaCalibratedPUTierRescue": {
        "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
        "central_eta_edges": [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
        "central_MedEtaSF": [0.60, 0.56, 0.36, 0.35, 0.35],
        "central_MinNeutralPtSlope": 0.015,
        "ptMaxCharged": 35.,
        "usePUTierRescue": True,
        "puTierRescueMarginCap": 5.0,
        "puppiL1RhoScale": 0.65,
    },
    # "ptMax4" (2026-10-26): finalEtaCalibratedPUTierRescue with PtMaxCharged
    # 35 -> 4 GeV, the production tune from v19 on. The 35 GeV threshold came
    # from a purity curve measured on the ONLINE-index "unassociated" bucket
    # with the dz scan as reference. Re-measured on the bucket actually left
    # after the dz scan, against the offline PF candidate of the same track
    # (v18 QCD + HH->bbtautau): P(LV) ~0.58 at 3-3.5 GeV, ~0.68 at 3.5-4,
    # ~0.84 at 4-4.5, >0.92 above 5 GeV -> 4 GeV.
    # Production again from 2026-10-30 (after the v21 ptMax4Slope03 detour),
    # so no own L1 rho scale: production's SCOUTING_PUPPI_L1_RHO_SCALE (0.67,
    # from the v21 stored jets; v21 itself ran this variant at 0.59, v19/v20
    # at 0.65).
    "ptMax4": {
        "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
        "central_eta_edges": [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
        "central_MedEtaSF": [0.60, 0.56, 0.36, 0.35, 0.35],
        "central_MinNeutralPtSlope": 0.015,
        "ptMaxCharged": 4.,
        "usePUTierRescue": True,
        "puTierRescueMarginCap": 5.0,
    },
    # "ptMax4Slope03" (2026-10-29): "ptMax4" with a neutral pT floor slope of
    # 0.03 per vertex instead of 0.015. Production for the v21 calibration
    # production only (with L1 rho scale 0.37). The offline rescan on v20
    # had predicted -7 to -11% fake rate at pileup above 60; the v21 stored
    # jets show the opposite: at equal real-jet yield above threshold, 12-18%
    # MORE fake jets than ptMax4 (QCD, growing with pileup), 1-2% worse
    # resolution below 40 GeV, ~1% better recoil resolution. L1 rho scale
    # 0.43 from the v21 stored-jet k-scan (jec_kscan_stored.py: 0.431 at gen
    # pT 20-40, 0.441 on the re-sorted vertices).
    "ptMax4Slope03": {
        "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
        "central_eta_edges": [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
        "central_MedEtaSF": [0.60, 0.56, 0.36, 0.35, 0.35],
        "central_MinNeutralPtSlope": 0.03,
        "ptMaxCharged": 4.,
        "usePUTierRescue": True,
        "puTierRescueMarginCap": 5.0,
        "puppiL1RhoScale": 0.43,
    },
    # "ptMax4PUTier10" (2026-10-26): "ptMax4" + keep charged candidates the
    # dz scan assigns to a PU vertex as LV above 10 GeV (PuppiProducer's new
    # PtMaxChargedPUTier). Same offline-reference check: these are P(LV)
    # ~0.52 at 6-7 GeV, ~0.72 at 9-10, ~0.85 at 12-15, ~0.92 at 15-20 GeV --
    # not ~100% PU as an earlier, circular (dz scan vs dz scan) check
    # concluded. Dropped 2026-10-29: on the re-sorted vertices (v20) it no
    # longer adds efficiency for light-quark/gluon jets (QCD HT-100to200 at
    # 15-20 GeV: 0.9587 vs 0.9586) but raises the fake rate by 11-19%; it
    # only helped b-jets by ~0.5 pt, i.e. most of its earlier gain came from
    # events with the wrong vertex 0.
    #"ptMax4PUTier10": {
    #    "improvedVertexAssociation": True, "trackMatchedVertexAssociation": True,
    #    "central_eta_edges": [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
    #    "central_MedEtaSF": [0.60, 0.56, 0.36, 0.35, 0.35],
    #    "central_MinNeutralPtSlope": 0.015,
    #    "ptMaxCharged": 4.,
    #    "ptMaxChargedPUTier": 10.,
    #    "usePUTierRescue": True,
    #    "puTierRescueMarginCap": 5.0,
    #},
}


# Signal-vertex re-ranking prototype (2026-10-28), NOT in DEFAULT_VARIANTS:
# "ptMax4" with the scouting vertices re-sorted by ScoutingPrimaryVertexSorter
# (PhysicsTools/PatFromScouting) before the candidate association, so vertex
# 0 -- the vertex CHS and PUPPI treat as the signal vertex -- is chosen by the
# offline physics-object score ("trackJets": anti-kT 0.4 track-jet pT^2,
# lepton pT^2, track MET, pT-error-scaled tracks) or by plain charged sum
# pT^2 ("sumPt2"), instead of taking the online vertex 0. Motivation: low-pT
# PUPPI jet losses in v19 are strongly event-correlated (both of two 20-60 GeV
# QCD jets lost 10x more often than independent losses would give) and ~5% of
# DY events have both Z muons off vertex 0. Enable with the test config's
# prototypeSortedPV=True (these variants only) or addSortedPV=True (on top of
# DEFAULT_VARIANTS, v20). Local 4000-event runs (2026-10-28): vertex 0 within
# 300 um of the generator vertex 77->88% (QCD HT-100to200), 92->98% (DY with
# a Z); sumPt2 was worse than trackJets in every sample and is dropped. A
# score-ratio or score-difference guard on the switch did not help.
# Re-tested on full v21 statistics (2026-11-02, analysis/results/
# sortedpv_guard_scan.py, _subsets.py, _mva.py; logs in results/v21/): a
# ratio guard (switch only if score > R x online vertex 0's) at R = 1.5 gains
# +0.01 to +0.17 points of right vertex 0 (HH +0.17, DY with a Z +0.09) but
# costs 1.2 points in QCD HT-100to200; the best possible guard on everything
# the sorter knows (both scores, |dz|, nVertices, online rank; calibrated BDT)
# gains <= 0.4 points (HH, DY) at no QCD cost. Not worth a production change.
SORTED_PV_PROTOTYPE_VARIANTS = {
    "ptMax4SortedPV": dict(DEFAULT_VARIANTS["ptMax4"], sortedPrimaryVertex="trackJets"),
    "ptMax4Slope03SortedPV": dict(DEFAULT_VARIANTS["ptMax4Slope03"], sortedPrimaryVertex="trackJets"),
}

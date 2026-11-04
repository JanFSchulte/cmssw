"""Offline reproduction of PuppiAlgo::compute() + PuppiProducer.cc's post-
processing, from the raw per-candidate diagnostics
(puppiRawAlpha/puppiAlphaMed/puppiAlphaRms) exposed by
PuppiRawAlphaToValueMapProducer, so MedEtaSF/RMSEtaSF/MinNeutralPt/
MinNeutralPtSlope can be re-scanned entirely offline without rerunning
PuppiProducer.

Traced directly from CommonTools/PileupAlgos/{src/PuppiAlgo.cc,
src/PuppiContainer.cc, plugins/PuppiProducer.cc} (CMSSW_16_1_0_pre4) and
Run3ScoutingParticleToPackedCandidateProducer.cc's baseline (non-improved)
vtxass/quality assignment.

REGION-AWARE (v6 data only): CRAB v5's PuppiRawAlphaToValueMapProducer had a
bug where every candidate's rawAlpha was read from the CENTRAL block
regardless of its own eta -- meaningless for forward (|eta|>=2.5) candidates
(wrong cone/rmsPtMin), which is why this module used to be central-only and
puppi_refit.py hard-overrode forward candidates' weight with the stored
puppiWeight_nominal instead of recomputing them. Fixed in
PuppiRawAlphaToValueMapProducer.cc (etaBoundaries parameter) for v6 --
rawAlpha now correctly reflects each candidate's own region. alphaMed/
alphaRms were ALWAYS correctly per-candidate-region (PuppiContainer::
calculatePuppiWeights fills them from fPuppiAlgo[pPupId].median()/.rms(),
already region-specific), so only rawAlpha needed the production fix; this
module's job is entirely on the analysis side, to correctly UN-scale that
already-SF-scaled alphaMed/alphaRms before applying a hypothetical new SF
(see recompute_weight's med/rms lines below).

Puppi_cff.py's production "algos" VPSet has 2 top-level entries: central
(|eta|<2.5, MedEtaSF=1.0/RMSEtaSF=1.0/MinNeutralPt=0.2/MinNeutralPtSlope=
0.015) and forward (a single PuppiAlgo object internally covering both
2.5<=|eta|<3.0, MedEtaSF=0.90/RMSEtaSF=1.20/MinNeutralPt=1.7/
MinNeutralPtSlope=0.08, and |eta|>=3.0, MedEtaSF=0.75/RMSEtaSF=0.95/
MinNeutralPt=2.0/MinNeutralPtSlope=0.08 -- see PuppiRawAlphaToValueMapProducer.cc's
own comment for why cone/rmsPtMin, and hence rawAlpha itself, don't
distinguish these two forward sub-bins even though MedEtaSF/RMSEtaSF/
MinNeutralPt do). In practice essentially all real scouting candidates that
reach the forward block sit in the first sub-bin (2.5-3.0) -- confirmed on
v6 data, max observed |eta| is exactly 3.0 -- so a forward parameter scan
only meaningfully probes that sub-bin; the second sub-bin's current values
are still applied correctly (for un-scaling only) to any candidate that
happens to have |eta|>=3.0, there just aren't real ones to calibrate against.

id-assignment reconstruction (PuppiProducer.cc:200-216, fUseVertexAssociation
branch, vertexAssociationQuality threshold default=0 so it never gates):
  charge==0                      -> id=0 (neutral, always goes through compute())
  pvAssocQuality==0  (NotReconstructedPrimary) -> id=0 (unassociated)
  pvAssocQuality==5  (CompatibilityDz)         -> id=2 (PU, baseline vtxass's
                                                   only "associated to a
                                                   non-leading vertex" tier)
  pvAssocQuality==7  (UsedInFitTight)          -> id=1 (PV, baseline vtxass's
                                                   only "associated to vtx 0" tier)
This 3-value-only correspondence was confirmed empirically against the CRAB
v4 candidate_weight_summary.txt (id=1/id=2 buckets have mean/median exactly
1.0/0.0 respectively, matching the fApplyCHS hard override) and is safe
because the baseline (pre-fix) vtxass producer only ever emits these three
quality codes for charged candidates.

weight formula (PuppiAlgo.cc:183-216, PuppiContainer.cc:298-330), central
block only (fNAlgos=1, fAlgoId=5, useExp=False so no external chi2 term,
puppiNoLep not used so id==3 never occurs):
  id==1                     -> weight = 1                         (CHS override)
  id==2                     -> weight = 0                         (CHS override)
  id==0:
    if event has NO id==2 candidate with |eta|<EtaMaxExtrap(2.0) that event:
      soft_w = 1            # PuppiAlgo::compute()'s "if (fNCount[i0]==0)
                             # return 1." -- the reference alpha distribution
                             # (built ONLY from id==2/PU-tagged candidates,
                             # PuppiAlgo.cc:100-103) is empty, so compute()
                             # bails out and returns 1 UNCONDITIONALLY for
                             # every id==0 candidate that event, regardless of
                             # its own alpha. Confirmed via direct C++ debug
                             # instrumentation: this triggers far more often
                             # for `nominal` specifically than one might
                             # expect, because nominal's OWN broken vtxass
                             # (see scouting_vertex_association_bug memory)
                             # starves the id==2 population that fNCount
                             # counts -- the same root bug motivating
                             # vtxAssocImproved also explains why nominal's
                             # weights are hard to reproduce from alpha alone.
    else:
      med = alphaMed_stored * (MedEtaSF_new / 1.0)   # stored already carries
      rms = alphaRms_stored * (RMSEtaSF_new / 1.0)   # the CURRENT central SF=1.0
      pVal = rawAlpha if rawAlpha != 0 else med       # algoId==5 zero-substitution
      chi2 = (pVal-med)*|pVal-med| / rms**2
      soft_w = chisquared_cdf(chi2, ndof=1)
    weight = soft_w
    if weight*pt < MinNeutralPt_new + MinNeutralPtSlope_new*nPUProxy:
      weight = 0                                    # "Basic Cuts" neutral-pt floor,
                                                       # applies to ANY id==0 candidate,
                                                       # not just true neutrals, and
                                                       # still applies even in the
                                                       # fNCount==0/soft_w=1 case above
    if pt>20 and |pdgId|==22 and |eta|<2.5: weight = 1   # PtMaxPhotons protection
    if weight < 0.01: weight = 0                    # MinPuppiWeight

KNOWN APPROXIMATION: nPUProxy should be the number of good reconstructed
vertices PuppiProducer counted that event (vtxNdofCut=4, vtxZCut=24cm) --
this was never saved as a branch (the alpha-diagnostics design in the prior
session missed this dependency). Empirically fit (puppi_refit.py) against
stored puppiWeight_nominal on the id0/raw!=0/has-PU-reference population:
0.5*Pileup_nPU matches to 97.7% (weighted-pT ratio 0.99) -- much better than
the originally-assumed Pileup_nPU+1 (77.7% match, ratio 0.85, systematically
too large -- HLT reconstructed-vertex efficiency is well below 100%, so
roughly half the true MC pileup-interaction count is a much closer estimate
of the actual reconstructed-vertex count than "true count + 1"). Still an
approximation, not exact -- treat fitted MinNeutralPt/MinNeutralPtSlope
values with appropriate caution.
"""

import awkward as ak
import numpy as np
from scipy.stats import chi2 as _chi2dist

PV_QUALITY_UNASSOCIATED = 0
PV_QUALITY_PU = 5   # CompatibilityDz
PV_QUALITY_PV = 7   # UsedInFitTight

MIN_PUPPI_WEIGHT = 0.01
PT_MAX_PHOTONS = 20.0
ETA_MAX_PHOTONS = 2.5

# Current production forward-region defaults (Puppi_cff.py), by sub-bin:
# [2.5<=|eta|<3.0, |eta|>=3.0]. Needed to UN-scale the already-SF-scaled
# alphaMed/alphaRms before applying a hypothetical new forward SF -- see
# module docstring.
FWD_ETA_BOUNDARY = 3.0
CURRENT_FWD_MED_SF = (0.90, 0.75)
CURRENT_FWD_RMS_SF = (1.20, 0.95)
CURRENT_FWD_MIN_NEUTRAL_PT = (1.7, 2.0)
CURRENT_FWD_MIN_NEUTRAL_PT_SLOPE = (0.08, 0.08)


def pu_tier_rescue_weight_sv(sv_idx):
    """Binary per-candidate rescue weight (0 or 1) for id==2 (PU-tier)
    candidates: 1 (full rescue -- routed through the same soft-alpha path as
    id==0) if the candidate is a genuine secondary-vertex daughter
    (svIdx>=0, see ScoutingCandidateSVAssociationProducer.cc), else 0 (keep
    the hard zero). Motivated by check_pu_tier_source.py's finding that
    ~30% of PU-tier candidates near true b-jets ARE genuine SV daughters,
    and that they are classified as PU CONFIDENTLY (high dz-significance
    margin vs the runner-up vertex), not marginally -- i.e. dz-window/margin
    tuning alone cannot recover this population, only SV-awareness can.
    """
    return ak.where(sv_idx >= 0, 1.0, 0.0)


def pu_tier_rescue_weight_margin(dzSigToPV, runnerUpDzSig, margin_cap=5.0):
    """Continuous per-candidate rescue weight in [0,1] for id==2 (PU-tier)
    candidates, based on how AMBIGUOUS the dz-based PV-vs-PU vertex call
    was -- a compromise between rescue_pu_tier's all-or-nothing choice.

    margin = runnerUpDzSig - dzSigToPV: how much more compatible the WINNING
    (assigned) vertex was than the runner-up, in dz-significance units.
    margin<=0 (a near-tie between the two best vertices) -> weight=1 (treat
    as fully as ambiguous as an id==0 candidate); margin>=margin_cap
    (confident, well-separated call) -> weight=0 (keep the hard zero);
    linear ramp in between. Candidates with no valid runner-up (single
    reconstructed vertex that event, margin undefined/NaN) get weight=0 --
    i.e. no rescue, matching production's existing behavior for those events
    since there's no genuine ambiguity to hedge against.
    """
    margin = runnerUpDzSig - dzSigToPV
    frac = 1.0 - margin / margin_cap
    frac = ak.where(frac < 0.0, 0.0, frac)
    frac = ak.where(frac > 1.0, 1.0, frac)
    frac = ak.where(np.isnan(margin), 0.0, frac)
    return frac


def lookup_eta_binned(abs_eta, eta_edges, values):
    """Step-function lookup: values[i] for eta_edges[i] <= |eta| < eta_edges[i+1],
    len(eta_edges) == len(values)+1, edges ascending. |eta| below eta_edges[0]
    or at/above eta_edges[-1] clips to the nearest bin's value (values[0] /
    values[-1] respectively) rather than erroring -- callers should choose
    edges that already span the full region of interest (e.g. central's
    [0, 2.5]) so clipping is a no-op in practice.

    This is the SAME mechanism PuppiAlgo.h/.cc already use internally for
    the stock central/forward split and the existing 2-sub-bin forward
    region (fEtaMin/fEtaMax are std::vector<double>, matched against |eta| --
    PuppiContainer.cc: "std::abs(iEta) >= algo.etaMin(i1) && ... < etaMax(i1)")
    -- extending the CENTRAL block to N eta bins this way requires NO C++
    changes, only a richer algos[0] PSet (etaMin/etaMax/MedEtaSF/RMSEtaSF/
    MinNeutralPt/MinNeutralPtSlope all becoming length-N cms.vdouble lists
    instead of the implicit length-1 default) -- see derive_eta_calibration.py
    for how per-bin values are derived, and scoutingPuppiCalibration_cff.py's
    _applyVariantParams for how to wire a validated profile into production.
    """
    out = ak.full_like(abs_eta, values[0], dtype=np.float64)
    for i in range(1, len(values)):
        out = ak.where(abs_eta >= eta_edges[i], values[i], out)
    return out


def assign_id(charge, pvAssocQuality, pt=None, ptMaxCharged=-1.0):
    """0=unassociated/neutral (soft alpha path), 1=PV (hard weight=1), 2=PU (hard weight=0).

    ptMaxCharged (PuppiProducer.cc's fPtMaxCharged, v15-style protection --
    see variants.py's chargedV15* comments): when >0, an "unassociated"
    charged candidate (quality==0, would otherwise stay id=0/soft-alpha-path)
    with pt>ptMaxCharged is force-promoted to id=1 (hard LV keep) instead --
    PuppiProducer.cc:227-229 ("Unassociated" branch: "if ((fPtMaxCharged > 0)
    && (pReco.pt > fPtMaxCharged)) pReco.id = 1;"). Only variants with
    ptMaxCharged configured (chargedV15/chargedV15TrackMatched/
    chargedV15Calibrated/chargedV15TrackMatchedCalibrated in variants.py) hit
    this; default -1 (off) exactly reproduces the pre-v15-patch behavior
    every other variant (nominal/optimized/vtxAssocTrackMatched/v5-v6 data)
    still uses. Note PU-associated (quality==5) candidates get NO such
    rescue post-v15-patch (see PuppiProducer.cc's own comment: proxy-truth
    calibration found that population ~99.9-100% genuinely PU at any pT) --
    only the unassociated bucket's override applies.
    """
    id_ = ak.zeros_like(charge, dtype=np.int32)
    charged = charge != 0
    id_ = ak.where(charged & (pvAssocQuality == PV_QUALITY_PV), 1, id_)
    id_ = ak.where(charged & (pvAssocQuality == PV_QUALITY_PU), 2, id_)
    # everything else (charge==0, or charged+quality==0/anything unrecognized) stays id=0
    if ptMaxCharged is not None and ptMaxCharged > 0 and pt is not None:
        unassociated = charged & (pvAssocQuality == PV_QUALITY_UNASSOCIATED)
        id_ = ak.where(unassociated & (pt > ptMaxCharged), 1, id_)
    return id_


def recompute_weight(pt, eta, charge, pdgId, pvAssocQuality, rawAlpha, alphaMed, alphaRms, nPUProxy,
                      medEtaSF=1.0, rmsEtaSF=1.0, minNeutralPt=0.2, minNeutralPtSlope=0.015,
                      fwd_medEtaSF=CURRENT_FWD_MED_SF[0], fwd_rmsEtaSF=CURRENT_FWD_RMS_SF[0],
                      fwd_minNeutralPt=CURRENT_FWD_MIN_NEUTRAL_PT[0],
                      fwd_minNeutralPtSlope=CURRENT_FWD_MIN_NEUTRAL_PT_SLOPE[0],
                      ptMaxCharged=-1.0, ref_central_medEtaSF=1.0, ref_central_rmsEtaSF=1.0,
                      rescue_pu_tier=False, pu_tier_rescue_weight=None,
                      central_eta_edges=None, central_medEtaSF_bins=None,
                      central_minNeutralPtSlope_bins=None,
                      ref_central_eta_edges=None, ref_central_medEtaSF_bins=None,
                      ptMaxNeutrals=None, ptMaxNeutralsStartSlope=20.0, floor_rescued_pu_tier=True,
                      pu_tier_rescue_eta_max=None):
    """ptMaxCharged: see assign_id -- must match whatever the REFERENCE
    variant (the one puppiDiagnostics was captured against) actually used,
    since it changes which candidates the chi2/soft-alpha path even applies
    to (and, via fNCount, the id==2 PU-reference population every id==0
    candidate that event is compared against).

    rescue_pu_tier / pu_tier_rescue_weight: an idealized "what if vertex
    association were perfect (or partially trusted)" ceiling test for id==2
    (charged, CompatibilityDz/"PU"-tier) candidates -- blends them, by a
    PER-CANDIDATE weight in [0,1], between the hard weight=0 assign_id would
    otherwise give them (0 = no rescue, production baseline) and the SAME
    continuous soft-alpha weight id==0 candidates get (1 = full rescue).
    pu_tier_rescue_weight, if given, is a jagged float array (same shape as
    charge) giving that per-candidate blend fraction directly -- e.g.
    pu_tier_rescue_weight_sv (binary, gated on genuine SV-daughter status)
    or pu_tier_rescue_weight_margin (continuous, gated on how ambiguous the
    dz-based vertex call was), both in this module. rescue_pu_tier=True is a
    shorthand for "rescue weight 1.0 for every id==2 candidate" (the
    original blanket ceiling test) and is ignored if pu_tier_rescue_weight
    is given explicitly.

    Deliberately blends the WEIGHT, not the id_ itself -- id_ (and hence
    has_pu_ref / the chi2 reference population) is always computed from the
    TRUE, unmodified classification. Rescuing candidates on the INPUT side
    instead (e.g. by overwriting pvAssocQuality before calling assign_id)
    wipes out the PU reference population and trips PuppiAlgo::compute()'s
    fNCount==0 fallback (soft_w=1 for every id==0 candidate, EVERYWHERE in
    the event), which is a much bigger, unintended change ("PUPPI
    effectively off" for that event) than the intended one (only rescuing
    specific misclassified candidates while leaving the algorithm's PU/LV
    discrimination for everyone else intact).

    ref_central_medEtaSF/ref_central_rmsEtaSF: the central-region MedEtaSF/
    RMSEtaSF the reference variant's OWN PuppiAlgo instance was configured
    with (PuppiAlgo.cc: fMedian_perEta = fMedian*fMedEtaSF, i.e. the exposed
    alphaMed/alphaRms diagnostics are already scaled by these -- see
    _addPuppiAlphaDiagnostics's docstring in scoutingPuppiCalibration_cff.py).
    Must be un-scaled by the ACTUAL captured value before re-scaling by a
    hypothetical new one, not always 1.0 -- e.g. v9-v13 CRAB output all used
    referenceVariant="optimized"/a chargedV15* variant, whose central
    MedEtaSF is 0.5, not the PF-default 1.0 v5/v6 data (referenceVariant=
    "nominal") was captured under. Defaults to 1.0 for backward compatibility
    with v5/v6-era callers.

    Requires v6+ candidate data (correct per-region rawAlpha) -- on v5 data,
    forward candidates' rawAlpha is meaningless (always the central block's
    value), so any forward-region result from this function on v5 input is
    garbage.

    central_eta_edges/central_medEtaSF_bins/central_minNeutralPtSlope_bins:
    finer |eta| segmentation WITHIN the central region (2026-08-14, user
    request) -- e.g. an eta-dependent tracking-efficiency-driven degradation
    the flat central_MedEtaSF=0.6 "final" tune doesn't correct for (see
    lookup_eta_binned's docstring for the mechanism). When given, these
    override the scalar medEtaSF/minNeutralPtSlope for CENTRAL candidates
    only (forward is untouched, still governed by fwd_medEtaSF/
    fwd_minNeutralPtSlope as before) -- central_eta_edges is a length-N+1
    ascending list of |eta| bin edges spanning [0, 2.5] and the two _bins
    lists are length-N per-bin values. ref_central_medEtaSF/
    ref_central_rmsEtaSF are still used UNSCALED as before (a single value,
    since the diagnostics being un-scaled were captured under a flat
    central SF regardless of what new eta-segmented profile is being
    tested here).

    ref_central_eta_edges/ref_central_medEtaSF_bins (2026-10-29): for a
    reference variant that itself had an eta-segmented central MedEtaSF
    (finalEtaCalibrated, ptMax4 -- v16+ productions), the stored alphaMed of a
    central candidate is scaled by ITS OWN |eta| bin's MedEtaSF
    (PuppiAlgo::fixAlgoEtaBin -> cur_Med = fMedian_perEta[0][i_eta]), so the
    un-scaling must be per bin too; these override ref_central_medEtaSF.

    ptMaxNeutrals/ptMaxNeutralsStartSlope: PuppiContainer's high-pT neutral
    protection (id==0, not protected photons: weight raised to at least
    (pt-start)/(ptMaxNeutrals-start)); stock Puppi_cff uses 200/20. None
    (default) leaves it unmodeled, as all callers before 2026-10-29 did.

    floor_rescued_pu_tier: whether the neutral-pt floor also applies to
    id==2 candidates with a nonzero rescue weight. PuppiContainer.cc applies
    it to id==0 only; True (default) keeps this tool's earlier behavior, False
    matches production.

    pu_tier_rescue_eta_max: no PU-tier rescue at |eta| >= this value. In
    production the rescue never acts at |eta| >= EtaMaxExtrap (2.0):
    PuppiContainer::getRMSAvg only computes alpha for id==1/2 candidates below
    it (alpha=-1 above, so chi2 weight 0) -- verified on v20 QCD, 99.4% of the
    rescue candidates at 2.0<|eta|<2.5 have stored weight 0, none below. None
    (default) rescues everywhere, like this tool did before 2026-10-29.
    """
    id_ = assign_id(charge, pvAssocQuality, pt=pt, ptMaxCharged=ptMaxCharged)

    abs_eta = np.abs(eta)
    is_central = abs_eta < ETA_MAX_PHOTONS  # 2.5
    is_fwd2 = abs_eta >= FWD_ETA_BOUNDARY

    # UN-scale alphaMed/alphaRms by whatever SF is CURRENTLY baked into the
    # stored value for this candidate's region, then re-scale by the
    # hypothetical new SF. Central's current SF defaults to 1.0 (v5/v6
    # no-op) but must be overridden via ref_central_medEtaSF/
    # ref_central_rmsEtaSF for v9+ data -- see docstring above.
    if ref_central_eta_edges is not None and ref_central_medEtaSF_bins is not None:
        ref_central_med_sf = lookup_eta_binned(abs_eta, ref_central_eta_edges, ref_central_medEtaSF_bins)
    else:
        ref_central_med_sf = ref_central_medEtaSF
    current_med_sf = ak.where(is_central, ref_central_med_sf, ak.where(is_fwd2, CURRENT_FWD_MED_SF[1], CURRENT_FWD_MED_SF[0]))
    current_rms_sf = ak.where(is_central, ref_central_rmsEtaSF, ak.where(is_fwd2, CURRENT_FWD_RMS_SF[1], CURRENT_FWD_RMS_SF[0]))
    if central_eta_edges is not None and central_medEtaSF_bins is not None:
        central_new_med_sf = lookup_eta_binned(abs_eta, central_eta_edges, central_medEtaSF_bins)
    else:
        central_new_med_sf = medEtaSF
    new_med_sf = ak.where(is_central, central_new_med_sf, fwd_medEtaSF)
    new_rms_sf = ak.where(is_central, rmsEtaSF, fwd_rmsEtaSF)

    med = (alphaMed / current_med_sf) * new_med_sf
    rms = (alphaRms / current_rms_sf) * new_rms_sf
    pVal = ak.where(rawAlpha != 0, rawAlpha, med)
    diff = pVal - med
    # (diff)*|diff|/rms^2 = sign(diff)*diff^2/rms^2 -- can be negative when
    # pVal<med. ROOT::Math::chisquared_cdf(x<0,...)==0, and scipy's chi2.cdf
    # already returns 0 for negative x, so no special-casing needed.
    chi2val = diff * abs(diff) / (rms * rms)
    counts = ak.num(chi2val) if chi2val.ndim > 1 else None
    chi2val_np = ak.to_numpy(ak.flatten(chi2val, axis=None))
    soft_w = _chi2dist.cdf(chi2val_np, df=1)
    soft_w = ak.unflatten(soft_w, counts) if counts is not None else ak.Array(soft_w)

    # PuppiAlgo::compute()'s "if (fNCount[i0]==0) return 1." fallback: no
    # id==2/PU-tagged reference candidates within |eta|<2.0 this event ->
    # soft_w=1 unconditionally for every id==0 candidate that event.
    has_pu_ref = ak.any((id_ == 2) & (np.abs(eta) < 2.0), axis=1)
    has_pu_ref_c = ak.broadcast_arrays(has_pu_ref, pt)[0]
    soft_w = ak.where(has_pu_ref_c, soft_w, 1.0)

    if pu_tier_rescue_weight is not None:
        rescue_w = pu_tier_rescue_weight
    elif rescue_pu_tier:
        rescue_w = ak.ones_like(soft_w)
    else:
        rescue_w = ak.zeros_like(soft_w)
    if pu_tier_rescue_eta_max is not None:
        rescue_w = ak.where(abs_eta < pu_tier_rescue_eta_max, rescue_w, 0.0)

    id2_weight = rescue_w * soft_w  # 0 -> hard-zeroed (production baseline), 1 -> full soft_w
    weight = ak.where(id_ == 1, 1.0, ak.where(id_ == 2, id2_weight, soft_w))
    floor_gate = (id_ == 0) | ((id_ == 2) & (rescue_w > 0)) if floor_rescued_pu_tier else (id_ == 0)

    region_minNeutralPt = ak.where(is_central, minNeutralPt, fwd_minNeutralPt)
    if central_eta_edges is not None and central_minNeutralPtSlope_bins is not None:
        central_new_slope = lookup_eta_binned(abs_eta, central_eta_edges, central_minNeutralPtSlope_bins)
    else:
        central_new_slope = minNeutralPtSlope
    region_minNeutralPtSlope = ak.where(is_central, central_new_slope, fwd_minNeutralPtSlope)
    neutralPtCut = region_minNeutralPt + region_minNeutralPtSlope * nPUProxy
    below_floor = (weight * pt < neutralPtCut) & floor_gate
    weight = ak.where(below_floor, 0.0, weight)

    is_photon_protected = (np.abs(pdgId) == 22) & (np.abs(eta) < ETA_MAX_PHOTONS) & (pt > PT_MAX_PHOTONS)
    weight = ak.where(is_photon_protected, 1.0, weight)
    if ptMaxNeutrals is not None:
        ramp = (pt - ptMaxNeutralsStartSlope) / (ptMaxNeutrals - ptMaxNeutralsStartSlope)
        protected_w = ak.where(ramp > weight, ak.where(ramp < 1.0, ramp, 1.0), weight)
        weight = ak.where(~is_photon_protected & (id_ == 0), protected_w, weight)

    weight = ak.where(weight < MIN_PUPPI_WEIGHT, 0.0, weight)
    return weight

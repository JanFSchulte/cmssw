"""Jet response/resolution vs gen-jet pt and vs true pileup.

response = reco_jet.pt / matched_gen_jet.pt (matching via genJetIdx, i.e. the
existing patJetGenJetMatch used throughout scoutingToMiniAODDerivedCollections_
cff.py -- no re-derivation of deltaR matching here). slimmedGenJets (the
GenJet table's source) is genuinely pileup-free truth since genParticles is
built solely from the signal HepMCProduct, so this is the primary, rigorous
calibration driver -- unlike the per-candidate pvAssocQuality proxy used in
candidates.py, which is only an online approximation.
"""

import numpy as np
import awkward as ak

from . import io


def response_table(jets, genjets, nTrueInt):
    """Flat per-matched-jet table: response, genjet_pt, jet_pt, jet_eta, nTrueInt."""
    response, gj_pt, j_pt, j_eta, has_match = io.matched_response(jets, genjets)
    pu = io.broadcast_pu(nTrueInt, has_match) if nTrueInt is not None else None
    return {
        "response": np.asarray(response),
        "genjet_pt": np.asarray(gj_pt),
        "jet_pt": np.asarray(j_pt),
        "jet_eta": np.asarray(j_eta),
        "nTrueInt": np.asarray(pu) if pu is not None else None,
    }


def _binned_stats(x, y, bins):
    """Median and IQR-based resolution of y in bins of x."""
    idx = np.digitize(x, bins) - 1
    centers, medians, resolutions, counts = [], [], [], []
    for b in range(len(bins) - 1):
        sel = idx == b
        n = np.count_nonzero(sel)
        if n < 20:
            continue
        yy = y[sel]
        q16, q50, q84 = np.percentile(yy, [16, 50, 84])
        centers.append(0.5 * (bins[b] + bins[b + 1]))
        medians.append(q50)
        resolutions.append(0.5 * (q84 - q16))  # IQR/2, robust to non-Gaussian tails
        counts.append(n)
    return np.array(centers), np.array(medians), np.array(resolutions), np.array(counts)


def response_vs_pt(table, pt_bins=None, eta_max=2.5):
    """Median response + resolution binned in gen-jet pt, |eta|<eta_max only
    (scouting jets/taggers elsewhere in this workflow are central-only)."""
    if pt_bins is None:
        pt_bins = np.array([15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300, 500])
    sel = np.abs(table["jet_eta"]) < eta_max
    return _binned_stats(table["genjet_pt"][sel], table["response"][sel], pt_bins)


def response_vs_pt_data(table, pt_bins=None, eta_max=2.5, min_scout_pt=10.0):
    """Same as response_vs_pt, but for the data/data comparison table from
    data_matching.build_comparison_table() (scout_pt/scout_eta/off_pt fields,
    dR-matched scouting-vs-offline jet pairs in real collisions -- no gen
    truth involved). response = scout_pt / off_pt, binned in off_pt (the
    fully-calibrated offline jet standing in for genjet_pt's role above).

    min_scout_pt drops pairs with RAW scout_pt below this (default 10 GeV --
    deliberately BELOW the 15 GeV hard floor MiniAOD/NanoAOD enforces on
    off_pt, since a genuine raw scouting jet at 10-14 GeV can have a real,
    if large, negative response and legitimately belongs in this
    diagnostic's population; only the most extreme, near-zero-pt tail is
    excluded). The scouting side has no floor of its own, so
    dr_match_jets()'s purely geometric matching can pair a real >=15 GeV
    offline jet with an unrelated near-zero-pt scouting noise candidate when
    the genuine scouting jet wasn't reconstructed -- a matching/efficiency
    failure, not a response difference. Checked empirically: dR to the
    matched offline jet degrades smoothly as scout_pt drops to 0, with no
    sharp "noise vs. real" elbow, so this threshold is a judgment call, not
    a uniquely correct number -- see jet_correction.derive_response_curve's
    docstring for the full rationale (same issue on the correction-
    derivation side). Pass None to disable.

    The selection is always evaluated against table["scout_pt_raw"] if that
    key is present, falling back to table["scout_pt"] otherwise -- NOT
    always table["scout_pt"] directly. This matters for "raw vs corrected"
    closure comparisons: every _corrected()-style helper across this repo
    overwrites table["scout_pt"] in place with the SF-corrected value, so
    filtering on "scout_pt" there would select a DIFFERENT set of jets for
    the corrected curve than for the raw one (some jets cross the threshold
    in either direction under correction) -- comparing bias before/after on
    two different populations, not a real closure check. scout_pt_raw is
    set once, before any correction is applied, and never overwritten, so
    the same jets are compared throughout.
    """
    if pt_bins is None:
        pt_bins = np.array([15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300, 500])
    scout_pt_for_sel = table.get("scout_pt_raw", table["scout_pt"])
    sel = np.abs(table["scout_eta"]) < eta_max
    if min_scout_pt is not None:
        sel &= scout_pt_for_sel >= min_scout_pt
    response = table["scout_pt"][sel] / table["off_pt"][sel]
    return _binned_stats(table["off_pt"][sel], response, pt_bins)


def response_vs_eta_data(table, eta_bins=None, pt_range=(30.0, None), min_scout_pt=10.0):
    """Same population as response_vs_pt_data, but binned in scout_eta instead
    of off_pt, at a fixed off_pt window (pt_range) so the strong pt-dependence
    of response doesn't leak into the eta-dependence being studied -- same
    rationale as response_vs_pu's fixed genjet_pt_min.

    min_scout_pt: see response_vs_pt_data's docstring, including why the
    selection uses table["scout_pt_raw"] (falling back to table["scout_pt"])
    rather than table["scout_pt"] directly. Default pt_range already starts
    at 30 GeV (above where the offline/scouting pt-floor mismatch matters),
    so this rarely changes anything here in practice -- kept for consistency
    and for callers that pass a lower pt_range.
    """
    if eta_bins is None:
        # Matches jet_correction._default_eta_bins(): core |eta|<2.5 in 0.5-wide
        # bins, plus two forward bins per side out to 3.0 -- see that function's
        # comment for why the forward edge sits at 3.0, not further.
        core = np.linspace(-2.5, 2.5, 11)
        eta_bins = np.concatenate(([-3.0, -2.7], core, [2.7, 3.0]))
    scout_pt_for_sel = table.get("scout_pt_raw", table["scout_pt"])
    pt_lo, pt_hi = pt_range
    sel = np.ones(len(table["off_pt"]), dtype=bool)
    if pt_lo is not None:
        sel &= table["off_pt"] >= pt_lo
    if pt_hi is not None:
        sel &= table["off_pt"] < pt_hi
    if min_scout_pt is not None:
        sel &= scout_pt_for_sel >= min_scout_pt
    response = table["scout_pt"][sel] / table["off_pt"][sel]
    return _binned_stats(table["scout_eta"][sel], response, eta_bins)


def response_vs_pu(table, pu_bins=None, genjet_pt_min=30.0, eta_max=2.5):
    """Median response + resolution binned in true pileup (Pileup_nTrueInt),
    for jets above a fixed gen-jet pt threshold so the pt-dependence of
    response doesn't leak into the PU-dependence being studied.
    """
    if table["nTrueInt"] is None:
        raise ValueError("Pileup_nTrueInt not available -- check puTable is in the input file")
    if pu_bins is None:
        pu_bins = np.arange(0, 80, 5)
    sel = (np.abs(table["jet_eta"]) < eta_max) & (table["genjet_pt"] > genjet_pt_min)
    return _binned_stats(table["nTrueInt"][sel], table["response"][sel], pu_bins)


def mass_table(jets, genjets, nTrueInt):
    """Flat per-matched-jet table for mass resolution: mass_diff (jet.mass -
    genjet.mass), genjet_pt, genjet_mass, jet_eta, nTrueInt. Kept separate
    from response_table since the matched population's mass_diff isn't
    derivable from response_table's pt-ratio fields alone.
    """
    mass_diff, gj_pt, gj_mass, j_eta, has_match = io.matched_mass(jets, genjets)
    pu = io.broadcast_pu(nTrueInt, has_match) if nTrueInt is not None else None
    return {
        "mass_diff": np.asarray(mass_diff),
        "genjet_pt": np.asarray(gj_pt),
        "genjet_mass": np.asarray(gj_mass),
        "jet_eta": np.asarray(j_eta),
        "nTrueInt": np.asarray(pu) if pu is not None else None,
    }


def mass_resolution_vs_pt(table, pt_bins=None, eta_max=2.5):
    """Median mass difference (bias) + resolution (IQR/2 of jet.mass -
    genjet.mass) binned in gen-jet pt, |eta|<eta_max only.
    """
    if pt_bins is None:
        pt_bins = np.array([15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300, 500])
    sel = np.abs(table["jet_eta"]) < eta_max
    return _binned_stats(table["genjet_pt"][sel], table["mass_diff"][sel], pt_bins)


def mass_resolution_vs_pu(table, pu_bins=None, genjet_pt_min=30.0, eta_max=2.5):
    """Median mass difference + resolution binned in true pileup, for jets
    above a fixed gen-jet pt threshold.
    """
    if table["nTrueInt"] is None:
        raise ValueError("Pileup_nTrueInt not available -- check puTable is in the input file")
    if pu_bins is None:
        pu_bins = np.arange(0, 80, 5)
    sel = (np.abs(table["jet_eta"]) < eta_max) & (table["genjet_pt"] > genjet_pt_min)
    return _binned_stats(table["nTrueInt"][sel], table["mass_diff"][sel], pu_bins)


def fake_rate_vs_pu(jets, nTrueInt, pt_cut=30.0, eta_max=2.5, pu_bins=None):
    """Fraction of reconstructed jets (pt>pt_cut, |eta|<eta_max) with no
    genJetIdx match, vs Pileup_nTrueInt -- the pileup-jet/fake-rate signal
    that MinNeutralPt/MinNeutralPtSlope tuning is meant to control.
    """
    if pu_bins is None:
        pu_bins = np.arange(0, 80, 5)
    sel = (jets["pt"] > pt_cut) & (np.abs(jets["eta"]) < eta_max)
    is_fake = jets["genJetIdx"] < 0
    pu_per_jet = ak.broadcast_arrays(nTrueInt, sel)[0]

    pu_flat = np.asarray(ak.flatten(pu_per_jet[sel]))
    fake_flat = np.asarray(ak.flatten(is_fake[sel]))

    idx = np.digitize(pu_flat, pu_bins) - 1
    centers, rates, counts = [], [], []
    for b in range(len(pu_bins) - 1):
        m = idx == b
        n = np.count_nonzero(m)
        if n < 20:
            continue
        centers.append(0.5 * (pu_bins[b] + pu_bins[b + 1]))
        rates.append(np.mean(fake_flat[m]))
        counts.append(n)
    return np.array(centers), np.array(rates), np.array(counts)


def response_matched_fake_rate_vs_pu(jets, nTrueInt, table, pt_cut=30.0, gen_pt_range=(30.0, 50.0),
                                     eta_max=2.5, pu_bins=None):
    """fake_rate_vs_pu with the reco-pt cut scaled by the series' own median
    response at gen pt in gen_pt_range (|eta|<eta_max), so series whose JEC
    leaves a different response are cut at the same true-pt-equivalent. A 1-2%
    response difference alone shifts the fixed-cut fake rate by several percent
    (MinNeutralPtSlope 0.03 in the v20 retune scan: -5.3% fixed vs -1.7%
    matched). Returns the fake_rate_vs_pu tuple plus the cut used."""
    sel = ((np.abs(table["jet_eta"]) < eta_max) & (table["genjet_pt"] >= gen_pt_range[0])
           & (table["genjet_pt"] < gen_pt_range[1]))
    cut = pt_cut * float(np.median(table["response"][sel]))
    return fake_rate_vs_pu(jets, nTrueInt, pt_cut=cut, eta_max=eta_max, pu_bins=pu_bins) + (cut,)


def fake_rate_vs_pt(jets, eta_max=2.5, pt_bins=None):
    """Fraction of reconstructed jets (|eta|<eta_max) with no genJetIdx
    match, binned in the jet's OWN reconstructed pt (not gen-jet pt -- fakes
    have no gen match by definition, so there's no gen pt to bin against).
    Unlike fake_rate_vs_pu's fixed pt_cut=30 (which sits above both the old
    ptmin=20 and new ptmin=10 clustering floors, and so can't see any fake-
    rate cost from lowering that floor), this bins from low pt so the
    jetPtMin=20->10 change's effect on the newly-admitted 10-20 GeV region
    is directly visible (2026-08-14, user request).
    """
    if pt_bins is None:
        pt_bins = np.array([10, 15, 20, 25, 30, 40, 50, 70, 100, 150, 200])
    sel = np.abs(jets["eta"]) < eta_max
    is_fake = jets["genJetIdx"] < 0

    pt_flat = np.asarray(ak.flatten(jets["pt"][sel]))
    fake_flat = np.asarray(ak.flatten(is_fake[sel]))

    idx = np.digitize(pt_flat, pt_bins) - 1
    centers, rates, counts = [], [], []
    for b in range(len(pt_bins) - 1):
        m = idx == b
        n = np.count_nonzero(m)
        if n < 20:
            continue
        centers.append(0.5 * (pt_bins[b] + pt_bins[b + 1]))
        rates.append(np.mean(fake_flat[m]))
        counts.append(n)
    return np.array(centers), np.array(rates), np.array(counts)

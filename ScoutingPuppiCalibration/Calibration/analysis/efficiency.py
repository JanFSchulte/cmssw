"""Jet reconstruction efficiency: for each GEN jet, was it matched by ANY
reco jet? (the inverse direction of response.py's reco->gen matching, which
only asks "what did this reco jet match to" and says nothing about gen jets
that were missed entirely).

genJetIdx (jetMCTable's convention, see PhysicsTools/NanoAOD/python/
jetMC_cff.py) is a per-RECO-jet index into the per-event GenJet collection.
There's no stored reverse map, so it's rebuilt here via an event-local
cartesian match: for each (genjet, recojet) pair in the same event, flag a
hit if recojet.genJetIdx == genjet's own local index, then reduce over the
reco axis. No new information needed -- this is fully derivable from data
already being collected.
"""

import awkward as ak
import numpy as np


def genjet_matched_flags(jets, genjets):
    """Per-genjet boolean: True if some reco jet in the same event has
    genJetIdx pointing at it. Shape matches genjets (jagged, one entry per
    genjet per event).

    Scatters each reco jet's genJetIdx into a flat per-genjet array (memory
    linear in the number of jets). The original event-local cartesian
    (genjet x recojet) product needed 2e9 pairs / 15 GB in one allocation for
    the 5 GeV plain jets of the full v21 QCD set; same result (negative or
    out-of-range genJetIdx match nothing).
    """
    ngen = np.asarray(ak.num(genjets["pt"], axis=1))
    gidx = jets["genJetIdx"]
    flat = np.asarray(ak.flatten(gidx))
    evt = np.repeat(np.arange(len(ngen)), np.asarray(ak.num(gidx, axis=1)))
    ok = (flat >= 0) & (flat < ngen[evt])
    first = np.concatenate([[0], np.cumsum(ngen)[:-1]])
    flags = np.zeros(int(ngen.sum()), dtype=bool)
    flags[first[evt[ok]] + flat[ok]] = True
    return ak.unflatten(flags, ngen)


def _binned_efficiency(x, matched, bins):
    idx = np.digitize(x, bins) - 1
    centers, effs, counts = [], [], []
    for b in range(len(bins) - 1):
        sel = idx == b
        n = np.count_nonzero(sel)
        if n < 20:
            continue
        centers.append(0.5 * (bins[b] + bins[b + 1]))
        effs.append(np.mean(matched[sel]))
        counts.append(n)
    return np.array(centers), np.array(effs), np.array(counts)


def efficiency_vs_pt(jets, genjets, pt_bins=None, eta_max=2.5):
    """Fraction of gen jets (|eta|<eta_max) with a matching reco jet, binned
    in gen-jet pt.
    """
    if pt_bins is None:
        pt_bins = np.array([15, 20, 25, 30, 40, 50, 70, 100, 150, 200, 300, 500])
    matched = genjet_matched_flags(jets, genjets)
    sel = np.abs(ak.flatten(genjets["eta"])) < eta_max
    pt = np.asarray(ak.flatten(genjets["pt"]))[sel]
    m = np.asarray(ak.flatten(matched))[sel]
    return _binned_efficiency(pt, m, pt_bins)


def efficiency_vs_pu(jets, genjets, nTrueInt, pu_bins=None, genjet_pt_min=30.0, eta_max=2.5):
    """Fraction of gen jets (pt>genjet_pt_min, |eta|<eta_max) with a matching
    reco jet, binned in true pileup.
    """
    if pu_bins is None:
        pu_bins = np.arange(0, 80, 5)
    matched = genjet_matched_flags(jets, genjets)
    pu_per_gj = ak.broadcast_arrays(nTrueInt, genjets["pt"])[0]
    sel = (np.abs(genjets["eta"]) < eta_max) & (genjets["pt"] > genjet_pt_min)
    pu = np.asarray(ak.flatten(pu_per_gj[sel]))
    m = np.asarray(ak.flatten(matched[sel]))
    return _binned_efficiency(pu, m, pu_bins)


def efficiency_vs_eta(jets, genjets, eta_bins=None, genjet_pt_min=30.0, extra_sel=None):
    """Fraction of gen jets (pt>genjet_pt_min) with a matching reco jet,
    binned in SIGNED gen-jet eta (not |eta| -- folding would hide a one-
    sided detector-region effect, e.g. an HLT tracking/pixel acceptance
    asymmetry, that a symmetric binning could average away). Added to check
    for suspicious eta dependencies not visible in the pt/PU-only efficiency
    curves (user request, 2026-08-13) -- see also scan_mitigation_point.py's
    own eta-binned block for the same check on offline-recomputed variants.

    Default eta_bins spans the full |eta|<=2.5 range scouting jets/candidates
    are restricted to elsewhere in this workflow (entirely PUPPI's "central"
    algo region).

    genjets MUST be the FULL, per-event, unfiltered GenJet collection whose
    local indices match jets["genJetIdx"] -- genjet_matched_flags compares
    genJetIdx against ak.local_index(genjets), so pre-filtering genjets
    (e.g. to a single flavour) before calling this silently breaks the index
    correspondence and produces wrong (mostly false) matches. To restrict to
    a subset (e.g. true b-jets, hadronFlavour==5), pass that boolean mask
    (same jagged shape as genjets) as extra_sel instead -- applied AFTER
    matching against the full collection, exactly like genjet_pt_min.
    """
    if eta_bins is None:
        eta_bins = np.linspace(-2.5, 2.5, 11)
    matched = genjet_matched_flags(jets, genjets)
    sel = genjets["pt"] > genjet_pt_min
    if extra_sel is not None:
        sel = sel & extra_sel
    eta = np.asarray(ak.flatten(genjets["eta"][sel]))
    m = np.asarray(ak.flatten(matched[sel]))
    return _binned_efficiency(eta, m, eta_bins)

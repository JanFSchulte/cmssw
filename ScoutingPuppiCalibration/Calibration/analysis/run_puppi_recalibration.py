#!/usr/bin/env python3
"""CLI entry point for the offline PUPPI parameter recalibration scan.

Recomputes candidate weights from the raw alpha diagnostics for one or more
hypothetical (MedEtaSF, RMSEtaSF, MinNeutralPt, MinNeutralPtSlope) tuples,
reclusters PUPPI jets with genuine FastJet anti-kt(0.4), matches to gen jets,
and reports response bias / resolution / fake rate -- the same metrics
summary.py already uses for the production PUPPI variants -- so a
hypothetical parameter choice's jet-level impact can be evaluated without a
new CRAB production pass.

Defaults follow the v19+ calibration productions (referenceVariant=ptMax4)
and the production PUPPI tune ("ptMax4" in python/variants.py):
  - --prefix ScoutingPuppiCalibTrackMatchedVtxAssocCand: ptMax4 uses the
    track-matched vertex association, so the alpha diagnostics
    (puppiRawAlpha/puppiAlphaMed/puppiAlphaRms) and the matching
    pvAssocQuality are on that table (ScoutingPuppiCalibCand has none).
  - the stored alphaMed is already scaled by the reference's central
    MedEtaSF profile (0.60, 0.56, 0.36, 0.35, 0.35) in |eta| bins
    (0, 0.5, 1, 1.5, 2, 2.5) -- un-scaled by that, not by 1.0
    (--ref-central-medEtaSF / --ref-central-eta-edges).
  - PtMaxCharged = 4 GeV: unassociated charged candidates above it are kept
    as leading-vertex (--ptMaxCharged; changes the id assignment, so it must
    match the reference variant).
  - PU-tier rescue as in PuppiProducer (usePUTierRescue): max(SV leg, dz
    margin leg), margin = dzSigToVertex0 - dzSigToPV, cap 5.0
    (--pu-tier-rescue / --pu-tier-rescue-margin-cap). Inputs without the
    dzSigToVertex0 column are rejected unless --legacy-runner-up-margin.
  - PtMaxNeutrals 200 / PtMaxNeutralsStartSlope 20 (stock Puppi_cff) and
    PUPPI L1 rho scale 0.67 (SCOUTING_PUPPI_L1_RHO_SCALE; v21 ran ptMax4 at
    0.59, v19/v20 at 0.65 -- pass --rho-scale for those).
The default scan point is the production tune itself (central MedEtaSF
profile, RMSEtaSF 1.0, MinNeutralPt 0.2, MinNeutralPtSlope 0.015);
--medEtaSF scans FLAT central MedEtaSF values instead of the profile.

--sanity-check validates against the reference variant (the only one whose
alpha diagnostics are stored): recomputed vs stored puppiWeight_<reference>
per candidate, and reclustered vs stored ScoutingPFJetReclusterPUPPI_<reference>
jets.

Usage:
    python run_puppi_recalibration.py --files calib_v22.root --sanity-check
    python run_puppi_recalibration.py --files "f1.root f2.root ..." \
        --medEtaSF 0.4 0.5 0.6 --minNeutralPtSlope 0.015 0.03
"""
import argparse
import glob
import itertools
import os
import sys
import time

import awkward as ak
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from analysis import io, puppi_recompute, puppi_refit, response as response_mod, summary

# Production / reference PUPPI settings (python/variants.py, "ptMax4").
REFERENCE_VARIANT = "ptMax4"
REFERENCE_PREFIX = "ScoutingPuppiCalibTrackMatchedVtxAssocCand"
PROD_CENTRAL_ETA_EDGES = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]
PROD_CENTRAL_MED_ETA_SF = [0.60, 0.56, 0.36, 0.35, 0.35]
PROD_PT_MAX_CHARGED = 4.0
PROD_PU_TIER_RESCUE_MARGIN_CAP = 5.0
PROD_PT_MAX_NEUTRALS = 200.0
PROD_PT_MAX_NEUTRALS_START_SLOPE = 20.0
PROD_PUPPI_L1_RHO_SCALE = 0.67


def _collect_files(patterns):
    files = []
    for p in patterns:
        matches = sorted(glob.glob(p))
        files.extend(matches if matches else [p])
    if not files:
        raise SystemExit("No input files found for patterns: %s" % patterns)
    return files


def _eta_profile(edges, values, what):
    """(edges, bins) for an eta-binned SF, or (None, scalar) for one value."""
    if len(values) == 1:
        return None, values[0]
    if len(edges) != len(values) + 1:
        raise SystemExit("%s: %d values need %d |eta| edges, got %d"
                         % (what, len(values), len(values) + 1, len(edges)))
    return list(edges), list(values)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", required=True)
    ap.add_argument("--prefix", default=REFERENCE_PREFIX,
                    help="Candidate table carrying the alpha diagnostics (default %(default)s, "
                         "the reference variant's table in v19+ productions).")
    ap.add_argument("--reference-variant", default=REFERENCE_VARIANT,
                    help="Variant the diagnostics were captured against (default %(default)s); "
                         "used by --sanity-check (puppiWeight_<variant>, "
                         "ScoutingPFJetReclusterPUPPI_<variant>).")
    ap.add_argument("--ref-central-eta-edges", nargs="+", type=float, default=PROD_CENTRAL_ETA_EDGES)
    ap.add_argument("--ref-central-medEtaSF", nargs="+", type=float, default=PROD_CENTRAL_MED_ETA_SF,
                    help="Central MedEtaSF of the REFERENCE variant (one value per "
                         "--ref-central-eta-edges bin, or a single flat value), used to un-scale "
                         "the stored alphaMed (default: ptMax4 profile %(default)s).")
    ap.add_argument("--ref-central-rmsEtaSF", type=float, default=1.0)
    ap.add_argument("--ref-central-minNeutralPtSlope", type=float, default=0.015,
                    help="Central MinNeutralPtSlope of the reference variant, used for the "
                         "--sanity-check recompute (default %(default)s, ptMax4; v21's "
                         "ptMax4Slope03 reference used 0.03).")
    ap.add_argument("--ptMaxCharged", type=float, default=PROD_PT_MAX_CHARGED,
                    help="PtMaxCharged for unassociated charged candidates (default %(default)s "
                         "GeV, production; <=0 disables).")
    ap.add_argument("--pu-tier-rescue", choices=["sv_or_margin", "sv", "margin", "none"],
                    default="sv_or_margin",
                    help="PU-tier (id==2) rescue: production is sv_or_margin (default).")
    ap.add_argument("--pu-tier-rescue-margin-cap", type=float, default=PROD_PU_TIER_RESCUE_MARGIN_CAP)
    ap.add_argument("--legacy-runner-up-margin", action="store_true",
                    help="LEGACY: for files without dzSigToVertex0, use runnerUpDzSig - dzSigToPV "
                         "as the rescue margin (old approximation, over-rescues; not production).")
    ap.add_argument("--sv-prefix", default="ScoutingPuppiCalibCand",
                    help="Table holding svIdx (joined positionally onto --prefix).")
    ap.add_argument("--ptMaxNeutrals", type=float, default=PROD_PT_MAX_NEUTRALS,
                    help="High-pT neutral protection (default %(default)s, stock; <=0 disables).")
    ap.add_argument("--ptMaxNeutralsStartSlope", type=float, default=PROD_PT_MAX_NEUTRALS_START_SLOPE)
    ap.add_argument("--rho-scale", type=float, default=PROD_PUPPI_L1_RHO_SCALE,
                    help="Scale on rho for the L1FastJet JEC of the reclustered jets "
                         "(default %(default)s = production SCOUTING_PUPPI_L1_RHO_SCALE).")
    ap.add_argument("--central-eta-edges", nargs="+", type=float, default=PROD_CENTRAL_ETA_EDGES)
    ap.add_argument("--central-medEtaSF-bins", nargs="+", type=float, default=PROD_CENTRAL_MED_ETA_SF,
                    help="Central MedEtaSF profile of the scan point used when --medEtaSF is not "
                         "given (default: production %(default)s).")
    ap.add_argument("--medEtaSF", nargs="*", type=float, default=None,
                    help="FLAT central MedEtaSF values to scan instead of the eta profile.")
    ap.add_argument("--rmsEtaSF", nargs="*", type=float, default=[1.0])
    ap.add_argument("--minNeutralPt", nargs="*", type=float, default=[0.2])
    ap.add_argument("--minNeutralPtSlope", nargs="*", type=float, default=[0.015])
    ap.add_argument("--sanity-check", action="store_true",
                    help="also compare the production-settings recompute against the stored "
                         "reference variant: candidate weights (puppiWeight_<reference>) and "
                         "reclustered jets (ScoutingPFJetReclusterPUPPI_<reference>).")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    ref = args.reference_variant
    ref_edges, ref_med = _eta_profile(args.ref_central_eta_edges, args.ref_central_medEtaSF,
                                      "--ref-central-medEtaSF")
    scan_edges, scan_med_bins = _eta_profile(args.central_eta_edges, args.central_medEtaSF_bins,
                                             "--central-medEtaSF-bins")

    rescue_sv = args.pu_tier_rescue in ("sv_or_margin", "sv")
    rescue_margin = args.pu_tier_rescue in ("sv_or_margin", "margin")
    extra_fields = []
    if rescue_margin:
        extra_fields += list(puppi_recompute.LEGACY_PU_TIER_RESCUE_DZ_FIELDS if args.legacy_runner_up_margin
                             else puppi_recompute.PU_TIER_RESCUE_DZ_FIELDS)

    files = _collect_files(args.files)
    print("Loading %d file(s)..." % len(files))
    t0 = time.time()
    try:
        cand, nPU, rho = puppi_refit.load_refit_inputs(files, prefix=args.prefix, variant_names=[ref],
                                                       extra_fields=extra_fields)
        if rescue_sv:
            cand = puppi_refit.attach_sv_idx(cand, files, sv_prefix=args.sv_prefix)
        rescue_w = None
        if rescue_sv or rescue_margin:
            rescue_w = puppi_recompute.pu_tier_rescue_weight_sv_or_margin(
                cand, margin_cap=args.pu_tier_rescue_margin_cap, use_sv=rescue_sv,
                use_margin=rescue_margin, legacy_runner_up_margin=args.legacy_runner_up_margin)
    except KeyError as exc:
        raise SystemExit("ERROR: %s" % (exc.args[0] if exc.args else exc))
    if args.legacy_runner_up_margin and rescue_margin:
        print("WARNING: LEGACY rescue margin runnerUpDzSig - dzSigToPV in use (not the production "
              "dzSigToVertex0 - dzSigToPV definition)")
    genjets = io.load_genjets(files)
    print("  loaded in %.1fs, %d events" % (time.time() - t0, len(cand["pt"])))

    # Settings shared by every recompute: what the reference variant's
    # diagnostics were captured with (un-scaling, id assignment) and the
    # production PuppiContainer details.
    common = dict(
        ptMaxCharged=args.ptMaxCharged,
        ref_central_medEtaSF=ref_med if ref_edges is None else 1.0,
        ref_central_eta_edges=ref_edges,
        ref_central_medEtaSF_bins=ref_med if ref_edges is not None else None,
        ref_central_rmsEtaSF=args.ref_central_rmsEtaSF,
        pu_tier_rescue_weight=rescue_w,
        ptMaxNeutrals=args.ptMaxNeutrals if args.ptMaxNeutrals > 0 else None,
        ptMaxNeutralsStartSlope=args.ptMaxNeutralsStartSlope,
    )

    def point_kwargs(medSF, rmsSF, minPt, minPtSlope):
        kw = dict(rmsEtaSF=rmsSF, minNeutralPt=minPt, minNeutralPtSlope=minPtSlope)
        if medSF is not None:
            kw["medEtaSF"] = medSF
        elif scan_edges is None:
            kw["medEtaSF"] = scan_med_bins
        else:
            kw.update(central_eta_edges=scan_edges, central_medEtaSF_bins=scan_med_bins)
        return kw

    def point_name(medSF, rmsSF, minPt, minPtSlope):
        med = "Prof" if (medSF is None and scan_edges is not None) else \
            "%.2f" % (medSF if medSF is not None else scan_med_bins)
        return "med%s_rms%.2f_minPt%.2f_slope%.3f" % (med, rmsSF, minPt, minPtSlope)

    jets_ref, nTrueInt_ref = io.load_jets(files, io.puppi_collection_name(ref))

    if args.sanity_check:
        print("\n=== Sanity check: production-settings recompute vs stored reference variant %s ===" % ref)
        prod_kw = point_kwargs(None, args.ref_central_rmsEtaSF, 0.2, args.ref_central_minNeutralPtSlope)
        if ref_edges is not None:  # the reference's own MedEtaSF profile
            prod_kw.update(central_eta_edges=ref_edges, central_medEtaSF_bins=ref_med)
        else:
            prod_kw.pop("central_eta_edges", None)
            prod_kw.pop("central_medEtaSF_bins", None)
            prod_kw["medEtaSF"] = ref_med
        stored_col = "puppiWeight_%s" % ref
        if stored_col not in cand.fields:
            raise SystemExit("ERROR: no %s_%s column -- --reference-variant must be the variant whose "
                             "diagnostics are on --prefix" % (args.prefix, stored_col))
        pt = cand["pt"]
        nPU_c = ak.broadcast_arrays(puppi_recompute.npu_proxy_from_pileup(nPU), pt)[0]
        weight = puppi_recompute.recompute_weight(
            pt, cand["eta"], cand["charge"], cand["pdgId"], cand["pvAssocQuality"],
            cand["puppiRawAlpha"], cand["puppiAlphaMed"], cand["puppiAlphaRms"], nPU_c,
            **prod_kw, **common)
        diff = np.abs(ak.to_numpy(ak.flatten(weight)) - ak.to_numpy(ak.flatten(cand[stored_col])))
        for tol in (1e-3, 1e-2, 0.05):
            print("  candidates with |recomputed - stored %s| < %g: %.2f%% of %d"
                  % (stored_col, tol, 100.0 * np.mean(diff < tol), len(diff)))

        label_ref = "%s (stored)" % ref
        table_ref = response_mod.response_table(jets_ref, genjets, nTrueInt_ref)
        rows_ref = summary.summarize_variant({label_ref: table_ref}, {label_ref: jets_ref},
                                             {label_ref: nTrueInt_ref})
        t0 = time.time()
        jets_refit = puppi_refit.refit_and_recluster(cand, nPU, genjets, rho=rho, rho_scale=args.rho_scale,
                                                     **prod_kw, **common)
        print("  reclustering took %.1fs" % (time.time() - t0))
        label_refit = "%s (refit, production settings)" % ref
        table_refit = response_mod.response_table(jets_refit, genjets, nTrueInt_ref)
        rows_refit = summary.summarize_variant({label_refit: table_refit}, {label_refit: jets_refit},
                                               {label_refit: nTrueInt_ref})
        print(summary.format_markdown_table(rows_ref + rows_refit))
        print()

    if args.outdir:
        os.makedirs(args.outdir, exist_ok=True)

    print("\n=== Parameter scan ===")
    med_values = args.medEtaSF if args.medEtaSF else [None]
    combos = list(itertools.product(med_values, args.rmsEtaSF, args.minNeutralPt, args.minNeutralPtSlope))
    print("%d parameter combination(s)" % len(combos))

    rows = []
    for combo in combos:
        name = point_name(*combo)
        t0 = time.time()
        jets = puppi_refit.refit_and_recluster(cand, nPU, genjets, rho=rho, rho_scale=args.rho_scale,
                                               **point_kwargs(*combo), **common)
        table = response_mod.response_table(jets, genjets, nTrueInt_ref)
        row = summary.summarize_variant({name: table}, {name: jets}, {name: nTrueInt_ref})
        rows += row
        print("  %-40s bias=%+.4f res=%.4f fake=%.4f  (%.1fs)"
              % (name, row[0]["response_bias"], row[0]["resolution"], row[0]["fake_rate"], time.time() - t0))

    print()
    print(summary.format_markdown_table(rows))
    if args.outdir:
        summary.write_csv(rows, os.path.join(args.outdir, "recalibration_scan.csv"))
        with open(os.path.join(args.outdir, "recalibration_scan.md"), "w") as f:
            f.write(summary.format_markdown_table(rows) + "\n")
        print("\nWrote scan results to %s" % args.outdir)


if __name__ == "__main__":
    main()

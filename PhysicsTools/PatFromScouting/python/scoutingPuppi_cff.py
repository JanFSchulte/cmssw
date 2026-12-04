import FWCore.ParameterSet.Config as cms

# Scouting PUPPI: PUPPI weights for the scouting PF candidates (production tune), AK4/AK8 PUPPI jets, PUPPI MET,
# and the PUPPI weights embedded into the packed candidates of the other derived collections. Built on the derived
# collections of scoutingToMiniAODDerivedCollections_cff; customiseScoutingNanoDerived adds all of it through
# customiseScoutingNanoDerivedPuppi.

from PhysicsTools.PatFromScouting.scoutingToMiniAODDerivedCollections_cff import (
    _runOnMC, _addJetCorrectionsAndCharge, _addPatJets, _addSlimmedJets, _addJetGenMatching,
    _pfJetVariables, _addJetTables, _sortPrimaryVertices)

# Fraction of the AK4PFHLT L1FastJet offset that CHS jets actually carry. The
# HLT L1 payload is derived for plain PF jets; applied unchanged it
# over-subtracts CHS jets (response falls with pileup). Applied by scaling the
# rho given to L1FastJet (offset ~ p1*rho*A, p0 negligible). The value gives a
# pileup-independent median response for 20-40 GeV jets (|eta|<2.5) in QCD MC
# (plain jets would want ~0.8 by the same criterion; they are left unscaled).
# Derived 2026-10-30 on the v21 calibration production for the CHS jets of
# scoutingToMiniAODDerivedCollections_cff (re-sorted vertices):
# ScoutingPuppiCalibration analysis/results/jec_kscan_stored.py, the production L1 rule re-applied to
# the stored jets, 10 files per QCD HT bin. Zero crossings at gen pT 20-40 /
# 40-100: 0.658 / 0.691 (online vertex order: 0.623). Supersedes 0.70 (v18).
# Applied by customizeForScoutingCHSScaledRho; kept with the PUPPI tune since
# both corrections rely on ScoutingRhoProducer's scale and are derived with
# the same ScoutingPuppiCalibration procedure.
SCOUTING_CHS_L1_RHO_SCALE = 0.66

# Fraction of the AK4PFHLT/AK8PFHLT L1FastJet offset that PUPPI jets actually
# carry (see SCOUTING_CHS_L1_RHO_SCALE above for CHS). The HLT L1 payload is
# derived for plain PF jets; applied unchanged it over-subtracts PUPPI jets
# (response falls with pileup), while dropping L1
# altogether (offline PUPPI practice) under-subtracts them, since scouting
# PUPPI still leaves pileup in the jets. Applied by scaling the rho given to
# L1FastJet (offset ~ p1*rho*A, p0 negligible). The value gives a
# pileup-independent median response for 20-40 GeV jets (|eta|<2.5) in QCD MC.
# Derived 2026-10-30 on the v21 calibration production for the jets this file
# builds (re-sorted vertices, PtMaxChargedUnassociated=4 / MinNeutralPtSlope
# 0.015): ScoutingPuppiCalibration analysis/results/jec_kscan_stored.py, the
# production L1 rule re-applied to the stored jets, 10 files per QCD HT bin.
# Zero crossings at gen pT 20-40 / 40-100: 0.674 / 0.710 (online vertex order:
# 0.665). Supersedes 0.37 / 0.59 (derive_puppi_l1_scale_v20.py: 25k events per
# HT bin, a statistical fluctuation of its lowest-pileup bin). Still closes
# after the PU-tier rescue fixes (v23 calibration production, 2026-12-04).
SCOUTING_PUPPI_L1_RHO_SCALE = 0.67
# AK8 PUPPI jets (AK8PFHLT payload): not derived separately yet. The scale stands for the fraction of the
# pileup energy that PUPPI removes, which does not depend on the jet size to first order (the area is part
# of the offset), so the AK4 value is used until an AK8 derivation is available.
SCOUTING_PUPPI_AK8_L1_RHO_SCALE = SCOUTING_PUPPI_L1_RHO_SCALE


def _scaledRho(scale):
    """rho scaled by <scale> for the L1FastJet correction of CHS and PUPPI jets (ScoutingRhoProducer's scale)."""
    return cms.EDProducer("ScoutingRhoProducer",
        src = cms.InputTag("fixedGridRhoFastjetAll"),
        scale = cms.double(scale),
    )


def customizeForScoutingCHSScaledRho(process):
    """L1FastJet of the CHS AK4 jets with rho scaled by SCOUTING_CHS_L1_RHO_SCALE instead of the full rho of
    the plain-PF payload. Requires the AK4 reclustered jets (customizeForScoutingAK4ReclusteredJets)."""
    if not hasattr(process, "fixedGridRhoFastjetAllScaledCHS"):
        process.fixedGridRhoFastjetAllScaledCHS = _scaledRho(SCOUTING_CHS_L1_RHO_SCALE)
        process.scoutingPFJetReclusterCHS2Task.add(process.fixedGridRhoFastjetAllScaledCHS)
    process.scoutingPFJetReclusterCHSCorrFactors.rho = cms.InputTag("fixedGridRhoFastjetAllScaledCHS")
    return process


def customizeForScoutingAK4PuppiJets(process, pName):
    """PUPPI-weighted AK4 scouting jets with the production PUPPI tune:
    eta-segmented MedEtaSF (data-derived, derive_eta_calibration.py),
    PtMaxChargedUnassociated=4, the PU-tier rescue (PuppiProducer's
    usePUTierRescue, also at 2.0<|eta|<2.5) and a neutral pT floor slope of
    0.015 per vertex. Validated at full statistics with ScoutingPuppiCalibration
    (variant "finalEtaCalibratedPUTierRescue") as a small, consistent efficiency
    gain for AK4/AK8/b-jets/tau jets/MET without a measurable fake-rate cost.

    No tagger on these jets: PUPPI reweights every constituent in [0,1], far
    outside the training distribution of the scouting UParT models.
    """
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from CommonTools.PileupAlgos.Puppi_cff import puppi

    # Track-matched vertex association: a per-vertex dz scan with the matched
    # reco::Tracks instead of the unreliable online particle.vertex(). Needed by
    # the PUPPI vertex association and for the dzSigToPV/dzSigToVertex0 inputs
    # of the PU-tier rescue (filled by the same producer).
    if not hasattr(process, "packedPFCandidatesTrackMatchedVtxAssoc"):
        process.packedPFCandidatesTrackMatchedVtxAssoc = process.packedPFCandidates.clone(
            useImprovedVertexAssociation = cms.bool(True),
            useTrackMatchedVertexAssociation = cms.bool(True),
        )

    # PU-tier rescue input: a genuine secondary-vertex daughter is never
    # truly "pileup" even when its dz fails the leading-vertex window -- see
    # ScoutingCandidateSVAssociationProducer.cc. svIdx is keyed to the candidates PUPPI runs on, while
    # the SV daughters point into packedPFCandidates:recoCands (index-aligned with them).
    process.scoutingPuppiPUTierRescueSVAssoc = cms.EDProducer("ScoutingCandidateSVAssociationProducer",
        candidates = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        svDaughterCandidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        secondaryVertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        dlenMin = cms.double(0.0),
        dlenSigMin = cms.double(3.0),
        produceTable = cms.bool(False),
    )

    process.scoutingPuppi = puppi.clone(
        candName = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        vertexName = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        useVertexAssociation = cms.bool(True),
        vertexAssociation = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "vtxass", pName),
        clonePackedCands = False,
        puppiDiagnostics = False,
        # Keep charged candidates without any vertex as LV above 4 GeV:
        # matched to the offline PF candidate of the same track, this bucket
        # (after the dz-scan association) is ~68% offline-PV at 3.5-4 GeV,
        # ~84% at 4-4.5 GeV and >92% above 5 GeV (v18 QCD + HH->bbtautau).
        PtMaxChargedUnassociated = cms.double(4.0),
        usePUTierRescue = cms.bool(True),
        puTierRescueMarginCap = cms.double(5.0),
        puTierRescueSvIdx = cms.InputTag("scoutingPuppiPUTierRescueSVAssoc", "svIdx"),
        puTierRescueDzSigToPV = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "dzSigToPV", pName),
        puTierRescueDzSigToVertex0 = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "dzSigToVertex0", pName),
    )
    # Eta-segmented central MedEtaSF (5 bins, [0,0.5,1.0,1.5,2.0,2.5]):
    # PuppiAlgo::fixAlgoEtaBin (PuppiAlgo.cc) reads etaMin/etaMax/ptMin/
    # MedEtaSF/RMSEtaSF/MinNeutralPt/MinNeutralPtSlope with a raw
    # std::vector::operator[], NO bounds checking -- all of them MUST have the
    # SAME length. ptMin/RMSEtaSF/MinNeutralPt replicate the cfi defaults
    # (0.0/1.0/0.2) in all bins; only MedEtaSF is eta-segmented.
    # MinNeutralPtSlope stays at the cfi default 0.015: 0.03 (v21 calibration
    # production) gave 12-18% more fake jets in QCD at the same real-jet yield
    # (the excess growing with pileup), with 1-2% worse resolution below 40 GeV.
    process.scoutingPuppi.algos[0].etaMin = cms.vdouble(0.0, 0.5, 1.0, 1.5, 2.0)
    process.scoutingPuppi.algos[0].etaMax = cms.vdouble(0.5, 1.0, 1.5, 2.0, 2.5)
    process.scoutingPuppi.algos[0].ptMin = cms.vdouble(0.0, 0.0, 0.0, 0.0, 0.0)
    process.scoutingPuppi.algos[0].MedEtaSF = cms.vdouble(0.60, 0.56, 0.36, 0.35, 0.35)
    process.scoutingPuppi.algos[0].RMSEtaSF = cms.vdouble(1.0, 1.0, 1.0, 1.0, 1.0)
    process.scoutingPuppi.algos[0].MinNeutralPt = cms.vdouble(0.2, 0.2, 0.2, 0.2, 0.2)
    process.scoutingPuppi.algos[0].MinNeutralPtSlope = cms.vdouble(0.015, 0.015, 0.015, 0.015, 0.015)

    jets = "recoScoutingPFJetReclusterPUPPI"
    process.recoScoutingPFJetReclusterPUPPI = ak4PFJets.clone(
        src = ("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        applyWeight = True,
        srcWeights = cms.InputTag("scoutingPuppi"),
        jetPtMin = 5,
    )

    # See SCOUTING_PUPPI_L1_RHO_SCALE at the top of this file.
    process.fixedGridRhoFastjetAllScaledPUPPI = _scaledRho(SCOUTING_PUPPI_L1_RHO_SCALE)
    _addJetCorrectionsAndCharge(process, "scoutingPFJetReclusterPUPPI", jets, "AK4PFHLT", pName,
                                rho="fixedGridRhoFastjetAllScaledPUPPI")
    _addPatJets(process, "scoutingPFJetReclusterPUPPI", "patScoutingPFJetReclusterPUPPI", jets)
    # the jets' daughters point into packedPFCandidatesTrackMatchedVtxAssoc, so the daughters are rekeyed with
    # its association
    _addSlimmedJets(process, "slimmedJetsPUPPI", "patScoutingPFJetReclusterPUPPI",
                    "packedPFCandidatesTrackMatchedVtxAssoc", pName)
    _addJetGenMatching(process, "scoutingPFJetReclusterPUPPI", jets, "patScoutingPFJetReclusterPUPPI",
                       genJets="slimmedGenJets", weights="scoutingPuppi")

    process.scoutingPFJetReclusterPUPPITask = cms.Task(
            process.packedPFCandidatesTrackMatchedVtxAssoc,
            process.scoutingPuppiPUTierRescueSVAssoc,
            process.scoutingPuppi,
            process.recoScoutingPFJetReclusterPUPPI,
            process.fixedGridRhoFastjetAllScaledPUPPI,
            process.scoutingPFJetReclusterPUPPICorrFactors,
            process.scoutingPFJetReclusterPUPPITracksAssociatorAtVertex, process.scoutingPFJetReclusterPUPPICharge,
            process.patScoutingPFJetReclusterPUPPI,
            process.slimmedJetsPUPPI,
            )
    process.scoutingPFJetReclusterPUPPIMCTask = cms.Task(
            process.scoutingPFJetReclusterPUPPIGenJetMatch,
            process.scoutingPFJetReclusterPUPPIGenPartonMatch,
            process.scoutingPFJetReclusterPUPPIGenParticleMatch,
            process.scoutingPFJetReclusterPUPPIFlavourAssociation,
            )

    _sortPrimaryVertices(process, pName)
    return process


def customizeForScoutingAK8PuppiJets(process, pName):
    """PUPPI-weighted AK8 scouting jets, with the PUPPI weights (scoutingPuppi)
    of customizeForScoutingAK4PuppiJets, which must run first. jetPtMin=170 and
    no gen parton matching, as for the plain AK8 jets: these are boosted-decay
    validation jets."""
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets

    jets = "recoScoutingFatPFJetReclusterPUPPI"
    process.recoScoutingFatPFJetReclusterPUPPI = ak4PFJets.clone(
        src = ("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        applyWeight = True,
        srcWeights = cms.InputTag("scoutingPuppi"),
        rParam = 0.8,
        jetPtMin = 170.0,
    )
    process.fixedGridRhoFastjetAllScaledPUPPIAK8 = _scaledRho(SCOUTING_PUPPI_AK8_L1_RHO_SCALE)
    _addJetCorrectionsAndCharge(process, "scoutingFatPFJetReclusterPUPPI", jets, "AK8PFHLT", pName,
                                rho="fixedGridRhoFastjetAllScaledPUPPIAK8")
    _addPatJets(process, "scoutingFatPFJetReclusterPUPPI", "patScoutingFatPFJetReclusterPUPPI", jets,
                partonMatch=False)
    _addSlimmedJets(process, "slimmedJetsAK8PUPPI", "patScoutingFatPFJetReclusterPUPPI",
                    "packedPFCandidatesTrackMatchedVtxAssoc", pName)
    _addJetGenMatching(process, "scoutingFatPFJetReclusterPUPPI", jets, "patScoutingFatPFJetReclusterPUPPI",
                       genJets="slimmedGenJetsAK8", rParam=0.8, weights="scoutingPuppi", partonMatch=False)

    process.scoutingFatPFJetReclusterPUPPITask = cms.Task(
            process.recoScoutingFatPFJetReclusterPUPPI,
            process.fixedGridRhoFastjetAllScaledPUPPIAK8, process.scoutingFatPFJetReclusterPUPPICorrFactors,
            process.scoutingFatPFJetReclusterPUPPITracksAssociatorAtVertex, process.scoutingFatPFJetReclusterPUPPICharge,
            process.patScoutingFatPFJetReclusterPUPPI,
            process.slimmedJetsAK8PUPPI,
            )
    process.scoutingFatPFJetReclusterPUPPIMCTask = cms.Task(
            process.scoutingFatPFJetReclusterPUPPIGenJetMatch,
            process.scoutingFatPFJetReclusterPUPPIFlavourAssociation,
            )

    _sortPrimaryVertices(process, pName)
    return process


def customizeForScoutingPuppiMET(process, pName):
    """PUPPI MET from the scouting PF candidates (NanoAOD table ScoutingPuppiMET:
    pt, phi, sumEt), the scouting analogue of offline PuppiMET (pfMetPuppi on
    puppiNoLep weights).

    The weights come from scoutingPuppiNoLep, a clone of the production
    scoutingPuppi (same eta-segmented tune, PtMaxCharged, PU-tier rescue and
    vertex association) with puppiNoLep = True: electrons and muons get
    weight 1 and are kept out of the PUPPI neighbour sums and pileup
    reference, as offline, so a lepton on a pileup vertex or without a
    vertex cannot lose its weight and fake MET. The clone must be made after
    customizeForScoutingAK4PuppiJets has applied the eta-segmented algos[0].
    PFMETProducer sums -p_T over
    packedPFCandidatesTrackMatchedVtxAssoc:recoCands, the collection the
    PUPPI weights are keyed to, with each candidate's weight. No MET
    significance (it needs jet resolutions that do not exist for scouting
    jets) and no type-1 correction.

    Checked 2026-11-03 on 2000 DY to mumu events with the ScoutingPuppiCalibration
    test cfg (keeps scoutingPuppiMETTable): the same PFMETProducer on the
    plain scoutingPuppi weights reproduces the MET recomputed from the stored
    candidate weights within 0.05 GeV in every event. puppiNoLep differs from
    simply forcing leptons to weight 1 by more than 5 GeV in 19% of DY events,
    because leptons no longer raise the alpha of nearby neutrals (FSR photons,
    pileup neutrals); the Z-recoil response at Z pT > 40 GeV is 0.87 (0.81 with
    leptons forced to 1), the perpendicular resolution is unchanged. Cost:
    0.5 ms/event for both modules (the full NanoAOD step is about 165 ms/event)."""
    from PhysicsTools.NanoAOD.common_cff import Var
    from RecoMET.METProducers.pfMetPuppi_cfi import pfMetPuppi

    process.scoutingPuppiNoLep = process.scoutingPuppi.clone(puppiNoLep = True)
    process.scoutingPuppiMET = pfMetPuppi.clone(
        src = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        srcWeights = cms.InputTag("scoutingPuppiNoLep"),
        alias = cms.string("scoutingPuppiMET"),
    )
    process.scoutingPuppiMETTable = cms.EDProducer("SimpleMETFlatTableProducer",
        src = cms.InputTag("scoutingPuppiMET"),
        name = cms.string("ScoutingPuppiMET"),
        doc = cms.string("PUPPI MET from the scouting PF candidates (production PUPPI tune with leptons at "
                          "weight 1, signal vertex as for the PUPPI jets); no type-1 correction"),
        singleton = cms.bool(True),
        extension = cms.bool(False),
        variables = cms.PSet(
            pt = Var("pt", float, doc="pt", precision=10),
            phi = Var("phi", float, doc="phi", precision=10),
            sumEt = Var("sumEt", float, doc="scalar sum of the weighted candidate pT", precision=10),
        ),
    )
    process.scoutingPuppiMETTask = cms.Task(process.scoutingPuppiNoLep, process.scoutingPuppiMET,
                                            process.scoutingPuppiMETTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiMETTask)
    _sortPrimaryVertices(process, pName)
    return process


def customizeForScoutingPuppiCandidateWeightEmbedding(process, pName, candSrcTarget="packedPFCandidates"):
    """Embed process.scoutingPuppi's calibrated weight into a clone of
    process.<candSrcTarget>, WITHOUT touching candidate p4 -- see
    ScoutingPuppiWeightedPackedCandidateProducer.cc for the mechanism
    (candidates are matched by physical-particle identity via origIdx, not
    positional index, so this works whether candSrcTarget is a same-size or
    a subset/reordered collection relative to the candidates PUPPI's own
    weight was computed from).

    Requires customizeForScoutingAK4PuppiJets to have already run (needs
    process.scoutingPuppi and process.packedPFCandidatesTrackMatchedVtxAssoc
    -- the collection scoutingPuppi's weight is keyed to).

    candSrcTarget selects which existing pat::PackedCandidateCollection to
    clone+embed:
      - "packedPFCandidates" (default): the plain, non-CHS collection that
        feeds slimmedJets/slimmedJetsAK8/slimmedSecondaryVertices/
        slimmedCandidateSecondaryVertices (SVs are always built from these,
        regardless of which jet collection a given ntuplizer config
        actually reads).
      - "packedPFCandidatesCHS": the CHS collection that feeds slimmedJetsCHS
        (the CHS AK4 jets).
      - "packedPFCandidatesTrackMatchedVtxAssoc": the SAME collection
        process.scoutingPuppi itself reads from -- i.e. the PUPPI jets'
        OWN constituent collection. Embedding here is a trivial 1:1
        origIdx self-match (every candidate's origIdx is present in its
        own collection by construction), so ScoutingPFJetReclusterPUPPI/
        ScoutingFatPFJetReclusterPUPPI's own daughters end up carrying a
        real puppiWeight() too, once slimmedJetsPUPPI/slimmedJetsAK8PUPPI
        are redirected to the output below -- mirroring how offline
        MiniAOD PackedCandidates natively carry puppiWeight() alongside
        their unweighted p4.

    Redirects whichever of slimmedJets/slimmedJetsAK8/slimmedJetsCHS/
    slimmedJetsPUPPI/slimmedJetsAK8PUPPI/slimmedSecondaryVertices/
    slimmedCandidateSecondaryVertices and the AK4 UParT tag infos of the
    plain and CHS jets already exist in the process and are appropriate for
    the chosen target, so that the tagger inputs carry the same PUPPI weights
    as the DeepNtuplizer training inputs.
    """
    outputMods = {"packedPFCandidates": "packedPFCandidatesPuppiWeighted",
                  "packedPFCandidatesCHS": "packedPFCandidatesCHSPuppiWeighted",
                  "packedPFCandidatesTrackMatchedVtxAssoc": "packedPFCandidatesTrackMatchedVtxAssocPuppiWeighted"}
    if candSrcTarget not in outputMods:
        raise ValueError("Unknown candSrcTarget %r (expected one of %s)" % (candSrcTarget, ", ".join(outputMods)))

    outputMod = outputMods[candSrcTarget]
    if not hasattr(process, outputMod):
        setattr(process, outputMod, cms.EDProducer("ScoutingPuppiWeightedPackedCandidateProducer",
            packedCandidates = cms.InputTag(candSrcTarget, "", pName),
            packedCandidatesAssociation = cms.InputTag(candSrcTarget, "", pName),
            recoCandidates = cms.InputTag(candSrcTarget, "recoCands", pName),
            recoCandidatesOrigIdx = cms.InputTag(candSrcTarget, "origIdx", pName),
            tracks = cms.InputTag("scoutingTracks"),
            puppiWeightCandidates = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
            puppiWeightCandidatesOrigIdx = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "origIdx", pName),
            puppiWeights = cms.InputTag("scoutingPuppi"),
        ))

    # scoutingToMiniAOD_cff already defines slimmedJets/slimmedJetsAK8 as PatFromScoutingJetProducer stubs
    # without a packedPFCandidates parameter, so only the PATJetSlimmer versions of the reclustered jets
    # (customizeForScoutingAK4/AK8ReclusteredJets) are retargeted.
    weightedTag = cms.InputTag(outputMod, "", pName)
    if candSrcTarget == "packedPFCandidates":
        if hasattr(process, "slimmedJets") and process.slimmedJets.type_() == "PATJetSlimmer":
            process.slimmedJets.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedJetsAK8") and process.slimmedJetsAK8.type_() == "PATJetSlimmer":
            process.slimmedJetsAK8.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedSecondaryVertices"):
            process.slimmedSecondaryVertices.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedCandidateSecondaryVertices"):
            process.slimmedCandidateSecondaryVertices.packedPFCandidates = weightedTag
        if hasattr(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos"):
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos.packed_candidates_association = weightedTag
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos.packed_candidates_puppi_weight = True
    elif candSrcTarget == "packedPFCandidatesCHS":
        if hasattr(process, "slimmedJetsCHS"):
            process.slimmedJetsCHS.packedPFCandidates = weightedTag
        if hasattr(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS"):
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS.packed_candidates_association = weightedTag
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS.packed_candidates_puppi_weight = True
    else:
        if hasattr(process, "slimmedJetsPUPPI"):
            process.slimmedJetsPUPPI.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedJetsAK8PUPPI"):
            process.slimmedJetsAK8PUPPI.packedPFCandidates = weightedTag

    _sortPrimaryVertices(process, pName)
    return process


def customiseScoutingNanoDerivedPuppi(process, pName):
    """The scouting PUPPI part of customiseScoutingNanoDerived: the scaled L1 rho of the CHS jets, AK4 and AK8
    PUPPI jets with their NanoAOD tables, PUPPI MET, and the PUPPI weights embedded into the packed candidates of the plain and CHS jets and
    of the SVs (as in the DeepNtuplizer configs with puppiWeights=True), which the UParT tag infos then read.
    Requires the AK4 reclustered jets (customizeForScoutingAK4ReclusteredJets)."""
    from PhysicsTools.NanoAOD.common_cff import Var, P4Vars
    from PhysicsTools.NanoAOD.jetMC_cff import jetMCTable, fatJetMCTable, genJetAK8Table

    process = customizeForScoutingCHSScaledRho(process)
    process = customizeForScoutingAK4PuppiJets(process, pName)
    process = customizeForScoutingAK8PuppiJets(process, pName)
    process = customizeForScoutingPuppiMET(process, pName)
    process = customizeForScoutingPuppiCandidateWeightEmbedding(process, pName)
    process = customizeForScoutingPuppiCandidateWeightEmbedding(process, pName, candSrcTarget="packedPFCandidatesCHS")
    process.scoutingNanoSequence.associate(cms.Task(process.packedPFCandidatesPuppiWeighted,
                                                    process.packedPFCandidatesCHSPuppiWeighted))
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPITask)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPIMCTask)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPITask)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPIMCTask)

    _addJetTables(process, "scoutingPFJetReclusterPUPPI", "patScoutingPFJetReclusterPUPPI", "ScoutingPFJetReclusterPUPPI",
                  "AK4 scouting jets reclustered with PUPPI weighting (production tune: eta-segmented "
                  "MedEtaSF + PtMaxChargedUnassociated=4 + the sv_or_margin PU-tier rescue; JEC AK4PFHLT "
                  "with the L1 rho scaled by %.2f)" % SCOUTING_PUPPI_L1_RHO_SCALE,
                  _pfJetVariables(), jetMCTable, genParticleMatch="scoutingPFJetReclusterPUPPIGenParticleMatch")

    # AK8 PUPPI jets: AK8 gen jets are not in the scouting NanoAOD otherwise
    AK8JetVariables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
    )
    if _runOnMC(process) and not hasattr(process, "genJetAK8Table"):
        process.genJetAK8Table = genJetAK8Table.clone()
        process.genJetAK8TableTask = cms.Task(process.genJetAK8Table)
        process.scoutingNanoSequence.associate(process.genJetAK8TableTask)
    _addJetTables(process, "scoutingFatPFJetReclusterPUPPI", "patScoutingFatPFJetReclusterPUPPI",
                  "ScoutingFatPFJetReclusterPUPPI",
                  "AK8 scouting jets reclustered with PUPPI weighting, same production tune as "
                  "ScoutingPFJetReclusterPUPPI, for boosted-decay validation",
                  AK8JetVariables, fatJetMCTable)

    process.scoutingPFJetReclusterPUPPITableTask = cms.Task(process.scoutingPFJetReclusterPUPPITable)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPITableTask)

    process.scoutingFatPFJetReclusterPUPPITableTask = cms.Task(process.scoutingFatPFJetReclusterPUPPITable)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPITableTask)

    if _runOnMC(process):
        process.scoutingPFJetReclusterPUPPIMCTableTask = cms.Task(process.scoutingPFJetReclusterPUPPIMCTask, process.scoutingPFJetReclusterPUPPIMCTable, process.scoutingPFJetReclusterPUPPIGenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPIMCTableTask)

        process.scoutingFatPFJetReclusterPUPPIMCTableTask = cms.Task(process.scoutingFatPFJetReclusterPUPPIMCTask, process.scoutingFatPFJetReclusterPUPPIMCTable)
        process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPIMCTableTask)

    _sortPrimaryVertices(process, pName)
    return process

import FWCore.ParameterSet.Config as cms

from ScoutingPuppiCalibration.Calibration.variants import DEFAULT_VARIANTS
from PhysicsTools.PatFromScouting.scoutingToMiniAODDerivedCollections_cff import SCOUTING_PUPPI_L1_RHO_SCALE


def _scaledPuppiRho(process, scale=None):
    """Rho for L1FastJet of PUPPI jets: the scouting rho scaled by
    SCOUTING_PUPPI_L1_RHO_SCALE (see its comment in
    scoutingToMiniAODDerivedCollections_cff.py). Normally already built by
    the production customizeForScoutingAK4PuppiJets; built here otherwise.
    A variant whose PUPPI settings leave a different amount of pileup in the
    jets can set its own scale (variant parameter "puppiL1RhoScale"), which
    gets its own module."""
    if scale is not None and scale != SCOUTING_PUPPI_L1_RHO_SCALE:
        mod = "fixedGridRhoFastjetAllScaledPUPPI%s" % ("%.3f" % scale).replace(".", "p").rstrip("0")
        if not hasattr(process, mod):
            setattr(process, mod, cms.EDProducer("ScoutingRhoProducer",
                src = cms.InputTag("fixedGridRhoFastjetAll"),
                scale = cms.double(scale),
            ))
            setattr(process, mod + "Task", cms.Task(getattr(process, mod)))
            process.scoutingNanoSequence.associate(getattr(process, mod + "Task"))
        return cms.InputTag(mod)
    if not hasattr(process, "fixedGridRhoFastjetAllScaledPUPPI"):
        process.fixedGridRhoFastjetAllScaledPUPPI = cms.EDProducer("ScoutingRhoProducer",
            src = cms.InputTag("fixedGridRhoFastjetAll"),
            scale = cms.double(SCOUTING_PUPPI_L1_RHO_SCALE),
        )
        process.scoutingPuppiCalibScaledRhoTask = cms.Task(process.fixedGridRhoFastjetAllScaledPUPPI)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibScaledRhoTask)
    return cms.InputTag("fixedGridRhoFastjetAllScaledPUPPI")

# See ScoutingPuppiCalibration/python/variants.py for the variant grid
# itself (kept in a separate, CMSSW-import-free module so analysis scripts
# can read the variant names/params without needing a full CMSSW
# environment). Briefly: "nominal" is the unmodified stock puppi
# configuration (baseline); coneSmall/coneLarge/rmsPtMinLoose probe the
# per-particle alpha-discrimination axis; neutralPtLoose/neutralPtTight probe
# the jet-level neutral-pt-threshold axis. Scouting jets/taggers elsewhere in
# this workflow are restricted to |eta|<=2.5 (entirely the "central" PUPPI
# region), so the forward-region knobs may turn out not to matter for this
# final state -- check that on the first pass before reading much into the
# forward-region comparisons.


def _applyVariantParams(mod, params):
    """Mutate a puppi.clone() in place according to one DEFAULT_VARIANTS entry.

    mod.algos[0] is the central-eta PSet (wraps puppiCentral), mod.algos[1] is
    the forward-eta PSet (wraps puppiForward) -- see CommonTools/PileupAlgos/
    python/Puppi_cff.py. Safe to mutate per-variant because .clone() deep-copies
    the whole algos VPSet.
    """
    if "central_cone" in params:
        mod.algos[0].puppiAlgos[0].cone = cms.double(params["central_cone"])
    if "forward_cone" in params:
        mod.algos[1].puppiAlgos[0].cone = cms.double(params["forward_cone"])
    if "central_rmsPtMin" in params:
        mod.algos[0].puppiAlgos[0].rmsPtMin = cms.double(params["central_rmsPtMin"])
    if "forward_rmsPtMin" in params:
        mod.algos[1].puppiAlgos[0].rmsPtMin = cms.double(params["forward_rmsPtMin"])
    # central_* below mutate algos[0]'s MedEtaSF/RMSEtaSF/MinNeutralPt/
    # MinNeutralPtSlope, which the offline recalibration scans (this
    # session's puppi_recompute.py/run_puppi_recalibration.py) tune as
    # medEtaSF/rmsEtaSF/minNeutralPt/minNeutralPtSlope -- not explicitly set
    # by Puppi_cff.py's algos[0] override (it only sets puppiAlgos=
    # puppiCentral), so these come from PuppiProducer_cfi's registered
    # defaults (1.0/1.0/0.2/0.015) until overridden here, exactly like
    # fwd_MedEtaSF etc. override algos[1]'s cfi-registered forward defaults.
    if "central_eta_edges" in params:
        # Finer |eta| segmentation WITHIN the central region (2026-08-14,
        # derive_eta_calibration.py's bisection-fit profile): PuppiAlgo.h/.cc
        # already support an arbitrary number of |eta| sub-bins per algo
        # block via parallel std::vector<double> (etaMin/etaMax/ptMin/
        # MedEtaSF/RMSEtaSF/MinNeutralPt/MinNeutralPtSlope) -- this is the
        # SAME mechanism the stock forward block already uses for its 2
        # sub-bins (Puppi_cff.py's algos[1]), just applied to algos[0] with
        # more bins. CRITICAL: PuppiAlgo::fixAlgoEtaBin (PuppiAlgo.cc) reads
        # all of these with a raw std::vector::operator[], NO bounds
        # checking -- every one of the 6 vectors below MUST end up the
        # SAME length as etaMin/etaMax or PuppiAlgo indexes out of bounds
        # (undefined behavior, not a clean exception). So this branch always
        # explicitly sets all 6, never leaving any at the cfi-registered
        # length-1 default, even for entries params doesn't override.
        edges = params["central_eta_edges"]
        n_bins = len(edges) - 1

        def _etaVec(key, default):
            v = params.get(key, default)
            if isinstance(v, (list, tuple)):
                if len(v) != n_bins:
                    raise ValueError(
                        "%s has %d entries, expected %d to match central_eta_edges (%d bins)"
                        % (key, len(v), n_bins, n_bins))
                return cms.vdouble(*v)
            return cms.vdouble(*([v] * n_bins))

        mod.algos[0].etaMin = cms.vdouble(*edges[:-1])
        mod.algos[0].etaMax = cms.vdouble(*edges[1:])
        mod.algos[0].ptMin = _etaVec("central_ptMin", 0.0)
        mod.algos[0].MedEtaSF = _etaVec("central_MedEtaSF", 1.0)
        mod.algos[0].RMSEtaSF = _etaVec("central_RMSEtaSF", 1.0)
        mod.algos[0].MinNeutralPt = _etaVec("central_MinNeutralPt", 0.2)
        mod.algos[0].MinNeutralPtSlope = _etaVec("central_MinNeutralPtSlope", 0.015)
    else:
        if "central_MedEtaSF" in params:
            mod.algos[0].MedEtaSF = cms.vdouble(params["central_MedEtaSF"])
        if "central_RMSEtaSF" in params:
            mod.algos[0].RMSEtaSF = cms.vdouble(params["central_RMSEtaSF"])
        if "central_MinNeutralPt" in params:
            mod.algos[0].MinNeutralPt = cms.vdouble(params["central_MinNeutralPt"])
        if "central_MinNeutralPtSlope" in params:
            mod.algos[0].MinNeutralPtSlope = cms.vdouble(params["central_MinNeutralPtSlope"])
    if "fwd_MinNeutralPt" in params:
        mod.algos[1].MinNeutralPt = cms.vdouble(*params["fwd_MinNeutralPt"])
    if "fwd_MinNeutralPtSlope" in params:
        mod.algos[1].MinNeutralPtSlope = cms.vdouble(*params["fwd_MinNeutralPtSlope"])
    if "fwd_RMSEtaSF" in params:
        mod.algos[1].RMSEtaSF = cms.vdouble(*params["fwd_RMSEtaSF"])
    if "fwd_MedEtaSF" in params:
        mod.algos[1].MedEtaSF = cms.vdouble(*params["fwd_MedEtaSF"])


def _sortedPVSuffix(params):
    algo = params["sortedPrimaryVertex"]
    return "SortedPV" + algo[0].upper() + algo[1:]


def _candSrcFor(params):
    """packedPFCandidates instance a variant's PUPPI runs on."""
    if params.get("sortedPrimaryVertex"):
        return "packedPFCandidatesTrackMatchedVtxAssoc" + _sortedPVSuffix(params)
    if params.get("trackMatchedVertexAssociation"):
        return "packedPFCandidatesTrackMatchedVtxAssoc"
    if params.get("improvedVertexAssociation"):
        return "packedPFCandidatesImprovedVtxAssoc"
    return "packedPFCandidates"


def _vertexSrcFor(params):
    """Vertex collection whose entry 0 is the variant's signal vertex."""
    if params.get("sortedPrimaryVertex"):
        return "scoutingPrimaryVertices" + _sortedPVSuffix(params)
    return "offlineSlimmedPrimaryVertices"


def _addSortedPrimaryVertices(process, pName, params):
    """Prototype (2026-10-28): re-rank the scouting vertices with
    ScoutingPrimaryVertexSorter (PhysicsTools/PatFromScouting) so vertex 0 is
    the hard scatter, and build a track-matched packedPFCandidates instance
    on the re-sorted vertices for variants with sortedPrimaryVertex=<algo>
    (see variants.py SORTED_PV_PROTOTYPE_VARIANTS). The online-order
    collection stays the dz reference for the candidate producer's
    linear-shift fallback and particle.vertex() indices. Also adds the
    ScoutingPV<Suffix> event table (online vs re-sorted vertex 0) and, once,
    the GenVtx table, to measure how often each vertex 0 is the hard scatter.
    Built once per algo; returns the candidate producer label.
    """
    from PhysicsTools.NanoAOD.common_cff import ExtVar
    suffix = _sortedPVSuffix(params)
    vtxMod = _vertexSrcFor(params)
    candMod = _candSrcFor(params)
    if hasattr(process, candMod):
        return candMod
    base = process.packedPFCandidatesTrackMatchedVtxAssoc
    setattr(process, vtxMod, cms.EDProducer("ScoutingPrimaryVertexSorter",
        src = base.src,
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        tracks = base.tracks,
        algo = cms.string(params["sortedPrimaryVertex"]),
    ))
    setattr(process, candMod, base.clone(
        vertices = cms.InputTag(vtxMod, "", pName),
        dzReferenceVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    ))
    # SV daughters for the PU-tier rescue, with flight distances from the
    # re-sorted vertex 0 (the generic per-candSrcMod instance in
    # customiseForScoutingPuppiCalibration would use the online one)
    svAssocMod = "scoutingPuppiCalibSVAssoc" + candMod[len("packedPFCandidates"):]
    setattr(process, svAssocMod, cms.EDProducer("ScoutingCandidateSVAssociationProducer",
        candidates = cms.InputTag(candMod, "recoCands", pName),
        svDaughterCandidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        secondaryVertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
        primaryVertices = cms.InputTag(vtxMod, "", pName),
        dlenMin = cms.double(0.0),
        dlenSigMin = cms.double(3.0),
    ))
    tblMod = "scoutingPV%sTable" % suffix
    setattr(process, tblMod, cms.EDProducer("GlobalVariablesTableProducer",
        name = cms.string("ScoutingPV%s" % suffix),
        variables = cms.PSet(
            nVertices = ExtVar(cms.InputTag(vtxMod, "nVertices"), "int", doc="number of scouting vertices"),
            onlineIndexOfFirst = ExtVar(cms.InputTag(vtxMod, "onlineIndexOfFirst"), "int",
                                        doc="online index of the vertex ranked first (0 = unchanged)"),
            firstZ = ExtVar(cms.InputTag(vtxMod, "firstZ"), "float", doc="z of the vertex ranked first [cm]",
                            precision=-1),
            onlineFirstZ = ExtVar(cms.InputTag(vtxMod, "onlineFirstZ"), "float",
                                  doc="z of the online vertex 0 [cm]", precision=-1),
            scoreFirst = ExtVar(cms.InputTag(vtxMod, "scoreFirst"), "float",
                                doc="score of the vertex ranked first [GeV^2]", precision=10),
            scoreOnlineFirst = ExtVar(cms.InputTag(vtxMod, "scoreOnlineFirst"), "float",
                                      doc="score of the online vertex 0 [GeV^2]", precision=10),
        ),
    ))
    tasks = [getattr(process, vtxMod), getattr(process, candMod), getattr(process, svAssocMod), getattr(process, tblMod)]
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if runOnMC and not hasattr(process, "genVertexTable"):
        from PhysicsTools.NanoAOD.genVertex_cff import genVertexTable
        process.genVertexTable = genVertexTable.clone()
        tasks.append(process.genVertexTable)
    setattr(process, "scoutingPuppiCalib%sTask" % suffix, cms.Task(*tasks))
    process.scoutingNanoSequence.associate(getattr(process, "scoutingPuppiCalib%sTask" % suffix))
    _addSortedPVCHSJets(process, pName, params)
    return candMod


def _addSortedPVCHSJets(process, pName, params):
    """CHS AK4 jets on the re-sorted vertices: clones of the production CHS
    chain (scoutingToMiniAODDerivedCollections_cff.customizeForScouting
    AK4ReclusteredJets, same scaled-rho JEC) on a packedPFCandidatesCHS
    instance that drops charged candidates of every vertex except the
    re-sorted vertex 0. No UParT tagging. Table ScoutingPFJetReclusterCHS<Suffix>,
    directly comparable with ScoutingPFJetReclusterCHS."""
    from PhysicsTools.NanoAOD.jetMC_cff import jetMCTable
    suffix = _sortedPVSuffix(params)
    vtx = cms.InputTag(_vertexSrcFor(params), "", pName)
    lab = lambda pattern: pattern % ("CHS" + suffix)
    candMod = "packedPFCandidatesCHS" + suffix
    setattr(process, candMod, process.packedPFCandidatesCHS.clone(
        vertices = vtx,
        dzReferenceVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    ))
    recoMod = lab("recoScoutingPFJetRecluster%s")
    setattr(process, recoMod, process.recoScoutingPFJetReclusterCHS.clone(src = (candMod, "recoCands", pName)))
    corrMod = lab("scoutingPFJetRecluster%sCorrFactors")
    setattr(process, corrMod, process.scoutingPFJetReclusterCHSCorrFactors.clone(src = recoMod, primaryVertices = vtx))
    tavMod = lab("scoutingPFJetRecluster%sTracksAssociatorAtVertex")
    setattr(process, tavMod, process.scoutingPFJetReclusterCHSTracksAssociatorAtVertex.clone(
        jets = cms.InputTag(recoMod), pvSrc = vtx))
    chgMod = lab("scoutingPFJetRecluster%sCharge")
    setattr(process, chgMod, process.scoutingPFJetReclusterCHSCharge.clone(src = cms.InputTag(tavMod)))
    gjmMod = lab("scoutingPFJetRecluster%sGenJetMatch")
    setattr(process, gjmMod, process.scoutingPFJetReclusterCHSGenJetMatch.clone(src = cms.InputTag(recoMod)))
    gpmMod = lab("scoutingPFJetRecluster%sGenPartonMatch")
    setattr(process, gpmMod, process.scoutingPFJetReclusterCHSGenPartonMatch.clone(src = cms.InputTag(recoMod)))
    flavMod = lab("scoutingPFJetRecluster%sFlavourAssociation")
    setattr(process, flavMod, process.scoutingPFJetReclusterCHSFlavourAssociation.clone(jets = cms.InputTag(recoMod)))
    patMod = lab("patScoutingPFJetRecluster%s")
    setattr(process, patMod, process.patScoutingPFJetReclusterCHS.clone(
        jetSource = recoMod,
        jetCorrFactorsSource = [corrMod],
        addBTagInfo = False,
        addDiscriminators = False,
        discriminatorSources = [],
        jetChargeSource = chgMod,
        genPartonMatch = cms.InputTag(gpmMod),
        genJetMatch = cms.InputTag(gjmMod),
        JetFlavourInfoSource = cms.InputTag(flavMod),
    ))
    tblMod = lab("scoutingPFJetRecluster%sTable")
    tbl = process.scoutingPFJetReclusterCHS2Table.clone(
        src = cms.InputTag(patMod),
        name = cms.string("ScoutingPFJetReclusterCHS" + suffix),
        doc = cms.string("AK4 scouting CHS jets, charged candidates kept only from the re-sorted vertex 0 "
                         "(ScoutingPrimaryVertexSorter, algo=%s); no tagger scores" % params["sortedPrimaryVertex"]),
    )
    for v in [v for v in tbl.variables.parameterNames_() if v.startswith("scoutUParT")]:
        delattr(tbl.variables, v)
    setattr(process, tblMod, tbl)
    mcTblMod = lab("scoutingPFJetRecluster%sMCTable")
    setattr(process, mcTblMod, jetMCTable.clone(src = cms.InputTag(patMod), name = tbl.name, cut = tbl.cut))
    tasks = [getattr(process, m) for m in (candMod, recoMod, corrMod, tavMod, chgMod, patMod, tblMod)]
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if runOnMC:
        tasks += [getattr(process, m) for m in (gjmMod, gpmMod, flavMod, mcTblMod)]
    setattr(process, lab("scoutingPFJetRecluster%sTask"), cms.Task(*tasks))
    process.scoutingNanoSequence.associate(getattr(process, lab("scoutingPFJetRecluster%sTask")))


def _addSortedPVCandidateTable(process, pName, params, vnames):
    """Candidate table for the re-sorted-vertex candidate instance (recoil
    validation): kinematics, pvAssocQuality against the re-sorted vertex 0
    and puppiWeight_<vname> per variant. Positionally aligned with
    ScoutingPuppiCalibTrackMatchedVtxAssocCand (same particles, same order,
    no CHS drop)."""
    from PhysicsTools.NanoAOD.common_cff import CandVars, ExtVar
    suffix = _sortedPVSuffix(params)
    candMod = _candSrcFor(params)
    externalVariables = dict(
        pvAssocQuality = ExtVar(cms.InputTag(candMod, "vtxass", pName), int,
                                doc="pat::PackedCandidate::PVAssociationQuality against the re-sorted vertex 0"),
    )
    for vname in vnames:
        vcap = vname[0].upper() + vname[1:]
        externalVariables["puppiWeight_%s" % vname] = ExtVar(
            cms.InputTag("scoutingPuppi%s" % vcap), float, doc="PUPPI weight, variant=%s" % vname, precision=12)
    tblMod = "scoutingPuppiCalib%sCandTable" % suffix
    setattr(process, tblMod, cms.EDProducer("SimplePFCandidateFlatTableProducer",
        src = cms.InputTag(candMod, "recoCands", pName),
        cut = cms.string(""),
        name = cms.string("ScoutingPuppiCalib%sCand" % suffix),
        doc = cms.string("Scouting PF candidates associated to the re-sorted vertices (variants=%s)" % ",".join(vnames)),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(CandVars),
        externalVariables = cms.PSet(**externalVariables),
    ))
    setattr(process, tblMod + "Task", cms.Task(getattr(process, tblMod)))
    process.scoutingNanoSequence.associate(getattr(process, tblMod + "Task"))


def customiseForScoutingPuppiCalibration(process, pName, variants=None, referenceVariant="ptMax4"):
    """Build one PUPPI-weighted AK4 jet collection per parameter variant.

    Mirrors the CHS block in PhysicsTools.PatFromScouting.
    scoutingToMiniAODDerivedCollections_cff.customizeForScoutingAK4ReclusteredJets:
    kinematics + JEC + charge + gen-matching only, no tagger rerun (the UParT/
    ParticleNet taggers are trained on un-weighted, non-CHS candidates, so
    PUPPI-reweighted constituents would be yet another train/inference
    mismatch). Requires customizeForScoutingAK4ReclusteredJets(process, pName)
    (i.e. customiseScoutingNanoDerived) to already have been run, since it
    reuses packedPFCandidates, offlineSlimmedPrimaryVertices, scoutingTracks,
    slimmedGenJets, prunedGenParticles and patJetPartonsNano from that step.
    """
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if variants is None:
        variants = DEFAULT_VARIANTS

    from CommonTools.PileupAlgos.Puppi_cff import puppi as _stockPuppi
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch, patJetPartonMatch
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano, jetMCTable
    from PhysicsTools.NanoAOD.common_cff import Var, P4Vars
    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer

    if not hasattr(process, "patJetPartonsNano"):
        process.patJetPartonsNano = patJetPartonsNano

    # Same kinematic/energy-fraction/multiplicity variables used for the
    # plain and CHS jet tables in scoutingToMiniAODDerivedCollections_cff.py,
    # redefined here since that module keeps its copy as a local variable.
    PFJetVariables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        hfHEF = Var("HFHadronEnergyFraction()", float, doc="hadronic Energy Fraction in HF", precision=10),
        hfEmEF = Var("HFEMEnergyFraction()", float, doc="electromagnetic Energy Fraction in HF", precision=10),
        muEF = Var("muonEnergyFraction()", float, doc="muon Energy Fraction", precision=10),
        chHadMultiplicity = Var("chargedHadronMultiplicity()", "int16", doc="number of charged hadrons in the jet"),
        neHadMultiplicity = Var("neutralHadronMultiplicity()", int, doc="number of neutral hadrons in the jet"),
        hfHadMultiplicity = Var("HFHadronMultiplicity()", int, doc="number of HF hadrons in the jet"),
        hfEMMultiplicity = Var("HFEMMultiplicity()", int, doc="number of HF EMs in the jet"),
        muMultiplicity = Var("muonMultiplicity()", int, doc="number of muons in the jet"),
        elMultiplicity = Var("electronMultiplicity()", int, doc="number of electrons in the jet"),
        phMultiplicity = Var("photonMultiplicity()", int, doc="number of photons in the jet"),
        nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
    )

    variantTasks = []
    variantMCTasks = []
    variantTableTasks = []
    variantMCTableTasks = []

    # vtxAssocImproved (see variants.py) needs its own packedPFCandidates
    # instance, built with useImprovedVertexAssociation=True, since that flag
    # changes the recoCands/vtxass products themselves rather than just how
    # PuppiProducer reads them. Built once, shared by any variant that asks
    # for it, and only if such a variant is actually present (this must run
    # after customiseScoutingNanoDerived, which is what defines
    # process.packedPFCandidates in the first place).
    if any(params.get("improvedVertexAssociation") and not params.get("trackMatchedVertexAssociation")
           for params in variants.values()):
        process.packedPFCandidatesImprovedVtxAssoc = process.packedPFCandidates.clone(
            useImprovedVertexAssociation = cms.bool(True),
        )
        process.scoutingPuppiCalibImprovedVtxAssocTask = cms.Task(process.packedPFCandidatesImprovedVtxAssoc)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibImprovedVtxAssocTask)

    # vtxAssocTrackMatched (see variants.py) needs its own packedPFCandidates
    # instance too, distinct from packedPFCandidatesImprovedVtxAssoc: both set
    # useImprovedVertexAssociation=True, but only this one also sets
    # useTrackMatchedVertexAssociation=True, so its recoCands/vtxass are
    # generally different (genuine per-vertex dz where a confident track
    # match exists, vtxAssocImproved's linear-shift dz otherwise).
    # Reuse the identical instance customiseScoutingNanoDerived already built
    # for production PUPPI (if any), so its configuration -- e.g. re-sorted
    # vertices with SCOUTING_SORT_PRIMARY_VERTICES -- carries over.
    if any(params.get("trackMatchedVertexAssociation") for params in variants.values()):
        if not hasattr(process, "packedPFCandidatesTrackMatchedVtxAssoc"):
            process.packedPFCandidatesTrackMatchedVtxAssoc = process.packedPFCandidates.clone(
                useImprovedVertexAssociation = cms.bool(True),
                useTrackMatchedVertexAssociation = cms.bool(True),
            )
        process.scoutingPuppiCalibTrackMatchedVtxAssocTask = cms.Task(process.packedPFCandidatesTrackMatchedVtxAssoc)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibTrackMatchedVtxAssocTask)

    for vname, params in variants.items():
        if params.get("sortedPrimaryVertex"):
            _addSortedPrimaryVertices(process, pName, params)
        candSrcMod = _candSrcFor(params)
        # EDM module labels must not contain underscores: outputCommands
        # keep/drop rules split on '_' expecting exactly 4 fields
        # (type_label_instance_process), and a label with embedded
        # underscores breaks that parse (confirmed at cmsRun time -- "keep
        # nanoaodFlatTable_scoutingPFJetReclusterPUPPI_nominal_Table_*_*" was
        # rejected as having too many fields). Use camelCase instead.
        vcap = vname[0].upper() + vname[1:]
        puppiMod = "scoutingPuppi%s" % vcap
        recoJetMod = "recoScoutingPFJetReclusterPUPPI%s" % vcap
        corrMod = "scoutingPFJetReclusterPUPPI%sCorrFactors" % vcap
        tavMod = "scoutingPFJetReclusterPUPPI%sTracksAssociatorAtVertex" % vcap
        chgMod = "scoutingPFJetReclusterPUPPI%sCharge" % vcap
        patMod = "patScoutingPFJetReclusterPUPPI%s" % vcap
        slimMod = "slimmedJetsPUPPI%s" % vcap
        gjmMod = "scoutingPFJetReclusterPUPPI%sGenJetMatch" % vcap
        gpmMod = "scoutingPFJetReclusterPUPPI%sGenPartonMatch" % vcap
        flavMod = "scoutingPFJetReclusterPUPPI%sFlavourAssociation" % vcap
        tblMod = "scoutingPFJetReclusterPUPPI%sTable" % vcap
        mcTblMod = "scoutingPFJetReclusterPUPPI%sMCTable" % vcap

        # --- PuppiProducer instance for this variant ---
        # useVertexAssociation=True + vertexAssociation="packedPFCandidates:vtxass"
        # reuses the Association<VertexCollection> + parallel ValueMap<int> of
        # pat::PackedCandidate::PVAssociationQuality that
        # Run3ScoutingParticleToPackedCandidateProducer already emits under
        # that instance label -- no new C++ needed.
        # useVertexAssociation defaults to True (trust the scouting candidate's
        # precomputed vtxass quality flag); the "vtxAssocOff" variant flips it
        # to False so PuppiProducer instead derives its own dz-threshold-based
        # categorization from the packed candidate's real dz()/fromPV() --
        # see the comment on vtxAssocOff in variants.py. vertexAssociation is
        # harmless to leave set either way: PuppiProducer only consumes()/
        # reads it when useVertexAssociation=True (PuppiProducer.cc L117-121).
        puppiClone = _stockPuppi.clone(
            candName = cms.InputTag(candSrcMod, "recoCands", pName),
            vertexName = cms.InputTag(_vertexSrcFor(params), "", pName),
            useVertexAssociation = params.get("useVertexAssociation", True),
            # required alongside useVertexAssociation=False -- see the long
            # comment on vtxAssocOff in variants.py for why (without it,
            # charged pileup rejection is effectively disabled for scouting's
            # |eta|<2.5, mostly-soft candidates).
            UseFromPVLooseTight = params.get("useFromPVLooseTight", False),
            vertexAssociation = cms.InputTag(candSrcMod, "vtxass", pName),
            clonePackedCands = False,
            puppiDiagnostics = (vname == referenceVariant),
            # PtMaxCharged: stock default is -1 (disabled). PuppiProducer.cc's
            # fUseVertexAssociation branch (the one every variant except
            # vtxAssocOff runs) was patched this session to read this same
            # top-level v15 knob -- see the "v15-style protection" comment
            # there -- so setting it here unconditionally protects high-pT
            # charged candidates the scouting vertex fit assigned to PU or
            # failed to associate at all, mirroring PUPPI v15 (DP-2021/001).
            # UseFromPV2Recovery/PtMinForFromPV2Recovery need no override:
            # Puppi_cff.py already sets them True/4. on _stockPuppi, so the
            # softer pT-floor half of that same patch is already active for
            # every variant below without any params.py change.
            PtMaxCharged = params.get("ptMaxCharged", -1.),
            PtMaxChargedUnassociated = params.get("ptMaxCharged", -1.),
            # Same kind of knob for charged candidates the dz scan assigns
            # to a PU vertex (PuppiProducer.cc, default -1/off).
            PtMaxChargedPUTier = params.get("ptMaxChargedPUTier", -1.),
        )
        # PU-tier (id==2) rescue (2026-08-25, see "finalEtaCalibratedPUTierRescue"
        # in variants.py): needs PuppiProducer.cc's new usePUTierRescue option.
        # puTierRescueDzSigToPV/puTierRescueRunnerUpDzSig are safe to key off
        # candSrcMod directly -- Run3ScoutingParticleToPackedCandidateProducer
        # fills those ValueMaps against the SAME OrphanHandle as recoCands
        # itself (pfHandle, see that plugin's produce()), so they share
        # candName's exact product id.
        #
        # svIdx does NOT: scoutingPuppiCalibSVAssoc (built by
        # _addCandidateSVAssociation, elsewhere in this function) is filled
        # against the BASE packedPFCandidates:recoCands product specifically
        # (its own "candidates" config). That's a *different* edm product
        # than candSrcMod:recoCands whenever candSrcMod != "packedPFCandidates"
        # (e.g. packedPFCandidatesTrackMatchedVtxAssoc here) -- same particle
        # content/ordering (confirmed elsewhere in this file, e.g. the
        # ScoutingPuppiCalibTrackMatchedVtxAssocCand table's svIdx join), but
        # edm::ValueMap lookup is by (ProductID, index), not raw index alone,
        # so reusing the base module's svIdx ValueMap against a
        # candSrcMod-keyed CandidatePtr throws "no associated value for given
        # product and index" at runtime (caught by this variant's own local
        # cmsRun smoke test, 2026-08-25) even though the two collections are
        # positionally identical. Fix: build a SEPARATE
        # ScoutingCandidateSVAssociationProducer instance keyed to
        # candSrcMod:recoCands whenever candSrcMod isn't the plain base
        # (shared across any variant using that same candSrcMod, built once).
        if params.get("usePUTierRescue"):
            if candSrcMod == "packedPFCandidates":
                svAssocMod = "scoutingPuppiCalibSVAssoc"  # built later by _addCandidateSVAssociation; keys already match
            else:
                svAssocMod = "scoutingPuppiCalibSVAssoc" + candSrcMod[len("packedPFCandidates"):]
                if not hasattr(process, svAssocMod):
                    setattr(process, svAssocMod, cms.EDProducer("ScoutingCandidateSVAssociationProducer",
                        candidates = cms.InputTag(candSrcMod, "recoCands", pName),
                        svDaughterCandidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
                        secondaryVertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
                        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
                        dlenMin = cms.double(0.0),
                        dlenSigMin = cms.double(3.0),
                    ))
                    svAssocTaskMod = svAssocMod + "Task"
                    setattr(process, svAssocTaskMod, cms.Task(getattr(process, svAssocMod)))
                    process.scoutingNanoSequence.associate(getattr(process, svAssocTaskMod))
            puppiClone.usePUTierRescue = cms.bool(True)
            puppiClone.puTierRescueMarginCap = cms.double(params.get("puTierRescueMarginCap", 5.0))
            puppiClone.puTierRescueSvIdx = cms.InputTag(svAssocMod, "svIdx")
            puppiClone.puTierRescueDzSigToPV = cms.InputTag(candSrcMod, "dzSigToPV", pName)
            puppiClone.puTierRescueDzSigToVertex0 = cms.InputTag(candSrcMod, "dzSigToVertex0", pName)
        _applyVariantParams(puppiClone, params)
        setattr(process, puppiMod, puppiClone)

        # --- reclustered AK4 jets: full (non-CHS) candidates, PUPPI-weighted ---
        # jetPtMin lowered 20->5 (2026-08-14, v16 production; 10 was an intermediate offline-validated step): the offline recompute+recluster
        # tool (scan_mitigation_point.py --clustering-ptmin) showed the
        # production 20 GeV floor was hiding the true effect -- PUPPI-
        # suppressed true b/tau-jets mostly MIGRATE to lower reconstructed pT
        # rather than losing all their constituents outright, so raising the
        # floor artificially inflates the apparent "missing jet" rate at low
        # true pT. Lowering it here doesn't force low-quality jets into any
        # analysis (users still apply their own pt selection downstream) --
        # it just stops silently discarding genuinely-reconstructable jets at
        # the NanoAOD level. Only this PUPPI-variant block is touched, not
        # the shared plain/CHS production blocks in
        # PhysicsTools.PatFromScouting.scoutingToMiniAODDerivedCollections_cff
        # (out of scope here -- those feed the main VVV production, not just
        # this calibration study, and didn't show the same migration effect:
        # plain/CHS efficiency was already flat/near-100% at the old floor).
        setattr(process, recoJetMod, ak4PFJets.clone(
            src = (candSrcMod, "recoCands", pName),
            applyWeight = True,
            srcWeights = cms.InputTag(puppiMod),
            jetPtMin = 5,
        ))

        # --- JEC: reuse AK4PFHLT, same approximation the CHS jets already use,
        # with the L1 offset scaled to the fraction PUPPI jets carry ---
        setattr(process, corrMod, patJetCorrFactors.clone(
            src = recoJetMod,
            levels = cms.vstring(
                "L1FastJet",
                "L2Relative",
                "L3Absolute",
                "L2L3Residual"),
            payload = cms.string("AK4PFHLT"),
            primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
            rho = _scaledPuppiRho(process, params.get("puppiL1RhoScale")),
        ))

        setattr(process, tavMod, ak4JetTracksAssociatorAtVertex.clone(
            jets = cms.InputTag(recoJetMod),
            coneSize = cms.double(0.4),
            tracks = cms.InputTag("scoutingTracks"),
            pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        ))
        setattr(process, chgMod, patJetCharge.clone(
            src = cms.InputTag(tavMod),
        ))

        # --- PAT-ify: kinematics/JEC/charge/gen-matching only, no tagger rerun ---
        setattr(process, patMod, _patJets.clone(
            jetSource = recoJetMod,
            addJetCorrFactors = True,
            jetCorrFactorsSource = [corrMod],
            addBTagInfo = False,
            addDiscriminators = False,
            addAssociatedTracks = False,
            addJetCharge = True,
            jetChargeSource = chgMod,
            addGenPartonMatch = runOnMC,
            embedGenPartonMatch = runOnMC,
            genPartonMatch = cms.InputTag(gpmMod),
            addGenJetMatch = runOnMC,
            embedGenJetMatch = runOnMC,
            genJetMatch = cms.InputTag(gjmMod),
            getJetMCFlavour = runOnMC,
            useLegacyJetMCFlavour = False,
            addJetFlavourInfo = runOnMC,
            JetFlavourInfoSource = cms.InputTag(flavMod),
        ))

        # --- slim: PUPPI does not drop constituents -> rekey against the
        # plain (non-CHS) packedPFCandidates, not packedPFCandidatesCHS ---
        setattr(process, slimMod, cms.EDProducer("PATJetSlimmer",
            src = cms.InputTag(patMod),
            packedPFCandidates = cms.InputTag(candSrcMod, "", pName),
            dropJetVars = cms.string("1"),
            dropDaughters = cms.string("0"),
            rekeyDaughters = cms.string("1"),
            dropTrackRefs = cms.string("1"),
            dropSpecific = cms.string("0"),
            dropTagInfos = cms.string("1"),
            modifyJets = cms.bool(True),
            mixedDaughters = cms.bool(False),
            modifierConfig = cms.PSet(modifications = cms.VPSet())
        ))

        # --- gen matching, same pattern as the plain/CHS blocks ---
        setattr(process, gjmMod, patJetGenJetMatch.clone(
            src = cms.InputTag(recoJetMod),
            matched = cms.InputTag("slimmedGenJets"),
            resolveByMatchQuality = cms.bool(True)
        ))
        setattr(process, gpmMod, patJetPartonMatch.clone(
            src = cms.InputTag(recoJetMod),
            matched = cms.InputTag("prunedGenParticles"),
        ))
        setattr(process, flavMod, patJetFlavourAssociation.clone(
            jets = cms.InputTag(recoJetMod),
            # required whenever the jet collection was clustered with
            # applyWeight/srcWeights (PUPPI): JetFlavourClustering needs the
            # same per-constituent weights for its internal ghost clustering,
            # otherwise it throws "No weights (e.g. PUPPI) given for weighted
            # jet collection" -- same pattern as stock
            # PhysicsTools/PatAlgos/python/tools/puppiJetMETReclusteringTools.py
            # (patJetFlavourAssociationPuppi.weights = cms.InputTag(puppiLabel)).
            weights = cms.InputTag(puppiMod),
            bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
            cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
            partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
            leptons = cms.InputTag("patJetPartonsNano", "leptons"),
        ))

        # --- NanoAOD tables ---
        setattr(process, tblMod, simplePATJetFlatTableProducer.clone(
            src = cms.InputTag(patMod),
            name = cms.string("ScoutingPFJetReclusterPUPPI_%s" % vname),
            doc = cms.string("AK4 scouting jets reclustered with PUPPI weighting, variant=%s "
                              "(JEC payload AK4PFHLT is an approximation, no dedicated "
                              "scouting-PUPPI payload exists)" % vname),
            cut = cms.string(""),
            variables = cms.PSet(
                PFJetVariables,
                rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
                charge = Var("jetCharge()", float, doc="charge", precision=10),
            ),
        ))
        setattr(process, mcTblMod, jetMCTable.clone(
            src = cms.InputTag(patMod),
            name = getattr(process, tblMod).name,
            cut = getattr(process, tblMod).cut,
        ))

        variantTasks.append(cms.Task(
            getattr(process, puppiMod),
            getattr(process, recoJetMod),
            getattr(process, corrMod),
            getattr(process, tavMod),
            getattr(process, chgMod),
            getattr(process, patMod),
            getattr(process, slimMod),
        ))
        variantMCTasks.append(cms.Task(
            getattr(process, gjmMod),
            getattr(process, gpmMod),
            getattr(process, flavMod),
        ))
        variantTableTasks.append(cms.Task(getattr(process, tblMod)))
        variantMCTableTasks.append(cms.Task(getattr(process, mcTblMod)))

    process.scoutingPuppiCalibJetTask = cms.Task(*variantTasks)
    process.scoutingPuppiCalibTableTask = cms.Task(*variantTableTasks)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibJetTask)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibTableTask)

    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if runOnMC:
        process.scoutingPuppiCalibJetMCTask = cms.Task(*variantMCTasks)
        process.scoutingPuppiCalibMCTableTask = cms.Task(*variantMCTableTasks)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibJetMCTask)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibMCTableTask)

    _addCandidateSVAssociation(process, pName)
    _addCandidateTable(process, pName, variants)
    # Collect ALL variants sharing each vtx-association path before building
    # its table (not one setattr(...) call per variant): both
    # _addTrackMatchedCandidateTable/_addImprovedCandidateTable used to be
    # called once per matching variant and unconditionally overwrite
    # process.scoutingPuppiCalib*VtxAssocCandTable each time -- harmless
    # while only one variant ever used a given path, but with a second
    # trackMatchedVertexAssociation variant added (chargedV15TrackMatched),
    # the second call silently clobbered the first's puppiWeight_<vname>
    # column entirely. Fixed by passing the full vname list once instead.
    trackMatchedVnames = [v for v, p in variants.items()
                          if p.get("trackMatchedVertexAssociation") and not p.get("sortedPrimaryVertex")]
    sortedPVAlgos = {}
    for v, p in variants.items():
        if p.get("sortedPrimaryVertex"):
            sortedPVAlgos.setdefault(p["sortedPrimaryVertex"], (p, []))[1].append(v)
    for p, vnames in sortedPVAlgos.values():
        _addSortedPVCandidateTable(process, pName, p, vnames)
    improvedVnames = [v for v, p in variants.items()
                       if p.get("improvedVertexAssociation") and not p.get("trackMatchedVertexAssociation")]
    if trackMatchedVnames:
        _addTrackMatchedCandidateTable(process, pName, trackMatchedVnames)
    if improvedVnames:
        _addImprovedCandidateTable(process, pName, improvedVnames)
    _addPuppiAlphaDiagnostics(process, pName, referenceVariant, variants)
    _addPileupTruthTable(process, pName)
    _addGenJetTable(process)
    _addRhoTable(process)

    return process


def customiseForScoutingPuppiWeightEmbedding(process, pName, variant="ptMax4",
                                              candSrcTarget="packedPFCandidates"):
    """Embed a calibrated PUPPI weight into a clone of process.<candSrcTarget>
    (the collection whose daughters jet clustering/tagging and SV building
    ultimately resolve to), WITHOUT touching candidate p4 -- see
    ScoutingPuppiWeightedPackedCandidateProducer.cc for the mechanism and
    rationale (avoids the train/inference mismatch the PUPPI-weighted-
    clustered jet variants above already deliberately avoid, by disabling
    tagging on themselves -- see customiseForScoutingPuppiCalibration's own
    docstring).

    candSrcTarget selects which existing pat::PackedCandidateCollection to
    clone+embed:
      - "packedPFCandidates" (default): the plain, non-CHS collection that
        feeds slimmedJets/slimmedJetsAK8/slimmedSecondaryVertices.
      - "packedPFCandidatesCHS": the CHS-filtered collection that feeds
        slimmedJetsCHS only. Requires customizeForScoutingAK4ReclusteredJets
        to already have built process.packedPFCandidatesCHS. Since CHS drops
        charged candidates assigned to a pileup vertex, its recoCands is a
        genuine subset/reordering of the PUPPI-variant candidate source
        (candSrcMod below) -- ScoutingPuppiWeightedPackedCandidateProducer
        matches candidates between the two by physical-particle identity
        (origIdx), not positional index, specifically so this case works.
    Each target produces its own output module (packedPFCandidatesPuppiWeighted
    or packedPFCandidatesCHSPuppiWeighted) and redirects only the jet/SV
    collection(s) actually built from that target.

    Unlike customiseForScoutingPuppiCalibration, this does NOT build any
    NanoAOD tables/Tasks on process.scoutingNanoSequence -- it targets plain
    EDM production configs (e.g. DeepNtuplizer_Scouting.py) that never build
    that sequence at all. Only the minimum needed to compute one
    PuppiProducer instance's weight ValueMap is built here: the vertex-
    association-variant packedPFCandidates clone (if not already present)
    and the PuppiProducer itself, following the exact same recipe
    customiseForScoutingPuppiCalibration uses for the same variant name (so
    calling both for the same variant in the same process is safe/idempotent
    -- each only builds what's missing).

    Requires process.packedPFCandidates, process.offlineSlimmedPrimaryVertices
    and process.scoutingTracks to already exist (i.e. call after
    scoutingToMiniAOD_cff has been loaded), and should run after the AK4/AK8
    reclustering + SV customizations so process.slimmedJets/.slimmedJetsAK8/
    .slimmedJetsCHS/.slimmedSecondaryVertices exist to redirect. The relevant
    collection's packedPFCandidates parameter is repointed at the new
    weight-embedded collection, so every downstream jet/SV daughter resolves
    to it.
    """
    from CommonTools.PileupAlgos.Puppi_cff import puppi as _stockPuppi

    if variant not in DEFAULT_VARIANTS:
        raise ValueError("Unknown PUPPI variant %r (known: %s)" % (variant, ", ".join(DEFAULT_VARIANTS)))
    params = DEFAULT_VARIANTS[variant]

    if candSrcTarget not in ("packedPFCandidates", "packedPFCandidatesCHS"):
        raise ValueError("Unknown candSrcTarget %r (expected packedPFCandidates or packedPFCandidatesCHS)"
                          % candSrcTarget)
    if candSrcTarget == "packedPFCandidatesCHS" and not hasattr(process, "packedPFCandidatesCHS"):
        raise RuntimeError("customiseForScoutingPuppiWeightEmbedding(candSrcTarget='packedPFCandidatesCHS') "
                            "requires process.packedPFCandidatesCHS -- call after "
                            "customizeForScoutingAK4ReclusteredJets")

    if params.get("trackMatchedVertexAssociation"):
        candSrcMod = "packedPFCandidatesTrackMatchedVtxAssoc"
    elif params.get("improvedVertexAssociation"):
        candSrcMod = "packedPFCandidatesImprovedVtxAssoc"
    else:
        candSrcMod = "packedPFCandidates"

    if candSrcMod != "packedPFCandidates" and not hasattr(process, candSrcMod):
        setattr(process, candSrcMod, process.packedPFCandidates.clone(
            useImprovedVertexAssociation = cms.bool(True),
            useTrackMatchedVertexAssociation = cms.bool(params.get("trackMatchedVertexAssociation", False)),
        ))

    vcap = variant[0].upper() + variant[1:]
    puppiMod = "scoutingPuppi%s" % vcap
    if not hasattr(process, puppiMod):
        # Same recipe as the per-variant PuppiProducer block in
        # customiseForScoutingPuppiCalibration -- see that function's
        # comments for the rationale behind each parameter.
        puppiClone = _stockPuppi.clone(
            candName = cms.InputTag(candSrcMod, "recoCands", pName),
            vertexName = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
            useVertexAssociation = params.get("useVertexAssociation", True),
            UseFromPVLooseTight = params.get("useFromPVLooseTight", False),
            vertexAssociation = cms.InputTag(candSrcMod, "vtxass", pName),
            clonePackedCands = False,
            puppiDiagnostics = False,
            PtMaxCharged = params.get("ptMaxCharged", -1.),
            PtMaxChargedUnassociated = params.get("ptMaxCharged", -1.),
        )
        # PU-tier rescue (2026-08-25/27) -- same recipe as the per-variant
        # block in customiseForScoutingPuppiCalibration, see that function's
        # comments for the full rationale/key-alignment gotcha.
        if params.get("usePUTierRescue"):
            if candSrcMod == "packedPFCandidates":
                svAssocMod = "scoutingPuppiCalibSVAssoc"
            else:
                svAssocMod = "scoutingPuppiCalibSVAssoc" + candSrcMod[len("packedPFCandidates"):]
                if not hasattr(process, svAssocMod):
                    setattr(process, svAssocMod, cms.EDProducer("ScoutingCandidateSVAssociationProducer",
                        candidates = cms.InputTag(candSrcMod, "recoCands", pName),
                        svDaughterCandidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
                        secondaryVertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
                        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
                        dlenMin = cms.double(0.0),
                        dlenSigMin = cms.double(3.0),
                    ))
            puppiClone.usePUTierRescue = cms.bool(True)
            puppiClone.puTierRescueMarginCap = cms.double(params.get("puTierRescueMarginCap", 5.0))
            puppiClone.puTierRescueSvIdx = cms.InputTag(svAssocMod, "svIdx")
            puppiClone.puTierRescueDzSigToPV = cms.InputTag(candSrcMod, "dzSigToPV", pName)
            puppiClone.puTierRescueDzSigToVertex0 = cms.InputTag(candSrcMod, "dzSigToVertex0", pName)
        _applyVariantParams(puppiClone, params)
        setattr(process, puppiMod, puppiClone)

    outputMod = "packedPFCandidatesCHSPuppiWeighted" if candSrcTarget == "packedPFCandidatesCHS" \
        else "packedPFCandidatesPuppiWeighted"
    setattr(process, outputMod, cms.EDProducer("ScoutingPuppiWeightedPackedCandidateProducer",
        packedCandidates = cms.InputTag(candSrcTarget, "", pName),
        packedCandidatesAssociation = cms.InputTag(candSrcTarget, "", pName),
        recoCandidates = cms.InputTag(candSrcTarget, "recoCands", pName),
        recoCandidatesOrigIdx = cms.InputTag(candSrcTarget, "origIdx", pName),
        tracks = cms.InputTag("scoutingTracks"),
        puppiWeightCandidates = cms.InputTag(candSrcMod, "recoCands", pName),
        puppiWeightCandidatesOrigIdx = cms.InputTag(candSrcMod, "origIdx", pName),
        puppiWeights = cms.InputTag(puppiMod),
    ))

    weightedTag = cms.InputTag(outputMod, "", pName)
    if candSrcTarget == "packedPFCandidatesCHS":
        if hasattr(process, "slimmedJetsCHS"):
            process.slimmedJetsCHS.packedPFCandidates = weightedTag
    else:
        if hasattr(process, "slimmedJets"):
            process.slimmedJets.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedJetsAK8"):
            process.slimmedJetsAK8.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedSecondaryVertices"):
            process.slimmedSecondaryVertices.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedCandidateSecondaryVertices"):
            process.slimmedCandidateSecondaryVertices.packedPFCandidates = weightedTag

    return process


def _addCandidateSVAssociation(process, pName):
    """Study-only diagnostic (added 2026-08-13, following up on this
    session's low-pT b/tau-jet efficiency mitigation study): exposes, per
    candidate, whether it is a daughter of a "good" (dlenSig>3) secondary
    vertex reconstructed from the SAME candidate collection PUPPI runs over
    -- see PhysicsTools/PatFromScouting/plugins/ScoutingCandidateSVAssociationProducer.cc's doc comment
    for the full rationale (charged candidates in the CompatibilityDz/"PU"
    tier get hard-zeroed by assign_id purely on dz-compatibility with the
    leading vertex, with no awareness that a genuinely displaced b-hadron
    decay product can legitimately fail that dz window while still
    belonging to the hard-scatter jet -- this table lets that hypothesis be
    tested directly against reconstructed secondary vertices instead of
    only inferred indirectly from efficiency numbers).

    Requires customiseScoutingNanoDerived to have already run (defines
    process.inclusiveCandidateSecondaryVertices via
    customiseForScoutingSecondaryCandidateVertices, and
    process.offlineSlimmedPrimaryVertices) -- see customiseScoutingPuppi
    CalibrationNano's call order.

    Does NOT change any production PUPPI weight -- this only adds new
    NanoAOD columns/tables for offline study. Wiring an SV-based rescue
    into the actual PUPPI weight (e.g. via puppi_recompute.recompute_weight,
    mirroring its rescue_pu_tier idealized-ceiling option) is a follow-up
    step once this diagnostic's real-data distributions are inspected.
    """
    process.scoutingPuppiCalibSVAssoc = cms.EDProducer("ScoutingCandidateSVAssociationProducer",
        candidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        secondaryVertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        dlenMin = cms.double(0.0),
        dlenSigMin = cms.double(3.0),
    )
    process.scoutingPuppiCalibSVAssocTask = cms.Task(process.scoutingPuppiCalibSVAssoc)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibSVAssocTask)


def _dzDiagnosticExtVars(candSrcMod, pName):
    """dzToPV/dzSigToPV/runnerUpDzSig ExternalVariables, sourced from
    Run3ScoutingParticleToPackedCandidateProducer's own new ValueMap outputs
    (added 2026-08-13, same producer instance as vtxass/quality -- see that
    plugin's produce() for the exact computation). Only meaningful (non-NaN)
    for candSrcMod instances with useImprovedVertexAssociation=True; shared
    by all three candidate tables (_addCandidateTable/_addImprovedCandidate
    Table/_addTrackMatchedCandidateTable) for schema consistency, following
    up on the SV-association diagnostic (_addCandidateSVAssociation) as a
    second, independent way to test whether the CompatibilityDz ("PU") tier
    hard-zero is misclassifying genuinely displaced hard-scatter tracks:
    dzSigToPV/dzSigToVertex0 let you check whether a PU-tier classification
    was a close call (dzSigToVertex0 - dzSigToPV small) against the leading
    vertex, or an unambiguous match to a pileup vertex.
    """
    from PhysicsTools.NanoAOD.common_cff import ExtVar
    return dict(
        dzToPV = ExtVar(
            cms.InputTag(candSrcMod, "dzToPV", pName), float,
            doc="dz (cm) to the NEAREST vertex found by the improved-vertex-association dz-significance "
                "search, BEFORE the maxDzForPrimaryAssignment/maxDzSigForPrimaryAssignment window decides "
                "pass/fail -- i.e. the raw measurement regardless of PV/PU classification outcome. NaN if "
                "useImprovedVertexAssociation=False for this table, candidate is neutral, or no vertices.",
            precision=10),
        dzSigToPV = ExtVar(
            cms.InputTag(candSrcMod, "dzSigToPV", pName), float,
            doc="|dz|/dzError significance of the same nearest vertex as dzToPV. NaN under the same "
                "conditions as dzToPV.",
            precision=10),
        runnerUpDzSig = ExtVar(
            cms.InputTag(candSrcMod, "runnerUpDzSig", pName), float,
            doc="|dz|/dzError significance of the second-nearest vertex in the same search. NaN if fewer "
                "than 2 vertices exist (or the same conditions as dzToPV).",
            precision=10),
        dzSigToVertex0 = ExtVar(
            cms.InputTag(candSrcMod, "dzSigToVertex0", pName), float,
            doc="|dz|/dzError significance of vertex 0 (the leading vertex) in the same search; "
                "(dzSigToVertex0 - dzSigToPV) is the margin used by the PUPPI PU-tier rescue: small means "
                "the association against the leading vertex was a close call. NaN under the same "
                "conditions as dzToPV.",
            precision=10),
    )


def _addCandidateTable(process, pName, variants):
    """Shared per-candidate table: kinematics + the (online-proxy) vertex-
    association quality + every variant's PUPPI weight as sibling columns.

    All three are keyed to the same packedPFCandidates:recoCands collection/
    index order (candidate kinematics directly, pvAssocQuality via the
    "vtxass" ValueMap<int>, each PUPPI weight via PuppiProducer's own
    ValueMap<float> output), so this is a single flat table with no
    Association-hopping between reco::PFCandidate and pat::PackedCandidate
    needed. SimplePFCandidateFlatTableProducer (PhysicsTools/NanoAOD/plugins/
    SimpleFlatTableProducerPlugins.cc) is templated on reco::PFCandidate and
    so reads packedPFCandidates:recoCands directly.
    """
    from PhysicsTools.NanoAOD.common_cff import CandVars, ExtVar

    externalVariables = dict(
        pvAssocQuality = ExtVar(
            cms.InputTag("packedPFCandidates", "vtxass", pName), int,
            doc="pat::PackedCandidate::PVAssociationQuality, derived from the HLT "
                "nearest-pixel-vertex match (particle.vertex()); an ONLINE proxy for "
                "pileup origin, NOT MC truth. 0=NotReconstructedPrimary, "
                "5=CompatibilityDz (associated to a pileup vertex), "
                "7=UsedInFitTight (associated to the leading/PV vertex)"),
        svIdx = ExtVar(
            cms.InputTag("scoutingPuppiCalibSVAssoc", "svIdx"), int,
            doc="Index into the ScoutingPuppiCalibSV table (-1 if none): is this candidate a "
                "daughter of a reconstructed secondary vertex with dlenSig>3, built from this "
                "SAME candidate collection -- see ScoutingCandidateSVAssociationProducer.cc. "
                "Positionally aligned with every other packedPFCandidates:recoCands-keyed table "
                "in this file (e.g. ScoutingPuppiCalibTrackMatchedVtxAssocCand), since they all "
                "reprocess the same underlying particles in the same per-event order."),
    )
    externalVariables.update(_dzDiagnosticExtVars("packedPFCandidates", pName))
    for vname, params in variants.items():
        if params.get("improvedVertexAssociation") or params.get("trackMatchedVertexAssociation"):
            # its PuppiProducer weight ValueMap is keyed to
            # packedPFCandidatesImprovedVtxAssoc:recoCands or
            # packedPFCandidatesTrackMatchedVtxAssoc:recoCands, a *different*
            # product than this table's src (packedPFCandidates:recoCands) --
            # attaching it here would throw "ValueMap: no associated value
            # for given product and index" at runtime. It gets its own table
            # instead, see _addImprovedCandidateTable/_addTrackMatchedCandidateTable.
            continue
        vcap = vname[0].upper() + vname[1:]
        # NOTE: "puppiWeight_<variant>" here is a PSet member name / NanoAOD
        # column name, not an EDM module label, so the underscore is fine --
        # only the InputTag's module-label part (built the same way as
        # puppiMod above) must be underscore-free.
        externalVariables["puppiWeight_%s" % vname] = ExtVar(
            cms.InputTag("scoutingPuppi%s" % vcap), float,
            doc="PUPPI weight, variant=%s" % vname, precision=12)

    process.scoutingPuppiCalibCandTable = cms.EDProducer("SimplePFCandidateFlatTableProducer",
        src = cms.InputTag("packedPFCandidates", "recoCands", pName),
        cut = cms.string(""),
        name = cms.string("ScoutingPuppiCalibCand"),
        doc = cms.string("Scouting PF candidates used as PUPPI input for the calibration study; "
                          "pvAssocQuality is an ONLINE HLT-vertex-matching proxy, NOT MC truth "
                          "(no TrackingParticle/TrackingVertex truth link exists for scouting)"),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(CandVars),
        externalVariables = cms.PSet(**externalVariables),
    )
    process.scoutingPuppiCalibCandTask = cms.Task(process.scoutingPuppiCalibCandTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibCandTask)


def _addImprovedCandidateTable(process, pName, vnames):
    """Second, small candidate table for variants with improvedVertexAssociation=True.

    packedPFCandidatesImprovedVtxAssoc:recoCands is a *different* product
    instance than packedPFCandidates:recoCands (same underlying particles,
    freshly reprocessed by a second Run3ScoutingParticleToPackedCandidate
    Producer with useImprovedVertexAssociation=True), so its vtxass ValueMap
    and this variant's PuppiProducer weight ValueMap can't be attached as
    ExternalVariables on the main scoutingPuppiCalibCandTable (src=
    packedPFCandidates:recoCands) -- an EDM Association/ValueMap lookup
    requires the value map's product ID to match the src collection's,
    and these come from a different producer instance. Hence a standalone
    table, keyed to packedPFCandidatesImprovedVtxAssoc:recoCands directly,
    so the vtxAssocOff-style before/after pvAssocQuality-vs-puppiWeight
    sanity check (analysis/candidates.py) can be rerun against it.

    vnames: every variant sharing this vtx-association path (all read the
    same packedPFCandidatesImprovedVtxAssoc:recoCands/vtxass, just with
    their own PuppiProducer instance/weight ValueMap) -- built as one table
    with one puppiWeight_<vname> column per variant, not one table per
    variant (a second call used to silently overwrite the first's column).
    """
    from PhysicsTools.NanoAOD.common_cff import CandVars, ExtVar

    tblName = "ScoutingPuppiCalibImprovedVtxAssocCand"
    externalVariables = dict(
        pvAssocQuality = ExtVar(
            cms.InputTag("packedPFCandidatesImprovedVtxAssoc", "vtxass", pName), int,
            doc="pat::PackedCandidate::PVAssociationQuality from the improved, dz-scan-based "
                "association -- see useImprovedVertexAssociation in Run3ScoutingParticleTo"
                "PackedCandidateProducer.cc"),
    )
    externalVariables.update(_dzDiagnosticExtVars("packedPFCandidatesImprovedVtxAssoc", pName))
    for vname in vnames:
        vcap = vname[0].upper() + vname[1:]
        externalVariables["puppiWeight_%s" % vname] = ExtVar(
            cms.InputTag("scoutingPuppi%s" % vcap), float,
            doc="PUPPI weight, variant=%s" % vname, precision=12)

    process.scoutingPuppiCalibImprovedVtxAssocCandTable = cms.EDProducer("SimplePFCandidateFlatTableProducer",
        src = cms.InputTag("packedPFCandidatesImprovedVtxAssoc", "recoCands", pName),
        cut = cms.string(""),
        name = cms.string(tblName),
        doc = cms.string("Scouting PF candidates as re-associated by useImprovedVertexAssociation=True "
                          "(variants=%s), for direct before/after comparison against ScoutingPuppiCalibCand's "
                          "pvAssocQuality" % ",".join(vnames)),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(CandVars),
        externalVariables = cms.PSet(**externalVariables),
    )
    process.scoutingPuppiCalibImprovedVtxAssocCandTask = cms.Task(process.scoutingPuppiCalibImprovedVtxAssocCandTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibImprovedVtxAssocCandTask)


def _addTrackMatchedCandidateTable(process, pName, vnames):
    """Third candidate table, for variants with trackMatchedVertexAssociation=True.

    Same rationale as _addImprovedCandidateTable: packedPFCandidatesTrackMatched
    VtxAssoc:recoCands is yet another distinct product instance, so its vtxass
    ValueMap and this variant's PuppiProducer weight ValueMap need their own
    table, keyed to that instance directly.

    vnames: every variant sharing this vtx-association path -- built as one
    table with one puppiWeight_<vname> column per variant (see the
    _addImprovedCandidateTable docstring for why this can't be one
    setattr(...) call per variant).
    """
    from PhysicsTools.NanoAOD.common_cff import CandVars, ExtVar

    tblName = "ScoutingPuppiCalibTrackMatchedVtxAssocCand"
    externalVariables = dict(
        pvAssocQuality = ExtVar(
            cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "vtxass", pName), int,
            doc="pat::PackedCandidate::PVAssociationQuality from the track-matched, genuine-dz "
                "association -- see useTrackMatchedVertexAssociation in Run3ScoutingParticleTo"
                "PackedCandidateProducer.cc"),
    )
    externalVariables.update(_dzDiagnosticExtVars("packedPFCandidatesTrackMatchedVtxAssoc", pName))
    for vname in vnames:
        vcap = vname[0].upper() + vname[1:]
        externalVariables["puppiWeight_%s" % vname] = ExtVar(
            cms.InputTag("scoutingPuppi%s" % vcap), float,
            doc="PUPPI weight, variant=%s" % vname, precision=12)

    process.scoutingPuppiCalibTrackMatchedVtxAssocCandTable = cms.EDProducer("SimplePFCandidateFlatTableProducer",
        src = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        cut = cms.string(""),
        name = cms.string(tblName),
        doc = cms.string("Scouting PF candidates as re-associated by useImprovedVertexAssociation=True "
                          "+ useTrackMatchedVertexAssociation=True (variants=%s), for direct before/after "
                          "comparison against ScoutingPuppiCalibCand's/ScoutingPuppiCalibImprovedVtxAssoc"
                          "Cand's pvAssocQuality" % ",".join(vnames)),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(CandVars),
        externalVariables = cms.PSet(**externalVariables),
    )
    process.scoutingPuppiCalibTrackMatchedVtxAssocCandTask = cms.Task(process.scoutingPuppiCalibTrackMatchedVtxAssocCandTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibTrackMatchedVtxAssocCandTask)


def _addPuppiAlphaDiagnostics(process, pName, referenceVariant, variants):
    """Expose PuppiProducer's puppiDiagnostics=True output (enabled only for
    referenceVariant -- see puppiDiagnostics=(vname==referenceVariant) above)
    as per-candidate columns on referenceVariant's own candidate table:
    puppiRawAlpha (this candidate's own alpha, the value PuppiAlgo::compute()
    compares to the event's median/RMS to derive the weight -- not the
    weight itself) and puppiAlphaMed/puppiAlphaRms (that event's per-algo
    median/RMS, broadcast to every candidate for convenience).
    PuppiRawAlphaToValueMapProducer (ScoutingPuppiCalibration/Calibration/
    plugins) does the actual vector->ValueMap conversion PuppiProducer's raw
    diagnostics products need, since they're bare event-level vector<double>
    products, not ValueMaps keyed to the candidate collection.

    With these three numbers plus a candidate's own pt, PuppiAlgo::compute()'s
    chi2 = (alpha-med)*|alpha-med|/rms^2, weight = chisquared_cdf(chi2, ndof)
    can be recomputed offline for any hypothetical MedEtaSF/RMSEtaSF/
    MinNeutralPt/MinNeutralPtSlope -- see the long comment in
    PuppiRawAlphaToValueMapProducer.cc for why those four parameters (unlike
    cone/rmsPtMin, which affect the alpha computation itself) never require
    rerunning PuppiProducer to retune.
    """
    from PhysicsTools.NanoAOD.common_cff import ExtVar

    if referenceVariant not in variants:
        raise ValueError("referenceVariant '%s' is not among the configured variants %s"
                         % (referenceVariant, sorted(variants)))
    refParams = variants[referenceVariant]
    # candidate collection the reference PUPPI runs on, and its candidate table
    candSrcMod = _candSrcFor(refParams)
    if refParams.get("sortedPrimaryVertex"):
        tableAttr = "scoutingPuppiCalib%sCandTable" % _sortedPVSuffix(refParams)
    elif refParams.get("trackMatchedVertexAssociation"):
        tableAttr = "scoutingPuppiCalibTrackMatchedVtxAssocCandTable"
    elif refParams.get("improvedVertexAssociation"):
        tableAttr = "scoutingPuppiCalibImprovedVtxAssocCandTable"
    else:
        tableAttr = "scoutingPuppiCalibCandTable"

    vcap = referenceVariant[0].upper() + referenceVariant[1:]
    puppiMod = "scoutingPuppi%s" % vcap

    process.puppiAlphaDiagnostics = cms.EDProducer("PuppiRawAlphaToValueMapProducer",
        candidates = cms.InputTag(candSrcMod, "recoCands", pName),
        rawAlphas = cms.InputTag(puppiMod, "PuppiRawAlphas"),
        alphasMed = cms.InputTag(puppiMod, "PuppiAlphasMed"),
        alphasRms = cms.InputTag(puppiMod, "PuppiAlphasRms"),
        # ascending |eta| upper edges of every PuppiRawAlphas block but the
        # last -- {2.5} matches Puppi_cff.py's production "algos" VPSet
        # (algos[0]=central |eta|<2.5, algos[1]=forward |eta|>=2.5, covering
        # both its 2.5-3.0/3.0-10.0 sub-bins with one shared raw-alpha block
        # since they share cone/rmsPtMin -- see PuppiRawAlphaToValueMapProducer.cc).
        etaBoundaries = cms.vdouble(2.5),
    )
    process.scoutingPuppiCalibAlphaDiagnosticsTask = cms.Task(process.puppiAlphaDiagnostics)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAlphaDiagnosticsTask)

    table = getattr(process, tableAttr)
    table.externalVariables.puppiRawAlpha = ExtVar(
        cms.InputTag("puppiAlphaDiagnostics", "rawAlpha"), float,
        doc="PUPPI's internal per-candidate shape variable (alpha) for variant=%s, the value "
            "PuppiAlgo::compute() compares to the event's median/RMS (puppiAlphaMed/puppiAlphaRms) "
            "to derive the weight -- NOT the weight itself. Correctly picks the central "
            "(|eta|<2.5, cone=0.4/rmsPtMin=0.1) or forward (|eta|>=2.5, cone=0.4/rmsPtMin=0.5) "
            "raw-alpha block per candidate's own eta." % referenceVariant, precision=12)
    table.externalVariables.puppiAlphaMed = ExtVar(
        cms.InputTag("puppiAlphaDiagnostics", "alphaMed"), float,
        doc="That event's median alpha for this candidate's own eta-region algo (already "
            "MedEtaSF-scaled: central and forward candidates get different values, and the two "
            "forward MedEtaSF sub-bins, 0.90 for 2.5-3.0 / 0.75 for 3.0-10.0, are both already "
            "correctly applied here even though rawAlpha's forward block is shared); divide out "
            "the configured MedEtaSF to recover the raw median.", precision=12)
    table.externalVariables.puppiAlphaRms = ExtVar(
        cms.InputTag("puppiAlphaDiagnostics", "alphaRms"), float,
        doc="Same as puppiAlphaMed but the RMS (RMSEtaSF-scaled); divide out the configured "
            "RMSEtaSF to recover the raw RMS.",
        precision=12)


def _addPileupTruthTable(process, pName):
    """Wire in Pileup_nTrueInt (not present in the stock scouting NanoAOD
    sequence) so jet response/resolution can be binned vs true pileup.
    """
    if hasattr(process, "puTable"):
        return
    from PhysicsTools.NanoAOD.globals_cff import puTable
    process.puTable = puTable.clone(
        pvsrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )
    process.scoutingPuppiCalibPUTask = cms.Task(process.puTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibPUTask)


def _addRhoTable(process):
    """Wire in the standard Rho NanoAOD table (fixedGridRhoFastjetAll etc),
    not present in the stock scouting NanoAOD sequence. Needed so an offline
    FastJet reclustering of the raw candidates (analysis/puppi_refit.py) can
    apply the same L1FastJet JEC term (which needs rho) production's
    patJetCorrFactors uses (default rho source, see PhysicsTools/PatAlgos/
    python/recoLayer0/jetCorrFactors_cfi.py's useRho/rho='fixedGridRhoFastjetAll',
    unmodified by scoutingToMiniAODDerivedCollections_cff.py) -- fixedGridRhoFastjetAll
    itself is a standard MiniAOD product (not scouting-specific), already
    present in the input file; only the NanoAOD table exposing it was missing.
    """
    if hasattr(process, "rhoTable"):
        return
    from PhysicsTools.NanoAOD.globals_cff import rhoTable
    process.rhoTable = rhoTable.clone()
    process.scoutingPuppiCalibRhoTask = cms.Task(process.rhoTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibRhoTask)


def _addGenJetTable(process):
    """Wire in the standard GenJet NanoAOD table (src=slimmedGenJets).

    Nothing in the stock scouting NanoAOD workflow (custom_run3scouting_cff)
    or in scoutingToMiniAODDerivedCollections_cff.py adds this table -- the
    latter only uses slimmedGenJets as an EDM product (patJetGenJetMatch's
    "matched" collection), never exposes its kinematics as a branch. Without
    it, the genJetIdx column on each jet table has nothing to index into
    from a flat-table analysis, so this is required for the response/
    resolution comparisons, not optional.
    """
    if hasattr(process, "genJetTable"):
        return
    from PhysicsTools.NanoAOD.jetMC_cff import genJetTable
    process.genJetTable = genJetTable.clone()
    process.scoutingPuppiCalibGenJetTask = cms.Task(process.genJetTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibGenJetTask)


def _addAK8Jets(process, pName, variants, referenceVariant):
    """AK8 validation for the PUPPI recalibration: wires in the existing
    plain-AK8 reclustering (PhysicsTools.PatFromScouting.
    scoutingToMiniAODDerivedCollections_cff.customizeForScoutingAK8Reclustered
    Jets, already in the codebase but never called by customiseScoutingNano
    Derived or exposed as a NanoAOD table -- confirmed by grepping this repo
    for "FatJet"/"fatJet", no hits) and adds one PUPPI-weighted AK8
    collection per variant alongside it.

    The PUPPI AK8 collections reuse the SAME scoutingPuppi<Variant>
    PuppiProducer instances customiseForScoutingPuppiCalibration already
    built for AK4 -- PUPPI weights are a per-candidate quantity, independent
    of which jet clustering radius consumes them, so no new PuppiProducer is
    needed, only a differently-configured jet clustering step. Must run
    AFTER customiseForScoutingPuppiCalibration for that reason.

    jetPtMin is left at the existing plain-AK8 default (170 GeV, matching
    the boosted-object trigger thresholds these jets are for) rather than
    lowered for broader validation coverage -- these jets are only needed
    for boosted particle decays, not a general AK8 validation sample.
    """
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    from PhysicsTools.PatFromScouting.scoutingToMiniAODDerivedCollections_cff import (
        customizeForScoutingAK8ReclusteredJets,
    )
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano, fatJetMCTable, genJetAK8Table
    from PhysicsTools.NanoAOD.common_cff import Var, P4Vars
    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer

    if variants is None:
        variants = DEFAULT_VARIANTS
    if not hasattr(process, "patJetPartonsNano"):
        process.patJetPartonsNano = patJetPartonsNano

    # AK8 gen truth: NOT the same table/branch as AK4's GenJet -- fatJetMCTable's
    # genJetAK8Idx (below) is gated at pt>100 to match this table's own cut
    # (both hardcoded in PhysicsTools/NanoAOD/python/jetMC_cff.py), unlike
    # AK4's jetMCTable/GenJetTable pair which gate at pt>10. Using the AK4
    # jetMCTable for AK8 collections (an earlier version of this function did)
    # would silently produce a genJetIdx branch pointing past the end of a
    # GenJetAK8 table that doesn't exist -- must use the matched pair.
    if not hasattr(process, "genJetAK8Table"):
        process.genJetAK8Table = genJetAK8Table.clone()
        process.scoutingPuppiCalibGenJetAK8Task = cms.Task(process.genJetAK8Table)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibGenJetAK8Task)

    AK8JetVariables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
    )

    # --- plain AK8: wire in the existing (never-called) customization ---
    process = customizeForScoutingAK8ReclusteredJets(process, pName)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetRecluster2Task)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetRecluster2MCTask)

    process.scoutingFatPFJetRecluster2Table = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("slimmedJetsAK8"),
        name = cms.string("ScoutingFatPFJetRecluster2"),
        doc = cms.string("AK8 scouting jets reclustered from plain (non-CHS, non-PUPPI) candidates, "
                          "for boosted-decay validation"),
        cut = cms.string(""),
        variables = cms.PSet(
            AK8JetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
        ),
    )
    process.scoutingFatPFJetRecluster2MCTable = fatJetMCTable.clone(
        src = cms.InputTag("slimmedJetsAK8"),
        name = process.scoutingFatPFJetRecluster2Table.name,
        cut = process.scoutingFatPFJetRecluster2Table.cut,
    )
    process.scoutingPuppiCalibAK8TableTask = cms.Task(
        process.scoutingFatPFJetRecluster2Table, process.scoutingFatPFJetRecluster2MCTable,
    )
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAK8TableTask)

    # --- softdrop-groomed companion collections (for msoftdrop, boosted-W/H
    # decay validation e.g. WWW). Recipe copied from RecoJets/JetProducers/
    # python/ak8PFJets_cfi.py's ak8PFJetsCHSSoftDrop/ak8PFJetsPuppiSoftDrop
    # (same underlying FastjetJetProducer as our own AK8 clustering, just
    # useSoftDrop=True + the standard zcut=0.1/beta=0.0/R0=0.8 CMS Run3
    # working point), WITHOUT that recipe's writeCompound=True/SubJets
    # output -- we only want the scalar groomed jet mass, not per-subjet
    # substructure, so plain (non-compound) output already has the groomed
    # mass directly in .mass(), no addSubjets()/groomedMass() indirection
    # needed. A companion table, own pt/eta/phi/mass only (no JEC/tagging) --
    # deliberately NOT index- or dR-matched back onto the ungroomed AK8
    # table here (would need a dedicated reco-to-reco matcher, since
    # PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi's GenJetMatcher only
    # accepts a GenJetCollection on the "matched" side); do that offline via
    # a simple deltaR nearest-match instead, analysis-side, the same way
    # puppi_refit.py's _match_to_gen already does for gen matching.
    def _addSoftDropTable(label, src, applyWeight, srcWeights, doc):
        recoMod = "reco%sSoftDrop" % label
        patMod = "pat%sSoftDrop" % label
        tblMod = "scouting%sSoftDropTable" % label
        setattr(process, recoMod, ak4PFJets.clone(
            src = src,
            applyWeight = applyWeight,
            srcWeights = srcWeights if srcWeights else cms.InputTag(""),
            rParam = 0.8,
            jetPtMin = 170.0,
            useSoftDrop = cms.bool(True),
            zcut = cms.double(0.1),
            beta = cms.double(0.0),
            R0 = cms.double(0.8),
        ))
        setattr(process, patMod, _patJets.clone(
            jetSource = recoMod,
            addJetCorrFactors = False,
            addBTagInfo = False,
            addDiscriminators = False,
            addAssociatedTracks = False,
            addJetCharge = False,
            addGenPartonMatch = False,
            addGenJetMatch = False,
            getJetMCFlavour = False,
            addJetFlavourInfo = False,
        ))
        setattr(process, tblMod, simplePATJetFlatTableProducer.clone(
            src = cms.InputTag(patMod),
            name = cms.string("Scouting%sSoftDrop" % label),
            doc = cms.string(doc),
            cut = cms.string(""),
            variables = cms.PSet(P4Vars),
        ))
        task = cms.Task(getattr(process, recoMod), getattr(process, patMod), getattr(process, tblMod))
        setattr(process, "scoutingPuppiCalib%sSoftDropTask" % label, task)
        process.scoutingNanoSequence.associate(task)

    _addSoftDropTable(
        "FatPFJetRecluster2", cms.InputTag("packedPFCandidates", "recoCands", pName),
        False, None,
        "Soft-drop-groomed mass (zcut=0.1, beta=0.0, R0=0.8) of the plain AK8 collection, "
        "own pt/eta/phi/mass only -- match to ScoutingFatPFJetRecluster2 by deltaR offline "
        "(not index-aligned by construction).",
    )

    # --- PUPPI AK8, one per variant, reusing the AK4 block's PuppiProducer ---
    variantTasks, variantMCTasks, variantTableTasks, variantMCTableTasks = [], [], [], []
    for vname, params in variants.items():
        candSrcMod = _candSrcFor(params)
        vcap = vname[0].upper() + vname[1:]
        puppiMod = "scoutingPuppi%s" % vcap  # already built by customiseForScoutingPuppiCalibration

        _addSoftDropTable(
            "FatPFJetReclusterPUPPI%s" % vcap, cms.InputTag(candSrcMod, "recoCands", pName),
            True, cms.InputTag(puppiMod),
            "Soft-drop-groomed mass (zcut=0.1, beta=0.0, R0=0.8) of the PUPPI-weighted AK8 "
            "collection, variant=%s, own pt/eta/phi/mass only -- match to "
            "ScoutingFatPFJetReclusterPUPPI_%s by deltaR offline (not index-aligned by "
            "construction)." % (vname, vname),
        )

        recoJetMod = "recoScoutingFatPFJetReclusterPUPPI%s" % vcap
        corrMod = "scoutingFatPFJetReclusterPUPPI%sCorrFactors" % vcap
        tavMod = "scoutingFatPFJetReclusterPUPPI%sTracksAssociatorAtVertex" % vcap
        chgMod = "scoutingFatPFJetReclusterPUPPI%sCharge" % vcap
        patMod = "patScoutingFatPFJetReclusterPUPPI%s" % vcap
        gjmMod = "scoutingFatPFJetReclusterPUPPI%sGenJetMatch" % vcap
        flavMod = "scoutingFatPFJetReclusterPUPPI%sFlavourAssociation" % vcap
        tblMod = "scoutingFatPFJetReclusterPUPPI%sTable" % vcap
        mcTblMod = "scoutingFatPFJetReclusterPUPPI%sMCTable" % vcap

        setattr(process, recoJetMod, ak4PFJets.clone(
            src = (candSrcMod, "recoCands", pName),
            applyWeight = True,
            srcWeights = cms.InputTag(puppiMod),
            rParam = 0.8,
            jetPtMin = 170.0,
        ))
        setattr(process, corrMod, patJetCorrFactors.clone(
            src = recoJetMod,
            levels = cms.vstring("L1FastJet", "L2Relative", "L3Absolute", "L2L3Residual"),
            payload = cms.string("AK8PFHLT"),
            primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
            rho = _scaledPuppiRho(process, params.get("puppiL1RhoScale")),
        ))
        # coneSize=0.4 (not 0.8) matches the plain-AK8 tracksAssociator's own
        # existing choice in customizeForScoutingAK8ReclusteredJets -- kept
        # consistent with that precedent rather than deviating for this
        # parallel PUPPI collection.
        setattr(process, tavMod, ak4JetTracksAssociatorAtVertex.clone(
            jets = cms.InputTag(recoJetMod),
            coneSize = cms.double(0.4),
            tracks = cms.InputTag("scoutingTracks"),
            pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        ))
        setattr(process, chgMod, patJetCharge.clone(src = cms.InputTag(tavMod)))

        setattr(process, patMod, _patJets.clone(
            jetSource = recoJetMod,
            addJetCorrFactors = True,
            jetCorrFactorsSource = [corrMod],
            addBTagInfo = False,
            addDiscriminators = False,
            addAssociatedTracks = False,
            addJetCharge = True,
            jetChargeSource = chgMod,
            addGenPartonMatch = False,
            embedGenPartonMatch = False,
            addGenJetMatch = runOnMC,
            embedGenJetMatch = runOnMC,
            genJetMatch = cms.InputTag(gjmMod),
            getJetMCFlavour = runOnMC,
            useLegacyJetMCFlavour = False,
            addJetFlavourInfo = runOnMC,
            JetFlavourInfoSource = cms.InputTag(flavMod),
        ))

        setattr(process, gjmMod, patJetGenJetMatch.clone(
            src = cms.InputTag(recoJetMod),
            matched = cms.InputTag("slimmedGenJetsAK8"),
            resolveByMatchQuality = cms.bool(True),
        ))
        setattr(process, flavMod, patJetFlavourAssociation.clone(
            jets = cms.InputTag(recoJetMod),
            rParam = cms.double(0.8),
            weights = cms.InputTag(puppiMod),
            bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
            cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
            partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
            leptons = cms.InputTag("patJetPartonsNano", "leptons"),
        ))

        setattr(process, tblMod, simplePATJetFlatTableProducer.clone(
            src = cms.InputTag(patMod),
            name = cms.string("ScoutingFatPFJetReclusterPUPPI_%s" % vname),
            doc = cms.string("AK8 scouting jets reclustered with PUPPI weighting, variant=%s, for "
                              "boosted-decay validation (JEC payload AK8PFHLT is an approximation, "
                              "no dedicated scouting-PUPPI-AK8 payload exists)" % vname),
            cut = cms.string(""),
            variables = cms.PSet(
                AK8JetVariables,
                rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
                charge = Var("jetCharge()", float, doc="charge", precision=10),
            ),
        ))
        setattr(process, mcTblMod, fatJetMCTable.clone(
            src = cms.InputTag(patMod),
            name = getattr(process, tblMod).name,
            cut = getattr(process, tblMod).cut,
        ))

        variantTasks.append(cms.Task(
            getattr(process, recoJetMod), getattr(process, corrMod),
            getattr(process, tavMod), getattr(process, chgMod), getattr(process, patMod),
        ))
        variantMCTasks.append(cms.Task(getattr(process, gjmMod), getattr(process, flavMod)))
        variantTableTasks.append(cms.Task(getattr(process, tblMod)))
        variantMCTableTasks.append(cms.Task(getattr(process, mcTblMod)))

    process.scoutingPuppiCalibAK8JetTask = cms.Task(*variantTasks)
    process.scoutingPuppiCalibAK8JetMCTask = cms.Task(*variantMCTasks)
    process.scoutingPuppiCalibAK8PuppiTableTask = cms.Task(*variantTableTasks)
    process.scoutingPuppiCalibAK8PuppiMCTableTask = cms.Task(*variantMCTableTasks)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAK8JetTask)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAK8PuppiTableTask)
    if runOnMC:
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAK8JetMCTask)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibAK8PuppiMCTableTask)

    return process


def _addMETTables(process, pName):
    """Wire in PF MET + GenMET NanoAOD tables, for MET/hadronic-recoil
    validation. Neither is present in the stock scouting NanoAOD workflow or
    in scoutingToMiniAODDerivedCollections_cff.py.

    slimmedMETs already exists as a process product from the base scouting->
    MiniAOD customization (PhysicsTools.PatFromScouting.scoutingToMiniAOD_cff,
    Run3ScoutingMETProducer reading hltScoutingPFPacker's raw pfMetPt/pfMetPhi
    -- confirmed the only genuine MET this HLT scouting chain has, there's no
    separate Type-1-corrected version) -- customiseScoutingNano already runs
    before this, so it's just never been exposed as a NanoAOD table.

    GenMET needs more: PhysicsTools.NanoAOD.met_cff's metMCTable reads
    pat::MET::genMET(), which Run3ScoutingMETProducer never sets (confirmed
    0 GenMET branches in existing v5 output) -- and the standard genMetTrue
    recipe (RecoMET/Configuration/python/GenMETParticles_cff.py) needs
    AOD-level genParticles, not available in a MiniAOD-derived workflow like
    this one (only prunedGenParticles/packedGenParticles survive slimming).
    So this rebuilds the same InputGenJetsParticleSelector->GenMETProducer
    chain pointed at packedGenParticles instead (the standard MiniAOD-level
    substitute), then sets it on slimmedMETs via Run3ScoutingMETProducer's
    new opt-in genMET parameter (default off, so every other user of that
    shared plugin is unaffected -- see its own comment).

    A PUPPI-weighted MET is deliberately NOT added here: it's fully
    derivable offline from the existing per-candidate puppiWeight_<variant>
    + kinematics columns (vector-sum of -weight*p_T over all candidates), no
    new production information needed for that piece -- see analysis-side
    code instead.
    """
    from PhysicsTools.NanoAOD.met_cff import pfmetTable, rawMetTable, metMCTable

    if not hasattr(process, "pfMetTable"):
        process.pfMetTable = pfmetTable.clone(src = cms.InputTag("slimmedMETs", "", pName))
        process.rawPFMetTable = rawMetTable.clone(src = process.pfMetTable.src)
        process.scoutingPuppiCalibMETTask = cms.Task(process.pfMetTable, process.rawPFMetTable)
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibMETTask)

    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if runOnMC and not hasattr(process, "genMetTable"):
        # MiniAOD-level substitute for RecoMET/Configuration/python/
        # GenMETParticles_cff.py's genParticlesForMETAllVisible (same
        # ignoreParticleIDs list -- neutrinos/LSP-like invisibles skipped in
        # the negative-vector-sum), src redirected to packedGenParticles.
        process.genParticlesForMETAllVisible = cms.EDProducer("InputGenJetsParticleSelector",
            src = cms.InputTag("packedGenParticles"),
            partonicFinalState = cms.bool(False),
            excludeResonances = cms.bool(False),
            excludeFromResonancePids = cms.vuint32(),
            tausAsJets = cms.bool(False),
            ignoreParticleIDs = cms.vuint32(
                1000022, 1000012, 1000014, 1000016, 2000012, 2000014, 2000016,
                1000039, 5100039, 4000012, 4000014, 4000016,
                9900012, 9900014, 9900016, 39, 12, 14, 16,
            ),
        )
        process.genMetTrue = cms.EDProducer("GenMETProducer",
            src = cms.InputTag("genParticlesForMETAllVisible"),
            alias = cms.string("genMetTrue"),
            onlyFiducialParticles = cms.bool(False),
            globalThreshold = cms.double(0.0),
            usePt = cms.bool(True),
            applyFiducialThresholdForFractions = cms.bool(False),
        )
        process.slimmedMETs.genMET = cms.InputTag("genMetTrue")

        process.genMetTable = metMCTable.clone(src = process.pfMetTable.src)
        process.scoutingPuppiCalibGenMETTask = cms.Task(
            process.genParticlesForMETAllVisible, process.genMetTrue, process.genMetTable,
        )
        process.scoutingNanoSequence.associate(process.scoutingPuppiCalibGenMETTask)


def _addMuonTable(process, pName):
    """Wire in a minimal muon NanoAOD table, for hadronic-recoil validation
    (reconstructing a Z->mumu candidate to define the recoil axis against --
    see met.py / the MET analysis notes on why QCD alone can't support that
    technique). slimmedMuons already exists as a process product from the
    base scouting->MiniAOD customization (PhysicsTools.PatFromScouting.
    scoutingToMiniAOD_cff, PatFromScoutingMuonProducer) -- same situation
    slimmedMETs was in before this session's MET table addition -- just
    never exposed as a NanoAOD table.

    Deliberately minimal (kinematics + charge + dz/dxy/pfRelIso03, all
    direct pat::Muon accessors needing no extra producers): the standard
    stock muonTable additionally needs slimmedMuonsUpdated/isoForMu/
    linkedObjects (miniIso, jetIdx, svIdx, jet-based isolation) built by the
    full PAT cross-linking chain, which doesn't exist in this workflow and
    isn't needed just to build a dimuon Z candidate.

    Named scoutingPuppiCalibMuonTable / "ScoutingPuppiCalibMuon", NOT
    scoutingMuonTable / "ScoutingMuon" -- the stock scouting NanoAOD
    workflow (PhysicsTools.NanoAOD.custom_run3scouting_cff, loaded before
    this runs) ALREADY defines its own process.scoutingMuonTable, a
    completely different producer (SimpleRun3ScoutingMuonCollectionFlatTable
    Producer, built from the raw HLT Run3ScoutingMuon collection, table
    name="ScoutingMuon") -- confirmed via edmConfigDump after this module's
    first version silently did nothing (its hasattr(process,
    "scoutingMuonTable") guard, meant to prevent double-registration on a
    second call, instead saw the STOCK module and returned immediately
    without ever creating this one). Reusing either the module label or the
    table name would collide with that pre-existing, unrelated table.
    """
    from PhysicsTools.NanoAOD.simplePATMuonFlatTableProducer_cfi import simplePATMuonFlatTableProducer
    from PhysicsTools.NanoAOD.common_cff import CandVars, Var

    if hasattr(process, "scoutingPuppiCalibMuonTable"):
        return
    process.scoutingPuppiCalibMuonTable = simplePATMuonFlatTableProducer.clone(
        src = cms.InputTag("slimmedMuons", "", pName),
        name = cms.string("ScoutingPuppiCalibMuon"),
        doc = cms.string("Scouting muons (slimmedMuons), minimal variable set for dimuon "
                          "(Z candidate / hadronic recoil) reconstruction"),
        variables = cms.PSet(
            CandVars,
            dz = Var("dB('PVDZ')", float, doc="dz (with sign) wrt first PV, in cm", precision=10),
            dxy = Var("dB('PV2D')", float, doc="dxy (with sign) wrt first PV, in cm", precision=10),
            pfRelIso03_all = Var(
                "(pfIsolationR03().sumChargedHadronPt + max(pfIsolationR03().sumNeutralHadronEt "
                "+ pfIsolationR03().sumPhotonEt - pfIsolationR03().sumPUPt/2,0.0))/pt",
                float, doc="PF relative isolation dR=0.3, total (deltaBeta corrections)", precision=8),
        ),
    )
    process.scoutingPuppiCalibMuonTask = cms.Task(process.scoutingPuppiCalibMuonTable)
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibMuonTask)


def _addGenVisTauTable(process, pName):
    """Wire in the standard GenVisTau NanoAOD table (visible four-momentum of
    hadronically-decaying gen taus), needed to identify "tau jets" in the
    HHBBTauTau sample -- nothing else in this workflow carries any gen-level
    tau-decay truth (GenJet/GenJetAK8 are flavour-blind, and hadronFlavour/
    partonFlavour from patJetFlavourAssociation only ever tag b/c hadrons or
    quark/gluon partons, never a lepton, so a hadronic tau's jet reads as
    flavour=0 same as a light-quark/gluon jet with no way to tell them apart
    -- confirmed by inspecting the HHBBTauTau v9/v10 NanoAOD branch list,
    which has hadronFlavour/partonFlavour but nothing tau-specific).

    Copied directly from PhysicsTools.NanoAOD.taus_cff's genTauTask (the
    stock offline NanoAOD tau workflow) rather than imported wholesale,
    since that cff also pulls in the full reco-tau (slimmedTaus) chain this
    workflow has no use for and scouting doesn't reconstruct anyway -- only
    tauGenJetsForNano -> tauGenJetsSelectorAllHadronsForNano -> genVisTaus ->
    genVisTauTable is needed. Requires only finalGenParticles, which
    PhysicsTools.NanoAOD.custom_run3scouting_cff already builds (imported
    from PhysicsTools.NanoAOD.genparticles_cff) -- no scouting-specific
    input needed.
    """
    if hasattr(process, "genVisTauTable"):
        return
    from PhysicsTools.JetMCAlgos.TauGenJets_cfi import tauGenJets
    from PhysicsTools.JetMCAlgos.TauGenJetsDecayModeSelectorAllHadrons_cfi import tauGenJetsSelectorAllHadrons
    from PhysicsTools.NanoAOD.simpleGenParticleFlatTableProducer_cfi import simpleGenParticleFlatTableProducer
    from PhysicsTools.NanoAOD.common_cff import Var

    process.tauGenJetsForNano = tauGenJets.clone(
        GenParticles = "finalGenParticles",
        includeNeutrinos = False,
    )
    process.tauGenJetsSelectorAllHadronsForNano = tauGenJetsSelectorAllHadrons.clone(
        src = "tauGenJetsForNano",
    )
    process.genVisTaus = cms.EDProducer("GenVisTauProducer",
        src = cms.InputTag("tauGenJetsSelectorAllHadronsForNano"),
        srcGenParticles = cms.InputTag("finalGenParticles"),
    )
    process.genVisTauTable = simpleGenParticleFlatTableProducer.clone(
        src = cms.InputTag("genVisTaus"),
        cut = cms.string("pt > 10."),
        name = cms.string("GenVisTau"),
        doc = cms.string("gen hadronic tau decays (visible four-momentum)"),
        variables = cms.PSet(
            pt = Var("pt", float, precision=8),
            phi = Var("phi", float, precision=8),
            eta = Var("eta", float, precision=8),
            mass = Var("mass", float, precision=8),
            charge = Var("charge", "int16"),
            status = Var("status", "uint8", doc="Hadronic tau decay mode. 0=OneProng0PiZero, "
                         "1=OneProng1PiZero, 2=OneProng2PiZero, 10=ThreeProng0PiZero, "
                         "11=ThreeProng1PiZero, 15=Other"),
        ),
    )
    process.scoutingPuppiCalibGenVisTauTask = cms.Task(
        process.tauGenJetsForNano, process.tauGenJetsSelectorAllHadronsForNano,
        process.genVisTaus, process.genVisTauTable,
    )
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibGenVisTauTask)


def _addGenJetFlavourTable(process, pName):
    """Wire in the standard GenJet hadron/parton-flavour extension table
    (GenJetFlavourTableProducer, ghost-hadron clustering directly on
    slimmedGenJets), needed for a TRUE b-jet efficiency: response.py/
    efficiency.py's genJetIdx-based efficiency asks "was this GEN jet
    matched by a reco jet", but selecting the b-jet subset of GEN jets has
    so far only been possible via the RECO jet's own hadronFlavour (from
    patJetFlavourAssociation, already wired per-collection in
    scoutingToMiniAODDerivedCollections_cff.py) -- which by construction
    only exists for jets that got reconstructed, making a b-jet EFFICIENCY
    (denominator = all true b-jets, including unmatched ones) impossible to
    compute that way. This table puts hadronFlavour/partonFlavour directly
    on GenJet so the denominator can be selected before any matching.

    Reuses process.patJetPartonsNano (bHadrons/cHadrons/physicsPartons/
    leptons), already built by customiseForScoutingPuppiCalibration for the
    per-collection RECO hadronFlavour -- no new heavy input required, just
    one more JetFlavourClustering run targeting slimmedGenJets directly
    (mirroring how PhysicsTools.NanoAOD.jetMC_cff builds genJetAK8FlavourTable
    off its own genJetAK8FlavourAssociation, rather than depending on
    slimmedGenJetsFlavourInfos being present -- that product's survival
    through this custom scouting-MiniAOD-like chain is unconfirmed, so
    building our own from patJetPartonsNano side-steps the question).
    """
    if hasattr(process, "genJetCalibFlavourTable"):
        return
    if not hasattr(process, "patJetPartonsNano"):
        raise RuntimeError("_addGenJetFlavourTable requires patJetPartonsNano; "
                            "call after customiseForScoutingPuppiCalibration")

    process.genJetCalibFlavourAssociation = cms.EDProducer("JetFlavourClustering",
        jets = cms.InputTag("slimmedGenJets"),
        bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
        partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano", "leptons"),
        jetAlgorithm = cms.string("AntiKt"),
        rParam = cms.double(0.4),
        ghostRescaling = cms.double(1e-18),
        hadronFlavourHasPriority = cms.bool(False),
    )
    process.genJetCalibFlavourTable = cms.EDProducer("GenJetFlavourTableProducer",
        name = cms.string("GenJet"),
        src = cms.InputTag("slimmedGenJets"),
        cut = cms.string("pt > 10"),
        deltaR = cms.double(0.1),
        jetFlavourInfos = cms.InputTag("genJetCalibFlavourAssociation"),
    )
    process.scoutingPuppiCalibGenJetFlavourTask = cms.Task(
        process.genJetCalibFlavourAssociation, process.genJetCalibFlavourTable,
    )
    process.scoutingNanoSequence.associate(process.scoutingPuppiCalibGenJetFlavourTask)


def _addOfflinePuppiComparison(process, offlineProcessName="PAT"):
    """Direct, event-level scouting-vs-offline PUPPI comparison (user
    request, 2026-08-14): rerun a STOCK (PF-default, un-tuned) PuppiProducer
    on the GENUINE offline PF candidates + vertices from the input MiniAOD,
    with puppiDiagnostics=True, and expose per-candidate weight/alpha plus a
    lean offline AK4 PUPPI jet collection -- alongside the offline CHS/AK8
    jet tables customiseScoutingNanoWithOfflineJets already adds.

    Why rerun rather than read a stored collection: standard Run3 MiniAOD's
    default offline AK4 collection (slimmedJets) is CHS, not PUPPI -- there
    is no stored offline AK4 PUPPI collection to just read -- and per-
    candidate alpha is never stored in MiniAOD regardless of jet flavor, so
    puppiDiagnostics=True must run fresh either way.

    offlineProcessName pins every InputTag to the process the central
    MiniAOD production ran under (same reasoning as
    customiseScoutingNanoWithOfflineJets): this process ALSO defines its own
    "packedPFCandidates" and "offlineSlimmedPrimaryVertices" modules (the
    scouting-derived reproductions -- see Run3ScoutingParticleToPacked
    CandidateProducer / Run3ScoutingVertexToRecoVertexProducer), so a plain
    InputTag without the process name would silently resolve to those
    instead of the real offline collections.

    clonePackedCands=True (unlike every scouting puppi.clone(), which uses
    False): offline packedPFCandidates is a genuine pat::PackedCandidate
    collection, not the reco::PFCandidate collection Run3ScoutingParticleTo
    PackedCandidateProducer's "recoCands" instance provides -- PuppiProducer
    needs to know which type it's reading. PuppiRawAlphaToValueMapProducer
    was generalized (2026-08-14) from reco::PFCandidateCollection to
    edm::View<reco::Candidate> specifically so the SAME plugin instance type
    works for both.
    """
    from CommonTools.PileupAlgos.Puppi_cff import puppi as _stockPuppi
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch
    from PhysicsTools.NanoAOD.jetMC_cff import jetMCTable
    from PhysicsTools.NanoAOD.common_cff import Var, ExtVar, CandVars
    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer

    offCandTag = cms.InputTag("packedPFCandidates", "", offlineProcessName)
    offVtxTag = cms.InputTag("offlineSlimmedPrimaryVertices", "", offlineProcessName)

    # --- rerun stock PUPPI on the genuine offline candidates ---
    process.offlinePuppi = _stockPuppi.clone(
        candName = offCandTag,
        vertexName = offVtxTag,
        clonePackedCands = True,
        puppiDiagnostics = True,
    )

    # --- offline AK4 PUPPI jets, lean (kinematics + JEC + gen-match only,
    # no tagger/charge/flavour -- this is for direct numeric comparison to
    # scouting PUPPI jets, not a tagging input) ---
    process.recoOfflineJetReclusterPUPPI = ak4PFJets.clone(
        src = offCandTag,
        applyWeight = True,
        srcWeights = cms.InputTag("offlinePuppi"),
        jetPtMin = 5,
    )
    process.offlineJetReclusterPUPPICorrFactors = patJetCorrFactors.clone(
        src = "recoOfflineJetReclusterPUPPI",
        levels = cms.vstring("L1FastJet", "L2Relative", "L3Absolute", "L2L3Residual"),
        payload = cms.string("AK4PFPuppi"),
        primaryVertices = offVtxTag,
        # offline rho of the input file (produced in RECO, not PAT); this process defines its own
        # (scouting) fixedGridRhoFastjetAll, which must not be used here
        rho = cms.InputTag("fixedGridRhoFastjetAll", "", "@skipCurrentProcess"),
    )
    process.offlineJetReclusterPUPPIGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoOfflineJetReclusterPUPPI"),
        matched = cms.InputTag("slimmedGenJets"),
        resolveByMatchQuality = cms.bool(True),
    )
    process.patOfflineJetReclusterPUPPI = _patJets.clone(
        jetSource = "recoOfflineJetReclusterPUPPI",
        addJetCorrFactors = True,
        jetCorrFactorsSource = ["offlineJetReclusterPUPPICorrFactors"],
        addBTagInfo = False,
        addDiscriminators = False,
        addAssociatedTracks = False,
        addJetCharge = False,
        addGenPartonMatch = False,
        addGenJetMatch = True,
        embedGenJetMatch = True,
        genJetMatch = cms.InputTag("offlineJetReclusterPUPPIGenJetMatch"),
        getJetMCFlavour = False,
        addJetFlavourInfo = False,
    )
    process.offlineJetTablePuppi = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("patOfflineJetReclusterPUPPI"),
        name = cms.string("OfflineJetPuppi"),
        doc = cms.string("Genuine offline AK4 PUPPI jets, freshly reclustered (PF-default/"
                          "un-tuned PUPPI, NOT the scouting tune) from the input MiniAOD's own "
                          "packedPFCandidates -- for direct comparison to scouting PUPPI jets. "
                          "No stored offline AK4 PUPPI collection exists in standard MiniAOD "
                          "(slimmedJets is CHS), so this is rerun rather than read."),
        cut = cms.string(""),
        variables = cms.PSet(
            pt = Var("pt", float, precision=-1),
            eta = Var("eta", float, precision=12),
            phi = Var("phi", float, precision=12),
            mass = Var("mass", float, precision=10),
            area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
        ),
    )
    process.offlineJetTablePuppiMC = jetMCTable.clone(
        src = cms.InputTag("patOfflineJetReclusterPUPPI"),
        name = process.offlineJetTablePuppi.name,
        cut = process.offlineJetTablePuppi.cut,
    )

    # --- offline per-candidate alpha diagnostics (reuses the same plugin
    # scouting's _addPuppiAlphaDiagnostics uses, generalized 2026-08-14 to
    # accept any reco::Candidate-derived collection) ---
    process.offlinePuppiAlphaDiagnostics = cms.EDProducer("PuppiRawAlphaToValueMapProducer",
        candidates = offCandTag,
        rawAlphas = cms.InputTag("offlinePuppi", "PuppiRawAlphas"),
        alphasMed = cms.InputTag("offlinePuppi", "PuppiAlphasMed"),
        alphasRms = cms.InputTag("offlinePuppi", "PuppiAlphasRms"),
        etaBoundaries = cms.vdouble(2.5),
    )

    # --- offline PF candidate table: kinematics + freshly-run PUPPI weight
    # + alpha. NOTE: SimpleCandidateFlatTableProducer is templated on the
    # BASE reco::Candidate (no pat::PackedCandidate-specific FlatTable
    # producer is registered anywhere in PhysicsTools/NanoAOD), so its Var()
    # string expressions only see the base class interface -- a native
    # puppiWeight() accessor Var (PackedCandidate-specific, not on
    # reco::Candidate) throws at startup (confirmed by an early smoke-test
    # crash dumping reco::Candidate's full method list); the freshly-run
    # offlinePuppi ValueMap-based ExtVar below doesn't have this problem
    # since it's type-erased/position-keyed, not a compiled member-function
    # call, so that's the only weight source here (no "stored, as originally
    # embedded in the input MiniAOD" cross-check column).
    process.offlineCandTable = cms.EDProducer("SimpleCandidateFlatTableProducer",
        src = offCandTag,
        name = cms.string("OfflineCand"),
        doc = cms.string("Genuine offline PF candidates (input MiniAOD packedPFCandidates), "
                          "for direct comparison to the scouting-derived candidate tables."),
        cut = cms.string(""),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(CandVars),
        externalVariables = cms.PSet(
            puppiWeight = ExtVar(cms.InputTag("offlinePuppi"), float,
                doc="Freshly-recomputed offline PUPPI weight (PF-default/un-tuned config, "
                    "puppiDiagnostics=True), consistent by construction with puppiRawAlpha/"
                    "puppiAlphaMed/puppiAlphaRms below."),
            puppiRawAlpha = ExtVar(cms.InputTag("offlinePuppiAlphaDiagnostics", "rawAlpha"), float,
                doc="This candidate's own alpha (PuppiAlgo::compute()'s comparison variable), "
                    "offline/PF-default config -- see puppiAlphaDiagnostics's scouting-side "
                    "counterpart for the full definition."),
            puppiAlphaMed = ExtVar(cms.InputTag("offlinePuppiAlphaDiagnostics", "alphaMed"), float,
                doc="That event's median alpha for this candidate's eta-region algo, offline config."),
            puppiAlphaRms = ExtVar(cms.InputTag("offlinePuppiAlphaDiagnostics", "alphaRms"), float,
                doc="Same as puppiAlphaMed but the RMS, offline config."),
        ),
    )

    # --- offline vertices ---
    process.offlineVertexTable = cms.EDProducer("SimpleVertexFlatTableProducer",
        src = offVtxTag,
        name = cms.string("OfflinePV"),
        doc = cms.string("Genuine offline primary vertices (input MiniAOD offlineSlimmedPrimaryVertices)."),
        cut = cms.string(""),
        singleton = cms.bool(False),
        extension = cms.bool(False),
        variables = cms.PSet(
            x = Var("position().x()", float, doc="position x coordinate, in cm", precision=10),
            y = Var("position().y()", float, doc="position y coordinate, in cm", precision=10),
            z = Var("position().z()", float, doc="position z coordinate, in cm", precision=14),
            ndof = Var("ndof()", float, doc="number of degrees of freedom", precision=8),
            chi2 = Var("normalizedChi2()", float, doc="reduced chi2, i.e. chi/ndof", precision=8),
            isFake = Var("isFake()", bool, doc="vertex is fake (built from beamspot only)"),
        ),
    )

    process.offlinePuppiComparisonTask = cms.Task(
        process.offlinePuppi,
        process.recoOfflineJetReclusterPUPPI,
        process.offlineJetReclusterPUPPICorrFactors,
        process.offlineJetReclusterPUPPIGenJetMatch,
        process.patOfflineJetReclusterPUPPI,
        process.offlineJetTablePuppi,
        process.offlineJetTablePuppiMC,
        process.offlinePuppiAlphaDiagnostics,
        process.offlineCandTable,
        process.offlineVertexTable,
    )
    process.scoutingNanoSequence.associate(process.offlinePuppiComparisonTask)
    return process


def customiseScoutingPuppiCalibrationNano(process, pName="NANO", variants=None, referenceVariant="ptMax4",
                                           offlineProcessName=None, sortPrimaryVertices=False):
    """Single entry point for the standalone calibration driver cfg: reuses
    the existing scouting NanoAOD customization unchanged, then adds the
    PUPPI variant collections and calibration tables on top.

    offlineProcessName: if given (e.g. "PAT", the standard official MiniAOD
    process label -- see customiseScoutingNanoWithOfflineJets's docstring),
    also adds the offline (non-scouting) CHS/AK8 jet tables AND the offline
    PUPPI comparison (jets, candidates, vertices, weights, alpha --
    _addOfflinePuppiComparison) from the input MiniAOD, for direct event-
    level scouting-vs-offline PUPPI comparison (user request, 2026-08-14).
    Left off (None) by default so existing local smoke tests / earlier
    invocations are unaffected.

    sortPrimaryVertices: overrides production's SCOUTING_SORT_PRIMARY_VERTICES
    (True since 2026-10-30) for this process. Off by default, so the
    production CHS/PUPPI chain and the baseline variants here stay on the
    online vertex order, as in the v20/v21 calibration productions, and the
    re-sorted vertices come from the *SortedPV variants. (With it on, the
    non-SortedPV PUPPI variants would run on production's re-sorted candidate
    association but take online vertex 0 everywhere else.)
    """
    from PhysicsTools.NanoAOD.custom_run3scouting_cff import customiseScoutingNano
    import PhysicsTools.PatFromScouting.scoutingToMiniAODDerivedCollections_cff as derived

    process = customiseScoutingNano(process)
    productionSort = derived.SCOUTING_SORT_PRIMARY_VERTICES
    derived.SCOUTING_SORT_PRIMARY_VERTICES = sortPrimaryVertices
    try:
        process = derived.customiseScoutingNanoDerived(process, pName)
    finally:
        derived.SCOUTING_SORT_PRIMARY_VERTICES = productionSort
    process = customiseForScoutingPuppiCalibration(process, pName, variants, referenceVariant)
    process = _addAK8Jets(process, pName, variants, referenceVariant)
    _addMETTables(process, pName)
    _addMuonTable(process, pName)
    _addGenVisTauTable(process, pName)
    _addGenJetFlavourTable(process, pName)
    if offlineProcessName:
        process = derived.customiseScoutingNanoWithOfflineJets(process, offlineProcessName)
        process = _addOfflinePuppiComparison(process, offlineProcessName)
    return process

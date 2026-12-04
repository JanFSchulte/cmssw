import FWCore.ParameterSet.Config as cms

from Configuration.ProcessModifiers.unifiedparticleTransformerAK4SonicTriton_cff import unifiedparticleTransformerAK4SonicTriton

# Fraction of the AK4PFHLT L1FastJet offset that CHS jets actually carry. The
# HLT L1 payload is derived for plain PF jets; applied unchanged it
# over-subtracts CHS jets (response falls with pileup). Applied by scaling the
# rho given to L1FastJet (offset ~ p1*rho*A, p0 negligible). The value gives a
# pileup-independent median response for 20-40 GeV jets (|eta|<2.5) in QCD MC
# (plain jets would want ~0.8 by the same criterion; they are left unscaled).
# Derived 2026-10-30 on the v21 calibration production for the jets this file
# now builds (re-sorted vertices): ScoutingPuppiCalibration
# analysis/results/jec_kscan_stored.py, the production L1 rule re-applied to
# the stored jets, 10 files per QCD HT bin. Zero crossings at gen pT 20-40 /
# 40-100: 0.658 / 0.691 (online vertex order: 0.623). Supersedes 0.70 (v18).
SCOUTING_CHS_L1_RHO_SCALE = 0.66

# Re-rank the scouting vertices and use the re-sorted collection everywhere
# (customizeForScoutingSortedPrimaryVertices below, applied by every derived
# customisation of this file). The online vertex 0 is
# more than 300 um from the generator vertex in 3-24% of MC events (QCD
# HT-400to600 / HT-100to200), and in those events CHS drops the hard
# scatter's tracks and PUPPI whole jets. On since 2026-10-30 (v20/v21
# calibration productions, all 7 samples): vertex 0 right in QCD HT-100to200
# 77.6% -> 86.8% of events (offline PV 88.6%); each of the two leading 20-60
# GeV generator jets lost by PUPPI 9.0% -> 4.2% of the time, both 4.9% -> 1.9%;
# fake jets at equal efficiency -13%.
SCOUTING_SORT_PRIMARY_VERTICES = True


# ---------------------------------------------------------------------------
# Building blocks of the jet collections
# ---------------------------------------------------------------------------

def _runOnMC(process):
    """The gen matching of the jets needs gen products (prunedGenParticles, slimmedGenJets, the
    patJetPartonsNano hadrons/partons) that do not exist in data."""
    return hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")


def _scaledRho(scale):
    """rho scaled by <scale> for the L1FastJet correction of CHS (and PUPPI) jets, see SCOUTING_CHS_L1_RHO_SCALE."""
    return cms.EDProducer("ScoutingRhoProducer",
        src = cms.InputTag("fixedGridRhoFastjetAll"),
        scale = cms.double(scale),
    )


def _discriminators(tagger, flavours):
    return ["%s:%s" % (tagger, flav) for flav in flavours]


def _addJetCorrectionsAndCharge(process, prefix, jets, payload, pName, rho=None):
    """<prefix>CorrFactors (JEC from the HLT payload, optionally with a scaled rho) and the jet charge,
    <prefix>TracksAssociatorAtVertex and <prefix>Charge, of the reco jets <jets>."""
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    corrFactors = patJetCorrFactors.clone(
        src = jets,
        levels = cms.vstring("L1FastJet", "L2Relative", "L3Absolute", "L2L3Residual"),
        payload = cms.string(payload),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )
    if rho:
        corrFactors.rho = cms.InputTag(rho)
    setattr(process, prefix + "CorrFactors", corrFactors)
    setattr(process, prefix + "TracksAssociatorAtVertex", ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag(jets),
        coneSize = cms.double(0.4),  # for all jet sizes, as in PAT (jetTools); only used for the jet charge
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    ))
    setattr(process, prefix + "Charge", patJetCharge.clone(
        src = cms.InputTag(prefix + "TracksAssociatorAtVertex"),
    ))


def _addScoutingUParTTagInfos(process, label, jets, packedCandidates, pName):
    """UParT tag infos of the reco jets <jets>, clustered from <packedCandidates>:recoCands."""
    setattr(process, label, cms.EDProducer('UnifiedParticleTransformerAK4TagInfoProducer',
        jet_radius = cms.double(0.4),
        min_candidate_pt = cms.double(0.1),
        flip = cms.bool(False),
        sort_cand_by_pt = cms.bool(False),
        fix_lt_sorting = cms.bool(True),
        max_lost_tracks = cms.uint32(8),  # lost-track input length of the scouting UParT models
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        losttracks = cms.InputTag("lostTracks", "", pName),
        puppi_value_map = cms.InputTag(''),
        secondary_vertices = cms.InputTag('slimmedSecondaryVertices', "", pName),
        jets = cms.InputTag(jets),
        unsubjet_map = cms.InputTag(''),
        candidates = cms.InputTag(packedCandidates, "recoCands", pName),
        vertex_associator = cms.InputTag(packedCandidates, "vtxass", pName),
        # compute the features from the pat::PackedCandidates of the jet constituents, i.e. from the same
        # objects (and with the same packed precision and pseudo-tracks) the DeepNtuplizer training inputs
        # are computed from
        packed_candidates_association = cms.InputTag(packedCandidates, "", pName),
        # the scouting packed candidates carry no PUPPI weight: the PUPPI-weight inputs of the constituents,
        # lost tracks and SV daughters are set to 1, as in the DeepNtuplizer (its puppiWeightAvailable)
        packed_candidates_puppi_weight = cms.bool(False),
        fallback_puppi_weight = cms.bool(True),
        fallback_vertex_association = cms.bool(True),
        is_weighted_jet = cms.bool(False),
        min_jet_pt = cms.double(0),
        max_jet_eta = cms.double(2.5),
        mightGet = cms.optional.untracked.vstring
    ))


def _addScoutingUParTTagger(process, label, tagInfos, modelFile, tritonModel, flavours):
    """Scouting UParT tagger <label> (ONNX model RecoBTag/CombinedScouting/data/<modelFile>, or the Triton
    model <tritonModel> with the unifiedparticleTransformerAK4SonicTriton process modifier)."""
    setattr(process, label, cms.EDProducer('UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer',
        src = cms.InputTag(tagInfos),
        input_names = cms.vstring('input_1', 'input_2', 'input_3', 'input_4'),
        model_path = cms.FileInPath('RecoBTag/CombinedScouting/data/' + modelFile),
        output_names = cms.vstring('ID_pred'),
        flav_names = cms.vstring(*flavours),
        mightGet = cms.optional.untracked.vstring
    ))
    onnx = getattr(process, label)
    unifiedparticleTransformerAK4SonicTriton.toReplaceWith(onnx,
        cms.EDProducer('UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer',
            Client = cms.PSet(
                mode = cms.string("Async"),
                timeout = cms.untracked.uint32(500),
                modelName = cms.string(tritonModel),
                modelConfigPath = cms.FileInPath("RecoBTag/CombinedScouting/data/models/%s/config.pbtxt" % tritonModel),
                modelVersion = cms.string(""),
                verbose = cms.untracked.bool(False),
                allowedTries = cms.untracked.uint32(0),
                useSharedMemory = cms.untracked.bool(True),
                compression = cms.untracked.string(""),
            ),
            src = onnx.src,
            input_names = onnx.input_names,
            flav_names = onnx.flav_names,
        )
    )


def _addPatJets(process, prefix, label, jets, discriminators=(), partonMatch=True):
    """PAT jets <label> of the reco jets <jets>, with the JEC and jet charge of _addJetCorrectionsAndCharge,
    the given discriminators and, in MC, the gen matching of _addJetGenMatching (all labelled <prefix>...)."""
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    runOnMC = _runOnMC(process)
    patJets = _patJets.clone(
        jetSource = jets,
        addJetCorrFactors = True,
        jetCorrFactorsSource = [prefix + "CorrFactors"],
        addBTagInfo = bool(discriminators),
        addDiscriminators = bool(discriminators),
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = prefix + "Charge",
        addGenPartonMatch = runOnMC and partonMatch,
        embedGenPartonMatch = runOnMC and partonMatch,
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag(prefix + "GenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag(prefix + "FlavourAssociation"),
    )
    if discriminators:
        patJets.discriminatorSources = list(discriminators)
    if partonMatch:
        patJets.genPartonMatch = cms.InputTag(prefix + "GenPartonMatch")
    setattr(process, label, patJets)


def _addSlimmedJets(process, label, patJets, packedCandidates, pName):
    """Slimmed jets <label>; the jet daughters are rekeyed with the association of the candidate producer
    whose recoCands the jets are clustered from (<packedCandidates>)."""
    setattr(process, label, cms.EDProducer("PATJetSlimmer",
        src = cms.InputTag(patJets),
        packedPFCandidates = cms.InputTag(packedCandidates, "", pName),
        dropJetVars = cms.string("1"),
        dropDaughters = cms.string("0"),
        rekeyDaughters = cms.string("1"),
        dropTrackRefs = cms.string("1"),
        dropSpecific = cms.string("0"),
        dropTagInfos = cms.string("1"),
        modifyJets = cms.bool(True),
        mixedDaughters = cms.bool(False),
        modifierConfig = cms.PSet(modifications = cms.VPSet()),
    ))


def _addJetGenMatching(process, prefix, jets, patJets, genJets, rParam=None, weights=None, partonMatch=True):
    """Gen matching of the reco jets <jets>: <prefix>GenJetMatch, the hadron/parton flavour
    (<prefix>FlavourAssociation, with the candidate weights <weights> for weighted jets) and, with
    partonMatch, <prefix>GenPartonMatch (embedded by the PAT jets) and <prefix>GenParticleMatch (for the
    genPartIdx of the NanoAOD jet tables)."""
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch, patJetPartonMatch
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano
    setattr(process, prefix + "GenJetMatch", patJetGenJetMatch.clone(
        src = cms.InputTag(jets),
        matched = cms.InputTag(genJets),
        resolveByMatchQuality = cms.bool(True),
    ))
    if partonMatch:
        setattr(process, prefix + "GenPartonMatch", patJetPartonMatch.clone(
            src = cms.InputTag(jets),
            matched = cms.InputTag("prunedGenParticles"),
        ))
        # Matched against finalGenParticles, the source of the GenPart table, so the recorded index is a
        # GenPart row. Keyed to the PAT jets, since CandMCMatchTableProducer looks the match up with the jets
        # of the table (unlike the genParton embedding above, done by PATJetProducer while iterating the
        # reco jets). Empty mcPdgId/mcStatus and a huge maxDPtRel: any gen particle within deltaR 0.4.
        setattr(process, prefix + "GenParticleMatch", patJetPartonMatch.clone(
            src = cms.InputTag(patJets),
            matched = cms.InputTag("finalGenParticles"),
            mcPdgId = cms.vint32(),
            mcStatus = cms.vint32(),
            maxDPtRel = cms.double(1e9),
        ))
    if not hasattr(process, "patJetPartonsNano"):
        process.patJetPartonsNano = patJetPartonsNano
    flavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag(jets),
        bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
        partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano", "leptons"),
    )
    if rParam is not None:
        flavourAssociation.rParam = cms.double(rParam)
    if weights:
        flavourAssociation.weights = cms.InputTag(weights)
    setattr(process, prefix + "FlavourAssociation", flavourAssociation)


def _pfJetVariables():
    from PhysicsTools.NanoAOD.common_cff import Var, P4Vars
    return cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs",precision=10),
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        hfHEF = Var("HFHadronEnergyFraction()",float,doc="hadronic Energy Fraction in HF",precision=10),
        hfEmEF = Var("HFEMEnergyFraction()",float,doc="electromagnetic Energy Fraction in HF",precision=10),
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


def _uparTScoreVariables(tagger, flavours, suffix=""):
    """NanoAOD variables scoutUParT_<flavour>[_<suffix>] with the scores of a scouting UParT tagger (-1 for
    jets below 15 GeV or outside |eta|<2.5)."""
    from PhysicsTools.NanoAOD.common_cff import Var
    return {"scoutUParT_" + flav + ("_" + suffix if suffix else ""):
            Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('%s:%s'):-1" % (tagger, flav), float,
                doc="scouting uParT tagger %s raw score%s" % (flav[len("prob"):], " " + suffix if suffix else ""),
                precision=10)
            for flav in flavours}


def _addJetTables(process, prefix, patJets, name, doc, jetVariables, mcTable, genParticleMatch=None, extraVariables={}):
    """NanoAOD tables <prefix>Table and <prefix>MCTable of the PAT jets <patJets> and, with genParticleMatch,
    <prefix>GenPartIdxTable, the index of the matched GenPart."""
    from PhysicsTools.NanoAOD.common_cff import Var
    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer
    table = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag(patJets),
        name = cms.string(name),
        doc = cms.string(doc),
        cut = cms.string(""),
        variables = cms.PSet(
            jetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
            **extraVariables
        ),
    )
    setattr(process, prefix + "Table", table)
    setattr(process, prefix + "MCTable", mcTable.clone(src = table.src, name = table.name, cut = table.cut))
    if genParticleMatch:
        # an extension table of its own (CandMCMatchTableProducer builds its own FlatTable, merged by name)
        setattr(process, prefix + "GenPartIdxTable", cms.EDProducer("CandMCMatchTableProducer",
            src = table.src,
            mcMap = cms.InputTag(genParticleMatch),
            objName = table.name,
            objType = cms.string("Other"),
            branchName = cms.string("genPart"),
            docString = cms.string("MC matching of AK4 jet axis to nearest parton (via patJetPartonMatch) into GenPart"),
        ))


def customiseForScoutingSecondaryVertices(process, pName):

    process.TransientTrackBuilderESProducer = cms.ESProducer( "TransientTrackBuilderESProducer",
      ComponentName = cms.string( "TransientTrackBuilder" ),
      appendToDataLabel = cms.string( "" )
    )

    from RecoVertex.AdaptiveVertexFinder.inclusiveVertexFinder_cfi import inclusiveVertexFinder

    process.inclusiveVertexFinder = inclusiveVertexFinder.clone(
        beamSpot = cms.InputTag("offlineBeamSpot", "", pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        tracks = cms.InputTag("scoutingTracks"),
    )

    from RecoVertex.AdaptiveVertexFinder.vertexMerger_cfi import vertexMerger
    process.vertexMerger = vertexMerger.clone(
        secondaryVertices = cms.InputTag("inclusiveVertexFinder", "", pName),
        )

    from RecoVertex.AdaptiveVertexFinder.trackVertexArbitrator_cfi import trackVertexArbitrator
    process.trackVertexArbitrator = trackVertexArbitrator.clone(
        beamSpot = cms.InputTag("offlineBeamSpot", "", pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        tracks = cms.InputTag("scoutingTracks"),
        secondaryVertices = cms.InputTag("vertexMerger", "", pName),
            )

    process.inclusiveSecondaryVertices = vertexMerger.clone(
        secondaryVertices = cms.InputTag("trackVertexArbitrator", "", pName),
        maxFraction = 0.2,
        minSignificance = 10.
    )

    process.slimmedSecondaryVertices = cms.EDProducer("PATSecondaryVertexSlimmer",
        src = cms.InputTag("inclusiveSecondaryVertices", "", "%s"%pName),
        packedPFCandidates = cms.InputTag("packedPFCandidates", "", "%s"%pName),
        lostTracksCandidates = cms.InputTag("lostTracks", "", pName)
    )   


    process.scoutingTransientTrackBuilderTask = cms.Task(process.TransientTrackBuilderESProducer)

    process.scoutingSecondaryVertexTask = cms.Task(process.inclusiveVertexFinder,
                                      process.vertexMerger,
                                      process.trackVertexArbitrator,
                                      process.inclusiveSecondaryVertices,
                                      process.slimmedSecondaryVertices)

    _sortPrimaryVertices(process, pName)
    return process


def customiseForScoutingSecondaryCandidateVertices(process, pName):
    process.TransientTrackBuilderESProducer = cms.ESProducer( "TransientTrackBuilderESProducer",
      ComponentName = cms.string( "TransientTrackBuilder" ),
      appendToDataLabel = cms.string( "" )
    )

    from RecoVertex.AdaptiveVertexFinder.inclusiveCandidateVertexFinder_cfi import inclusiveCandidateVertexFinder
    process.inclusiveCandidateVertexFinder = inclusiveCandidateVertexFinder.clone(
        beamSpot = cms.InputTag("offlineBeamSpot", "", "%s"%pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", "%s"%pName),
        tracks = cms.InputTag("packedPFCandidates", "recoCands", "%s"%pName),
        minHits = cms.uint32(8), # HLT is 8, offline is 0
    )

    from RecoVertex.AdaptiveVertexFinder.candidateVertexMerger_cfi import candidateVertexMerger
    process.candidateVertexMerger = candidateVertexMerger.clone(
        secondaryVertices = cms.InputTag("inclusiveCandidateVertexFinder", "", "%s"%pName),
    )

    from RecoVertex.AdaptiveVertexFinder.candidateVertexArbitrator_cfi import candidateVertexArbitrator
    process.candidateVertexArbitrator = candidateVertexArbitrator.clone(
        beamSpot = cms.InputTag("offlineBeamSpot", "", "%s"%pName),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", "%s"%pName),
        tracks = cms.InputTag("packedPFCandidates", "recoCands", "%s"%pName),
        secondaryVertices = cms.InputTag("candidateVertexMerger"),
    )

    process.inclusiveCandidateSecondaryVertices = candidateVertexMerger.clone(
        secondaryVertices = cms.InputTag("candidateVertexArbitrator", "", "%s"%pName),
        maxFraction = cms.double(0.2),
        minSignificance = cms.double(10.0)
    )

    process.slimmedCandidateSecondaryVertices = cms.EDProducer("PATSecondaryVertexSlimmer",
        src = cms.InputTag("inclusiveCandidateSecondaryVertices", "", "%s"%pName),
        packedPFCandidates = cms.InputTag("packedPFCandidates", "", "%s"%pName),
        lostTracksCandidates = cms.InputTag("lostTracks", "", pName)
    )   

    process.scoutingTransientTrackBuilderTask = cms.Task(process.TransientTrackBuilderESProducer)

    process.scoutingCandidateSecondaryVertexTask = cms.Task(process.inclusiveCandidateVertexFinder, process.candidateVertexMerger, process.candidateVertexArbitrator, process.inclusiveCandidateSecondaryVertices, process.slimmedCandidateSecondaryVertices)


    _sortPrimaryVertices(process, pName)
    return process

def customizeForScoutingLostTracks(process, pName):
    #LostTracks

    
    from PhysicsTools.PatAlgos.slimming.packedPFCandidates_cfi import packedPFCandidates
    from CommonTools.RecoAlgos.primaryVertexAssociation_cfi import primaryVertexAssociation

    process.lostTracks = cms.EDProducer("PATLostTracks",
        inputCandidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        packedPFCandidates	= cms.InputTag("packedPFCandidates", "", pName),
        inputTracks = cms.InputTag("scoutingTracks"),
        secondaryVertices = cms.InputTag("inclusiveSecondaryVertices", "", pName),
        kshorts=cms.InputTag("scoutingV0Candidates","Kshort"),
        lambdas=cms.InputTag("scoutingV0Candidates","Lambda"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", "%s"%pName),
        originalVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", "%s"%pName),
        muons = cms.InputTag(""),  # no reco::Muon collection in scouting: skip muon pdgId assignment
        minPt = cms.double(0.95),
        minHits = cms.uint32(8),
        minPixelHits = cms.uint32(1),
        covarianceVersion = cms.int32(1), #so far: 0 is Phase0, 1 is Phase1
        covariancePackingSchemas = packedPFCandidates.covariancePackingSchemas,
        qualsToAutoAccept = cms.vstring("highPurity"),
        minPtToStoreProps = cms.double(0.95),
        minPtToStoreLowQualityProps = cms.double(0.0),
        passThroughCut = cms.string("pt>2"),
        pvAssignment = primaryVertexAssociation.assignment,
        useLegacySetup = cms.bool(False), #When True: check only if track used to fit vertex[0] and do not store track detailed info for Pt between 0.5 and minPtToStoreProps GeV
        xiSelection = cms.bool(True),
        xiMassCut = cms.double(1.5)
    )


    # candidates from the lost tracks
    process.lostTrackCandidates = cms.EDProducer("ConcreteChargedCandidateProducer",
        src = cms.InputTag("lostTracks", "", pName),
        particleType = cms.string('pi+')
    )

    process.scoutingLostTracksTask = cms.Task(process.lostTracks, process.lostTrackCandidates)

    _sortPrimaryVertices(process, pName)
    return process


def customizeForScoutingV0s(process, pName):
    from RecoVertex.V0Producer.generalV0Candidates_cfi import generalV0Candidates
    process.scoutingV0Candidates = generalV0Candidates.clone(
        beamSpot = cms.InputTag("offlineBeamSpot", "", pName),
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        trackRecoAlgorithm = cms.InputTag("scoutingTracks"),
        innerHitPosCut = cms.double(-1) # disable, default is 4
    )

    from PhysicsTools.PatAlgos.slimming.slimmedSecondaryVertices_cfi import slimmedSecondaryVertices
    process.slimmedKshortVertices=slimmedSecondaryVertices.clone(src=cms.InputTag("scoutingV0Candidates","Kshort"), packedPFCandidates = cms.InputTag("packedPFCandidates", "", "%s"%pName), lostTracksCandidates = cms.InputTag("lostTracks", "", pName)
 )
    process.slimmedLambdaVertices=slimmedSecondaryVertices.clone(src=cms.InputTag("scoutingV0Candidates","Lambda"), packedPFCandidates = cms.InputTag("packedPFCandidates", "", "%s"%pName), lostTracksCandidates = cms.InputTag("lostTracks", "", pName)
)


    process.scoutingV0Task = cms.Task(process.scoutingV0Candidates, process.slimmedKshortVertices, process.slimmedLambdaVertices)    

    _sortPrimaryVertices(process, pName)
    return process



def customizeForScoutingAK8ReclusteredJets(process, pName):
    """AK8 jets from all scouting candidates, with the HLT ParticleNet AK8 tagger."""
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets

    jets = "recoScoutingFatPFJetRecluster"
    process.recoScoutingFatPFJetRecluster = ak4PFJets.clone(
        src = ("packedPFCandidates", "recoCands", pName),
        rParam   = 0.8,
        jetPtMin = 170.0,
    )
    _addJetCorrectionsAndCharge(process, "scoutingFatPFJetRecluster", jets, "AK8PFHLT", pName)

    process.scoutingFatPFJetReclusterPrimaryVertexAssociation = cms.EDProducer("PFCandidatePrimaryVertexSorter",
        assignment = cms.PSet(
            DzCutForChargedFromPUVtxs = cms.double(0.2),
            EtaMinUseDz = cms.double(-1.0),
            NumOfPUVtxsForCharged = cms.uint32(0),
            OnlyUseFirstDz = cms.bool(False),
            PtMaxCharged = cms.double(-1.0),
            maxDistanceToJetAxis = cms.double(0.07),
            maxDtSigForPrimaryAssignment = cms.double(3.0),
            maxDxyForJetAxisAssigment = cms.double(0.1),
            maxDxyForNotReconstructedPrimary = cms.double(0.01),
            maxDxySigForNotReconstructedPrimary = cms.double(2.0),
            maxDzErrorForPrimaryAssignment = cms.double(0.05),
            maxDzForJetAxisAssigment = cms.double(0.1),
            maxDzForPrimaryAssignment = cms.double(0.1),
            maxDzSigForPrimaryAssignment = cms.double(5.0),
            maxJetDeltaR = cms.double(0.5),
            minJetPt = cms.double(5.0), # lower from 25.0
            preferHighRanked = cms.bool(False),
            useTiming = cms.bool(False),
            useVertexFit = cms.bool(True)
        ),
        jets = cms.InputTag(jets),
        particles = cms.InputTag("packedPFCandidates", "recoCands", pName),
        produceAssociationToOriginalVertices = cms.bool(True),
        produceNoPileUpCollection = cms.bool(False),
        producePileUpCollection = cms.bool(False),
        produceSortedVertices = cms.bool(False),
        qualityForPrimary = cms.int32(2),
        sorting = cms.PSet(

        ),
        usePVMET = cms.bool(True),
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName)
    )

    process.scoutingFatPFJetReclusterHLTParticleNetJetTagsInfosAK8 = cms.EDProducer("DeepBoostedJetTagInfoProducer",
        covariancePackingSchemas = cms.vint32(8, 264, 520, 776, 0),
        covarianceVersion = cms.int32(1),
        dxy_value_map = cms.InputTag(""),
        dxysig_value_map = cms.InputTag(""),
        dz_value_map = cms.InputTag(""),
        dzsig_value_map = cms.InputTag(""),
        flip_ip_sign = cms.bool(False),
        include_neutrals = cms.bool(True),
        jet_radius = cms.double(0.8),
        jets = cms.InputTag(jets),
        lostInnerHits_value_map = cms.InputTag(""),
        max_jet_eta = cms.double(2.5),
        min_jet_pt = cms.double(200.0),
        min_pt_for_pfcandidates = cms.double(0.1),
        min_pt_for_track_properties = cms.double(0.95),
        min_puppi_wgt = cms.double(-1.0),
        normchi2_value_map = cms.InputTag(""),
        pf_candidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        puppi_value_map = cms.InputTag(""),
        quality_value_map = cms.InputTag(""),
        secondary_vertices = cms.InputTag("inclusiveCandidateSecondaryVertices", "", pName),
        sip3dSigMax = cms.double(-1.0),
        sort_by_sip2dsig = cms.bool(False),
        trkEta_value_map = cms.InputTag(""),
        trkPhi_value_map = cms.InputTag(""),
        trkPt_value_map = cms.InputTag(""),
        unsubjet_map = cms.InputTag(""),
        use_hlt_features = cms.bool(True),
        use_puppiP4 = cms.bool(False),
        use_scouting_features = cms.bool(False),
        vertex_associator = cms.InputTag("scoutingFatPFJetReclusterPrimaryVertexAssociation", "original"),
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName)
    )

    pnetFlavours = ('probHtt', 'probHtm', 'probHte', 'probHbb', 'probHcc', 'probHqq', 'probHgg', 'probQCD2hf', 'probQCD1hf', 'probQCD0hf')
    process.scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8 = cms.EDProducer("BoostedJetONNXJetTagsProducer",
        debugMode = cms.untracked.bool(False),
        flav_names = cms.vstring(*pnetFlavours),
        jets = cms.InputTag(""),
        model_path = cms.FileInPath('RecoBTag/Combined/data/HLT/ParticleNetAK8/V01/particle-net.onnx'),
        preprocessParams = cms.PSet(

        ),
        preprocess_json = cms.string('RecoBTag/Combined/data/HLT/ParticleNetAK8/V01/preprocess.json'),
        produceValueMap = cms.untracked.bool(False),
        src = cms.InputTag("scoutingFatPFJetReclusterHLTParticleNetJetTagsInfosAK8")
    )

    _addPatJets(process, "scoutingFatPFJetRecluster", "patScoutingFatPFJetRecluster", jets,
                discriminators=_discriminators("scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8", pnetFlavours),
                partonMatch=False)
    _addSlimmedJets(process, "slimmedJetsAK8", "patScoutingFatPFJetRecluster", "packedPFCandidates", pName)
    _addJetGenMatching(process, "scoutingFatPFJetRecluster", jets, "patScoutingFatPFJetRecluster",
                       genJets="slimmedGenJetsAK8", rParam=0.8, partonMatch=False)

    process.scoutingFatPFJetRecluster2Task = cms.Task(
            process.recoScoutingFatPFJetRecluster, # jet clustering
            process.scoutingFatPFJetReclusterCorrFactors, # JEC
            process.scoutingFatPFJetReclusterTracksAssociatorAtVertex, process.scoutingFatPFJetReclusterCharge, # jet charge
            process.scoutingFatPFJetReclusterPrimaryVertexAssociation, # pv association
            process.scoutingFatPFJetReclusterHLTParticleNetJetTagsInfosAK8, process.scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8, # HLTPNet tagging
            process.patScoutingFatPFJetRecluster, # pat-ify
            process.slimmedJetsAK8
    )

    process.scoutingFatPFJetRecluster2MCTask = cms.Task(
            process.patJetPartonsNano,
            process.scoutingFatPFJetReclusterGenJetMatch,
            process.scoutingFatPFJetReclusterFlavourAssociation,
    )

    _sortPrimaryVertices(process, pName)
    return process


def customizeForScoutingAK4ReclusteredJets(process, pName):
    """AK4 jets from all scouting candidates (slimmedJets), with the scouting UParT taggers (model_v3 and
    the TT4Q model), and the same jets with charged-hadron subtraction (slimmedJetsCHS), with the scouting
    UParT tau tagger."""
    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets

    # jetPtMin 5 instead of 20: jets whose pt PUPPI (or JEC) moves across 20 GeV are real jets and must not
    # be lost at clustering level (studied with ScoutingPuppiCalibration's scan_mitigation_point.py,
    # --clustering-ptmin); the plain and CHS jets use the same floor.
    jets = "recoScoutingPFJetRecluster"
    process.recoScoutingPFJetRecluster = ak4PFJets.clone(
        src = ("packedPFCandidates", "recoCands", pName),
        jetPtMin = 5,
    )
    _addJetCorrectionsAndCharge(process, "scoutingPFJetRecluster", jets, "AK4PFHLT", pName)

    _addScoutingUParTTagInfos(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos", jets,
                              "packedPFCandidates", pName)
    uparTFlavours = ('probb', 'probbb', 'probleptonicB', 'probc', 'probuds', 'probg')
    _addScoutingUParTTagger(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags",
                            "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos",
                            "model_v3.onnx", "unifiedparticletransformer_AK4_scouting_v3", uparTFlavours)
    _addScoutingUParTTagger(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q",
                            "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos",
                            "model_upartv2.onnx", "unifiedparticletransformer_AK4_scouting_tt4q", uparTFlavours)

    _addPatJets(process, "scoutingPFJetRecluster", "patScoutingPFJetRecluster", jets,
                discriminators=_discriminators("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags", uparTFlavours)
                             + _discriminators("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q", uparTFlavours))
    _addSlimmedJets(process, "slimmedJets", "patScoutingPFJetRecluster", "packedPFCandidates", pName)
    _addJetGenMatching(process, "scoutingPFJetRecluster", jets, "patScoutingPFJetRecluster", genJets="slimmedGenJets")

    process.scoutingPFJetRecluster2Task = cms.Task(
            process.recoScoutingPFJetRecluster, # jet clustering
            process.scoutingPFJetReclusterCorrFactors, # JEC
            process.scoutingPFJetReclusterTracksAssociatorAtVertex, process.scoutingPFJetReclusterCharge, # jet charge
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos, process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags, process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q,
            process.patScoutingPFJetRecluster, # pat-ify
            process.slimmedJets
            )

    process.scoutingPFJetRecluster2MCTask = cms.Task(
            process.patJetPartonsNano,
            process.scoutingPFJetReclusterGenJetMatch,
            process.scoutingPFJetReclusterGenPartonMatch,
            process.scoutingPFJetReclusterGenParticleMatch,
            process.scoutingPFJetReclusterFlavourAssociation,
            )

    # ------------------------------------------------------------------
    # AK4 jets with charged-hadron subtraction (CHS): the candidate producer
    # drops the charged candidates associated to a vertex other than vertex 0,
    # with the track-matched dz association (the online particle.vertex() is
    # unreliable for charged candidates, see Run3ScoutingParticleToPacked
    # CandidateProducer.cc). Scoped to these jets: MET, SVs, lost tracks and
    # the plain jets are unaffected. The UParT tau tagger runs on these jets.
    # ------------------------------------------------------------------
    if not hasattr(process, "packedPFCandidatesCHS"):
        process.packedPFCandidatesCHS = process.packedPFCandidates.clone(
            CHS = True,
            useImprovedVertexAssociation = cms.bool(True),
            useTrackMatchedVertexAssociation = cms.bool(True),
        )

    # jetPtMin: see recoScoutingPFJetRecluster
    jetsCHS = "recoScoutingPFJetReclusterCHS"
    process.recoScoutingPFJetReclusterCHS = ak4PFJets.clone(
        src = ("packedPFCandidatesCHS", "recoCands", pName),
        jetPtMin = 5,
    )

    # See SCOUTING_CHS_L1_RHO_SCALE at the top of this file.
    process.fixedGridRhoFastjetAllScaledCHS = _scaledRho(SCOUTING_CHS_L1_RHO_SCALE)
    _addJetCorrectionsAndCharge(process, "scoutingPFJetReclusterCHS", jetsCHS, "AK4PFHLT", pName,
                                rho="fixedGridRhoFastjetAllScaledCHS")

    _addScoutingUParTTagInfos(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS", jetsCHS,
                              "packedPFCandidatesCHS", pName)
    tauFlavours = ('probb', 'probc', 'probuds', 'probg', 'probtaup', 'probtaum')
    _addScoutingUParTTagger(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS",
                            "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS",
                            "model_tautagging.onnx", "unifiedparticletransformer_AK4_scouting_tautagging", tauFlavours)

    _addPatJets(process, "scoutingPFJetReclusterCHS", "patScoutingPFJetReclusterCHS", jetsCHS,
                discriminators=_discriminators("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS", tauFlavours))
    # the CHS jets' daughters point into packedPFCandidatesCHS, so the daughters are rekeyed with its association
    _addSlimmedJets(process, "slimmedJetsCHS", "patScoutingPFJetReclusterCHS", "packedPFCandidatesCHS", pName)
    _addJetGenMatching(process, "scoutingPFJetReclusterCHS", jetsCHS, "patScoutingPFJetReclusterCHS",
                       genJets="slimmedGenJets")

    process.scoutingPFJetReclusterCHS2Task = cms.Task(
            process.packedPFCandidatesCHS, # CHS candidate collection
            process.recoScoutingPFJetReclusterCHS, # jet clustering
            process.fixedGridRhoFastjetAllScaledCHS, process.scoutingPFJetReclusterCHSCorrFactors, # JEC
            process.scoutingPFJetReclusterCHSTracksAssociatorAtVertex, process.scoutingPFJetReclusterCHSCharge, # jet charge
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS, process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS,
            process.patScoutingPFJetReclusterCHS, # pat-ify
            process.slimmedJetsCHS
            )

    process.scoutingPFJetReclusterCHS2MCTask = cms.Task(
            process.scoutingPFJetReclusterCHSGenJetMatch,
            process.scoutingPFJetReclusterCHSGenPartonMatch,
            process.scoutingPFJetReclusterCHSGenParticleMatch,
            process.scoutingPFJetReclusterCHSFlavourAssociation,
            )

    _sortPrimaryVertices(process, pName)
    return process


def customiseScoutingForStandalone(process):
    """Add the scouting-to-MiniAOD conversion (scoutingToMiniAOD_cff) to the
    scouting NanoAOD sequence. Safe to call more than once.

    scoutingToMiniAOD_cff provides gmtStage2Digis/caloStage2Digis as copies of
    the scouting L1 objects, so it cannot be combined with configurations that
    unpack the full L1 from RAW under those labels (e.g. NANO:@ScoutMonitor).
    """
    if hasattr(process, "packedPFCandidates") and process.scoutingNanoSequence.contains(process.packedPFCandidates):
        return process
    for label in ("gmtStage2Digis", "caloStage2Digis"):
        if hasattr(process, label) and getattr(process, label).type_() == "L1TRawToDigi":
            raise RuntimeError("customiseScoutingForStandalone: process.%s unpacks L1 from RAW, which "
                               "scoutingToMiniAOD_cff would replace by its scouting copy" % label)

    process.load("PhysicsTools.PatFromScouting.scoutingToMiniAOD_cff")
    # particle data table, needed by the packed-candidate producer
    process.load("SimGeneral.HepPDTESSource.pdt_cfi")
    process.scoutingNanoSequence += process.scoutingToMiniAODSequence

    return process


ONLINE_PRIMARY_VERTICES = "offlineSlimmedPrimaryVerticesOnline"


def customizeForScoutingSortedPrimaryVertices(process, pName):
    """Re-rank the scouting vertices with ScoutingPrimaryVertexSorter (offline
    physics-object score: anti-kT 0.4 track-jet pT^2, lepton pT^2, track MET)
    and make the re-sorted collection THE primary-vertex collection of the
    process, so that vertex 0 is the hard scatter for every consumer: the
    plain, CHS and PUPPI candidates (vertex association, fromPV, dz), lost
    tracks, secondary vertices and V0s, all jets with their JEC/track
    association and taggers, the PUPPI weights and PUPPI MET, the pileup
    table, and analyzers such as the DeepNtuplizer.

    The sorted collection takes over the label offlineSlimmedPrimaryVertices
    and the online one moves to ONLINE_PRIMARY_VERTICES, so every module reads
    the sorted vertices regardless of when it is defined. The only readers of
    the online collection are the sorter itself and the candidate producers'
    dzReferenceVertices: particle.dz()/dxy() are measured from the online
    vertex 0 and particle.vertex() indexes the online collection (see
    Run3ScoutingParticleToPackedCandidateProducer.cc). The raw scouting
    vertex table of the NanoAOD reads hltScoutingPrimaryVertexPacker directly
    and stays in the online order, consistent with the vertex indices of the
    other raw scouting tables.

    Applied by every derived customisation of this file when
    SCOUTING_SORT_PRIMARY_VERTICES is set; safe to call more than once."""
    online = cms.InputTag(ONLINE_PRIMARY_VERTICES, "", pName)
    if not hasattr(process, ONLINE_PRIMARY_VERTICES):
        setattr(process, ONLINE_PRIMARY_VERTICES, process.offlineSlimmedPrimaryVertices.clone())
        process.offlineSlimmedPrimaryVertices = cms.EDProducer("ScoutingPrimaryVertexSorter",
            src = process.packedPFCandidates.src,
            vertices = online,
            tracks = process.packedPFCandidates.tracks,
            algo = cms.string("trackJets"),
        )
        process.scoutingSortedPrimaryVerticesTask = cms.Task(getattr(process, ONLINE_PRIMARY_VERTICES),
                                                             process.offlineSlimmedPrimaryVertices)
        if hasattr(process, "scoutingToMiniAODTask"):
            process.scoutingToMiniAODTask.add(process.scoutingSortedPrimaryVerticesTask)
    # candidates defined since the last call (clones of packedPFCandidates inherit the setting)
    for mod in process.producers_().values():
        if mod.type_() == "Run3ScoutingParticleToPackedCandidateProducer":
            mod.dzReferenceVertices = cms.InputTag(ONLINE_PRIMARY_VERTICES, "", pName)
    return process


def _sortPrimaryVertices(process, pName):
    if SCOUTING_SORT_PRIMARY_VERTICES:
        customizeForScoutingSortedPrimaryVertices(process, pName)


def customiseScoutingNanoDerived(process, pName):

    # additions to (and slimming of) the standard scouting NanoAOD content
    from PhysicsTools.PatFromScouting.scoutingNanoExtensions_cff import customiseScoutingNanoExtensions, customiseScoutingNanoSlim
    process = customiseScoutingNanoExtensions(process)
    process = customiseScoutingNanoSlim(process)

    process = customiseScoutingForStandalone(process)
    process = customizeForScoutingV0s(process, pName)
    process = customizeForScoutingLostTracks(process, pName)
    process = customiseForScoutingSecondaryVertices(process, pName)
    process = customiseForScoutingSecondaryCandidateVertices(process, pName)
    process.scoutingNanoSequence.associate(process.scoutingTransientTrackBuilderTask)
    process.scoutingNanoSequence.associate(process.scoutingSecondaryVertexTask)
    process.scoutingNanoSequence.associate(process.scoutingCandidateSecondaryVertexTask)
    process.scoutingNanoSequence.associate(process.scoutingV0Task)
    process.scoutingNanoSequence.associate(process.scoutingLostTracksTask)

    process = customizeForScoutingAK4ReclusteredJets(process, pName)
    # The AK4 UParT taggers run one ONNX inference per jet with a filled tag
    # info (~12 ms/jet for model_v3, a fixed cost since every jet is padded to
    # the same input size) and, with jetPtMin=5, were ~80% of this sequence's
    # CPU time -- yet the tables below only store their scores for jets with
    # corrected pt>=15. Gate the tag infos on that same corrected pt, read
    # from the JEC factors the PAT jets are built with; 14.9 rather than 15
    # just absorbs floating-point rounding against PAT's own corrected p4.
    # (min_jet_pt can't do this: it cuts on raw pt, and the JEC factor reaches
    # ~1.7 at low rho, so a safe raw cut has to sit near 8 GeV.) Set here
    # rather than in customizeForScoutingAK4ReclusteredJets, which the
    # DeepNtuplizer configs also call and which aren't bound by these tables'
    # pt>=15 cut.
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos.jet_corr_factors = cms.InputTag("scoutingPFJetReclusterCorrFactors")
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos.min_corrected_jet_pt = cms.double(14.9)
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS.jet_corr_factors = cms.InputTag("scoutingPFJetReclusterCHSCorrFactors")
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS.min_corrected_jet_pt = cms.double(14.9)

    from PhysicsTools.NanoAOD.common_cff import ExtVar
    PFJetVariables = _pfJetVariables()

    from PhysicsTools.NanoAOD.jetMC_cff import jetMCTable
    _addJetTables(process, "scoutingPFJetRecluster2", "patScoutingPFJetRecluster", "ScoutingPFJetRecluster2", "",
                  PFJetVariables, jetMCTable, genParticleMatch="scoutingPFJetReclusterGenParticleMatch",
                  extraVariables=dict(
                      _uparTScoreVariables("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags",
                                           ('probb', 'probbb', 'probleptonicB', 'probc', 'probuds', 'probg')),
                      **_uparTScoreVariables("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q",
                                             ('probb', 'probbb', 'probleptonicB', 'probc', 'probuds', 'probg'),
                                             suffix="TT4Q")))

    # DeepNTuples-style jet flavour category, following the categorization in
    # DeepNTuples/DeepNtuplizer/src/helpers.cc (deep_ntuples::jet_flavour), minus
    # its muon/electron/tau sub-categories (see ScoutingJetFlavourCategoryProducer.cc).
    process.scoutingPFJetRecluster2FlavourCategory = cms.EDProducer("ScoutingJetFlavourCategoryProducer",
        jets = process.scoutingPFJetRecluster2Table.src,
        genParticles = cms.InputTag("prunedGenParticles"),
        usePhysForLightAndUndefined = cms.bool(False),
    )
    process.scoutingPFJetRecluster2MCTable.externalVariables = cms.PSet(
        jetFlavourCategory = ExtVar(cms.InputTag("scoutingPFJetRecluster2FlavourCategory"), int,
            doc="DeepNTuples-style jet flavour category, following DeepNTuples/DeepNtuplizer/interface/helpers.h::JetFlavor "
                "(UNDEFINED=0, G=1, U=2, D=3, S=4, C=5, GCC=6, CC=7, B=8, GBB=9, BB=10, LeptonicB=11, LeptonicB_C=12, PU=26); "
                "the muon/electron/tau sub-categories of that scheme are not produced and never appear"),
    )

    _addJetTables(process, "scoutingPFJetReclusterCHS2", "patScoutingPFJetReclusterCHS", "ScoutingPFJetReclusterCHS",
                  "AK4 scouting jets reclustered with charged-hadron subtraction (CHS)",
                  PFJetVariables, jetMCTable, genParticleMatch="scoutingPFJetReclusterCHSGenParticleMatch",
                  extraVariables=_uparTScoreVariables("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS",
                                                      ('probb', 'probc', 'probuds', 'probg', 'probtaup', 'probtaum')))

    process.scoutingPFJetRecluster2TableTask = cms.Task( process.scoutingSecondaryVertexTask, process.scoutingCandidateSecondaryVertexTask, process.scoutingV0Task, process.scoutingLostTracksTask, process.scoutingPFJetRecluster2Task, process.scoutingPFJetRecluster2Table)
    process.scoutingNanoSequence.associate(process.scoutingPFJetRecluster2TableTask)

    process.scoutingPFJetReclusterCHS2TableTask = cms.Task( process.scoutingPFJetReclusterCHS2Task, process.scoutingPFJetReclusterCHS2Table)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterCHS2TableTask)

    if _runOnMC(process):
        process.scoutingPFJetRecluster2MCTableTask = cms.Task(process.scoutingPFJetRecluster2MCTask, process.scoutingPFJetRecluster2FlavourCategory, process.scoutingPFJetRecluster2MCTable, process.scoutingPFJetRecluster2GenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetRecluster2MCTableTask)

        process.scoutingPFJetReclusterCHS2MCTableTask = cms.Task(process.scoutingPFJetReclusterCHS2MCTask, process.scoutingPFJetReclusterCHS2MCTable, process.scoutingPFJetReclusterCHS2GenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterCHS2MCTableTask)

    # scouting PUPPI jets, MET and the PUPPI-weighted candidates
    from PhysicsTools.PatFromScouting.scoutingPuppi_cff import customiseScoutingNanoDerivedPuppi
    process = customiseScoutingNanoDerivedPuppi(process, pName)

    _sortPrimaryVertices(process, pName)
    return process


def customiseScoutingNanoWithOfflineJets(process, offlineProcessName="PAT"):
    """
    Add the *offline* (non-scouting) AK4 PFCHS and AK8 PFPUPPI jets from the
    input MiniAOD to the scouting NanoAOD output, so scouting jets can be
    dR-matched to fully-calibrated offline jets downstream to derive ad-hoc
    scouting jet corrections.

    Why the explicit process name: customiseScoutingNanoDerived() (above)
    reuses the standard MiniAOD module labels "slimmedJets"/"slimmedJetsAK8"
    for jets *reclustered from scouting PF candidates*, produced fresh in the
    current process. A plain InputTag("slimmedJets") therefore always
    resolves to that scouting-reclustered collection, never the genuine
    offline one already sitting in the input file. Pinning the InputTag to
    the process the central MiniAOD production ran under reaches the real
    collection instead; "PAT" is the standard label for official Run2/Run3
    MiniAOD (see e.g. DeepNtuplizer_cfi.py's
    InputTag("slimmedJets", "tagInfos", "PAT")). Pass offlineProcessName= if
    a given input file was produced under a different process name.

    Branch names intentionally match the ScoutingPFJetRecluster2/
    ScoutingPFJetReclusterCHS tables' PFJetVariables (chHEF, neHEF, ...) so
    offline and scouting jets can be compared with the same downstream code.
    """

    from PhysicsTools.NanoAOD.common_cff import Var, P4Vars
    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer

    # All fraction/multiplicity accessors below read pat::Jet's PFSpecific
    # struct (pfSpecific()), which throws cms::Exception("Type Mismatch") --
    # "This PAT jet was not made from a JPTJet nor from PFJet" -- if it isn't
    # embedded. Official MiniAOD does NOT embed it for AK8 (slimmedJetsAK8;
    # confirmed via isPFJet()==!specificPF_.empty()==false there, unlike AK4
    # slimmedJets), which is exactly why central NanoAOD's own FatJet table
    # (PhysicsTools/NanoAOD/python/jetsAK8_cff.py) guards every one of these
    # with the same "?isPFJet()?...():-1" ternary -- copied here rather than
    # dropping the branches, so offlineJetTable (AK4, where it IS embedded)
    # still gets real values and only offlineFatJetTable reads back -1.
    offlineJetVariables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
        chHEF = Var("?isPFJet()?chargedHadronEnergyFraction():-1", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("?isPFJet()?neutralHadronEnergyFraction():-1", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("?isPFJet()?chargedEmEnergyFraction():-1", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("?isPFJet()?neutralEmEnergyFraction():-1", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        hfHEF = Var("?isPFJet()?HFHadronEnergyFraction():-1", float, doc="hadronic Energy Fraction in HF", precision=10),
        hfEmEF = Var("?isPFJet()?HFEMEnergyFraction():-1", float, doc="electromagnetic Energy Fraction in HF", precision=10),
        muEF = Var("?isPFJet()?muonEnergyFraction():-1", float, doc="muon Energy Fraction", precision=10),
        chHadMultiplicity = Var("?isPFJet()?chargedHadronMultiplicity():-1", "int16", doc="number of charged hadrons in the jet"),
        neHadMultiplicity = Var("?isPFJet()?neutralHadronMultiplicity():-1", int, doc="number of neutral hadrons in the jet"),
        hfHadMultiplicity = Var("?isPFJet()?HFHadronMultiplicity():-1", int, doc="number of HF hadrons in the jet"),
        hfEMMultiplicity = Var("?isPFJet()?HFEMMultiplicity():-1", int, doc="number of HF EMs in the jet"),
        muMultiplicity = Var("?isPFJet()?muonMultiplicity():-1", int, doc="number of muons in the jet"),
        elMultiplicity = Var("?isPFJet()?electronMultiplicity():-1", int, doc="number of electrons in the jet"),
        phMultiplicity = Var("?isPFJet()?photonMultiplicity():-1", int, doc="number of photons in the jet"),
        nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
        # Plain stored ints (jetFlavourInfo_), not PF-specific -- safe to read
        # unconditionally on both AK4 and AK8, unlike the accessors above.
        # Added so scouting-vs-offline response/SF studies can be sliced by
        # truth flavour (e.g. hadronFlavour==5 for b-jets), not just inclusive.
        hadronFlavour = Var("hadronFlavour()", int, doc="flavour from ghost hadron clustering (0=light/undefined, 4=c, 5=b)"),
        partonFlavour = Var("partonFlavour()", int, doc="flavour from parton matching"),
    )

    process.offlineJetTable = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("slimmedJets", "", offlineProcessName),
        name = cms.string("OfflineJet"),
        doc = cms.string("Offline AK4 PFCHS jets from the input MiniAOD (process '%s'), for comparison to scouting jets" % offlineProcessName),
        cut = cms.string(""),
        variables = offlineJetVariables,
    )

    # AK4 PUPPI: the same collection as the central NanoAOD Jet table, i.e. the reference that matches data
    process.offlinePuppiJetTable = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("slimmedJetsPuppi", "", offlineProcessName),
        name = cms.string("OfflinePuppiJet"),
        doc = cms.string("Offline AK4 PFPUPPI jets from the input MiniAOD (process '%s'), for comparison to scouting jets" % offlineProcessName),
        cut = cms.string(""),
        variables = offlineJetVariables,
    )

    process.offlineFatJetTable = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("slimmedJetsAK8", "", offlineProcessName),
        name = cms.string("OfflineFatJet"),
        doc = cms.string("Offline AK8 PFPUPPI jets from the input MiniAOD (process '%s'), for comparison to scouting jets" % offlineProcessName),
        cut = cms.string(""),
        variables = cms.PSet(
            offlineJetVariables,
            msoftdrop = Var("groomedMass('SoftDropPuppi')", float, doc="Corrected soft drop mass", precision=10),
        ),
    )

    process.offlineJetTableTask = cms.Task(process.offlineJetTable, process.offlinePuppiJetTable, process.offlineFatJetTable)
    process.scoutingNanoSequence.associate(process.offlineJetTableTask)

    return process


def customiseScoutingNanoWithGenVisTau(process):
    """
    Add the generator-level visible hadronic tau collection (GenVisTau) to
    the scouting NanoAOD output. MC only (reads prunedGenParticles, which
    doesn't exist in data) -- only ever call this from an MC cfg (see
    scoutingnano_mc_standalone2.py), exactly like
    customiseScoutingNanoWithOfflineJets's own MC-only usage.

    Standard CMS chain, the same one central NanoAOD's own tau sequence uses
    (PhysicsTools/NanoAOD/python/taus_cff.py's genTauTask) -- cloned here
    since our scouting NanoAOD doesn't run the full central NanoAOD tau
    sequence that normally provides it:

        prunedGenParticles -> TauGenJetProducer (visible-momentum gen jet per
        tau, neutrinos excluded) -> TauGenJetsDecayModeSelectorAllHadrons
        (keep only hadronic decays) -> GenVisTauProducer (final GenVisTau
        collection) -> a flat table.

    Purpose: dR-match scouting/offline jets to genuine hadronic tau decays in
    the analysis layer (same idea as the offline-jet hadronFlavour/
    partonFlavour fields added for the b-jet-specific correction study in
    run_flavor_correction.py -- a match to GenVisTau plays the same role for
    taus that hadronFlavour==5 plays for b-jets), to check whether the pT
    correction generalizes to boosted tau-jets.
    """
    from PhysicsTools.JetMCAlgos.TauGenJets_cfi import tauGenJets
    from PhysicsTools.JetMCAlgos.TauGenJetsDecayModeSelectorAllHadrons_cfi import tauGenJetsSelectorAllHadrons
    from PhysicsTools.NanoAOD.simpleGenParticleFlatTableProducer_cfi import simpleGenParticleFlatTableProducer
    from PhysicsTools.NanoAOD.common_cff import Var

    process.tauGenJetsForScoutingNano = tauGenJets.clone(
        GenParticles = "prunedGenParticles",
        includeNeutrinos = False,
    )
    process.tauGenJetsSelectorAllHadronsForScoutingNano = tauGenJetsSelectorAllHadrons.clone(
        src = "tauGenJetsForScoutingNano",
    )
    process.genVisTausForScoutingNano = cms.EDProducer("GenVisTauProducer",
        src = cms.InputTag("tauGenJetsSelectorAllHadronsForScoutingNano"),
        srcGenParticles = cms.InputTag("prunedGenParticles"),
    )
    process.genVisTauTable = simpleGenParticleFlatTableProducer.clone(
        src = cms.InputTag("genVisTausForScoutingNano"),
        cut = cms.string("pt > 10."),
        name = cms.string("GenVisTau"),
        doc = cms.string("Generator-level visible hadronic tau decays (neutrinos excluded), "
                          "for dR-matching scouting/offline jets to genuine tau-jets"),
        variables = cms.PSet(
            pt = Var("pt", float, precision=8),
            eta = Var("eta", float, precision=8),
            phi = Var("phi", float, precision=8),
            mass = Var("mass", float, precision=8),
            charge = Var("charge", "int16"),
            status = Var("status", "uint8", doc="Hadronic tau decay mode: 0=OneProng0PiZero, "
                          "1=OneProng1PiZero, 2=OneProng2PiZero, 10=ThreeProng0PiZero, "
                          "11=ThreeProng1PiZero, 15=Other"),
        ),
    )

    process.genVisTauTask = cms.Task(
        process.tauGenJetsForScoutingNano,
        process.tauGenJetsSelectorAllHadronsForScoutingNano,
        process.genVisTausForScoutingNano,
        process.genVisTauTable,
    )
    process.scoutingNanoSequence.associate(process.genVisTauTask)

    return process


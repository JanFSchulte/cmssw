import FWCore.ParameterSet.Config as cms

from Configuration.ProcessModifiers.unifiedparticleTransformerAK4SonicTriton_cff import unifiedparticleTransformerAK4SonicTriton

# Fraction of the AK4PFHLT/AK8PFHLT L1FastJet offset that CHS and PUPPI jets
# actually carry. The HLT L1 payload is derived for plain PF jets; applied
# unchanged it over-subtracts CHS/PUPPI jets (response falls with pileup),
# while dropping L1 altogether (offline PUPPI practice) under-subtracts them,
# since scouting PUPPI still leaves pileup in the jets. Applied by scaling the
# rho given to L1FastJet (offset ~ p1*rho*A, p0 negligible). Values give a
# pileup-independent median response for 20-40 GeV jets (|eta|<2.5) in QCD MC
# (plain jets would want ~0.8 by the same criterion; they are left unscaled).
# Derived 2026-10-30 on the v21 calibration production for the jets this file
# now builds (re-sorted vertices, PUPPI PtMaxChargedUnassociated=4 / MinNeutralPtSlope
# 0.015): ScoutingPuppiCalibration analysis/results/jec_kscan_stored.py, the
# production L1 rule re-applied to the stored jets, 10 files per QCD HT bin.
# Zero crossings at gen pT 20-40 / 40-100: CHS 0.658 / 0.691, PUPPI 0.674 /
# 0.710 (online vertex order: CHS 0.623, PUPPI 0.665). Supersedes CHS 0.70
# (v18) and PUPPI 0.37 / 0.59 (derive_puppi_l1_scale_v20.py: 25k events per
# HT bin, a statistical fluctuation of its lowest-pileup bin).
SCOUTING_CHS_L1_RHO_SCALE = 0.66
SCOUTING_PUPPI_L1_RHO_SCALE = 0.67
# AK8 PUPPI jets (AK8PFHLT payload): not derived separately yet. The scale stands for the fraction of the
# pileup energy that PUPPI removes, which does not depend on the jet size to first order (the area is part
# of the offset), so the AK4 value is used until an AK8 derivation is available.
SCOUTING_PUPPI_AK8_L1_RHO_SCALE = SCOUTING_PUPPI_L1_RHO_SCALE

# Re-rank the scouting vertices and use the re-sorted collection everywhere
# (customizeForScoutingSortedPrimaryVertices below; CHS and PUPPI since
# 2026-10-30, all other consumers -- plain candidates and jets, their taggers,
# lost tracks, secondary vertices, V0s -- since 2026-11-04). The online vertex 0 is
# more than 300 um from the generator vertex in 3-24% of MC events (QCD
# HT-400to600 / HT-100to200), and in those events CHS drops the hard
# scatter's tracks and PUPPI whole jets. On since 2026-10-30 (v20/v21
# calibration productions, all 7 samples): vertex 0 right in QCD HT-100to200
# 77.6% -> 86.8% of events (offline PV 88.6%); each of the two leading 20-60
# GeV generator jets lost by PUPPI 9.0% -> 4.2% of the time, both 4.9% -> 1.9%;
# fake jets at equal efficiency -13%.
SCOUTING_SORT_PRIMARY_VERTICES = True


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
    #process.scoutingSecondaryVertexTask = cms.Task(process.inclusiveCandidateVertexFinder, process.candidateVertexMerger, process.candidateVertexArbitrator, process.inclusiveCandidateSecondaryVertices)

    #process.scoutingToMiniAODTask.add(process.scoutingTransientTrackBuilderTask, process.scoutingSecondaryVertexTask)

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

    return process



def customizeForScoutingAK8ReclusteredJets(process, pName):

    # See the matching comment in customizeForScoutingAK4ReclusteredJets on
    # why this needs to gate the MC-only genJetMatch/getJetMCFlavour/
    # addJetFlavourInfo flags below.
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")

    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets

    process.recoScoutingFatPFJetRecluster = ak4PFJets.clone(
        src = ("packedPFCandidates", "recoCands", pName),
        rParam   = 0.8,
        jetPtMin = 170.0,
    )

    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    process.scoutingFatPFJetReclusterCorrFactors = patJetCorrFactors.clone(
        src = "recoScoutingFatPFJetRecluster",
        levels = cms.vstring(
            "L1FastJet",
            "L2Relative",
            "L3Absolute",
            "L2L3Residual"),
        payload = cms.string("AK8PFHLT"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )

    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    process.scoutingFatPFJetReclusterTracksAssociatorAtVertex = ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag("recoScoutingFatPFJetRecluster"),
        coneSize = cms.double(0.4),  # as for all jet sizes in PAT (jetTools), used for the jet charge
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )

    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    process.scoutingFatPFJetReclusterCharge = patJetCharge.clone(
        src = cms.InputTag("scoutingFatPFJetReclusterTracksAssociatorAtVertex"),
    )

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
        jets = cms.InputTag("recoScoutingFatPFJetRecluster"),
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
        jets = cms.InputTag("recoScoutingFatPFJetRecluster"),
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

    process.scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8 = cms.EDProducer("BoostedJetONNXJetTagsProducer",
        debugMode = cms.untracked.bool(False),
        flav_names = cms.vstring('probHtt', 'probHtm', 'probHte', 'probHbb', 'probHcc', 'probHqq', 'probHgg', 'probQCD2hf', 'probQCD1hf', 'probQCD0hf'),
        jets = cms.InputTag(""),
        model_path = cms.FileInPath('RecoBTag/Combined/data/HLT/ParticleNetAK8/V01/particle-net.onnx'),
        preprocessParams = cms.PSet(

        ),
        preprocess_json = cms.string('RecoBTag/Combined/data/HLT/ParticleNetAK8/V01/preprocess.json'),
        produceValueMap = cms.untracked.bool(False),
        src = cms.InputTag("scoutingFatPFJetReclusterHLTParticleNetJetTagsInfosAK8")
    )

    # convert to PAT
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    process.patScoutingFatPFJetRecluster = _patJets.clone(
        jetSource = "recoScoutingFatPFJetRecluster",
        addJetCorrFactors = True,
        jetCorrFactorsSource = [
            "scoutingFatPFJetReclusterCorrFactors",
            ],
        addBTagInfo = True,
        addDiscriminators = True,
        discriminatorSources = [
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHtt",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHtm",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHte",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHbb",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHcc",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHqq",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probHgg",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probQCD2hf",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probQCD1hf",
            "scoutingFatPFJetReclusterHLTParticleNetONNXJetTagsAK8:probQCD0hf",
            ],
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = "scoutingFatPFJetReclusterCharge",
        addGenPartonMatch = False,
        embedGenPartonMatch = False,
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag("scoutingFatPFJetReclusterGenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag("scoutingFatPFJetReclusterFlavourAssociation"),
    )

    process.slimmedJetsAK8 = cms.EDProducer("PATJetSlimmer",
       src = cms.InputTag("patScoutingFatPFJetRecluster"),
       packedPFCandidates = cms.InputTag("packedPFCandidates", "", pName),
       dropJetVars = cms.string("1"),
       dropDaughters = cms.string("0"),
       rekeyDaughters = cms.string("1"),
       dropTrackRefs = cms.string("1"),
       dropSpecific = cms.string("0"),
       dropTagInfos = cms.string("1"),
       modifyJets = cms.bool(True),
       mixedDaughters = cms.bool(False),
       modifierConfig = cms.PSet( modifications = cms.VPSet() )
    )


    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch
    process.scoutingFatPFJetReclusterGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoScoutingFatPFJetRecluster"),
        matched = cms.InputTag("slimmedGenJetsAK8"),
        resolveByMatchQuality = cms.bool(True)
    )

    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano

    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    process.scoutingFatPFJetReclusterFlavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag("recoScoutingFatPFJetRecluster"),
        rParam = cms.double(0.8),
        bHadrons = cms.InputTag("patJetPartonsNano","bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano","cHadrons"),
        partons = cms.InputTag("patJetPartonsNano","physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano","leptons"),
    )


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

    return process


def customizeForScoutingAK4ReclusteredJets(process, pName):

    # Gen-matching (genPartonMatch/genJetMatch/getJetMCFlavour/
    # addJetFlavourInfo below) needs prunedGenParticles/finalGenParticles and
    # patJetPartonsNano's bHadrons/cHadrons/partons, none of which exist on
    # data. These flags used to be hardcoded True unconditionally, which made
    # patScoutingPFJetRecluster/patScoutingPFJetReclusterCHS request those
    # products on data too -> ProductNotFound ("Looking for module label:
    # patJetPartonsNano") thrown from NANOAODoutput_step for every event,
    # caught by TryToContinue but leaving 0 events written (empty Events
    # tree). Gate on the same runOnMC check used for the MC-only tables
    # further down in customiseScoutingNanoDerived.
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")

    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets

    # jetPtMin lowered 20->5 (2026-08-14, v16 production; 10 was an intermediate offline-validated step): the offline
    # PUPPI recompute+recluster tool showed the 20 GeV floor was hiding jets
    # that PUPPI-suppression merely pushes to lower (but still real,
    # reconstructable) pt rather than losing entirely -- see
    # ScoutingPuppiCalibration/Calibration/analysis/results/
    # scan_mitigation_point.py's --clustering-ptmin option and this session's
    # writeup. Testing here too since plain jets aren't reweighted at all
    # (this floor is a pure clustering-level cut, independent of PUPPI), to
    # see whether the same "hidden migration" effect applies without
    # PUPPI's weight collapse driving it -- see validate_new_setup_chunk.py /
    # a dedicated plain/CHS ptmin=10 smoke test for the comparison.
    process.recoScoutingPFJetRecluster = ak4PFJets.clone(
        src = ("packedPFCandidates", "recoCands", pName),
        jetPtMin = 5,
    )

    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    process.scoutingPFJetReclusterCorrFactors = patJetCorrFactors.clone(
        src = "recoScoutingPFJetRecluster",
        levels = cms.vstring(
            "L1FastJet",
            "L2Relative",
            "L3Absolute",
            "L2L3Residual"),
        payload = cms.string("AK4PFHLT"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )

    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    process.scoutingPFJetReclusterTracksAssociatorAtVertex = ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag("recoScoutingPFJetRecluster"),
        coneSize = cms.double(0.4),
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )

    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    process.scoutingPFJetReclusterCharge = patJetCharge.clone(
        src = cms.InputTag("scoutingPFJetReclusterTracksAssociatorAtVertex"),
    )

    process.scoutingPFJetReclusterPrimaryVertexAssociation = cms.EDProducer("PFCandidatePrimaryVertexSorter",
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
            preferHighRanked = cms.bool(True),
            useTiming = cms.bool(False),
            useVertexFit = cms.bool(True)
        ),
        jets = cms.InputTag("recoScoutingPFJetRecluster"),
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

    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos = cms.EDProducer('UnifiedParticleTransformerAK4TagInfoProducer',
        jet_radius = cms.double(0.4),
        min_candidate_pt = cms.double(0.1),
        flip = cms.bool(False),
        scouting = cms.bool(True),
        sort_cand_by_pt = cms.bool(False),
        fix_lt_sorting = cms.bool(True),
        max_lost_tracks = cms.uint32(8),  # lost-track input length of the scouting UParT models
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        losttracks = cms.InputTag("lostTracks", "", pName),
        puppi_value_map = cms.InputTag(''),
        #secondary_vertices = cms.InputTag('inclusiveCandidateSecondaryVertices'),
        secondary_vertices = cms.InputTag('slimmedSecondaryVertices', "", pName),
        jets = cms.InputTag('recoScoutingPFJetRecluster'),
        unsubjet_map = cms.InputTag(''),
        candidates = cms.InputTag("packedPFCandidates", "recoCands", pName),
        #vertex_associator = cms.InputTag("scoutingPFJetReclusterPrimaryVertexAssociation", "original", pName),
        vertex_associator = cms.InputTag("packedPFCandidates", "vtxass", pName),
        quality = cms.InputTag("packedPFCandidates", "quality", pName),
        # compute the features from the pat::PackedCandidates of the jet constituents, i.e. from the same
        # objects (and with the same packed precision and pseudo-tracks) the DeepNtuplizer training inputs
        # are computed from; customizeForScoutingPuppiCandidateWeightEmbedding retargets this to the
        # PUPPI-weighted clone
        packed_candidates_association = cms.InputTag("packedPFCandidates", "", pName),
        fallback_puppi_weight = cms.bool(True),
        fallback_vertex_association = cms.bool(True),
        is_weighted_jet = cms.bool(False),
        min_jet_pt = cms.double(0),
        max_jet_eta = cms.double(2.5),
        mightGet = cms.optional.untracked.vstring
      )
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags = cms.EDProducer('UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer',
        src = cms.InputTag('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos'),
        input_names = cms.vstring(
          'input_1',
          'input_2',
          'input_3',
          'input_4',
        ),
        model_path = cms.FileInPath('RecoBTag/CombinedScouting/data/model_v3.onnx'),
        output_names = cms.vstring('ID_pred'),
        flav_names = cms.vstring(
        'probb',
        'probbb',
        'probleptonicB',
        'probc',
        'probuds',
        'probg',
        ),
        mightGet = cms.optional.untracked.vstring
    )
    unifiedparticleTransformerAK4SonicTriton.toReplaceWith(
        process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags,
        cms.EDProducer('UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer',
            Client = cms.PSet(
                mode = cms.string("Async"),
                timeout = cms.untracked.uint32(500),
                modelName = cms.string("unifiedparticletransformer_AK4_scouting_v3"),
                modelConfigPath = cms.FileInPath("RecoBTag/CombinedScouting/data/models/unifiedparticletransformer_AK4_scouting_v3/config.pbtxt"),
                modelVersion = cms.string(""),
                verbose = cms.untracked.bool(True),
                allowedTries = cms.untracked.uint32(0),
                useSharedMemory = cms.untracked.bool(True),
                compression = cms.untracked.string(""),
            ),
            src = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags.src,
            input_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags.input_names,
            flav_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags.flav_names,
        )
    )
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q = cms.EDProducer('UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer',
        src = cms.InputTag('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos'),
        input_names = cms.vstring(
          'input_1',
          'input_2',
          'input_3',
          'input_4',
        ),
        model_path = cms.FileInPath('RecoBTag/CombinedScouting/data/model_upartv2.onnx'),
        output_names = cms.vstring('ID_pred'),
        flav_names = cms.vstring(
        'probb',
        'probbb',
        'probleptonicB',
        'probc',
        'probuds',
        'probg',
        ),
        mightGet = cms.optional.untracked.vstring
    )
    unifiedparticleTransformerAK4SonicTriton.toReplaceWith(
        process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q,
        cms.EDProducer('UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer',
            Client = cms.PSet(
                mode = cms.string("Async"),
                timeout = cms.untracked.uint32(500),
                modelName = cms.string("unifiedparticletransformer_AK4_scouting_tt4q"),
                modelConfigPath = cms.FileInPath("RecoBTag/CombinedScouting/data/models/unifiedparticletransformer_AK4_scouting_tt4q/config.pbtxt"),
                modelVersion = cms.string(""),
                verbose = cms.untracked.bool(True),
                allowedTries = cms.untracked.uint32(0),
                useSharedMemory = cms.untracked.bool(True),
                compression = cms.untracked.string(""),
            ),
            src = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q.src,
            input_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q.input_names,
            flav_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q.flav_names,
        )
    )


    # convert to PAT
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    process.patScoutingPFJetRecluster = _patJets.clone(
        jetSource = "recoScoutingPFJetRecluster",
        addJetCorrFactors = True,
        jetCorrFactorsSource = [
            "scoutingPFJetReclusterCorrFactors",
            ],
        addBTagInfo = True,
        addDiscriminators = True,
        discriminatorSources = [
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probb',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probbb',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probleptonicB',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probc',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probuds',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probg',            
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probb',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probbb',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probleptonicB',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probc',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probuds',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probg',            
        
            ],
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = "scoutingPFJetReclusterCharge",
        addGenPartonMatch = runOnMC,
        embedGenPartonMatch = runOnMC,
        genPartonMatch = cms.InputTag("scoutingPFJetReclusterGenPartonMatch"),
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag("scoutingPFJetReclusterGenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag("scoutingPFJetReclusterFlavourAssociation"),
    )

    process.slimmedJets = cms.EDProducer("PATJetSlimmer",
       src = cms.InputTag("patScoutingPFJetRecluster"),
       packedPFCandidates = cms.InputTag("packedPFCandidates", "", pName),
       dropJetVars = cms.string("1"),
       dropDaughters = cms.string("0"),
       rekeyDaughters = cms.string("1"),
       dropTrackRefs = cms.string("1"),
       dropSpecific = cms.string("0"),
       dropTagInfos = cms.string("1"),
       modifyJets = cms.bool(True),
       mixedDaughters = cms.bool(False),
       modifierConfig = cms.PSet( modifications = cms.VPSet() )
    )



    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch, patJetPartonMatch
    process.scoutingPFJetReclusterGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoScoutingPFJetRecluster"),
        matched = cms.InputTag("slimmedGenJets"),
        resolveByMatchQuality = cms.bool(True)
    )

    process.scoutingPFJetReclusterGenPartonMatch = patJetPartonMatch.clone(
        src = cms.InputTag("recoScoutingPFJetRecluster"),
        matched = cms.InputTag("prunedGenParticles"),
    )

    # genPartIdx (separate from the genParton() embedding above, which stays
    # targeted at prunedGenParticles): matches against finalGenParticles, the
    # exact source of the GenPart table, so the index this producer records
    # is a genuine GenPart row index. src must be patScoutingPFJetRecluster
    # (not recoScoutingPFJetRecluster): CandMCMatchTableProducer below reads
    # this match keyed by the *same* product it's looking up (the final PAT
    # jets used by the ScoutingPFJetRecluster2 table); an Association/ValueMap
    # keyed to the pre-PAT reco jets would not resolve against edm::Ptrs into
    # a different product ("ValueMap: no associated value" at run time). This
    # is unlike scoutingPFJetReclusterGenPartonMatch above, which is consumed
    # by _patJets/PATJetProducer itself while it still iterates the original
    # recoScoutingPFJetRecluster collection, so that one is fine as-is.
    # mcPdgId/mcStatus/maxDPtRel loosened to match nothing but deltaR<0.4
    # (same requirement used to derive genJetIdx via GenJetMatcher, which has
    # no pdgId/status/dPt restriction at all): empty mcPdgId/mcStatus lists
    # mean MCMatchSelector accepts any pdgId/status, and maxDPtRel is set high
    # enough to never reject a candidate (genparticles, unlike genjets, can
    # have near-zero pt, so a merely "large" value isn't enough headroom).
    process.scoutingPFJetReclusterGenParticleMatch = patJetPartonMatch.clone(
        src = cms.InputTag("patScoutingPFJetRecluster"),
        matched = cms.InputTag("finalGenParticles"),
        mcPdgId = cms.vint32(),
        mcStatus = cms.vint32(),
        maxDPtRel = cms.double(1e9),
    )


    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano
    process.patJetPartonsNano = patJetPartonsNano

    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    process.scoutingPFJetReclusterFlavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag("recoScoutingPFJetRecluster"),
        bHadrons = cms.InputTag("patJetPartonsNano","bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano","cHadrons"),
        partons = cms.InputTag("patJetPartonsNano","physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano","leptons"),
    )

    process.scoutingPFJetRecluster2Task = cms.Task(
            process.recoScoutingPFJetRecluster, # jet clustering
            process.scoutingPFJetReclusterCorrFactors, # JEC
            process.scoutingPFJetReclusterTracksAssociatorAtVertex, process.scoutingPFJetReclusterCharge, # jet charge
            process.scoutingPFJetReclusterPrimaryVertexAssociation, # pv association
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
    # Parallel AK4 collection with charged-hadron subtraction (CHS).
    #
    # These jets provide pileup-mitigated kinematics only. They deliberately
    # do NOT run the UParT/ParticleNet taggers: those taggers are trained on
    # the full (non-CHS) PF candidates, and the jet constituents are exactly
    # the tagger inputs, so re-using them on CHS jets would create a
    # train/inference mismatch. Tagging stays on the non-CHS jets above.
    # ------------------------------------------------------------------

    # CHS candidate collection: clone the scouting PF->PackedCandidate producer
    # with CHS enabled, which drops charged candidates assigned to a pileup
    # vertex. Scoped to these jets only, so MET, SVs, lost tracks and the
    # tagged jets are unaffected.
    #
    # useImprovedVertexAssociation/useTrackMatchedVertexAssociation are also
    # enabled here (2026, following the PUPPI calibration studies): the CHS
    # drop decision is keyed off vtxIdx in Run3ScoutingParticleToPacked
    # CandidateProducer.cc, which without these flags falls back to the raw
    # Run3ScoutingParticle::vertex() online proxy -- the exact quantity those
    # studies found ~56-65% unreliable for charged candidates (see the long
    # comment on useImprovedVertexAssociation in that producer). CHS without
    # this fix was silently subtracting based on a mostly-wrong PV/PU call;
    # this makes CHS use the same corrected, track-matched dz association the
    # PUPPI-weighted collections above already use.
    if not hasattr(process, "packedPFCandidatesCHS"):
        process.packedPFCandidatesCHS = process.packedPFCandidates.clone(
            CHS = True,
            useImprovedVertexAssociation = cms.bool(True),
            useTrackMatchedVertexAssociation = cms.bool(True),
        )

    # jetPtMin lowered 20->5 (2026-08-14, v16 production; 10 was an intermediate offline-validated step) -- see the
    # matching comment on recoScoutingPFJetRecluster (plain) above.
    process.recoScoutingPFJetReclusterCHS = ak4PFJets.clone(
        src = ("packedPFCandidatesCHS", "recoCands", pName),
        jetPtMin = 5,
    )

    # See SCOUTING_CHS_L1_RHO_SCALE at the top of this file.
    process.fixedGridRhoFastjetAllScaledCHS = cms.EDProducer("ScoutingRhoProducer",
        src = cms.InputTag("fixedGridRhoFastjetAll"),
        scale = cms.double(SCOUTING_CHS_L1_RHO_SCALE),
    )

    process.scoutingPFJetReclusterCHSCorrFactors = patJetCorrFactors.clone(
        src = "recoScoutingPFJetReclusterCHS",
        levels = cms.vstring(
            "L1FastJet",
            "L2Relative",
            "L3Absolute",
            "L2L3Residual"),
        payload = cms.string("AK4PFHLT"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        rho = cms.InputTag("fixedGridRhoFastjetAllScaledCHS"),
    )

    process.scoutingPFJetReclusterCHSTracksAssociatorAtVertex = ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag("recoScoutingPFJetReclusterCHS"),
        coneSize = cms.double(0.4),
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )

    process.scoutingPFJetReclusterCHSCharge = patJetCharge.clone(
        src = cms.InputTag("scoutingPFJetReclusterCHSTracksAssociatorAtVertex"),
    )

    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS = cms.EDProducer('UnifiedParticleTransformerAK4TagInfoProducer',
        jet_radius = cms.double(0.4),
        min_candidate_pt = cms.double(0.1),
        flip = cms.bool(False),
        scouting = cms.bool(True),
        sort_cand_by_pt = cms.bool(False),
        fix_lt_sorting = cms.bool(True),
        max_lost_tracks = cms.uint32(8),  # lost-track input length of the scouting UParT models
        vertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        losttracks = cms.InputTag("lostTracks", "", pName),
        puppi_value_map = cms.InputTag(''),
        #secondary_vertices = cms.InputTag('inclusiveCandidateSecondaryVertices'),
        secondary_vertices = cms.InputTag('slimmedSecondaryVertices', "", pName),
        jets = cms.InputTag('recoScoutingPFJetReclusterCHS'),
        unsubjet_map = cms.InputTag(''),
        candidates = cms.InputTag("packedPFCandidatesCHS", "recoCands", pName),
        #vertex_associator = cms.InputTag("scoutingPFJetReclusterPrimaryVertexAssociation", "original", pName),
        vertex_associator = cms.InputTag("packedPFCandidatesCHS", "vtxass", pName),
        quality = cms.InputTag("packedPFCandidatesCHS", "quality", pName),
        # see scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos
        packed_candidates_association = cms.InputTag("packedPFCandidatesCHS", "", pName),
        fallback_puppi_weight = cms.bool(True),
        fallback_vertex_association = cms.bool(True),
        is_weighted_jet = cms.bool(False),
        min_jet_pt = cms.double(0),
        max_jet_eta = cms.double(2.5),
        mightGet = cms.optional.untracked.vstring
      )
    process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS = cms.EDProducer('UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer',
        src = cms.InputTag('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS'),
        input_names = cms.vstring(
          'input_1',
          'input_2',
          'input_3',
          'input_4',
        ),
        model_path = cms.FileInPath('RecoBTag/CombinedScouting/data/model_tautagging.onnx'),
        output_names = cms.vstring('ID_pred'),
        flav_names = cms.vstring(
        'probb',
        'probc',
        'probuds',
        'probg',
        'probtaup',
        'probtaum',
        ),
        mightGet = cms.optional.untracked.vstring
    )
    unifiedparticleTransformerAK4SonicTriton.toReplaceWith(
        process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS,
        cms.EDProducer('UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer',
            Client = cms.PSet(
                mode = cms.string("Async"),
                timeout = cms.untracked.uint32(500),
                modelName = cms.string("unifiedparticletransformer_AK4_scouting_tautagging"),
                modelConfigPath = cms.FileInPath("RecoBTag/CombinedScouting/data/models/unifiedparticletransformer_AK4_scouting_tautagging/config.pbtxt"),
                modelVersion = cms.string(""),
                verbose = cms.untracked.bool(True),
                allowedTries = cms.untracked.uint32(0),
                useSharedMemory = cms.untracked.bool(True),
                compression = cms.untracked.string(""),
            ),
            src = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS.src,
            input_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS.input_names,
            flav_names = process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS.flav_names,
        )
    )

    # convert to PAT (no b-tagging / discriminators on CHS jets)
    process.patScoutingPFJetReclusterCHS = _patJets.clone(
        jetSource = "recoScoutingPFJetReclusterCHS",
        addJetCorrFactors = True,
        jetCorrFactorsSource = [
            "scoutingPFJetReclusterCHSCorrFactors",
            ],
        addBTagInfo = True,
        addDiscriminators = True,
        discriminatorSources = [
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probb',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probc',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probuds',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probg',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probtaup',
            'scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probtaum',
            ],
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = "scoutingPFJetReclusterCHSCharge",
        addGenPartonMatch = runOnMC,
        embedGenPartonMatch = runOnMC,
        genPartonMatch = cms.InputTag("scoutingPFJetReclusterCHSGenPartonMatch"),
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag("scoutingPFJetReclusterCHSGenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag("scoutingPFJetReclusterCHSFlavourAssociation"),
    )
    process.slimmedJetsCHS = cms.EDProducer("PATJetSlimmer",
       src = cms.InputTag("patScoutingPFJetReclusterCHS"),
       # The CHS jets are clustered from packedPFCandidatesCHS:recoCands, so
       # their daughters are Ptrs into the CHS product. rekeyDaughters reads an
       # Association<PackedCandidateCollection> to remap them; it must come from
       # the CHS producer, not the non-CHS packedPFCandidates (whose association
       # has no entry for the CHS product -> "ValueMap: no associated value").
       packedPFCandidates = cms.InputTag("packedPFCandidatesCHS", "", pName),
       dropJetVars = cms.string("1"),
       dropDaughters = cms.string("0"),
       rekeyDaughters = cms.string("1"),
       dropTrackRefs = cms.string("1"),
       dropSpecific = cms.string("0"),
       dropTagInfos = cms.string("1"),
       modifyJets = cms.bool(True),
       mixedDaughters = cms.bool(False),
       modifierConfig = cms.PSet( modifications = cms.VPSet() )
    )

    process.scoutingPFJetReclusterCHSGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoScoutingPFJetReclusterCHS"),
        matched = cms.InputTag("slimmedGenJets"),
        resolveByMatchQuality = cms.bool(True)
    )

    process.scoutingPFJetReclusterCHSGenPartonMatch = patJetPartonMatch.clone(
        src = cms.InputTag("recoScoutingPFJetReclusterCHS"),
        matched = cms.InputTag("prunedGenParticles"),
    )

    # genPartIdx (separate from the genParton() embedding above): matches
    # against finalGenParticles, mirroring scoutingPFJetReclusterGenParticleMatch.
    # src must be patScoutingPFJetReclusterCHS, not recoScoutingPFJetReclusterCHS
    # -- see the comment on scoutingPFJetReclusterGenParticleMatch above.
    process.scoutingPFJetReclusterCHSGenParticleMatch = patJetPartonMatch.clone(
        src = cms.InputTag("patScoutingPFJetReclusterCHS"),
        matched = cms.InputTag("finalGenParticles"),
        mcPdgId = cms.vint32(),
        mcStatus = cms.vint32(),
        maxDPtRel = cms.double(1e9),
    )

    process.scoutingPFJetReclusterCHSFlavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag("recoScoutingPFJetReclusterCHS"),
        bHadrons = cms.InputTag("patJetPartonsNano","bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano","cHadrons"),
        partons = cms.InputTag("patJetPartonsNano","physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano","leptons"),
    )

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

    return process


def customizeForScoutingAK4PuppiJets(process, pName):
    """PUPPI-weighted AK4 scouting jets, using the locked-in production
    PUPPI tune: eta-segmented central MedEtaSF (data-derived via
    derive_eta_calibration.py) + PtMaxChargedUnassociated=4 (unassociated-charged
    recovery, calibrated against offline PF candidates; was 35 before
    2026-10-26) + the sv_or_margin PU-tier rescue (now
    real C++ in PuppiProducer.cc/PuppiContainer.cc's usePUTierRescue
    option; since 2026-10-29 also at 2.0<|eta|<2.5, where PuppiContainer
    previously never computed alpha for PU-tier candidates); neutral pT
    floor slope 0.015 per vertex (0.03 tried in v21 and reverted, see
    below). Validated end-to-end at full CRAB statistics (v18,
    ScoutingPuppiCalibration/Calibration's "finalEtaCalibratedPUTierRescue"
    variant) as a small, consistent efficiency win across AK4/AK8/b-jet/
    tau-jet/MET with no measurable fake-rate cost -- see the
    scouting_puppi_recalibration memory for the full derivation. This
    function is the graduated production version: no dependency on that
    R&D package, self-contained like the plain/CHS blocks above.

    No tagger rerun (addBTagInfo=False, unlike plain/CHS above): PUPPI
    continuously reweights every constituent in [0,1], a fundamentally
    different distribution shift from CHS's binary keep/drop, so the
    scouting UParT tagger (trained on un-reweighted constituents) would be
    evaluated far outside its training distribution -- same rationale the
    calibration package's own PUPPI variants use.
    """
    # See the matching comment in customizeForScoutingAK4ReclusteredJets on
    # why this needs to gate the MC-only genPartonMatch/genJetMatch/
    # getJetMCFlavour/addJetFlavourInfo flags below.
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")

    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch, patJetPartonMatch
    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation
    from CommonTools.PileupAlgos.Puppi_cff import puppi

    # Track-matched vertex association: fixes particle.vertex()'s ~100um
    # position-coincidence bug for charged candidates (see the
    # scouting_vertex_association_bug memory) via a genuine per-vertex dz
    # scan against matched reco::Track objects. Required both for the PUPPI
    # tune's own useVertexAssociation path and for the PU-tier rescue's
    # dzSigToPV/dzSigToVertex0 inputs below (filled by this same producer
    # instance).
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
    # std::vector::operator[], NO bounds checking -- all 6 MUST end up the
    # SAME length or PuppiAlgo indexes out of bounds (undefined behavior,
    # not a clean exception). ptMin/RMSEtaSF/MinNeutralPt replicate the
    # cfi-registered flat defaults (0.0/1.0/0.2) across all 5 bins -- only
    # MedEtaSF is actually eta-segmented in this tune. MinNeutralPtSlope stays
    # at the cfi default 0.015 ("ptMax4" in ScoutingPuppiCalibration's
    # variants.py). 0.03 was production for the v21 calibration production
    # only (2026-10-29/30): at the same real-jet yield above threshold it gave
    # 12-18% MORE fake jets than 0.015 (QCD, the excess growing with pileup),
    # with 1-2% worse resolution below 40 GeV.
    process.scoutingPuppi.algos[0].etaMin = cms.vdouble(0.0, 0.5, 1.0, 1.5, 2.0)
    process.scoutingPuppi.algos[0].etaMax = cms.vdouble(0.5, 1.0, 1.5, 2.0, 2.5)
    process.scoutingPuppi.algos[0].ptMin = cms.vdouble(0.0, 0.0, 0.0, 0.0, 0.0)
    process.scoutingPuppi.algos[0].MedEtaSF = cms.vdouble(0.60, 0.56, 0.36, 0.35, 0.35)
    process.scoutingPuppi.algos[0].RMSEtaSF = cms.vdouble(1.0, 1.0, 1.0, 1.0, 1.0)
    process.scoutingPuppi.algos[0].MinNeutralPt = cms.vdouble(0.2, 0.2, 0.2, 0.2, 0.2)
    process.scoutingPuppi.algos[0].MinNeutralPtSlope = cms.vdouble(0.015, 0.015, 0.015, 0.015, 0.015)

    process.recoScoutingPFJetReclusterPUPPI = ak4PFJets.clone(
        src = ("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        applyWeight = True,
        srcWeights = cms.InputTag("scoutingPuppi"),
        jetPtMin = 5,
    )

    # See SCOUTING_PUPPI_L1_RHO_SCALE at the top of this file; shared with
    # the AK8 PUPPI jets below.
    process.fixedGridRhoFastjetAllScaledPUPPI = cms.EDProducer("ScoutingRhoProducer",
        src = cms.InputTag("fixedGridRhoFastjetAll"),
        scale = cms.double(SCOUTING_PUPPI_L1_RHO_SCALE),
    )

    process.scoutingPFJetReclusterPUPPICorrFactors = patJetCorrFactors.clone(
        src = "recoScoutingPFJetReclusterPUPPI",
        levels = cms.vstring("L1FastJet", "L2Relative", "L3Absolute", "L2L3Residual"),
        payload = cms.string("AK4PFHLT"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        rho = cms.InputTag("fixedGridRhoFastjetAllScaledPUPPI"),
    )

    process.scoutingPFJetReclusterPUPPITracksAssociatorAtVertex = ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag("recoScoutingPFJetReclusterPUPPI"),
        coneSize = cms.double(0.4),
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )
    process.scoutingPFJetReclusterPUPPICharge = patJetCharge.clone(
        src = cms.InputTag("scoutingPFJetReclusterPUPPITracksAssociatorAtVertex"),
    )

    process.patScoutingPFJetReclusterPUPPI = _patJets.clone(
        jetSource = "recoScoutingPFJetReclusterPUPPI",
        addJetCorrFactors = True,
        jetCorrFactorsSource = ["scoutingPFJetReclusterPUPPICorrFactors"],
        addBTagInfo = False,
        addDiscriminators = False,
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = "scoutingPFJetReclusterPUPPICharge",
        addGenPartonMatch = runOnMC,
        embedGenPartonMatch = runOnMC,
        genPartonMatch = cms.InputTag("scoutingPFJetReclusterPUPPIGenPartonMatch"),
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag("scoutingPFJetReclusterPUPPIGenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag("scoutingPFJetReclusterPUPPIFlavourAssociation"),
    )

    process.slimmedJetsPUPPI = cms.EDProducer("PATJetSlimmer",
        src = cms.InputTag("patScoutingPFJetReclusterPUPPI"),
        # PUPPI does not drop constituents, but the jets ARE clustered from
        # packedPFCandidatesTrackMatchedVtxAssoc:recoCands, so their
        # daughters are Ptrs into THAT product -- rekeyDaughters must come
        # from the matching producer instance, not the base
        # packedPFCandidates (same requirement CHS's own slimmedJetsCHS
        # documents for its own CHS-specific candidate product).
        packedPFCandidates = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "", pName),
        dropJetVars = cms.string("1"),
        dropDaughters = cms.string("0"),
        rekeyDaughters = cms.string("1"),
        dropTrackRefs = cms.string("1"),
        dropSpecific = cms.string("0"),
        dropTagInfos = cms.string("1"),
        modifyJets = cms.bool(True),
        mixedDaughters = cms.bool(False),
        modifierConfig = cms.PSet(modifications = cms.VPSet()),
    )

    process.scoutingPFJetReclusterPUPPIGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoScoutingPFJetReclusterPUPPI"),
        matched = cms.InputTag("slimmedGenJets"),
        resolveByMatchQuality = cms.bool(True),
    )
    process.scoutingPFJetReclusterPUPPIGenPartonMatch = patJetPartonMatch.clone(
        src = cms.InputTag("recoScoutingPFJetReclusterPUPPI"),
        matched = cms.InputTag("prunedGenParticles"),
    )
    # genPartIdx (separate from the genParton() embedding above): matches
    # against finalGenParticles, mirroring scoutingPFJetReclusterGenParticleMatch/
    # scoutingPFJetReclusterCHSGenParticleMatch above. src must be
    # patScoutingPFJetReclusterPUPPI, not recoScoutingPFJetReclusterPUPPI --
    # same requirement those two document.
    process.scoutingPFJetReclusterPUPPIGenParticleMatch = patJetPartonMatch.clone(
        src = cms.InputTag("patScoutingPFJetReclusterPUPPI"),
        matched = cms.InputTag("finalGenParticles"),
        mcPdgId = cms.vint32(),
        mcStatus = cms.vint32(),
        maxDPtRel = cms.double(1e9),
    )
    if not hasattr(process, "patJetPartonsNano"):
        process.patJetPartonsNano = patJetPartonsNano
    process.scoutingPFJetReclusterPUPPIFlavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag("recoScoutingPFJetReclusterPUPPI"),
        weights = cms.InputTag("scoutingPuppi"),
        bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
        partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano", "leptons"),
    )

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

    return process


def customizeForScoutingAK8PuppiJets(process, pName):
    """PUPPI-weighted AK8 scouting jets, same production tune as
    customizeForScoutingAK4PuppiJets (PUPPI weights are a per-candidate
    quantity, independent of jet clustering radius, so the SAME
    scoutingPuppi PuppiProducer instance is reused here -- only the
    clustering radius/pt floor differ). Must run AFTER
    customizeForScoutingAK4PuppiJets for that reason.

    jetPtMin=170 (not lowered like AK4's 5) and addGenPartonMatch=False,
    matching the existing plain-AK8 collection's own conventions
    (customizeForScoutingAK8ReclusteredJets above) -- these are boosted-decay
    validation jets, not a general low-pT AK8 sample, and AK8 has no
    established GenPartIdx/FlavourCategory table anywhere else in this file
    either.
    """
    # See the matching comment in customizeForScoutingAK4ReclusteredJets on
    # why this needs to gate the MC-only genJetMatch/getJetMCFlavour/
    # addJetFlavourInfo flags below (addGenPartonMatch is already False here
    # regardless of runOnMC -- see the docstring above).
    runOnMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")

    from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets
    from PhysicsTools.PatAlgos.recoLayer0.jetCorrFactors_cfi import patJetCorrFactors
    from RecoJets.JetAssociationProducers.ak4JTA_cff import ak4JetTracksAssociatorAtVertex
    from PhysicsTools.PatAlgos.recoLayer0.jetTracksCharge_cff import patJetCharge
    from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetGenJetMatch
    from PhysicsTools.NanoAOD.jetMC_cff import patJetPartonsNano
    from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation

    process.recoScoutingFatPFJetReclusterPUPPI = ak4PFJets.clone(
        src = ("packedPFCandidatesTrackMatchedVtxAssoc", "recoCands", pName),
        applyWeight = True,
        srcWeights = cms.InputTag("scoutingPuppi"),
        rParam = 0.8,
        jetPtMin = 170.0,
    )
    process.fixedGridRhoFastjetAllScaledPUPPIAK8 = cms.EDProducer("ScoutingRhoProducer",
        src = cms.InputTag("fixedGridRhoFastjetAll"),
        scale = cms.double(SCOUTING_PUPPI_AK8_L1_RHO_SCALE),
    )
    process.scoutingFatPFJetReclusterPUPPICorrFactors = patJetCorrFactors.clone(
        src = "recoScoutingFatPFJetReclusterPUPPI",
        levels = cms.vstring("L1FastJet", "L2Relative", "L3Absolute", "L2L3Residual"),
        payload = cms.string("AK8PFHLT"),
        primaryVertices = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
        rho = cms.InputTag("fixedGridRhoFastjetAllScaledPUPPIAK8"),
    )
    process.scoutingFatPFJetReclusterPUPPITracksAssociatorAtVertex = ak4JetTracksAssociatorAtVertex.clone(
        jets = cms.InputTag("recoScoutingFatPFJetReclusterPUPPI"),
        coneSize = cms.double(0.4),  # as for all jet sizes in PAT (jetTools), used for the jet charge
        tracks = cms.InputTag("scoutingTracks"),
        pvSrc = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName),
    )
    process.scoutingFatPFJetReclusterPUPPICharge = patJetCharge.clone(
        src = cms.InputTag("scoutingFatPFJetReclusterPUPPITracksAssociatorAtVertex"),
    )

    process.patScoutingFatPFJetReclusterPUPPI = _patJets.clone(
        jetSource = "recoScoutingFatPFJetReclusterPUPPI",
        addJetCorrFactors = True,
        jetCorrFactorsSource = ["scoutingFatPFJetReclusterPUPPICorrFactors"],
        addBTagInfo = False,
        addDiscriminators = False,
        addAssociatedTracks = False,
        addJetCharge = True,
        jetChargeSource = "scoutingFatPFJetReclusterPUPPICharge",
        addGenPartonMatch = False,
        embedGenPartonMatch = False,
        addGenJetMatch = runOnMC,
        embedGenJetMatch = runOnMC,
        genJetMatch = cms.InputTag("scoutingFatPFJetReclusterPUPPIGenJetMatch"),
        getJetMCFlavour = runOnMC,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = runOnMC,
        JetFlavourInfoSource = cms.InputTag("scoutingFatPFJetReclusterPUPPIFlavourAssociation"),
    )

    process.slimmedJetsAK8PUPPI = cms.EDProducer("PATJetSlimmer",
        src = cms.InputTag("patScoutingFatPFJetReclusterPUPPI"),
        packedPFCandidates = cms.InputTag("packedPFCandidatesTrackMatchedVtxAssoc", "", pName),
        dropJetVars = cms.string("1"),
        dropDaughters = cms.string("0"),
        rekeyDaughters = cms.string("1"),
        dropTrackRefs = cms.string("1"),
        dropSpecific = cms.string("0"),
        dropTagInfos = cms.string("1"),
        modifyJets = cms.bool(True),
        mixedDaughters = cms.bool(False),
        modifierConfig = cms.PSet(modifications = cms.VPSet()),
    )

    process.scoutingFatPFJetReclusterPUPPIGenJetMatch = patJetGenJetMatch.clone(
        src = cms.InputTag("recoScoutingFatPFJetReclusterPUPPI"),
        matched = cms.InputTag("slimmedGenJetsAK8"),
        resolveByMatchQuality = cms.bool(True),
    )
    if not hasattr(process, "patJetPartonsNano"):
        process.patJetPartonsNano = patJetPartonsNano
    process.scoutingFatPFJetReclusterPUPPIFlavourAssociation = patJetFlavourAssociation.clone(
        jets = cms.InputTag("recoScoutingFatPFJetReclusterPUPPI"),
        rParam = cms.double(0.8),
        weights = cms.InputTag("scoutingPuppi"),
        bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
        partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano", "leptons"),
    )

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
    customizeForScoutingAK4PuppiJets has applied the eta-segmented algos[0];
    customizeForScoutingSortedPrimaryVertices re-points its vertexName like
    scoutingPuppi's. PFMETProducer sums -p_T over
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

    # slimmedJets/slimmedJetsAK8 exist from the moment scoutingToMiniAOD_cff
    # is loaded (a base PatFromScoutingJetProducer stub with NO
    # packedPFCandidates parameter at all), regardless of whether the
    # reclustered PATJetSlimmer-based versions (from
    # customizeForScoutingAK4/AK8ReclusteredJets) were ever built in this
    # process -- a bare hasattr() check can't tell the two apart and would
    # throw "Illegal parameter ... packedPFCandidates" against the stub
    # (caught by a local cmsRun smoke test, 2026-08-28, for a script that
    # calls this function without ever calling the reclustering ones). Only
    # touch the module if it's genuinely the PATJetSlimmer version.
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
    elif candSrcTarget == "packedPFCandidatesCHS":
        if hasattr(process, "slimmedJetsCHS"):
            process.slimmedJetsCHS.packedPFCandidates = weightedTag
        if hasattr(process, "scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS"):
            process.scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfosCHS.packed_candidates_association = weightedTag
    else:
        if hasattr(process, "slimmedJetsPUPPI"):
            process.slimmedJetsPUPPI.packedPFCandidates = weightedTag
        if hasattr(process, "slimmedJetsAK8PUPPI"):
            process.slimmedJetsAK8PUPPI.packedPFCandidates = weightedTag

    return process


def customiseScoutingForStandalone(process):

    process.load("PhysicsTools.PatFromScouting.scoutingToMiniAOD_cff")

    """
    Minimal customization for scouting for scouting outside of CMSSW data formats.

    The customization only:
    - Loads particle data table (needed for PackedCandidate producer)
    - Extends output to include scoutingTracks and L1 collections

    The --step USER:...Task handles adding the producers.
    The --eventcontent MINIAOD provides standard MiniAOD output commands.
    """

    # Load particle data table (needed for PackedCandidate producer)
    process.load("SimGeneral.HepPDTESSource.pdt_cfi")

    process.scoutingNanoSequence += process.scoutingToMiniAODSequence

    return process

def customiseForUParTInference(process, pName):

    process = customiseScoutingForStandalone(process)
    process = customizeForScoutingLostTracks(process, pName)
    process = customiseForScoutingSecondaryCandidateVertices(process, pName)

    process = customizeForScoutingAK4ReclusteredJets(process, pName)

    return process



def _retargetInputTags(pset, isTarget, newTag, skip=()):
    """Replace, recursively through PSets/VPSets, every InputTag (and VInputTag
    entry) of pset for which isTarget(tag) holds by a fresh copy of newTag with
    the original's trackedness. Fresh copies, because one InputTag object can
    be shared by several modules (e.g. src = process.packedPFCandidates.src).
    Parameters named in skip are left alone. Returns the replaced names."""
    def fresh(tag):
        maker = cms.InputTag if tag.isTracked() else cms.untracked.InputTag
        return maker(newTag.getModuleLabel(), newTag.getProductInstanceLabel(), newTag.getProcessName())
    changed = []
    for name in pset.parameterNames_():
        if name in skip:
            continue
        par = getattr(pset, name)
        if isinstance(par, cms.InputTag):
            if isTarget(par):
                setattr(pset, name, fresh(par))
                changed.append(name)
        elif isinstance(par, cms.VInputTag):
            tags = [e if isinstance(e, cms.InputTag) else cms.InputTag._valueFromString(e) for e in par]
            if any(isTarget(t) for t in tags):
                setattr(pset, name, type(par)(*[fresh(t) if isTarget(t) else t for t in tags]))
                changed.append(name)
        elif isinstance(par, cms.PSet):
            changed += ["%s.%s" % (name, c) for c in _retargetInputTags(par, isTarget, newTag, skip)]
        elif isinstance(par, cms.VPSet):
            for i, ps in enumerate(par):
                changed += ["%s[%d].%s" % (name, i, c) for c in _retargetInputTags(ps, isTarget, newTag, skip)]
    return changed


def customizeForScoutingSortedPrimaryVertices(process, pName, verbose=False):
    """Replace the scouting vertices by a copy re-sorted with
    ScoutingPrimaryVertexSorter (offline physics-object score: anti-kT 0.4
    track-jet pT^2, lepton pT^2, track MET) EVERYWHERE in the process, so
    vertex 0 is the hard scatter for every consumer: the plain, CHS and PUPPI
    candidates (vertex association, fromPV, dz), lost tracks, secondary
    vertices and V0s, all jets with their JEC/track association and taggers
    (UParT, ParticleNet), the PUPPI weights and PUPPI MET, the pileup table,
    and analyzers such as the DeepNtuplizer.

    Done by a sweep over all producers, filters and analyzers rather than a
    list, so modules added later are covered as long as this runs LAST: every
    InputTag to offlineSlimmedPrimaryVertices of this process (or without a
    process name, which resolves to it) is re-pointed. Two exceptions keep
    the online collection: the sorter's own input, and the candidate
    producers' dzReferenceVertices -- particle.dz()/dxy() are measured from
    the online vertex 0 and particle.vertex() indexes the online collection
    (see Run3ScoutingParticleToPackedCandidateProducer.cc). The raw scouting
    vertex tables of the NanoAOD read hltScoutingPrimaryVertexPacker directly
    and stay in the online order.

    Called at the end of customiseScoutingNanoDerived when
    SCOUTING_SORT_PRIMARY_VERTICES is set, and at the end of the scouting
    DeepNtuplizer configs. verbose=True prints the re-pointed parameters."""
    online = cms.InputTag("offlineSlimmedPrimaryVertices", "", pName)
    sortedVtx = cms.InputTag("scoutingPrimaryVerticesSorted", "", pName)
    process.scoutingPrimaryVerticesSorted = cms.EDProducer("ScoutingPrimaryVertexSorter",
        src = process.packedPFCandidates.src,
        vertices = online,
        tracks = process.packedPFCandidates.tracks,
        algo = cms.string("trackJets"),
    )

    def isOnline(tag):
        return (tag.getModuleLabel() == "offlineSlimmedPrimaryVertices" and
                tag.getProductInstanceLabel() == "" and tag.getProcessName() in ("", pName))

    retargeted = []
    modules = dict(process.producers_())
    modules.update(process.filters_())
    modules.update(process.analyzers_())
    for label, mod in sorted(modules.items()):
        if label == "scoutingPrimaryVerticesSorted":
            continue
        changed = _retargetInputTags(mod, isOnline, sortedVtx, skip=("dzReferenceVertices",))
        if changed and mod.type_() == "Run3ScoutingParticleToPackedCandidateProducer":
            mod.dzReferenceVertices = cms.InputTag(online.getModuleLabel(), "", pName)
        retargeted += ["%s.%s" % (label, c) for c in changed]
    if verbose:
        print("customizeForScoutingSortedPrimaryVertices: %d parameters re-pointed to %s" % (len(retargeted), sortedVtx.getModuleLabel()))
        for r in retargeted:
            print("    " + r)

    process.scoutingSortedPrimaryVerticesTask = cms.Task(process.scoutingPrimaryVerticesSorted)
    if hasattr(process, "scoutingNanoSequence"):
        process.scoutingNanoSequence.associate(process.scoutingSortedPrimaryVerticesTask)
    return process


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
    process = customizeForScoutingAK4PuppiJets(process, pName)
    process = customizeForScoutingAK8PuppiJets(process, pName)
    process = customizeForScoutingPuppiMET(process, pName)
    # PUPPI weights embedded into the packed candidates of the plain and CHS jets and of the SVs, as in the
    # DeepNtuplizer configs, so that the UParT tag infos see the same candidates as the training inputs
    process = customizeForScoutingPuppiCandidateWeightEmbedding(process, pName)
    process = customizeForScoutingPuppiCandidateWeightEmbedding(process, pName, candSrcTarget="packedPFCandidatesCHS")
    process.scoutingNanoSequence.associate(cms.Task(process.packedPFCandidatesPuppiWeighted,
                                                    process.packedPFCandidatesCHSPuppiWeighted))
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPITask)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPIMCTask)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPITask)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPIMCTask)

    from PhysicsTools.NanoAOD.common_cff import Var, ExtVar, P4Vars
    PFJetVariables = cms.PSet(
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

    from PhysicsTools.NanoAOD.simplePATJetFlatTableProducer_cfi import simplePATJetFlatTableProducer
    process.scoutingPFJetRecluster2Table = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("patScoutingPFJetRecluster"),
        name = cms.string("ScoutingPFJetRecluster2"),
        doc = cms.string(""),
        cut = cms.string(""),
        variables = cms.PSet(
            PFJetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
            scoutUParT_probb = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probb'):-1", float, doc="scouting uParT tagger b raw score", precision=10),
            scoutUParT_probbb = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probbb'):-1", float, doc="scouting uParT tagger bb raw score", precision=10),
            scoutUParT_probleptonicB = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probleptonicB'):-1", float, doc="scouting uParT tagger leptonicB raw score", precision=10),
            scoutUParT_probc = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probc'):-1", float, doc="scouting uParT tagger c raw score", precision=10),
            scoutUParT_probuds = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probuds'):-1", float, doc="scouting uParT tagger uds raw score", precision=10),
            scoutUParT_probg = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4Tags:probg'):-1", float, doc="scouting uParT tagger g raw score", precision=10),
            scoutUParT_probb_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probb'):-1", float, doc="scouting uParT tagger b raw score TT4Q", precision=10),
            scoutUParT_probbb_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probbb'):-1", float, doc="scouting uParT tagger bb raw score TT4Q", precision=10),
            scoutUParT_probleptonicB_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probleptonicB'):-1", float, doc="scouting uParT tagger leptonicB raw score TT4Q", precision=10),
            scoutUParT_probc_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probc'):-1", float, doc="scouting uParT tagger c raw score TT4Q", precision=10),
            scoutUParT_probuds_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probuds'):-1", float, doc="scouting uParT tagger uds raw score TT4Q", precision=10),
            scoutUParT_probg_TT4Q = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsTT4Q:probg'):-1", float, doc="scouting uParT tagger g raw score TT4Q", precision=10),
           
        ),
    )

    # CHS jets: kinematics + JEC only (no tagger discriminators)
    process.scoutingPFJetReclusterCHS2Table = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("patScoutingPFJetReclusterCHS"),
        name = cms.string("ScoutingPFJetReclusterCHS"),
        doc = cms.string("AK4 scouting jets reclustered with charged-hadron subtraction (CHS)"),
        cut = cms.string(""),
        variables = cms.PSet(
            PFJetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
            scoutUParT_probb = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probb'):-1", float, doc="scouting uParT tagger b raw score", precision=10),
            scoutUParT_probc = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probc'):-1", float, doc="scouting uParT tagger c raw score", precision=10),
            scoutUParT_probuds = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probuds'):-1", float, doc="scouting uParT tagger uds raw score", precision=10),
            scoutUParT_probg = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probg'):-1", float, doc="scouting uParT tagger g raw score", precision=10),
            scoutUParT_probtaup = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probtaup'):-1", float, doc="scouting uParT tagger taup raw score", precision=10),
            scoutUParT_probtaum = Var("?(pt>=15)&&(abs(eta)<=2.5)?bDiscriminator('scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagsCHS:probtaum'):-1", float, doc="scouting uParT tagger taum raw score", precision=10),
          
        ),
    )

    from PhysicsTools.NanoAOD.jetMC_cff import jetMCTable
    process.scoutingPFJetRecluster2MCTable = jetMCTable.clone(
        src = process.scoutingPFJetRecluster2Table.src,
        name = process.scoutingPFJetRecluster2Table.name,
        cut = process.scoutingPFJetRecluster2Table.cut,
    )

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

    process.scoutingPFJetReclusterCHS2MCTable = jetMCTable.clone(
        src = process.scoutingPFJetReclusterCHS2Table.src,
        name = process.scoutingPFJetReclusterCHS2Table.name,
        cut = process.scoutingPFJetReclusterCHS2Table.cut,
    )

    # Matched gen particle index (only): independent extension table
    # (CandMCMatchTableProducer builds its own nanoaod::FlatTable, merged by
    # objName -- it can't be wired via ExtVar into the *MCTable above).
    process.scoutingPFJetRecluster2GenPartIdxTable = cms.EDProducer("CandMCMatchTableProducer",
        src = process.scoutingPFJetRecluster2Table.src,
        mcMap = cms.InputTag("scoutingPFJetReclusterGenParticleMatch"),
        objName = process.scoutingPFJetRecluster2Table.name,
        objType = cms.string("Other"),
        branchName = cms.string("genPart"),
        docString = cms.string("MC matching of AK4 jet axis to nearest parton (via patJetPartonMatch) into GenPart"),
    )

    process.scoutingPFJetReclusterCHS2GenPartIdxTable = cms.EDProducer("CandMCMatchTableProducer",
        src = process.scoutingPFJetReclusterCHS2Table.src,
        mcMap = cms.InputTag("scoutingPFJetReclusterCHSGenParticleMatch"),
        objName = process.scoutingPFJetReclusterCHS2Table.name,
        objType = cms.string("Other"),
        branchName = cms.string("genPart"),
        docString = cms.string("MC matching of AK4 jet axis to nearest parton (via patJetPartonMatch) into GenPart"),
    )

    # --- PUPPI AK4: kinematics + JEC only (no tagger discriminators, same
    # scope as CHS above) ---
    process.scoutingPFJetReclusterPUPPITable = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("patScoutingPFJetReclusterPUPPI"),
        name = cms.string("ScoutingPFJetReclusterPUPPI"),
        doc = cms.string("AK4 scouting jets reclustered with PUPPI weighting (production tune: eta-segmented "
                          "MedEtaSF + PtMaxChargedUnassociated=4 + the sv_or_margin PU-tier rescue; JEC AK4PFHLT "
                          "with the L1 rho scaled by %.2f)" % SCOUTING_PUPPI_L1_RHO_SCALE),
        cut = cms.string(""),
        variables = cms.PSet(
            PFJetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
        ),
    )
    process.scoutingPFJetReclusterPUPPIMCTable = jetMCTable.clone(
        src = process.scoutingPFJetReclusterPUPPITable.src,
        name = process.scoutingPFJetReclusterPUPPITable.name,
        cut = process.scoutingPFJetReclusterPUPPITable.cut,
    )
    process.scoutingPFJetReclusterPUPPIGenPartIdxTable = cms.EDProducer("CandMCMatchTableProducer",
        src = process.scoutingPFJetReclusterPUPPITable.src,
        mcMap = cms.InputTag("scoutingPFJetReclusterPUPPIGenParticleMatch"),
        objName = process.scoutingPFJetReclusterPUPPITable.name,
        objType = cms.string("Other"),
        branchName = cms.string("genPart"),
        docString = cms.string("MC matching of AK4 jet axis to nearest parton (via patJetPartonMatch) into GenPart"),
    )

    # --- PUPPI AK8: same tune, rParam=0.8/jetPtMin=170 -- see
    # customizeForScoutingAK8PuppiJets. AK8JetVariables/genJetAK8Table
    # mirror ScoutingPuppiCalibration's own _addAK8Jets, since AK8 gen
    # truth was never wired into production NanoAOD before this. ---
    AK8JetVariables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=10),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=10),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=10),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=10),
        nConstituents = Var("numberOfDaughters()", int, doc="number of particles in the jet"),
    )
    from PhysicsTools.NanoAOD.jetMC_cff import fatJetMCTable, genJetAK8Table
    isMC = hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")
    if isMC and not hasattr(process, "genJetAK8Table"):
        process.genJetAK8Table = genJetAK8Table.clone()
        process.genJetAK8TableTask = cms.Task(process.genJetAK8Table)
        process.scoutingNanoSequence.associate(process.genJetAK8TableTask)

    process.scoutingFatPFJetReclusterPUPPITable = simplePATJetFlatTableProducer.clone(
        src = cms.InputTag("patScoutingFatPFJetReclusterPUPPI"),
        name = cms.string("ScoutingFatPFJetReclusterPUPPI"),
        doc = cms.string("AK8 scouting jets reclustered with PUPPI weighting, same production tune as "
                          "ScoutingPFJetReclusterPUPPI, for boosted-decay validation"),
        cut = cms.string(""),
        variables = cms.PSet(
            AK8JetVariables,
            rawFactor = Var("1.-jecFactor('Uncorrected')", float, doc="1 - Factor to get back to raw pT", precision=10),
            charge = Var("jetCharge()", float, doc="charge", precision=10),
        ),
    )
    process.scoutingFatPFJetReclusterPUPPIMCTable = fatJetMCTable.clone(
        src = process.scoutingFatPFJetReclusterPUPPITable.src,
        name = process.scoutingFatPFJetReclusterPUPPITable.name,
        cut = process.scoutingFatPFJetReclusterPUPPITable.cut,
    )

    process.scoutingPFJetRecluster2TableTask = cms.Task( process.scoutingSecondaryVertexTask, process.scoutingCandidateSecondaryVertexTask, process.scoutingV0Task, process.scoutingLostTracksTask, process.scoutingPFJetRecluster2Task, process.scoutingPFJetRecluster2Table)
    process.scoutingNanoSequence.associate(process.scoutingPFJetRecluster2TableTask)

    process.scoutingPFJetReclusterCHS2TableTask = cms.Task( process.scoutingPFJetReclusterCHS2Task, process.scoutingPFJetReclusterCHS2Table)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterCHS2TableTask)

    process.scoutingPFJetReclusterPUPPITableTask = cms.Task(process.scoutingPFJetReclusterPUPPITable)
    process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPITableTask)

    process.scoutingFatPFJetReclusterPUPPITableTask = cms.Task(process.scoutingFatPFJetReclusterPUPPITable)
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPITableTask)

    runOnMC = hasattr(process,"NANOEDMAODSIMoutput") or hasattr(process,"NANOAODSIMoutput")
    if runOnMC:
        process.scoutingPFJetRecluster2MCTableTask = cms.Task(process.scoutingPFJetRecluster2MCTask, process.scoutingPFJetRecluster2FlavourCategory, process.scoutingPFJetRecluster2MCTable, process.scoutingPFJetRecluster2GenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetRecluster2MCTableTask)

        process.scoutingPFJetReclusterCHS2MCTableTask = cms.Task(process.scoutingPFJetReclusterCHS2MCTask, process.scoutingPFJetReclusterCHS2MCTable, process.scoutingPFJetReclusterCHS2GenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterCHS2MCTableTask)

        process.scoutingPFJetReclusterPUPPIMCTableTask = cms.Task(process.scoutingPFJetReclusterPUPPIMCTask, process.scoutingPFJetReclusterPUPPIMCTable, process.scoutingPFJetReclusterPUPPIGenPartIdxTable)
        process.scoutingNanoSequence.associate(process.scoutingPFJetReclusterPUPPIMCTableTask)

        process.scoutingFatPFJetReclusterPUPPIMCTableTask = cms.Task(process.scoutingFatPFJetReclusterPUPPIMCTask, process.scoutingFatPFJetReclusterPUPPIMCTable)
        process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterPUPPIMCTableTask)

    if SCOUTING_SORT_PRIMARY_VERTICES:
        process = customizeForScoutingSortedPrimaryVertices(process, pName)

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


import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var, ExtVar, P4Vars

# Optional additions to the Run-3 scouting NanoAOD (PhysicsTools/NanoAOD/python/custom_run3scouting_cff.py)
# used by the scouting VVV analysis, applied on top of customiseScoutingNano via
#   customiseScoutingNanoExtensions(process): AK8 CHS jets, MC truth (gen tables, lepton and AK8 gen
#                                             matching, AK8 flavour and top/W/GloParT categories)
#   customiseScoutingNanoSlim(process):       drops official tables that the analysis does not use
# Only modules with labels unique to this file are defined at module level, so that the file can be
# loaded with process.load; generic NanoAOD modules are attached in the customise functions.

from RecoJets.JetProducers.ak4PFJets_cfi import ak4PFJets as _ak4PFJets
from RecoJets.JetProducers.ECF_cff import ecfNbeta1 as _ecfNbeta1
from RecoJets.JetProducers.nJettinessAdder_cfi import Njettiness as _Njettiness
from PhysicsTools.PatAlgos.mcMatchLayer0.jetFlavourId_cff import patJetFlavourAssociation as _patJetFlavourAssociation
from PhysicsTools.PatAlgos.mcMatchLayer0.jetMatch_cfi import patJetPartonMatch as _patJetPartonMatch
from PhysicsTools.PatAlgos.producersLayer1.jetProducer_cfi import _patJets

#####################################
# Lepton gen matching (only for MC) #
#####################################
# Run3ScoutingMuon/Electron are not reco::Candidates, so dedicated matchers are used; the index points
# into finalGenParticles, i.e. it is a GenPart row index.

scoutingMuonGenPartMatch = cms.EDProducer("ScoutingMuonGenParticleMatcher",
    src = cms.InputTag("hltScoutingMuonPacker"),
    matched = cms.InputTag("finalGenParticles"),
    mcPdgId = cms.vint32(13),
    mcStatus = cms.vint32(1),
    maxDeltaR = cms.double(0.3),
)
scoutingMuonVtxGenPartMatch = scoutingMuonGenPartMatch.clone(src = "hltScoutingMuonPackerVtx")
scoutingMuonNoVtxGenPartMatch = scoutingMuonGenPartMatch.clone(src = "hltScoutingMuonPackerNoVtx")

scoutingElectronGenPartMatch = cms.EDProducer("ScoutingElectronGenParticleMatcher",
    src = cms.InputTag("hltScoutingEgammaPacker"),
    matched = cms.InputTag("finalGenParticles"),
    mcPdgId = cms.vint32(11, 22),
    mcStatus = cms.vint32(1),
    maxDeltaR = cms.double(0.3),
)

# table -> matcher; a matcher only runs if its table is scheduled
_leptonGenPartMatches = (
    ("scoutingMuonTable", "scoutingMuonGenPartMatch"),
    ("scoutingMuonVtxTable", "scoutingMuonVtxGenPartMatch"),
    ("scoutingMuonNoVtxTable", "scoutingMuonNoVtxGenPartMatch"),
    ("scoutingElectronTable", "scoutingElectronGenPartMatch"),
)

#############################################
# AK8 PFJet Reclustered: MC truth additions #
#############################################

# The GenJetAK8 table only keeps gen jets with pt > 100, so genJetAK8Idx is computed against the same
# order-preserving selection the table is filled from.
genJetsAK8ForMatch = cms.EDFilter("GenJetSelector",
    src = cms.InputTag("slimmedGenJetsAK8"),
    cut = cms.string("pt > 100."),
    filter = cms.bool(False),
)

def _ak8FlavourModules(jets):
    """Hadron/parton flavour of a bare reco::PFJet collection: JetFlavourClustering is run on it, the
    result is embedded into output-only PAT jets and read back with a deltaR value map (PATJetProducer
    re-sorts its output by pt)."""
    association = _patJetFlavourAssociation.clone(
        jets = jets,
        rParam = 0.8,
        bHadrons = cms.InputTag("patJetPartonsNano", "bHadrons"),
        cHadrons = cms.InputTag("patJetPartonsNano", "cHadrons"),
        partons = cms.InputTag("patJetPartonsNano", "physicsPartons"),
        leptons = cms.InputTag("patJetPartonsNano", "leptons"),
    )
    patJets = _patJets.clone(
        jetSource = jets,
        addJetCorrFactors = False,
        jetCorrFactorsSource = [],
        addBTagInfo = False,
        addDiscriminators = False,
        discriminatorSources = [],
        addTagInfos = False,
        addAssociatedTracks = False,
        addJetCharge = False,
        addJetID = False,
        addGenPartonMatch = False,
        addGenJetMatch = False,
        addPartonJetMatch = False,
        getJetMCFlavour = True,
        useLegacyJetMCFlavour = False,
        addJetFlavourInfo = True,
        JetFlavourInfoSource = cms.InputTag(jets + "MatchFlavourAssociation"),
        addEfficiencies = False,
        addResolutions = False,
    )
    flavour = cms.EDProducer("RecoJetToPatJetDeltaRValueMapProducer",
        src = cms.InputTag(jets),
        matched = cms.InputTag(jets + "FlavourOnlyPATJets"),
        distMax = cms.double(0.01),
        values = cms.vstring(
            "hadronFlavour()",
            "partonFlavour()",
            "jetFlavourInfo().getbHadrons().size()",
            "jetFlavourInfo().getcHadrons().size()",
        ),
        valueLabels = cms.vstring("hadronFlavour", "partonFlavour", "nBHadrons", "nCHadrons"),
    )
    return association, patJets, flavour

def _ak8GenPartIdxModules(jets, objName):
    """Index of the gen particle (GenPart row) nearest to the jet axis."""
    match = _patJetPartonMatch.clone(
        src = jets,
        matched = "finalGenParticles",
        mcPdgId = [],
        mcStatus = [],
        maxDPtRel = 1e9,
    )
    table = cms.EDProducer("CandMCMatchTableProducer",
        src = cms.InputTag(jets),
        mcMap = cms.InputTag(jets + "GenParticleMatch"),
        objName = cms.string(objName),
        objType = cms.string("Other"),
        branchName = cms.string("genPart"),
        docString = cms.string("MC matching of AK8 jet axis to nearest parton (via patJetPartonMatch) into GenPart"),
    )
    return match, table

# top/W/Z merging category, following slide 5 of https://cds.cern.ch/record/2941747/files/DP2025_052.pdf
# (1=Top-merged, 2=W-merged, 3=Non-merged, 4=Others, 5=Z-merged); see setScoutingFatJetTopWCategoryAsBackground
scoutingFatPFJetReclusterTopWCategory = cms.EDProducer("ScoutingAK8TopWCategoryProducer",
    jets = cms.InputTag("scoutingFatPFJetRecluster"),
    genParticles = cms.InputTag("prunedGenParticles"),
    applyTopWMerging = cms.bool(True),
)

# gen truth category index-aligned to the GlobalParT output classes (15=Non-merged);
# see setScoutingFatJetGloParTCategoryAsBackground
scoutingFatPFJetReclusterGloParTCategory = cms.EDProducer("ScoutingAK8GloParTCategoryProducer",
    jets = cms.InputTag("scoutingFatPFJetRecluster"),
    genParticles = cms.InputTag("prunedGenParticles"),
    applyGloParTMatching = cms.bool(True),
)

(scoutingFatPFJetReclusterMatchFlavourAssociation,
 scoutingFatPFJetReclusterFlavourOnlyPATJets,
 scoutingFatPFJetReclusterMatchFlavour) = _ak8FlavourModules("scoutingFatPFJetRecluster")
(scoutingFatPFJetReclusterGenParticleMatch,
 scoutingFatPFJetReclusterGenPartIdxTable) = _ak8GenPartIdxModules("scoutingFatPFJetRecluster", "ScoutingFatPFJetRecluster")

_topWCategoryDoc = ("gen-level top/W/Z merging category (1=Top-merged, 2=W-merged, 3=Non-merged, 4=Others, 5=Z-merged); "
                    "1-4 follow DP2025_052 slide 5, 5 is an added extension")

def _ak8MCExtensionVariables(prefix):
    return dict(
        hadronFlavour = ExtVar(cms.InputTag(prefix + "MatchFlavour", "hadronFlavour"), float, doc="flavour from hadron ghost clustering"),
        partonFlavour = ExtVar(cms.InputTag(prefix + "MatchFlavour", "partonFlavour"), float, doc="flavour from parton matching"),
        nBHadrons = ExtVar(cms.InputTag(prefix + "MatchFlavour", "nBHadrons"), float, doc="number of b-hadrons"),
        nCHadrons = ExtVar(cms.InputTag(prefix + "MatchFlavour", "nCHadrons"), float, doc="number of c-hadrons"),
        topWCategory = ExtVar(cms.InputTag(prefix + "TopWCategory"), int, doc=_topWCategoryDoc),
    )

scoutingFatPFJetReclusterExtensionMCTask = cms.Task(
    genJetsAK8ForMatch,
    scoutingFatPFJetReclusterMatchFlavourAssociation, scoutingFatPFJetReclusterFlavourOnlyPATJets, scoutingFatPFJetReclusterMatchFlavour,
    scoutingFatPFJetReclusterTopWCategory,
    scoutingFatPFJetReclusterGloParTCategory,
    scoutingFatPFJetReclusterGenParticleMatch, scoutingFatPFJetReclusterGenPartIdxTable,
)

#############################
# AK8 PFJet Reclustered CHS #
#############################
# Clustered from the same CHS candidates as the AK4 CHS jets of scoutingToMiniAODDerivedCollections_cff
# (packedPFCandidatesCHS: charged candidates associated to a pileup vertex by the track-matched dz
# association on the re-sorted vertices are dropped), so this requires customiseScoutingNanoDerived.
# The GlobalParT tagger is not evaluated: it is trained on non-CHS constituents.

_ak8CHSCandidates = cms.InputTag("packedPFCandidatesCHS", "recoCands")

scoutingFatPFJetReclusterCHS = _ak4PFJets.clone(
    src = _ak8CHSCandidates,
    rParam = 0.8,
    jetPtMin = 170.0,
)

scoutingFatPFJetReclusterCHSSoftDrop = _ak4PFJets.clone(
    src = _ak8CHSCandidates,
    rParam = 0.8,
    jetPtMin = 170.0,
    useSoftDrop = cms.bool(True),
    zcut = cms.double(0.1),
    beta = cms.double(0.0),
    R0 = cms.double(0.8),
    useExplicitGhosts = cms.bool(True),
    writeCompound = cms.bool(True),
    jetCollInstanceName = cms.string("SubJets"),
)

scoutingFatPFJetReclusterCHSSoftDropMass = cms.EDProducer("RecoJetDeltaRValueMapProducer",
    src = cms.InputTag("scoutingFatPFJetReclusterCHS"),
    matched = cms.InputTag("scoutingFatPFJetReclusterCHSSoftDrop"),
    distMax = cms.double(0.8),
    value = cms.string("mass"),
)

scoutingFatPFJetReclusterCHSEcfNbeta1 = _ecfNbeta1.clone(src = "scoutingFatPFJetReclusterCHS", srcWeights = "")
scoutingFatPFJetReclusterCHSNjettiness = _Njettiness.clone(src = "scoutingFatPFJetReclusterCHS", srcWeights = "")

scoutingFatPFJetReclusterCHSTable = cms.EDProducer("SimplePFJetFlatTableProducer",
    src = cms.InputTag("scoutingFatPFJetReclusterCHS"),
    name = cms.string("ScoutingFatPFJetReclusterCHS"),
    cut = cms.string(""),
    doc = cms.string("ak8 jet from re-clustering scouting PF Candidates with charged-hadron subtraction (CHS)"),
    singleton = cms.bool(False),
    extension = cms.bool(False),
    variables = cms.PSet(
        P4Vars,
        area = Var("jetArea()", float, doc="jet catchment area, for JECs", precision=10),
        # energy fractions
        chHEF = Var("chargedHadronEnergyFraction()", float, doc="charged Hadron Energy Fraction", precision=6),
        neHEF = Var("neutralHadronEnergyFraction()", float, doc="neutral Hadron Energy Fraction", precision=6),
        chEmEF = Var("chargedEmEnergyFraction()", float, doc="charged Electromagnetic Energy Fraction", precision=6),
        neEmEF = Var("neutralEmEnergyFraction()", float, doc="neutral Electromagnetic Energy Fraction", precision=6),
        muEF = Var("muonEnergyFraction()", float, doc="muon Energy Fraction", precision=6),
        hfHEF = Var("HFHadronEnergyFraction()", float, doc="hadronic Energy Fraction in HF", precision=6),
        hfEmEF = Var("HFEMEnergyFraction()", float, doc="electromagnetic Energy Fraction in HF", precision=6),
        # multiplicities
        nCh = Var("chargedHadronMultiplicity()", int, doc="number of charged hadrons in the jet"),
        nNh = Var("neutralHadronMultiplicity()", int, doc="number of neutral hadrons in the jet"),
        nMuons = Var("muonMultiplicity()", int, doc="number of muons in the jet"),
        nElectrons = Var("electronMultiplicity()", int, doc="number of electrons in the jet"),
        nPhotons = Var("photonMultiplicity()", int, doc="number of photons in the jet"),
        nConstituents = Var("numberOfDaughters()", "uint8", doc="number of particles in the jet"),
    ),
    externalVariables = cms.PSet(
        msoftdrop = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSSoftDropMass"), float, doc="Softdrop mass", precision=10),
        n2b1 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSEcfNbeta1:ecfN2"), float, doc="N2 with beta=1", precision=10),
        n3b1 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSEcfNbeta1:ecfN3"), float, doc="N3 with beta=1", precision=10),
        tau1 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSNjettiness:tau1"), float, doc="Nsubjettiness (1 axis)", precision=10),
        tau2 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSNjettiness:tau2"), float, doc="Nsubjettiness (2 axis)", precision=10),
        tau3 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSNjettiness:tau3"), float, doc="Nsubjettiness (3 axis)", precision=10),
        tau4 = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSNjettiness:tau4"), float, doc="Nsubjettiness (4 axis)", precision=10),
    ),
)

scoutingFatPFJetReclusterCHSTask = cms.Task(
    scoutingFatPFJetReclusterCHS,
    scoutingFatPFJetReclusterCHSSoftDrop, scoutingFatPFJetReclusterCHSSoftDropMass,
    scoutingFatPFJetReclusterCHSEcfNbeta1, scoutingFatPFJetReclusterCHSNjettiness,
    scoutingFatPFJetReclusterCHSTable,
)

# MC truth for the AK8 CHS jets (no GloParT category, since the tagger is not run on them)

scoutingFatPFJetReclusterCHSMatchGen = cms.EDProducer("RecoJetToGenJetDeltaRValueMapProducer",
    src = cms.InputTag("scoutingFatPFJetReclusterCHS"),
    matched = cms.InputTag("genJetsAK8ForMatch"),
    distMax = cms.double(0.8),
    value = cms.string("index"),
)

(scoutingFatPFJetReclusterCHSMatchFlavourAssociation,
 scoutingFatPFJetReclusterCHSFlavourOnlyPATJets,
 scoutingFatPFJetReclusterCHSMatchFlavour) = _ak8FlavourModules("scoutingFatPFJetReclusterCHS")

scoutingFatPFJetReclusterCHSTopWCategory = scoutingFatPFJetReclusterTopWCategory.clone(jets = "scoutingFatPFJetReclusterCHS")

(scoutingFatPFJetReclusterCHSGenParticleMatch,
 scoutingFatPFJetReclusterCHSGenPartIdxTable) = _ak8GenPartIdxModules("scoutingFatPFJetReclusterCHS", "ScoutingFatPFJetReclusterCHS")

scoutingFatPFJetReclusterCHSMatchGenExtensionTable = cms.EDProducer("SimplePFJetFlatTableProducer",
    src = cms.InputTag("scoutingFatPFJetReclusterCHS"),
    name = cms.string("ScoutingFatPFJetReclusterCHS"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    extension = cms.bool(True),
    variables = cms.PSet(),
    externalVariables = cms.PSet(
        genJetAK8Idx = ExtVar(cms.InputTag("scoutingFatPFJetReclusterCHSMatchGen"), int, doc="gen jet idx"),
        **_ak8MCExtensionVariables("scoutingFatPFJetReclusterCHS")
    ),
)

scoutingFatPFJetReclusterCHSMatchGenExtensionTask = cms.Task(
    scoutingFatPFJetReclusterCHSMatchGen,
    scoutingFatPFJetReclusterCHSMatchFlavourAssociation, scoutingFatPFJetReclusterCHSFlavourOnlyPATJets, scoutingFatPFJetReclusterCHSMatchFlavour,
    scoutingFatPFJetReclusterCHSTopWCategory,
    scoutingFatPFJetReclusterCHSGenParticleMatch, scoutingFatPFJetReclusterCHSGenPartIdxTable,
    scoutingFatPFJetReclusterCHSMatchGenExtensionTable,
)

scoutingNanoExtensionsMCTask = cms.Task(
    scoutingMuonGenPartMatch, scoutingMuonVtxGenPartMatch, scoutingMuonNoVtxGenPartMatch,
    scoutingElectronGenPartMatch,
    scoutingFatPFJetReclusterExtensionMCTask,
    scoutingFatPFJetReclusterCHSMatchGenExtensionTask,
)

#####################
### Customisation ###
#####################

def _runOnMC(process):
    return hasattr(process, "NANOEDMAODSIMoutput") or hasattr(process, "NANOAODSIMoutput")

def customiseScoutingNanoExtensions(process):
    """AK8 CHS jets and, for MC, gen tables, lepton gen matching and AK8 jet MC truth.
    To be applied after PhysicsTools.NanoAOD.custom_run3scouting_cff.customiseScoutingNano."""
    process.load("PhysicsTools.PatFromScouting.scoutingNanoExtensions_cff")
    for label in ("scoutingFatPFJetReclusterCHS", "scoutingFatPFJetReclusterCHSSoftDrop"):
        getattr(process, label).src = cms.InputTag("packedPFCandidatesCHS", "recoCands", process.name_())
    process.scoutingNanoSequence.associate(process.scoutingFatPFJetReclusterCHSTask)
    if not _runOnMC(process):
        return process

    # gen particles, gen jets and their flavour, generator weights (modules from the standard NanoAOD,
    # added only if the process does not have them already)
    from PhysicsTools.NanoAOD.genparticles_cff import finalGenParticles, genIso, genParticleTable
    from PhysicsTools.NanoAOD.genWeightsTable_cfi import genWeightsTable
    from PhysicsTools.NanoAOD.jetMC_cff import (genJetTable, patJetPartonsNano, genJetFlavourAssociation, genJetFlavourTable,
                                                genJetAK8Table, genJetAK8FlavourAssociation, genJetAK8FlavourTable)
    genModules = dict(
        finalGenParticles = finalGenParticles,
        genIso = genIso,
        genParticleTable = genParticleTable,
        genWeightsTable = genWeightsTable,
        genJetTable = genJetTable,
        patJetPartonsNano = patJetPartonsNano,
        genJetFlavourAssociation = genJetFlavourAssociation,
        genJetFlavourTable = genJetFlavourTable,
        # GenJetAK8 filled from the same pt>100 selection that genJetAK8Idx refers to. The flavour
        # association keeps running on all slimmedGenJetsAK8 (as in the standard NanoAOD): the flavour
        # table matches its jets to the association by deltaR, not by index, so this is consistent.
        genJetAK8Table = genJetAK8Table.clone(src = "genJetsAK8ForMatch", cut = ""),
        genJetAK8FlavourAssociation = genJetAK8FlavourAssociation,
        genJetAK8FlavourTable = genJetAK8FlavourTable.clone(src = "genJetsAK8ForMatch", cut = ""),
    )
    for label, module in genModules.items():
        if not hasattr(process, label):
            setattr(process, label, module)
    process.scoutingNanoExtensionsGenTask = cms.Task(*[getattr(process, label) for label in genModules])

    # lepton gen particle index
    for tableLabel, matchLabel in _leptonGenPartMatches:
        if hasattr(process, tableLabel):
            table = getattr(process, tableLabel)
            if not hasattr(table, "externalVariables"):
                table.externalVariables = cms.PSet()
            table.externalVariables.genPartIdx = ExtVar(cms.InputTag(matchLabel), int, doc="index of the matched gen particle")

    # AK8 jets: match to the pt>100 gen jets stored in GenJetAK8, add flavour, categories and GenPart index
    process.scoutingFatPFJetReclusterMatchGen.matched = "genJetsAK8ForMatch"
    extension = process.scoutingFatPFJetReclusterMatchGenExtensionTable.externalVariables
    for name, var in _ak8MCExtensionVariables("scoutingFatPFJetRecluster").items():
        setattr(extension, name, var)
    extension.gloParTCategory = ExtVar(cms.InputTag("scoutingFatPFJetReclusterGloParTCategory"), int,
        doc="gen truth category matching the GlobalParT tagger's own classes (index-aligned to its flav_names: "
            "0=QCD, 1=Xbb, 2=Xcc, 3=Xss, 4=Xqq, 5=Xbs, 6=Xgg, 9=Xtauhtaue, 10=Xtauhtaum, 11=Xtauhtauh, 12=Xbc, "
            "13=Xcs, 14=Xud, 15=Non-merged; 7=Xee/8=Xmm reserved, not produced)")

    process.scoutingNanoSequence.associate(process.scoutingNanoExtensionsGenTask)
    process.scoutingNanoSequence.associate(process.scoutingNanoExtensionsMCTask)
    return process

def customiseScoutingNanoSlim(process):
    """Drop official scouting NanoAOD content not used by the scouting VVV analysis: photons, online
    PF jets, the AK4 reclustered jets with ParticleNet, the AK8 ParticleNet scores and mass regression,
    NoVtx muons, L1 objects and the muon track covariances."""
    removals = (
        ("scoutingNanoTaskCommon", ("scoutingPhotonTable", "scoutingPFJetTable", "scoutingPFJetReclusterTask")),
        ("scoutingNanoTaskMC", ("scoutingPFJetReclusterMatchGenExtensionTask",)),
        ("scoutingMuonTableTask", ("scoutingMuonNoVtxTable",)),
        ("scoutingMuonDisplacedVertexTableTask", ("scoutingMuonNoVtxDisplacedVertexTable",)),
        ("scoutingTriggerTask", ("l1MuScoutingTable", "l1EGScoutingTable", "l1TauScoutingTable", "l1JetScoutingTable", "l1EtSumScoutingTable")),
        ("scoutingFatPFJetReclusterTask", ("scoutingFatPFJetReclusterParticleNetJetTagInfos",
                                           "scoutingFatPFJetReclusterParticleNetJetTags",
                                           "scoutingFatPFJetReclusterParticleNetMassRegressionJetTags")),
    )
    for taskLabel, labels in removals:
        task = getattr(process, taskLabel)
        for label in labels:
            task.remove(getattr(process, label))

    fatJetVars = process.scoutingFatPFJetReclusterTable.externalVariables
    for name in ("particleNet_prob_QCD", "particleNet_prob_Hbb", "particleNet_prob_Hcc", "particleNet_prob_Hqq", "particleNet_mass"):
        delattr(fatJetVars, name)

    covariances = ("trk_qoverp_lambda_cov", "trk_qoverp_phi_cov", "trk_qoverp_dxy_cov", "trk_qoverp_dsz_cov", "trk_lambda_phi_cov",
                   "trk_lambda_dxy_cov", "trk_lambda_dsz_cov", "trk_phi_dxy_cov", "trk_phi_dsz_cov", "trk_dxy_dsz_cov")
    for tableLabel in ("scoutingMuonTable", "scoutingMuonVtxTable", "scoutingMuonNoVtxTable"):
        if hasattr(process, tableLabel):
            variables = getattr(process, tableLabel).variables
            for name in covariances:
                if hasattr(variables, name):
                    delattr(variables, name)
    return process

# For samples without a top/W/Z truth chain (e.g. multijet QCD): every jet's topWCategory becomes "Others".
# Hadronically decaying W/Z bosons not from a top (e.g. in W+jets or VV) are categorised as W-merged/Z-merged
# by default, so this is only meant for samples without such bosons.
def setScoutingFatJetTopWCategoryAsBackground(process):
    for label in ("scoutingFatPFJetReclusterTopWCategory", "scoutingFatPFJetReclusterCHSTopWCategory"):
        getattr(process, label).applyTopWMerging = False
    return process

# For samples without a resonance decay chain (e.g. multijet QCD): every jet's gloParTCategory becomes "QCD".
def setScoutingFatJetGloParTCategoryAsBackground(process):
    process.scoutingFatPFJetReclusterGloParTCategory.applyGloParTMatching = False
    return process

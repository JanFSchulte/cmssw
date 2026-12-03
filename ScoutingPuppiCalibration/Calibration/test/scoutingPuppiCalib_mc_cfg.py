# Standalone driver cfg for the scouting-PUPPI calibration study.
#
# Structurally the same as ScoutingNanoProduction/scoutingnano_mc_standalone2.py
# (same process/era/GlobalTag/output module), but parameterized via VarParsing
# and calling customiseScoutingPuppiCalibrationNano instead of just
# customiseScoutingNanoDerived, with a trimmed outputCommands list so files
# stay small when run over several QCD HT bins.
#
# Usage:
#   cmsRun scoutingPuppiCalib_mc_cfg.py maxEvents=300 \
#       inputFiles=root://xrootd-cms.infn.it//store/mc/.../someFile.root \
#       outputFile=calib_smoke.root
#
# NOTE: VarParsing('analysis')'s outputFile is a "tagString" that
# auto-appends "_numEvent<N>" whenever maxEvents>0 (standard CMSSW batch-job
# collision avoidance, not a bug here) -- e.g. outputFile=calib_smoke.root
# with maxEvents=300 actually writes calib_smoke_numEvent300.root.

import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing

from Configuration.Eras.Era_Run3_2024_cff import Run3_2024

options = VarParsing.VarParsing('analysis')
options.maxEvents = 100
options.outputFile = 'scouting_puppi_calib.root'
# Which variant gets puppiDiagnostics=True (raw alpha dumped for the offline
# MedEtaSF/RMSEtaSF/MinNeutralPt/MinNeutralPtSlope recompute scan, see
# _addPuppiAlphaDiagnostics in scoutingPuppiCalibration_cff.py) -- defaults
# to "optimized" (all v1-v12 production) so existing invocations are
# unaffected; override e.g. referenceVariant=chargedV15TrackMatchedCalibrated
# to rescan the neutral-region parameters against the corrected charged-
# particle treatment, which the v5/v6 "optimized" scan was never done
# against (that scan predates the v15 charged-handling patches entirely).
options.register('referenceVariant', 'ptMax4', VarParsing.VarParsing.multiplicity.singleton,
                  VarParsing.VarParsing.varType.string, 'referenceVariant for puppiDiagnostics')
# Direct scouting-vs-offline PUPPI comparison (user request, 2026-08-14):
# rerun a stock/PF-default PuppiProducer on the input MiniAOD's OWN PF
# candidates + vertices (offline CHS/AK8 jet tables too), alongside the
# scouting collections -- see customiseScoutingPuppiCalibrationNano's
# offlineProcessName parameter / _addOfflinePuppiComparison in
# scoutingPuppiCalibration_cff.py. Empty string (default) leaves it off, so
# existing invocations without this flag are unaffected; "PAT" is the
# standard official Run2/Run3 MiniAOD process label.
options.register('offlineProcessName', '', VarParsing.VarParsing.multiplicity.singleton,
                  VarParsing.VarParsing.varType.string, 'process name of the input MiniAOD, '
                  'for the offline PUPPI comparison tables -- empty disables them')
# Signal-vertex re-ranking prototype (2026-10-28): run only ptMax4 and its
# re-sorted-vertex counterpart
# (SORTED_PV_PROTOTYPE_VARIANTS in variants.py), plus the vertex-truth
# tables (ScoutingPV*, GenVtx). Off by default; production is unaffected.
options.register('prototypeSortedPV', False, VarParsing.VarParsing.multiplicity.singleton,
                  VarParsing.VarParsing.varType.bool, 'run the re-sorted primary vertex prototype variants only')
# v20: the re-sorted primary vertex variants (+ CHS on the re-sorted
# vertices) on top of DEFAULT_VARIANTS.
options.register('addSortedPV', False, VarParsing.VarParsing.multiplicity.singleton,
                  VarParsing.VarParsing.varType.bool, 'add the re-sorted primary vertex variants to DEFAULT_VARIANTS')
# Production's re-sorted primary vertices (SCOUTING_SORT_PRIMARY_VERTICES in
# scoutingToMiniAODDerivedCollections_cff.py, on since 2026-10-30) for the
# production CHS/PUPPI chain here. Off by default: the calibration keeps
# that chain and the baseline variants on the online vertex order and gets
# the re-sorted vertices from the *SortedPV variants (addSortedPV) -- see
# customiseScoutingPuppiCalibrationNano's sortPrimaryVertices.
options.register('sortPrimaryVertices', False, VarParsing.VarParsing.multiplicity.singleton,
                  VarParsing.VarParsing.varType.bool, 'run the production CHS/PUPPI chain on re-sorted vertices (production default since 2026-10-30)')
options.parseArguments()

process = cms.Process('NANO', Run3_2024)

# import of standard configurations
process.load('Configuration.StandardSequences.Services_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('PhysicsTools.NanoAOD.custom_run3scouting_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(options.maxEvents)
)

process.source = cms.Source("PoolSource",
    fileNames = cms.untracked.vstring(options.inputFiles),
    secondaryFileNames = cms.untracked.vstring()
)

process.options = cms.untracked.PSet(
    numberOfThreads = cms.untracked.uint32(2),
    numberOfStreams = cms.untracked.uint32(0),
    wantSummary = cms.untracked.bool(False),
)

# Output definition: kept lean on purpose (see keepTables below) so running
# over several QCD HT bins doesn't produce bloated files.
process.NANOAODSIMoutput = cms.OutputModule("NanoAODOutputModule",
    compressionAlgorithm = cms.untracked.string('LZMA'),
    compressionLevel = cms.untracked.int32(9),
    dataset = cms.untracked.PSet(
        dataTier = cms.untracked.string('NANOAODSIM'),
        filterName = cms.untracked.string('')
    ),
    fileName = cms.untracked.string(options.outputFile),
    outputCommands = process.NANOAODSIMEventContent.outputCommands
)

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, '150X_mcRun3_2024_realistic_v2', '')

process.nanoAOD_step = cms.Path(process.scoutingNanoSequence)
process.endjob_step = cms.EndPath(process.endOfProcess)
process.NANOAODSIMoutput_step = cms.EndPath(process.NANOAODSIMoutput)

process.schedule = cms.Schedule(process.nanoAOD_step, process.endjob_step, process.NANOAODSIMoutput_step)
from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

# customisation: reuse the stock scouting NanoAOD customisation, then layer
# the PUPPI-variant calibration collections + tables on top.
from ScoutingPuppiCalibration.Calibration.scoutingPuppiCalibration_cff import customiseScoutingPuppiCalibrationNano
from ScoutingPuppiCalibration.Calibration.variants import DEFAULT_VARIANTS, SORTED_PV_PROTOTYPE_VARIANTS
variants = DEFAULT_VARIANTS
if options.prototypeSortedPV:
    variants = {"ptMax4": DEFAULT_VARIANTS["ptMax4"]}
    variants.update(SORTED_PV_PROTOTYPE_VARIANTS)
elif options.addSortedPV:
    variants = dict(DEFAULT_VARIANTS, **SORTED_PV_PROTOTYPE_VARIANTS)
process = customiseScoutingPuppiCalibrationNano(process, "NANO", variants=variants,
                                                 referenceVariant=options.referenceVariant,
                                                 offlineProcessName=(options.offlineProcessName or None),
                                                 sortPrimaryVertices=options.sortPrimaryVertices)

# Trim outputCommands to just what the calibration analysis needs: the
# baseline plain/CHS jet tables, every PUPPI variant's jet table, the shared
# candidate table, and pileup/gen-weight bookkeeping. Everything else from
# the stock NANOAODSIMEventContent (muons, electrons, tracks, V0s, SVs, ...)
# is dropped to keep files small across many HT bins.
#
# NOTE: 'keep'/'drop' patterns match on the EDM *module label*
# (nanoaodFlatTable_<moduleLabel>_<instance>_<process>), not the table's
# name= branch-name parameter -- these module labels must match the
# attribute names assigned in scoutingToMiniAODDerivedCollections_cff.py
# and scoutingPuppiCalibration_cff.py exactly.
keepModuleLabels = [
    "scoutingPFJetRecluster2Table", "scoutingPFJetRecluster2MCTable",
    "scoutingPFJetReclusterCHS2Table", "scoutingPFJetReclusterCHS2MCTable",
    "scoutingPuppiCalibCandTable",
    # Secondary-vertex study diagnostic (_addCandidateSVAssociation,
    # scoutingPuppiCalibration_cff.py): the ScoutingPuppiCalibSV table
    # (FlatTable instance "svs") is a SEPARATE product from this same
    # module's svIdx ValueMap, which is instead absorbed as an
    # externalVariable column directly into scoutingPuppiCalibCandTable
    # above (no separate keep needed for that one).
    "scoutingPuppiCalibSVAssoc",
    "puTable",
    "genJetTable",
    "rhoTable",
    # AK8 validation (_addAK8Jets, scoutingPuppiCalibration_cff.py) -- plain
    # AK8 plus one PUPPI-weighted AK8 table per variant, below, and the AK8
    # gen-truth table (a DIFFERENT branch/cut than AK4's GenJet -- needed to
    # resolve genJetAK8Idx, see io.py's genjet_idx_branch parameter).
    "scoutingFatPFJetRecluster2Table", "scoutingFatPFJetRecluster2MCTable",
    "genJetAK8Table",
    # Soft-drop-groomed mass companions (_addSoftDropTable in _addAK8Jets),
    # for boosted-decay (e.g. WWW) softdrop-mass validation.
    "scoutingFatPFJetRecluster2SoftDropTable",
    # MET/hadronic-recoil validation (_addMETTables, scoutingPuppiCalibration_cff.py).
    "pfMetTable", "rawPFMetTable", "genMetTable",
    # Production PUPPI MET (customizeForScoutingPuppiMET in
    # scoutingToMiniAODDerivedCollections_cff.py), on the production chain's vertices.
    "scoutingPuppiMETTable",
    # Muons, for dimuon Z reconstruction / hadronic-recoil validation
    # (_addMuonTable, scoutingPuppiCalibration_cff.py). NOT scoutingMuonTable
    # -- that name collides with a pre-existing, unrelated stock scouting
    # table (raw HLT Run3ScoutingMuon-based) -- see _addMuonTable's docstring.
    "scoutingPuppiCalibMuonTable",
    # Hadronic-tau gen truth (_addGenVisTauTable, scoutingPuppiCalibration_cff.py),
    # needed to identify tau jets in the HHBBTauTau sample -- see that
    # function's docstring for why nothing else in this workflow carries
    # tau-decay truth.
    "genVisTauTable",
    # GEN-level b/c-hadron flavour on GenJet (_addGenJetFlavourTable,
    # scoutingPuppiCalibration_cff.py), needed for a true b-jet EFFICIENCY
    # denominator (all true b-jets, not just reconstructed ones) in the
    # HHBBTauTau sample -- see that function's docstring.
    "genJetCalibFlavourTable",
    # Offline (non-scouting) comparison, only populated when
    # offlineProcessName is set -- harmless no-op keep patterns otherwise.
    # offlineJetTable/offlinePuppiJetTable/offlineFatJetTable: offline CHS(AK4)/
    # PUPPI(AK4, the reference for the corrections)/PUPPI(AK8) tables from
    # customiseScoutingNanoWithOfflineJets.
    # offlineJetTablePuppi(MC)/offlineCandTable/offlineVertexTable: offline AK4
    # PUPPI jets re-clustered with stock PUPPI/candidates/vertices from _addOfflinePuppiComparison.
    "offlineJetTable", "offlinePuppiJetTable", "offlineFatJetTable",
    "offlineJetTablePuppi", "offlineJetTablePuppiMC",
    "offlineCandTable", "offlineVertexTable",
]
for v, params in variants.items():
    # module labels are camelCase, no underscores -- see the comment on
    # vcap in customiseForScoutingPuppiCalibration (scoutingPuppiCalibration_cff.py)
    vcap = v[0].upper() + v[1:]
    keepModuleLabels.append("scoutingPFJetReclusterPUPPI%sTable" % vcap)
    keepModuleLabels.append("scoutingPFJetReclusterPUPPI%sMCTable" % vcap)
    keepModuleLabels.append("scoutingFatPFJetReclusterPUPPI%sTable" % vcap)
    keepModuleLabels.append("scoutingFatPFJetReclusterPUPPI%sMCTable" % vcap)
    keepModuleLabels.append("scoutingFatPFJetReclusterPUPPI%sSoftDropTable" % vcap)
    if params.get("sortedPrimaryVertex"):
        algo = params["sortedPrimaryVertex"]
        suffix = "SortedPV" + algo[0].upper() + algo[1:]
        keepModuleLabels.append("scoutingPuppiCalib%sCandTable" % suffix)
        keepModuleLabels.append("scoutingPV%sTable" % suffix)
        keepModuleLabels.append("scoutingPFJetReclusterCHS%sTable" % suffix)
        keepModuleLabels.append("scoutingPFJetReclusterCHS%sMCTable" % suffix)
        keepModuleLabels.append("genVertexTable")
    elif params.get("trackMatchedVertexAssociation"):
        # its own candidate table, separate from scoutingPuppiCalibCandTable
        # -- see _addTrackMatchedCandidateTable in scoutingPuppiCalibration_cff.py
        keepModuleLabels.append("scoutingPuppiCalibTrackMatchedVtxAssocCandTable")
    elif params.get("improvedVertexAssociation"):
        # its own candidate table, separate from scoutingPuppiCalibCandTable
        # -- see _addImprovedCandidateTable in scoutingPuppiCalibration_cff.py
        keepModuleLabels.append("scoutingPuppiCalibImprovedVtxAssocCandTable")

outputCommands = cms.untracked.vstring('drop *')
for m in keepModuleLabels:
    outputCommands.append('keep nanoaodFlatTable_%s_*_*' % m)
outputCommands += [
    'keep nanoaodFlatTable_genTable_*_*',
    'keep nanoaodMergeableCounterTable_*_*_*',
    'keep nanoaodUniqueString_nanoMetadata_*_*',
]
process.NANOAODSIMoutput.outputCommands = outputCommands

process.source.delayReadingEventProducts = cms.untracked.bool(False)
from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)

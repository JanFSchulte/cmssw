/**
 * ScoutingPuppiWeightedPackedCandidateProducer
 *
 * Clones a scouting pat::PackedCandidateCollection (e.g. "packedPFCandidates"
 * or "packedPFCandidatesCHS") and embeds a calibrated PUPPI weight
 * (edm::ValueMap<float>, e.g. from a ScoutingPuppiCalibration/Calibration
 * PuppiProducer instance) into each cloned candidate via setPuppiWeight().
 * The candidate's p4/kinematics are left untouched -- unlike PuppiProducer's
 * own clonePackedCands option, which also reweights p4, this producer is
 * meant for feeding jets/ntuplizers that must keep consuming unweighted
 * candidates (avoiding a train/inference mismatch) while still exposing the
 * PUPPI weight as a per-candidate feature, exactly mirroring how offline
 * MiniAOD PackedCandidates carry puppiWeight() as metadata alongside their
 * original (unweighted) 4-vector.
 *
 * The PUPPI weight ValueMap is typically keyed to a *different* recoCands
 * product (e.g. packedPFCandidatesTrackMatchedVtxAssoc:recoCands) than the
 * packedCandidates collection being cloned (e.g. plain packedPFCandidates,
 * or packedPFCandidatesCHS), since ScoutingPuppiCalibration variants with
 * improved/track-matched vertex association build their own
 * Run3ScoutingParticleToPackedCandidateProducer instance. Candidates are
 * matched between the two collections by PHYSICAL-PARTICLE IDENTITY, via
 * each producer instance's own "origIdx" ValueMap (index into the shared
 * input Run3ScoutingParticle collection) -- NOT by positional index. A
 * naive positional match only works when both collections process the same
 * particles in the same order with nothing dropped; that assumption breaks
 * for CHS (packedPFCandidatesCHS drops charged candidates assigned to a
 * pileup vertex, so it is a genuine, reordered-by-dropping subsequence of a
 * non-CHS instance like packedPFCandidatesTrackMatchedVtxAssoc). Matching by
 * origIdx works correctly in both the plain (same-size) and CHS
 * (subset-size) cases with one implementation.
 *
 * The output collection replaces the input packedCandidates collection
 * wherever downstream code (PATJetSlimmer, PATSecondaryVertexSlimmer) needs
 * to rekey candidate/track daughters through an
 * edm::Association<pat::PackedCandidateCollection>, so this producer also
 * reconstructs that Association: the recoCands-keyed half is a straight
 * identity map (Run3ScoutingParticleToPackedCandidateProducer builds its
 * pat::PackedCandidateCollection and "recoCands" reco::PFCandidateCollection
 * in lockstep, so index i in one is index i in the other, regardless of
 * CHS), while the TrackRef-keyed half is resolved by looking up each track
 * in the ORIGINAL association (needed by PATSecondaryVertexSlimmer's legacy
 * reco::Vertex daughter-rekeying path, which keys off reco::TrackRef, not
 * recoCands Ref).
 */

#include <memory>
#include <numeric>
#include <unordered_map>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/Common/interface/Association.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"

class ScoutingPuppiWeightedPackedCandidateProducer : public edm::global::EDProducer<> {
public:
  explicit ScoutingPuppiWeightedPackedCandidateProducer(const edm::ParameterSet&);
  ~ScoutingPuppiWeightedPackedCandidateProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;

  const edm::EDGetTokenT<pat::PackedCandidateCollection> packedCandidatesToken_;
  const edm::EDGetTokenT<edm::Association<pat::PackedCandidateCollection>> packedCandidatesAssociationToken_;
  const edm::EDGetTokenT<reco::PFCandidateCollection> recoCandidatesToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> recoCandidatesOrigIdxToken_;
  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<reco::PFCandidateCollection> puppiWeightCandidatesToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> puppiWeightCandidatesOrigIdxToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> puppiWeightsToken_;
  edm::EDGetTokenT<edm::ValueMap<float>> puppiNoLepWeightsToken_;  // uninitialized: NoLep weight = weight
};

ScoutingPuppiWeightedPackedCandidateProducer::ScoutingPuppiWeightedPackedCandidateProducer(
    const edm::ParameterSet& iConfig)
    : packedCandidatesToken_(
          consumes<pat::PackedCandidateCollection>(iConfig.getParameter<edm::InputTag>("packedCandidates"))),
      packedCandidatesAssociationToken_(consumes<edm::Association<pat::PackedCandidateCollection>>(
          iConfig.getParameter<edm::InputTag>("packedCandidatesAssociation"))),
      recoCandidatesToken_(
          consumes<reco::PFCandidateCollection>(iConfig.getParameter<edm::InputTag>("recoCandidates"))),
      recoCandidatesOrigIdxToken_(
          consumes<edm::ValueMap<int>>(iConfig.getParameter<edm::InputTag>("recoCandidatesOrigIdx"))),
      tracksToken_(consumes<reco::TrackCollection>(iConfig.getParameter<edm::InputTag>("tracks"))),
      puppiWeightCandidatesToken_(
          consumes<reco::PFCandidateCollection>(iConfig.getParameter<edm::InputTag>("puppiWeightCandidates"))),
      puppiWeightCandidatesOrigIdxToken_(consumes<edm::ValueMap<int>>(
          iConfig.getParameter<edm::InputTag>("puppiWeightCandidatesOrigIdx"))),
      puppiWeightsToken_(consumes<edm::ValueMap<float>>(iConfig.getParameter<edm::InputTag>("puppiWeights"))) {
  const auto& noLepTag = iConfig.getParameter<edm::InputTag>("puppiNoLepWeights");
  if (!noLepTag.label().empty())
    puppiNoLepWeightsToken_ = consumes<edm::ValueMap<float>>(noLepTag);
  produces<pat::PackedCandidateCollection>();
  produces<edm::Association<pat::PackedCandidateCollection>>();
}

void ScoutingPuppiWeightedPackedCandidateProducer::produce(edm::StreamID,
                                                            edm::Event& iEvent,
                                                            const edm::EventSetup&) const {
  edm::Handle<pat::PackedCandidateCollection> origCandsHandle;
  iEvent.getByToken(packedCandidatesToken_, origCandsHandle);
  const auto& origCands = *origCandsHandle;

  edm::Handle<edm::Association<pat::PackedCandidateCollection>> origAssocHandle;
  iEvent.getByToken(packedCandidatesAssociationToken_, origAssocHandle);

  edm::Handle<reco::PFCandidateCollection> recoCandsHandle;
  iEvent.getByToken(recoCandidatesToken_, recoCandsHandle);

  edm::Handle<edm::ValueMap<int>> recoCandsOrigIdxHandle;
  iEvent.getByToken(recoCandidatesOrigIdxToken_, recoCandsOrigIdxHandle);

  edm::Handle<reco::TrackCollection> tracksHandle;
  iEvent.getByToken(tracksToken_, tracksHandle);

  edm::Handle<reco::PFCandidateCollection> puppiWeightCandsHandle;
  iEvent.getByToken(puppiWeightCandidatesToken_, puppiWeightCandsHandle);

  edm::Handle<edm::ValueMap<int>> puppiWeightCandsOrigIdxHandle;
  iEvent.getByToken(puppiWeightCandidatesOrigIdxToken_, puppiWeightCandsOrigIdxHandle);

  edm::Handle<edm::ValueMap<float>> puppiWeightsHandle;
  iEvent.getByToken(puppiWeightsToken_, puppiWeightsHandle);

  const bool useNoLepWeights = !puppiNoLepWeightsToken_.isUninitialized();
  edm::Handle<edm::ValueMap<float>> puppiNoLepWeightsHandle;
  if (useNoLepWeights)
    iEvent.getByToken(puppiNoLepWeightsToken_, puppiNoLepWeightsHandle);

  // Build origIdx -> puppi weight lookup from the (possibly differently-
  // sized/ordered) collection the PUPPI weight was actually computed
  // against.
  // origIdx -> (weight, NoLep weight)
  std::unordered_map<int, std::pair<float, float>> origIdxToWeight;
  origIdxToWeight.reserve(puppiWeightCandsHandle->size());
  for (size_t j = 0; j < puppiWeightCandsHandle->size(); ++j) {
    int origIdx = puppiWeightCandsOrigIdxHandle->get(puppiWeightCandsHandle.id(), j);
    float w = puppiWeightsHandle->get(puppiWeightCandsHandle.id(), j);
    float wNoLep = useNoLepWeights ? puppiNoLepWeightsHandle->get(puppiWeightCandsHandle.id(), j) : w;
    origIdxToWeight.emplace(origIdx, std::make_pair(w, wNoLep));
  }

  auto out = std::make_unique<pat::PackedCandidateCollection>();
  out->reserve(origCands.size());
  for (size_t i = 0; i < origCands.size(); ++i) {
    pat::PackedCandidate cand = origCands[i];
    int origIdx = recoCandsOrigIdxHandle->get(recoCandsHandle.id(), i);
    auto it = origIdxToWeight.find(origIdx);
    if (it == origIdxToWeight.end()) {
      // Every candidate in packedCandidates is expected to also be present
      // in puppiWeightCandidates (the latter must be built with CHS=False,
      // i.e. a superset of any CHS-filtered packedCandidates target -- see
      // the file header). A miss here means the two InputTags were
      // configured inconsistently.
      throw cms::Exception("Configuration")
          << "ScoutingPuppiWeightedPackedCandidateProducer: candidate with origIdx=" << origIdx
          << " (index " << i << " in packedCandidates) has no match in puppiWeightCandidates -- "
          << "puppiWeightCandidates must be built from a superset of packedCandidates' particles "
          << "(e.g. CHS=False), sharing the same input Run3ScoutingParticle collection.";
    }
    cand.setPuppiWeight(it->second.first, it->second.second);
    out->push_back(cand);
  }
  auto outHandle = iEvent.put(std::move(out));

  auto newAssoc = std::make_unique<edm::Association<pat::PackedCandidateCollection>>(outHandle);
  edm::Association<pat::PackedCandidateCollection>::Filler filler(*newAssoc);

  // recoCands-keyed half: identity map (see file header comment).
  std::vector<int> fromRecoCands(recoCandsHandle->size());
  std::iota(fromRecoCands.begin(), fromRecoCands.end(), 0);
  filler.insert(recoCandsHandle, fromRecoCands.begin(), fromRecoCands.end());

  // TrackRef-keyed half: resolve through the original association, so
  // consumers keying off reco::TrackRef (e.g. PATSecondaryVertexSlimmer's
  // legacy reco::Vertex daughter-rekeying path) keep working against this
  // weight-embedded collection.
  std::vector<int> fromTracks(tracksHandle->size(), -1);
  for (size_t iTk = 0; iTk < tracksHandle->size(); ++iTk) {
    reco::TrackRef trackRef(tracksHandle, iTk);
    const auto& origRef = (*origAssocHandle)[trackRef];
    if (origRef.isNonnull()) {
      fromTracks[iTk] = origRef.key();
    }
  }
  filler.insert(tracksHandle, fromTracks.begin(), fromTracks.end());

  filler.fill();
  iEvent.put(std::move(newAssoc));
}

void ScoutingPuppiWeightedPackedCandidateProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("packedCandidates", edm::InputTag("packedPFCandidates"))
      ->setComment("pat::PackedCandidateCollection to clone and embed the PUPPI weight into");
  desc.add<edm::InputTag>("packedCandidatesAssociation", edm::InputTag("packedPFCandidates"))
      ->setComment("edm::Association<pat::PackedCandidateCollection> from the same producer instance as "
                   "packedCandidates, used to carry over the TrackRef-keyed half of the association");
  desc.add<edm::InputTag>("recoCandidates", edm::InputTag("packedPFCandidates", "recoCands"))
      ->setComment("recoCands instance from the same producer instance as packedCandidates");
  desc.add<edm::InputTag>("recoCandidatesOrigIdx", edm::InputTag("packedPFCandidates", "origIdx"))
      ->setComment("origIdx ValueMap from the same producer instance as packedCandidates/recoCandidates");
  desc.add<edm::InputTag>("tracks", edm::InputTag("scoutingTracks"))
      ->setComment("Track collection the association's TrackRef half is keyed against");
  desc.add<edm::InputTag>("puppiWeightCandidates", edm::InputTag("packedPFCandidates", "recoCands"))
      ->setComment("recoCands product the PUPPI weight ValueMap is keyed to (may be a different producer "
                   "instance than packedCandidates/recoCandidates, e.g. "
                   "packedPFCandidatesTrackMatchedVtxAssoc:recoCands -- must be a superset of "
                   "packedCandidates' particles, e.g. built with CHS=False)");
  desc.add<edm::InputTag>("puppiWeightCandidatesOrigIdx", edm::InputTag("packedPFCandidates", "origIdx"))
      ->setComment("origIdx ValueMap from the same producer instance as puppiWeightCandidates");
  desc.add<edm::InputTag>("puppiWeights", edm::InputTag("scoutingPuppi"))
      ->setComment("edm::ValueMap<float> PUPPI weight, keyed to puppiWeightCandidates");
  desc.add<edm::InputTag>("puppiNoLepWeights", edm::InputTag(""))
      ->setComment("Optional edm::ValueMap<float> PUPPI weight without lepton protection (puppiNoLep), keyed to "
                   "puppiWeightCandidates; if empty, puppiWeightNoLep is set to the puppiWeights value");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(ScoutingPuppiWeightedPackedCandidateProducer);

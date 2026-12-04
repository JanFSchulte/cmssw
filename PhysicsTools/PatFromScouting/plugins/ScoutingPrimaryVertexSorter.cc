/**
 * ScoutingPrimaryVertexSorter
 *
 * Re-ranks the scouting primary vertices so that vertex 0 -- the one CHS and
 * PUPPI treat as the signal vertex (Run3ScoutingParticleToPackedCandidate
 * Producer's vtxIdx > 0 CHS drop, PuppiProducer's pVtxId == 0 in
 * useVertexAssociation mode) -- is the hard-scatter vertex, rather than
 * whatever the online packer put first. In the ScoutingPuppiCalibration v19
 * MC, low-pT PUPPI jet losses are strongly correlated within events (both of
 * two 20-60 GeV QCD jets lost 10x more often than for independent losses),
 * and in ~5% of DY events both Z muons sit on a vertex other than vertex 0:
 * when vertex 0 is a pileup vertex, CHS drops the hard scatter's tracks and
 * PUPPI, finding no leading-vertex charged neighbours, zeroes its neutrals
 * as well.
 *
 * Charged candidates are associated to vertices with the same track match and
 * dz scan (interface/ScoutingVertexAssociation.h) as
 * Run3ScoutingParticleToPackedCandidateProducer's useImprovedVertexAssociation
 * + useTrackMatchedVertexAssociation mode (track dz(Point) for a confident
 * track match, linear z shift from particle.dz()/dzsig() otherwise; same
 * dz/dz-significance window), then each vertex is scored by
 *   algo = "trackJets": the offline physics-object score of CommonTools/
 *          RecoAlgos PrimaryVertexSorting -- anti-kT R=0.4 jets of the
 *          vertex's non-lepton charged candidates (pT^2 * 0.8^2), lepton
 *          pT^2, and the track MET above 2 sqrt(sumEt) -- with every
 *          candidate scaled by (pt - ptError)/pt of its matched track, which
 *          suppresses single mismeasured high-pT tracks
 *   algo = "sumPt2":    sum of the same scaled charged-candidate pT^2
 *   algo = "online":    no re-ranking (pass-through, for validation)
 * and the vertices are written out sorted by descending score (stable, so
 * ties keep the online order).
 *
 * vertices must be the collection in ONLINE order: particle.dz()/dzsig() are
 * measured against its vertex 0. Consumers that need the online order (the
 * linear-shift fallback, particle.vertex() indices) get it back through
 * Run3ScoutingParticleToPackedCandidateProducer's dzReferenceVertices.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/isFinite.h"

#include "DataFormats/Scouting/interface/Run3ScoutingParticle.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/Math/interface/LorentzVector.h"

#include "PhysicsTools/PatFromScouting/interface/ScoutingVertexAssociation.h"

#include "fastjet/ClusterSequence.hh"
#include "fastjet/JetDefinition.hh"
#include "fastjet/PseudoJet.hh"

class ScoutingPrimaryVertexSorter : public edm::stream::EDProducer<> {
public:
  explicit ScoutingPrimaryVertexSorter(const edm::ParameterSet&);
  ~ScoutingPrimaryVertexSorter() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  enum class Algo { TrackJets, SumPt2, Online };

  struct ScoringCand {
    math::XYZTLorentzVector p4;  // already scaled by (pt - ptError)/pt
    bool isLepton;
  };

  void produce(edm::Event&, const edm::EventSetup&) override;
  float score(const std::vector<ScoringCand>& cands, size_t nScaledToZero) const;

  const edm::EDGetTokenT<std::vector<Run3ScoutingParticle>> particleToken_;
  const edm::EDGetTokenT<reco::VertexCollection> vertexToken_;
  const edm::EDGetTokenT<reco::TrackCollection> trackToken_;
  Algo algo_;
  const double maxDzForAssignment_;
  const double maxDzSigForAssignment_;
  const bool useMet_;
};

ScoutingPrimaryVertexSorter::ScoutingPrimaryVertexSorter(const edm::ParameterSet& iConfig)
    : particleToken_(consumes<std::vector<Run3ScoutingParticle>>(iConfig.getParameter<edm::InputTag>("src"))),
      vertexToken_(consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("vertices"))),
      trackToken_(consumes<reco::TrackCollection>(iConfig.getParameter<edm::InputTag>("tracks"))),
      maxDzForAssignment_(iConfig.getParameter<double>("maxDzForAssignment")),
      maxDzSigForAssignment_(iConfig.getParameter<double>("maxDzSigForAssignment")),
      useMet_(iConfig.getParameter<bool>("useMet")) {
  const std::string algo = iConfig.getParameter<std::string>("algo");
  if (algo == "trackJets")
    algo_ = Algo::TrackJets;
  else if (algo == "sumPt2")
    algo_ = Algo::SumPt2;
  else if (algo == "online")
    algo_ = Algo::Online;
  else
    throw cms::Exception("Configuration")
        << "ScoutingPrimaryVertexSorter: unknown algo '" << algo << "' (trackJets, sumPt2, online)";

  produces<reco::VertexCollection>();
  // originalIndex[i] = online index of the vertex now at position i
  produces<std::vector<int>>("originalIndex");
  // event-level summaries for a NanoAOD GlobalVariablesTable (validation)
  produces<int>("onlineIndexOfFirst");
  produces<int>("nVertices");
  produces<float>("firstZ");
  produces<float>("onlineFirstZ");
  produces<float>("scoreFirst");
  produces<float>("scoreOnlineFirst");
}

float ScoutingPrimaryVertexSorter::score(const std::vector<ScoringCand>& cands, size_t nScaledToZero) const {
  if (cands.empty())
    return 0.f;
  float sumPt2 = 0.f;
  if (algo_ == Algo::SumPt2) {
    for (const auto& c : cands)
      sumPt2 += c.p4.pt() * c.p4.pt();
    return sumPt2;
  }
  // Algo::TrackJets -- CommonTools/RecoAlgos/src/PrimaryVertexSorting.cc
  float sumEt = 0.f;
  math::XYZTLorentzVector met;
  std::vector<fastjet::PseudoJet> fjInputs;
  fjInputs.reserve(cands.size());
  for (const auto& c : cands) {
    if (c.isLepton) {
      sumPt2 += c.p4.pt() * c.p4.pt();
      met += c.p4;
      sumEt += c.p4.pt();
    } else if (c.p4.pt() > 0) {
      fjInputs.emplace_back(c.p4.px(), c.p4.py(), c.p4.pz(), c.p4.E());
    }
  }
  fastjet::ClusterSequence sequence(fjInputs, fastjet::JetDefinition(fastjet::antikt_algorithm, 0.4));
  for (const auto& pj : sequence.inclusive_jets(0.)) {
    const math::XYZTLorentzVector p4(pj.px(), pj.py(), pj.pz(), pj.e());
    sumPt2 += p4.pt() * p4.pt() * 0.8f * 0.8f;
    met += p4;
    sumEt += p4.pt();
  }
  const float metAbove = met.pt() - 2.f * std::sqrt(sumEt);
  if (useMet_ && metAbove > 0)
    sumPt2 += metAbove * metAbove;
  if (nScaledToZero == cands.size())
    sumPt2 = nScaledToZero * 0.01f;  // same epsilon as offline for vertices with only unknown-pT tracks
  return sumPt2;
}

void ScoutingPrimaryVertexSorter::produce(edm::Event& iEvent, const edm::EventSetup&) {
  const auto& particles = iEvent.get(particleToken_);
  const auto& vertices = iEvent.get(vertexToken_);
  const auto& tracks = iEvent.get(trackToken_);
  const size_t nVtx = vertices.size();

  std::vector<std::vector<ScoringCand>> perVertex(nVtx);
  std::vector<size_t> scaledToZero(nVtx, 0);

  if (algo_ != Algo::Online && nVtx > 0) {
    const double z0 = vertices[0].position().z();
    std::vector<bool> trackUsed(tracks.size(), false);
    for (const auto& particle : particles) {
      const int pdgId = particle.pdgId();
      const int absId = std::abs(pdgId);
      if (pdgId == 22 || pdgId == 130 || pdgId == 1 || pdgId == 2 || pdgId == 0)
        continue;  // neutral: carries no vertex information
      const auto trk = scoutingvtx::trackKinematics(particle);
      if (!(trk.pt > 0))
        continue;

      // same track match and dz scan as the candidate producer (with useTrackMatchedVertexAssociation)
      const int matchedTrackIdx = scoutingvtx::matchTrack(trk, tracks, trackUsed);
      const reco::Track* tk = matchedTrackIdx >= 0 ? &tracks[matchedTrackIdx] : nullptr;
      const auto scan = scoutingvtx::scanVertices(particle, tk, vertices, z0);
      if (!scan.passes(maxDzForAssignment_, maxDzSigForAssignment_))
        continue;
      const int bestVtx = scan.bestVtx;

      float scale = 1.f;
      if (tk && particle.pt() > 0) {
        scale = (particle.pt() - tk->ptError()) / particle.pt();
        if (edm::isNotFinite(scale))
          scale = 0.f;
        if (scale < 0.f)
          scale = 0.f;
      }
      if (scale == 0.f)
        ++scaledToZero[bestVtx];
      const float pt = particle.pt() * scale;
      const float eta = particle.eta();
      const float phi = particle.phi();
      const float px = pt * std::cos(phi), py = pt * std::sin(phi), pz = pt * std::sinh(eta);
      perVertex[bestVtx].push_back(
          {math::XYZTLorentzVector(px, py, pz, std::sqrt(px * px + py * py + pz * pz)), absId == 11 || absId == 13});
    }
  }

  std::vector<float> scores(nVtx, 0.f);
  for (size_t iv = 0; iv < nVtx; ++iv)
    scores[iv] = score(perVertex[iv], scaledToZero[iv]);

  std::vector<int> order(nVtx);
  std::iota(order.begin(), order.end(), 0);
  if (algo_ != Algo::Online)
    std::stable_sort(order.begin(), order.end(), [&scores](int a, int b) { return scores[a] > scores[b]; });

  auto sorted = std::make_unique<reco::VertexCollection>();
  sorted->reserve(nVtx);
  for (int i : order)
    sorted->push_back(vertices[i]);

  const float nan = std::numeric_limits<float>::quiet_NaN();
  iEvent.put(std::make_unique<int>(nVtx ? order[0] : -1), "onlineIndexOfFirst");
  iEvent.put(std::make_unique<int>(static_cast<int>(nVtx)), "nVertices");
  iEvent.put(std::make_unique<float>(nVtx ? vertices[order[0]].position().z() : nan), "firstZ");
  iEvent.put(std::make_unique<float>(nVtx ? vertices[0].position().z() : nan), "onlineFirstZ");
  iEvent.put(std::make_unique<float>(nVtx ? scores[order[0]] : nan), "scoreFirst");
  iEvent.put(std::make_unique<float>(nVtx ? scores[0] : nan), "scoreOnlineFirst");
  iEvent.put(std::make_unique<std::vector<int>>(order), "originalIndex");
  iEvent.put(std::move(sorted));
}

void ScoutingPrimaryVertexSorter::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("hltScoutingPFPacker"))->setComment("Input scouting particles");
  desc.add<edm::InputTag>("vertices", edm::InputTag("offlineSlimmedPrimaryVertices"))
      ->setComment("Scouting vertices in ONLINE order (particle.dz() is measured against its vertex 0)");
  desc.add<edm::InputTag>("tracks", edm::InputTag("scoutingTracks"))
      ->setComment("reco::Tracks for the track-matched dz and the (pt - ptError)/pt scaling");
  desc.add<std::string>("algo", "trackJets")
      ->setComment("trackJets (offline PrimaryVertexSorting score), sumPt2, online");
  desc.add<double>("maxDzForAssignment", 0.1)->setComment("cm, same window as the candidate producer's dz scan");
  desc.add<double>("maxDzSigForAssignment", 5.0);
  desc.add<bool>("useMet", true)->setComment("trackJets only: add (track MET - 2 sqrt(sumEt))^2 when positive");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(ScoutingPrimaryVertexSorter);

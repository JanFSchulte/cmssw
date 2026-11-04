/**
 * ScoutingCandidateGenMatchProducer
 *
 * MC-truth pileup-origin proxy for scouting candidates. No TrackingParticle/
 * TrackingVertex truth link exists for scouting (nothing in this codebase
 * builds one -- see the "pvAssocQuality ... is NOT MC truth" comments
 * elsewhere in ScoutingPuppiCalibration/Calibration), so this uses the
 * standard fallback when only MiniAOD-tier truth is available: match each
 * reconstructed candidate to a status-1 packedGenParticles entry by a
 * combined delta-R / relative-pT metric. packedGenParticles only stores
 * signal-event (hard-scatter) final-state particles -- pileup gen truth is
 * discarded at MiniAOD production -- so "no match found" is the accepted
 * proxy for "this candidate is pileup". This also catches genuine reco
 * inefficiency/soft radiation as a false PU tag; that is a known, documented
 * limitation of this proxy, not a bug.
 *
 * Matching windows are split by candidate charge, NOT shared: charged
 * candidates are track-based (excellent angular/momentum resolution), so a
 * tight window (mirroring the online track-matching metric in
 * Run3ScoutingParticleToPackedCandidateProducer.cc) is appropriate. Neutral
 * candidates are calorimeter-cluster-based, with much coarser position
 * resolution (HCAL segmentation is ~0.087x0.087 in eta-phi, already bigger
 * than a tight track-like window) and nonlinear, often poor energy response
 * -- especially at HLT/scouting granularity, which is coarser than offline
 * PF. Using the tight charged-candidate window for neutrals as well was
 * tried first and measured to mislabel ~95% of genuine hard-scatter neutral
 * jet constituents as PU purely from calorimeter resolution, not real
 * pileup contamination -- hence the separate, much looser neutral window
 * below. These neutral defaults are a starting point, not a calibrated
 * value; validate/retune against real data the same way this codebase
 * calibrates everything else (e.g. cross-referencing against a proxy-truth
 * quantity) before trusting absolute PU fractions.
 *
 * Matching is many-to-one (a genParticle may match more than one candidate):
 * this produces a boolean-ish per-candidate label, not a bijective
 * association, so that's fine.
 *
 * Output: edm::ValueMap<int> ("isPU"), keyed to the input candidates
 * collection. 0 = matched to a hard-scatter final-state particle, 1 = no
 * match found (PU proxy).
 */

#include <cmath>
#include <limits>
#include <memory>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"

class ScoutingCandidateGenMatchProducer : public edm::global::EDProducer<> {
public:
  explicit ScoutingCandidateGenMatchProducer(const edm::ParameterSet&);
  ~ScoutingCandidateGenMatchProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;

  const edm::EDGetTokenT<pat::PackedCandidateCollection> candidatesToken_;
  const edm::EDGetTokenT<edm::View<reco::Candidate>> genParticlesToken_;
  const double maxDeltaRCharged_;
  const double maxRelPtDiffCharged_;
  const double maxDeltaRNeutral_;
  const double maxRelPtDiffNeutral_;
};

ScoutingCandidateGenMatchProducer::ScoutingCandidateGenMatchProducer(const edm::ParameterSet& iConfig)
    : candidatesToken_(consumes<pat::PackedCandidateCollection>(iConfig.getParameter<edm::InputTag>("candidates"))),
      genParticlesToken_(consumes<edm::View<reco::Candidate>>(iConfig.getParameter<edm::InputTag>("genParticles"))),
      maxDeltaRCharged_(iConfig.getParameter<double>("maxDeltaRCharged")),
      maxRelPtDiffCharged_(iConfig.getParameter<double>("maxRelPtDiffCharged")),
      maxDeltaRNeutral_(iConfig.getParameter<double>("maxDeltaRNeutral")),
      maxRelPtDiffNeutral_(iConfig.getParameter<double>("maxRelPtDiffNeutral")) {
  produces<edm::ValueMap<int>>("isPU");
}

void ScoutingCandidateGenMatchProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const {
  edm::Handle<pat::PackedCandidateCollection> candidatesHandle;
  iEvent.getByToken(candidatesToken_, candidatesHandle);
  const auto& candidates = *candidatesHandle;

  edm::Handle<edm::View<reco::Candidate>> genParticlesHandle;
  iEvent.getByToken(genParticlesToken_, genParticlesHandle);
  const auto& genParticles = *genParticlesHandle;

  std::vector<int> isPU;
  isPU.reserve(candidates.size());

  for (const auto& cand : candidates) {
    const bool isCharged = (cand.charge() != 0);
    const double maxDeltaR = isCharged ? maxDeltaRCharged_ : maxDeltaRNeutral_;
    const double maxRelPtDiff = isCharged ? maxRelPtDiffCharged_ : maxRelPtDiffNeutral_;

    bool matched = false;
    double bestMetric = std::numeric_limits<double>::max();
    for (const auto& gp : genParticles) {
      double dR = reco::deltaR(cand, gp);
      if (dR >= maxDeltaR)
        continue;
      double relPtDiff = (gp.pt() > 0) ? std::abs(cand.pt() - gp.pt()) / gp.pt() : std::numeric_limits<double>::max();
      if (relPtDiff >= maxRelPtDiff)
        continue;
      double metric = (dR / maxDeltaR) * (dR / maxDeltaR) + (relPtDiff / maxRelPtDiff) * (relPtDiff / maxRelPtDiff);
      if (metric < bestMetric) {
        bestMetric = metric;
        matched = true;
      }
    }
    isPU.push_back(matched ? 0 : 1);
  }

  auto isPUMap = std::make_unique<edm::ValueMap<int>>();
  edm::ValueMap<int>::Filler filler(*isPUMap);
  filler.insert(candidatesHandle, isPU.begin(), isPU.end());
  filler.fill();
  iEvent.put(std::move(isPUMap), "isPU");
}

void ScoutingCandidateGenMatchProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("candidates", edm::InputTag("packedPFCandidates"))
      ->setComment("pat::PackedCandidateCollection to label");
  desc.add<edm::InputTag>("genParticles", edm::InputTag("packedGenParticles"))
      ->setComment("Status-1 (final-state) gen particles, hard-scatter only by MiniAOD construction");
  desc.add<double>("maxDeltaRCharged", 0.03)
      ->setComment("Delta-R matching window for charged (track-based) candidates");
  desc.add<double>("maxRelPtDiffCharged", 0.5)
      ->setComment("Relative pT difference matching window for charged (track-based) candidates");
  desc.add<double>("maxDeltaRNeutral", 0.15)
      ->setComment("Delta-R matching window for neutral (calorimeter-cluster-based) candidates -- "
                   "looser than the charged window: HCAL segmentation alone is ~0.087x0.087 in eta-phi");
  desc.add<double>("maxRelPtDiffNeutral", 1.5)
      ->setComment("Relative pT difference matching window for neutral (calorimeter-cluster-based) "
                   "candidates -- looser than the charged window: calorimetric hadron energy response "
                   "is nonlinear and can deviate well beyond the charged-candidate tolerance even for "
                   "genuine hard-scatter particles");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(ScoutingCandidateGenMatchProducer);

/**
 * ScoutingCandidateSVAssociationProducer
 *
 * Candidate-to-secondary-vertex association for the PUPPI PU-tier rescue.
 * PUPPI gives every charged candidate the dz scan assigns to a pileup vertex
 * weight 0, but a displaced track (e.g. a b-hadron decay product) can fail
 * the leading-vertex dz window while belonging to the hard-scatter jet: near
 * true b jets about 30% of the pileup-vertex scouting candidates are
 * secondary-vertex daughters. This producer writes, per candidate, the index
 * of the "good" secondary vertex it is a daughter of (svIdx, -1 if none),
 * using the vertices reconstructed from the SAME candidate collection PUPPI
 * runs over (inclusiveCandidateSecondaryVertices, see
 * customiseForScoutingSecondaryCandidateVertices in
 * PhysicsTools/PatFromScouting/python/scoutingToMiniAODDerivedCollections_cff.py).
 * The production PuppiProducer reads svIdx as puTierRescueSvIdx
 * (scoutingPuppiPUTierRescueSVAssoc in customizeForScoutingAK4PuppiJets): a
 * pileup-vertex candidate with svIdx >= 0 gets its full alpha-based weight.
 * The optional "svs" FlatTable output (per-SV kinematics and flight
 * distances, produceTable) is a diagnostic used by the ScoutingPuppiCalibration
 * package.
 *
 * inclusiveCandidateSecondaryVertices' daughters are reco::CandidatePtrs
 * into the "tracks" input of the SV reconstruction (packedPFCandidates:recoCands,
 * see customiseForScoutingSecondaryCandidateVertices), given here as
 * "svDaughterCandidates". If "candidates" (the collection svIdx is keyed to) is
 * a different product, it must be index-aligned with it (another non-CHS
 * Run3ScoutingParticleToPackedCandidateProducer instance on the same scouting
 * particles): the daughter Ptr key is then used as the candidate index. The
 * alignment is checked (sizes and the matched candidates' pdgId and pt).
 *
 * "Good" SV selection (dlen/dlenSig cut against the leading PV) and the
 * dlen/dlenSig/pAngle/dxy/dxySig computation mirror PhysicsTools/NanoAOD's
 * standard VertexTableProducer exactly (same VertexDistance3D/VertexDistanceXY
 * usage) -- not reused directly because VertexTableProducer requires a PV
 * "score" ValueMap (primaryVertexAssociation-style, computed for standard
 * MiniAOD's offlineSlimmedPrimaryVertices) that scouting's
 * offlineSlimmedPrimaryVertices does not have, and because svIdx-per-
 * candidate is not something VertexTableProducer produces at all.
 */

#include <cmath>
#include <memory>
#include <vector>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/Candidate/interface/VertexCompositePtrCandidate.h"
#include "DataFormats/VertexReco/interface/Vertex.h"

#include "RecoVertex/VertexTools/interface/VertexDistance3D.h"
#include "RecoVertex/VertexTools/interface/VertexDistanceXY.h"
#include "RecoVertex/VertexPrimitives/interface/ConvertToFromReco.h"
#include "RecoVertex/VertexPrimitives/interface/VertexState.h"

class ScoutingCandidateSVAssociationProducer : public edm::stream::EDProducer<> {
public:
  explicit ScoutingCandidateSVAssociationProducer(const edm::ParameterSet&);
  ~ScoutingCandidateSVAssociationProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::Event&, const edm::EventSetup&) override;

  const edm::EDGetTokenT<reco::PFCandidateCollection> candToken_;
  edm::EDGetTokenT<reco::PFCandidateCollection> svDaughterCandToken_;  // uninitialized: same as candToken_
  const edm::EDGetTokenT<edm::View<reco::VertexCompositePtrCandidate>> svToken_;
  const edm::EDGetTokenT<std::vector<reco::Vertex>> pvToken_;
  const double dlenMin_;
  const double dlenSigMin_;
  const bool produceTable_;
};

ScoutingCandidateSVAssociationProducer::ScoutingCandidateSVAssociationProducer(const edm::ParameterSet& iConfig)
    : candToken_(consumes<reco::PFCandidateCollection>(iConfig.getParameter<edm::InputTag>("candidates"))),
      svToken_(consumes<edm::View<reco::VertexCompositePtrCandidate>>(
          iConfig.getParameter<edm::InputTag>("secondaryVertices"))),
      pvToken_(consumes<std::vector<reco::Vertex>>(iConfig.getParameter<edm::InputTag>("primaryVertices"))),
      dlenMin_(iConfig.getParameter<double>("dlenMin")),
      dlenSigMin_(iConfig.getParameter<double>("dlenSigMin")),
      produceTable_(iConfig.getParameter<bool>("produceTable")) {
  const auto& svDaughterTag = iConfig.getParameter<edm::InputTag>("svDaughterCandidates");
  if (!svDaughterTag.label().empty() && svDaughterTag != iConfig.getParameter<edm::InputTag>("candidates"))
    svDaughterCandToken_ = consumes<reco::PFCandidateCollection>(svDaughterTag);
  produces<edm::ValueMap<int>>("svIdx");
  if (produceTable_)
    produces<nanoaod::FlatTable>("svs");
}

void ScoutingCandidateSVAssociationProducer::produce(edm::Event& iEvent, const edm::EventSetup&) {
  auto candHandle = iEvent.getHandle(candToken_);
  auto svHandle = iEvent.getHandle(svToken_);
  auto pvHandle = iEvent.getHandle(pvToken_);

  const size_t nCand = candHandle->size();
  std::vector<int> svIdxOut(nCand, -1);

  // collection the SV daughter Ptrs point into, index-aligned with "candidates"
  auto svDaughterHandle = candHandle;
  if (!svDaughterCandToken_.isUninitialized()) {
    svDaughterHandle = iEvent.getHandle(svDaughterCandToken_);
    if (svDaughterHandle->size() != nCand)
      throw cms::Exception("LogicError") << "ScoutingCandidateSVAssociationProducer: svDaughterCandidates ("
                                         << svDaughterHandle->size() << ") and candidates (" << nCand
                                         << ") are not index-aligned";
  }

  std::vector<float> pt, eta, phi, mass, x, y, z, chi2, ndof, dlen, dlenSig, pAngle, dxy, dxySig;
  std::vector<uint8_t> ntracks;

  if (!pvHandle->empty()) {
    const auto& PV0 = pvHandle->front();
    VertexDistance3D vdist;
    VertexDistanceXY vdistXY;

    int goodIdx = 0;
    for (size_t i = 0; i < svHandle->size(); ++i) {
      const auto& sv = (*svHandle)[i];
      VertexState svState(RecoVertex::convertPos(sv.vertex()), RecoVertex::convertError(sv.error()));
      Measurement1D dl = vdist.distance(PV0, svState);
      if (!(dl.value() > dlenMin_ && dl.significance() > dlenSigMin_)) {
        continue;  // not a "good" SV -- its daughters stay svIdx=-1
      }

      for (unsigned int id = 0; id < sv.numberOfDaughters(); ++id) {
        edm::Ptr<reco::Candidate> dPtr = sv.daughterPtr(id);
        if (dPtr.isNull() || dPtr.id() != svDaughterHandle.id() || dPtr.key() >= nCand)
          continue;
        const auto& daughter = (*svDaughterHandle)[dPtr.key()];
        const auto& cand = (*candHandle)[dPtr.key()];
        if (daughter.pdgId() != cand.pdgId() || std::abs(daughter.pt() - cand.pt()) > 1e-4f * daughter.pt())
          throw cms::Exception("LogicError")
              << "ScoutingCandidateSVAssociationProducer: candidate " << dPtr.key()
              << " differs between svDaughterCandidates and candidates, the collections are not index-aligned";
        svIdxOut[dPtr.key()] = goodIdx;
      }
      ++goodIdx;
      if (!produceTable_)
        continue;
      pt.push_back(sv.pt());
      eta.push_back(sv.eta());
      phi.push_back(sv.phi());
      mass.push_back(sv.mass());
      x.push_back(sv.vx());
      y.push_back(sv.vy());
      z.push_back(sv.vz());
      chi2.push_back(sv.vertexNormalizedChi2());
      ndof.push_back(sv.vertexNdof());
      ntracks.push_back(static_cast<uint8_t>(sv.numberOfDaughters()));
      dlen.push_back(dl.value());
      dlenSig.push_back(dl.significance());

      double ddx = PV0.x() - sv.vx(), ddy = PV0.y() - sv.vy(), ddz = PV0.z() - sv.vz();
      double pdotv =
          (ddx * sv.px() + ddy * sv.py() + ddz * sv.pz()) / sv.p() / std::sqrt(ddx * ddx + ddy * ddy + ddz * ddz);
      pAngle.push_back(std::acos(pdotv));
      Measurement1D d2d = vdistXY.distance(PV0, svState);
      dxy.push_back(d2d.value());
      dxySig.push_back(d2d.significance());
    }
  }

  auto svIdxMap = std::make_unique<edm::ValueMap<int>>();
  edm::ValueMap<int>::Filler svIdxFiller(*svIdxMap);
  svIdxFiller.insert(candHandle, svIdxOut.begin(), svIdxOut.end());
  svIdxFiller.fill();
  iEvent.put(std::move(svIdxMap), "svIdx");

  if (!produceTable_)
    return;
  auto svTable = std::make_unique<nanoaod::FlatTable>(pt.size(), "ScoutingPuppiCalibSV", false);
  svTable->addColumn<float>("pt", pt, "secondary vertex pt", 10);
  svTable->addColumn<float>("eta", eta, "secondary vertex eta", 12);
  svTable->addColumn<float>("phi", phi, "secondary vertex phi", 12);
  svTable->addColumn<float>("mass", mass, "secondary vertex mass", 10);
  svTable->addColumn<float>("x", x, "secondary vertex X position, in cm", 10);
  svTable->addColumn<float>("y", y, "secondary vertex Y position, in cm", 10);
  svTable->addColumn<float>("z", z, "secondary vertex Z position, in cm", 14);
  svTable->addColumn<float>("chi2", chi2, "reduced chi2, i.e. chi2/ndof", 8);
  svTable->addColumn<float>("ndof", ndof, "number of degrees of freedom", 8);
  svTable->addColumn<uint8_t>("ntracks", ntracks, "number of candidates (tracks) at this SV");
  svTable->addColumn<float>("dlen", dlen, "3D decay length wrt the leading PV, in cm", 10);
  svTable->addColumn<float>("dlenSig", dlenSig, "3D decay length significance wrt the leading PV", 10);
  svTable->addColumn<float>("pAngle", pAngle, "pointing angle, i.e. acos(p_SV . (SV-PV)/|SV-PV|)", 10);
  svTable->addColumn<float>("dxy", dxy, "2D decay length wrt the leading PV, in cm", 10);
  svTable->addColumn<float>("dxySig", dxySig, "2D decay length significance wrt the leading PV", 10);
  iEvent.put(std::move(svTable), "svs");
}

void ScoutingCandidateSVAssociationProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("candidates")->setComment("Candidates the svIdx ValueMap is keyed to.");
  desc.add<edm::InputTag>("svDaughterCandidates", edm::InputTag(""))
      ->setComment(
          "Candidates the SV daughters point to (the \"tracks\" input of the SV reconstruction), if "
          "different from \"candidates\"; must be index-aligned with \"candidates\". Empty: same as "
          "\"candidates\".");
  desc.add<edm::InputTag>("secondaryVertices")
      ->setComment(
          "The un-slimmed candidate-based SV collection, e.g. inclusiveCandidateSecondaryVertices "
          "(reco::VertexCompositePtrCandidate, daughters are CandidatePtrs into \"candidates\" "
          "directly) -- NOT the PAT-slimmed slimmedCandidateSecondaryVertices, whose daughters get "
          "remapped to lostTracks/packedCandidates by PATSecondaryVertexSlimmer.");
  desc.add<edm::InputTag>("primaryVertices")->setComment("offlineSlimmedPrimaryVertices -- dlen/dlenSig reference.");
  desc.add<double>("dlenMin", 0.0)->setComment("Minimum 3D decay length (cm) for an SV to count as \"good\".");
  desc.add<double>("dlenSigMin", 3.0)
      ->setComment(
          "Minimum 3D decay length significance for an SV to count as \"good\" "
          "(same default as PhysicsTools.NanoAOD.vertices_cff's svCandidateTable).");
  desc.add<bool>("produceTable", true)->setComment("Also produce the \"svs\" FlatTable of the good SVs.");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(ScoutingCandidateSVAssociationProducer);

/**
 * Run3ScoutingParticleToPackedCandidateProducer
 *
 * Converts Run3ScoutingParticle to pat::PackedCandidate for MiniAOD compatibility.
 * Matches charged candidates to reco::Tracks to embed track details
 * (hasTrackDetails() == true, dxyError/dzError/normalizedChi2/hit counts available).
 *
 * Requires vertices and scoutingTracks to be produced first.
 */

#include <memory>
#include <cmath>
#include <limits>
#include <numeric>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Common/interface/Association.h"

#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/Scouting/interface/Run3ScoutingParticle.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/Math/interface/LorentzVector.h"
#include "DataFormats/Math/interface/deltaR.h"

#include "SimGeneral/HepPDTRecord/interface/ParticleDataTable.h"

class Run3ScoutingParticleToPackedCandidateProducer : public edm::stream::EDProducer<> {
public:
  typedef edm::Association<reco::VertexCollection> CandToVertex;

  explicit Run3ScoutingParticleToPackedCandidateProducer(const edm::ParameterSet&);
  ~Run3ScoutingParticleToPackedCandidateProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::Event&, const edm::EventSetup&) override;

  const edm::EDGetTokenT<std::vector<Run3ScoutingParticle>> particleToken_;
  const edm::EDGetTokenT<reco::VertexCollection> vertexToken_;
  const edm::EDGetTokenT<reco::TrackCollection> trackToken_;
  const edm::ESGetToken<HepPDT::ParticleDataTable, edm::DefaultRecord> pdtToken_;
  const bool useCHS_;
  const int covarianceVersion_;
  const int covarianceSchema_;
  const bool useImprovedVertexAssociation_;
  const double maxDzForPrimaryAssignment_;
  const double maxDzSigForPrimaryAssignment_;
  const bool useTrackMatchedVertexAssociation_;
  // Optional: the scouting vertices in ONLINE order, when "vertices" is a
  // re-sorted copy (ScoutingPrimaryVertexSorter). particle.dz()/dzsig() are
  // measured against the ONLINE vertex 0 and particle.vertex() indexes the
  // online order, so both are translated through this collection.
  const bool useDzReferenceVertices_;
  edm::EDGetTokenT<reco::VertexCollection> dzReferenceVertexToken_;
};

Run3ScoutingParticleToPackedCandidateProducer::Run3ScoutingParticleToPackedCandidateProducer(
    const edm::ParameterSet& iConfig)
    : particleToken_(consumes<std::vector<Run3ScoutingParticle>>(iConfig.getParameter<edm::InputTag>("src"))),
      vertexToken_(consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("vertices"))),
      trackToken_(consumes<reco::TrackCollection>(iConfig.getParameter<edm::InputTag>("tracks"))),
      pdtToken_(esConsumes<HepPDT::ParticleDataTable, edm::DefaultRecord>()),
      useCHS_(iConfig.getParameter<bool>("CHS")),
      covarianceVersion_(iConfig.getParameter<int>("covarianceVersion")),
      covarianceSchema_(iConfig.getParameter<int>("covarianceSchema")),
      useImprovedVertexAssociation_(iConfig.getParameter<bool>("useImprovedVertexAssociation")),
      maxDzForPrimaryAssignment_(iConfig.getParameter<double>("maxDzForPrimaryAssignment")),
      maxDzSigForPrimaryAssignment_(iConfig.getParameter<double>("maxDzSigForPrimaryAssignment")),
      useTrackMatchedVertexAssociation_(iConfig.getParameter<bool>("useTrackMatchedVertexAssociation")),
      useDzReferenceVertices_(!iConfig.getParameter<edm::InputTag>("dzReferenceVertices").label().empty()) {
  if (useDzReferenceVertices_)
    dzReferenceVertexToken_ =
        consumes<reco::VertexCollection>(iConfig.getParameter<edm::InputTag>("dzReferenceVertices"));
  produces<reco::PFCandidateCollection>("recoCands");
  produces<pat::PackedCandidateCollection>();
  produces<edm::Association<pat::PackedCandidateCollection>>();
  produces<edm::ValueMap<int>>("quality");
  produces<edm::ValueMap<int>>("vtxass");
  produces<CandToVertex>("vtxass");
  // Index of each surviving candidate in the INPUT Run3ScoutingParticle
  // collection ("src"). Lets any two producer instances that share the same
  // "src" (e.g. this instance and a CHS-filtering or vertex-association
  // variant clone) match up candidates by physical-particle identity even
  // when one instance drops or reorders relative to the other -- see
  // ScoutingPuppiWeightedPackedCandidateProducer.cc, which needs this to
  // embed a PUPPI weight (computed against one instance's recoCands) into a
  // DIFFERENT instance's candidates (e.g. the CHS subset) correctly.
  produces<edm::ValueMap<int>>("origIdx");
  // Study diagnostics (added 2026-08-13, following up on the ScoutingPuppi
  // Calibration low-pT b/tau-jet efficiency mitigation study): dzToPV/
  // dzSigToPV are the NEAREST vertex's dz/significance found by the
  // improved-vertex-association search below, BEFORE the maxDzForPrimary
  // Assignment_/maxDzSigForPrimaryAssignment_ window decides pass/fail --
  // i.e. these reflect the raw measurement regardless of the PV/PU
  // classification outcome, unlike the "dz" local variable (only updated
  // when the window passes). runnerUpDzSig is the SECOND-best vertex's
  // significance, so (runnerUpDzSig - dzSigToPV) is a "how close was this
  // call" margin -- e.g. to test whether a candidate landing in the PU
  // tier was a genuine, unambiguous match to a pileup vertex or a close
  // call against the leading vertex. NaN when useImprovedVertexAssociation_
  // is off, the candidate is neutral, or fewer than 2 vertices exist.
  produces<edm::ValueMap<float>>("dzToPV");
  produces<edm::ValueMap<float>>("dzSigToPV");
  produces<edm::ValueMap<float>>("runnerUpDzSig");
}

void Run3ScoutingParticleToPackedCandidateProducer::produce(edm::Event& iEvent, const edm::EventSetup& iSetup) {
  auto outputReco = std::make_unique<reco::PFCandidateCollection>();
  auto output = std::make_unique<pat::PackedCandidateCollection>();

  const auto& pdt = iSetup.getData(pdtToken_);
  const auto& particles = iEvent.get(particleToken_);

  auto verticesHandle = iEvent.getHandle(vertexToken_);
  const auto& vertices = *verticesHandle;
  reco::VertexRefProd vertexRefProd(verticesHandle);

  // z of the vertex particle.dz() is measured against, and online index ->
  // index in "vertices" (identity unless dzReferenceVertices is set)
  math::XYZPoint dzReferencePos = vertices.empty() ? math::XYZPoint(0, 0, 0) : vertices[0].position();
  std::vector<int> onlineToVertexIdx(vertices.size());
  std::iota(onlineToVertexIdx.begin(), onlineToVertexIdx.end(), 0);
  if (useDzReferenceVertices_) {
    const auto& online = iEvent.get(dzReferenceVertexToken_);
    if (!online.empty())
      dzReferencePos = online[0].position();
    onlineToVertexIdx.assign(online.size(), -1);
    for (size_t io = 0; io < online.size(); ++io) {
      for (size_t iv = 0; iv < vertices.size(); ++iv) {
        if (vertices[iv].position() == online[io].position()) {
          onlineToVertexIdx[io] = static_cast<int>(iv);
          break;
        }
      }
    }
  }
  const double dzReferenceZ = dzReferencePos.z();

  edm::Handle<reco::TrackCollection> trackHandle;
  iEvent.getByToken(trackToken_, trackHandle);
  const auto& tracks = *trackHandle.product();
  std::vector<int> mappingTk(tracks.size(), -1);

  // Build a "used" flag so each reco::Track is matched at most once
  std::vector<bool> trackUsed(tracks.size(), false);

  output->reserve(particles.size());
  std::vector<int> mapping;
  mapping.reserve(particles.size());
  std::vector<int> vtx_ass;
  std::vector<int> qual;
  std::vector<int> origIdxVector;
  std::vector<int> pfToPVVector;
  std::vector<float> dzToPVVector;
  std::vector<float> dzSigToPVVector;
  std::vector<float> runnerUpDzSigVector;

  for (unsigned int ic = 0, nc = particles.size(); ic < nc; ++ic) {
	  const auto& particle = particles[ic];
  //for (const auto& particle : particles) {
    // CHS drop decision is made further down, AFTER vtxIdx is finalized (see
    // the "if (useCHS_ && vtxIdx > 0) continue;" below) -- it must use the
    // SAME vtxIdx the improved/track-matched vertex association computes,
    // not the raw particle.vertex() online proxy, since that proxy is the
    // exact quantity the PUPPI studies found unreliable for charged
    // candidates (see the long comment on useImprovedVertexAssociation_'s
    // use below). Deciding CHS here, before that recomputation, would keep
    // CHS on the broken proxy even when useImprovedVertexAssociation_/
    // useTrackMatchedVertexAssociation_ are enabled.

    int pdgId = particle.pdgId();
    // same convention as pat::PackedCandidate::charge(): pdgId 211 has charge +1, while the leptons with
    // positive pdgId have charge -1 (11 = electron, 13 = muon)
    int charge = 0;
    switch (std::abs(pdgId)) {
      case 211:
        charge = (pdgId > 0) - (pdgId < 0);
        break;
      case 11:
      case 13:
        charge = (pdgId < 0) - (pdgId > 0);
        break;
      default:
        break;
    }

    const HepPDT::ParticleData* pdtData = pdt.particle(HepPDT::ParticleID(particle.pdgId()));
    if (!pdtData) {
      continue;
    }
    float mass = pdtData->mass().value();

    // Index this candidate will occupy in the output collections. Particles can
    // be skipped (CHS pileup drop, unknown PDG id) so this differs from ic.
    const int outIdx = static_cast<int>(output->size());

    reco::PFCandidate::ParticleType particleType = reco::PFCandidate::ParticleType::X;
    switch(std::abs(pdgId)) {
      case 211: // charge hadron
        particleType = reco::PFCandidate::ParticleType::h;
        break;
      case 11: // electron
        particleType = reco::PFCandidate::ParticleType::e;
        break;
      case 13: // muon
        particleType = reco::PFCandidate::ParticleType::mu;
        break;
      case 22: // gamma
        particleType = reco::PFCandidate::ParticleType::gamma;
        break;
      case 130: // neutral hadron
        particleType = reco::PFCandidate::ParticleType::h0;
        break;
      case 1: // HF hadron
        particleType = reco::PFCandidate::ParticleType::h_HF;
        break;
      case 2: // HF em
        particleType = reco::PFCandidate::ParticleType::egamma_HF;
        break;
      case 0:
      default:
        particleType = reco::PFCandidate::ParticleType::X;
        break;
    }



    float pt = particle.pt();
    float eta = particle.eta();
    float phi = particle.phi();
    float px = pt * std::cos(phi);
    float py = pt * std::sin(phi);
    float pz = pt * std::sinh(eta);
    float energy = std::sqrt(px * px + py * py + pz * pz + mass * mass);
    math::XYZTLorentzVector p4(px, py, pz, energy);

    bool relativeTrackVars = particle.relative_trk_vars();
    float trkPt = relativeTrackVars ? particle.trk_pt() + particle.pt() : particle.trk_pt();
    float trkEta = relativeTrackVars ? particle.trk_eta() + particle.eta() : particle.trk_eta();
    float trkPhi = relativeTrackVars ? particle.trk_phi() + particle.phi() : particle.trk_phi();

    // Find a kinematically-matched reco::Track early, before deciding vtxIdx,
    // so a confident match (if any) can be used below for genuine per-vertex
    // dz/dxy via tracks[matchedTrackIdx].dz(Point)/.dxy(Point) -- exact
    // analytic closest-approach formulas (DataFormats/TrackReco/TrackBase.h),
    // depending on the vertex's full (x,y,z) position -- instead of
    // approximating from particle.dz() by a z-only shift. The track-detail
    // embedding block further down reuses this same search result rather
    // than repeating it.
    bool eligibleForTrackMatch =
        (pdgId != 22 && pdgId != 130 && pdgId != 2 && pdgId != 1 && trkPt > 0);
    int matchedTrackIdx = -1;
    float matchedTrackMetric = 999.f;
    if (eligibleForTrackMatch) {
      for (size_t iTk = 0; iTk < tracks.size(); ++iTk) {
        if (trackUsed[iTk])
          continue;
        const auto& tk = tracks[iTk];
        float dEta = trkEta - tk.eta();
        float dPhi = reco::deltaPhi(trkPhi, tk.phi());
        float dR2 = dEta * dEta + dPhi * dPhi;
        float dPtRel = std::abs(trkPt - tk.pt()) / trkPt;
        float metric = dR2 + dPtRel * dPtRel;
        if (metric < matchedTrackMetric) {
          matchedTrackMetric = metric;
          matchedTrackIdx = static_cast<int>(iTk);
        }
      }
    }
    constexpr float kTrackMatchMaxMetric = 0.01f;
    bool hasConfidentTrackMatch = (matchedTrackIdx >= 0 && matchedTrackMetric < kTrackMatchMaxMetric);

    int vtxIdx = particle.vertex();
    // Neutral candidates carry online index 0 by convention (no vertex
    // information), i.e. "the signal vertex" -- keep them on vertex 0 of the
    // re-sorted collection rather than following the online vertex 0, which
    // would make CHS drop every neutral in events where vertex 0 changed.
    if (useDzReferenceVertices_ && charge != 0 && vtxIdx >= 0)
      vtxIdx = static_cast<size_t>(vtxIdx) < onlineToVertexIdx.size() ? onlineToVertexIdx[vtxIdx] : -1;
    float dxy = particle.dxy();
    float dz = particle.dz();
    // true once dz (and, with a track match, dxy) is recomputed against the
    // assigned vertex below; until then both refer to the online vertex 0
    bool ipRelativeToAssignedVertex = false;
    float dzToPVOut = std::numeric_limits<float>::quiet_NaN();
    float dzSigToPVOut = std::numeric_limits<float>::quiet_NaN();
    float runnerUpDzSigOut = std::numeric_limits<float>::quiet_NaN();

    if (useImprovedVertexAssociation_ && charge != 0 && trkPt > 0 && !vertices.empty()) {
      // particle.vertex() is essentially unusable for charged candidates: at HLT
      // (HLTScoutingPFProducer.cc) it comes from a 100-micron 3D-position match
      // between the PF candidate's *stored* vertex point and the scouting vertex
      // positions. For charged candidates that stored point is the track's helix
      // reference point near the beamline (set in PFAlgo.cc), which essentially
      // never coincides with a reconstructed vertex position -- so the large
      // majority of charged candidates end up with vertex()<0 ("unassociated")
      // regardless of their true origin, not because of any real dz-based
      // incompatibility with the leading vertex. particle.dz()/dzsig(), by
      // contrast, ARE a genuine trk->dz() against vertex 0 (see
      // HLTScoutingPFProducer.cc), so redo a proper nearest-vertex-in-dz search
      // here instead of trusting vertex().
      if (useTrackMatchedVertexAssociation_ && hasConfidentTrackMatch) {
        // tracks[matchedTrackIdx] is a full reco::Track (pat::makeRecoTrack,
        // built by Run3ScoutingTrackToRecoTrackProducer from the same
        // underlying track, with its own reference point/momentum/
        // covariance), so .dz(Point)/.dxy(Point) give a genuine per-vertex
        // impact parameter honoring the vertex's x/y position too, not just
        // its z -- unlike the linear z-shift approximation below, and the
        // same calculation offline PrimaryVertexAssignment-style code
        // performs, just reusing the persisted track covariance for the
        // error rather than a fresh refit.
        const auto& matchedTrack = tracks[matchedTrackIdx];
        double trackDzError = matchedTrack.dzError();
        if (trackDzError > 0.0 && std::isfinite(trackDzError)) {
          double bestDist = std::numeric_limits<double>::max();
          double secondBestDist = std::numeric_limits<double>::max();
          int bestVtx = -1;
          double bestDz = 0.0;
          double bestDzE = 0.0;
          for (size_t iv = 0; iv < vertices.size(); ++iv) {
            double dzI = matchedTrack.dz(vertices[iv].position());
            double dzE = std::hypot(trackDzError, static_cast<double>(vertices[iv].zError()));
            double dist = (dzI / dzE) * (dzI / dzE);
            if (dist < bestDist) {
              secondBestDist = bestDist;
              bestDist = dist;
              bestVtx = static_cast<int>(iv);
              bestDz = dzI;
              bestDzE = dzE;
            } else if (dist < secondBestDist) {
              secondBestDist = dist;
            }
          }
          if (bestVtx >= 0) {
            dzToPVOut = static_cast<float>(bestDz);
            dzSigToPVOut = static_cast<float>(std::sqrt(bestDist));
          }
          if (secondBestDist < std::numeric_limits<double>::max()) {
            runnerUpDzSigOut = static_cast<float>(std::sqrt(secondBestDist));
          }
          if (bestVtx >= 0 && std::abs(bestDz) < maxDzForPrimaryAssignment_ &&
              std::abs(bestDz) / bestDzE < maxDzSigForPrimaryAssignment_) {
            vtxIdx = bestVtx;
            dz = static_cast<float>(bestDz);
            dxy = static_cast<float>(matchedTrack.dxy(vertices[bestVtx].position()));
            ipRelativeToAssignedVertex = true;
          } else {
            vtxIdx = -1;
          }
        } else {
          vtxIdx = -1;
        }
      } else {
        // Fallback used whenever useTrackMatchedVertexAssociation_ is off, or
        // no confident track match was found for this particle: approximate
        // dz to a vertex other than 0 the same way pat::PackedCandidate::
        // dz(ipv) itself approximates dz to a vertex it wasn't packed
        // against -- shifting by the Delta_z between vertex positions --
        // mirroring CommonTools/RecoAlgos/PrimaryVertexAssignment's dz+dzSig
        // window test.
        float dzSig0 = particle.dzsig();
        double dzError0 = (dzSig0 != 0.f) ? std::abs(static_cast<double>(dz) / static_cast<double>(dzSig0)) : 0.0;
        if (dzError0 > 0.0) {
          double bestDist = std::numeric_limits<double>::max();
          double secondBestDist = std::numeric_limits<double>::max();
          int bestVtx = -1;
          double bestDz = 0.0;
          double bestDzE = 0.0;
          for (size_t iv = 0; iv < vertices.size(); ++iv) {
            double dzI = static_cast<double>(dz) - (vertices[iv].position().z() - dzReferenceZ);
            double dzE = std::hypot(dzError0, static_cast<double>(vertices[iv].zError()));
            double dist = (dzI / dzE) * (dzI / dzE);
            if (dist < bestDist) {
              secondBestDist = bestDist;
              bestDist = dist;
              bestVtx = static_cast<int>(iv);
              bestDz = dzI;
              bestDzE = dzE;
            } else if (dist < secondBestDist) {
              secondBestDist = dist;
            }
          }
          if (bestVtx >= 0) {
            dzToPVOut = static_cast<float>(bestDz);
            dzSigToPVOut = static_cast<float>(std::sqrt(bestDist));
          }
          if (secondBestDist < std::numeric_limits<double>::max()) {
            runnerUpDzSigOut = static_cast<float>(std::sqrt(secondBestDist));
          }
          if (bestVtx >= 0 && std::abs(bestDz) < maxDzForPrimaryAssignment_ &&
              std::abs(bestDz) / bestDzE < maxDzSigForPrimaryAssignment_) {
            vtxIdx = bestVtx;
            dz = static_cast<float>(bestDz);
            ipRelativeToAssignedVertex = true;
          } else {
            vtxIdx = -1;
          }
        }
      }
    }

    // CHS drop decision, using the FINAL vtxIdx (raw particle.vertex() when
    // useImprovedVertexAssociation_ is off -- unchanged behavior for existing
    // CHS users -- or the fixed dz/track-matched association when it's on).
    if (useCHS_ && vtxIdx > 0) {
      continue;
    }

    pfToPVVector.push_back(vtxIdx);
    dzToPVVector.push_back(dzToPVOut);
    dzSigToPVVector.push_back(dzSigToPVOut);
    runnerUpDzSigVector.push_back(runnerUpDzSigOut);

    reco::VertexRef::key_type pvKey = 0;
    if (vtxIdx >= 0 && static_cast<size_t>(vtxIdx) < vertices.size()) {
      pvKey = static_cast<reco::VertexRef::key_type>(vtxIdx);
    }

    math::XYZPoint pvPos(0, 0, 0);
    if (pvKey < vertices.size()) {
      pvPos = vertices[pvKey].position();
    }

    float sinPhi = std::sin(phi);
    float cosPhi = std::cos(phi);

    // Reference point = the vertex dxy/dz are measured from + (dxy, dz). For a
    // charged candidate whose impact parameters were not recomputed above
    // (no improved association, or no vertex passed the dz window) they are
    // still the stored ones, measured from the ONLINE vertex 0, so start from
    // that vertex: starting from vertices[pvKey] would displace the track by
    // the distance between the two vertices whenever they differ (online
    // vertex index > 0, or a re-sorted vertex 0 with dzReferenceVertices),
    // and PackedCandidate::dz()/the pseudo-track would inherit the offset.
    // Neutrals (no impact parameters) stay at their vertex.
    const math::XYZPoint& ipOrigin = (charge != 0 && !ipRelativeToAssignedVertex) ? dzReferencePos : pvPos;
    math::XYZPoint vtxPos(ipOrigin.X() - dxy * sinPhi, ipOrigin.Y() + dxy * cosPhi, ipOrigin.Z() + dz);

    reco::PFCandidate pfCand(charge, p4, particleType);
    pfCand.setVertex(vtxPos);

    pat::PackedCandidate cand(p4, vtxPos, trkPt, trkEta, trkPhi, particle.pdgId(), vertexRefProd, pvKey);

    // Set lost inner hits
    pat::PackedCandidate::LostInnerHits lostHits = pat::PackedCandidate::noLostInnerHits;
    uint8_t scoutingLostHits = particle.lostInnerHits();
    if (scoutingLostHits == 0) {
      lostHits = pat::PackedCandidate::noLostInnerHits;
    } else if (scoutingLostHits == 1) {
      lostHits = pat::PackedCandidate::oneLostInnerHit;
    } else if (scoutingLostHits >= 2) {
      lostHits = pat::PackedCandidate::moreLostInnerHits;
    }
    cand.setLostInnerHits(lostHits);

    // Set track quality
    int quality = particle.quality();
    bool highPurity = (quality & 4);
    cand.setTrackHighPurity(highPurity);

    // Set PV association quality
    if (vtxIdx == 0) {
      cand.setAssociationQuality(pat::PackedCandidate::UsedInFitTight);
    } else if (vtxIdx > 0) {
      cand.setAssociationQuality(pat::PackedCandidate::CompatibilityDz);
    } else {
      cand.setAssociationQuality(pat::PackedCandidate::NotReconstructedPrimary);
    }


    // Match charged candidates to reco::Tracks and embed track details.
    // Reuses the search already performed above (matchedTrackIdx/
    // matchedTrackMetric/hasConfidentTrackMatch), rather than repeating it.
    if (eligibleForTrackMatch) {
      if (hasConfidentTrackMatch) {
        reco::TrackRef trackRef(trackHandle, matchedTrackIdx);
        pfCand.setTrackRef(trackRef);
        cand.setTrackProperties(tracks[matchedTrackIdx], covarianceSchema_, covarianceVersion_);
        trackUsed[matchedTrackIdx] = true;
      }

      if (pfCand.trackRef().isNonnull() && pfCand.trackRef().id() == trackHandle.id()) {
          mappingTk[pfCand.trackRef().key()] = outIdx;
      }

    }

    mapping.push_back(outIdx);
    outputReco->push_back(pfCand);
    output->push_back(cand);
    qual.push_back(cand.hasTrackDetails() ? cand.pseudoTrack().qualityMask() : (1 << reco::TrackBase::loose));
    vtx_ass.push_back(cand.pvAssociationQuality());
    origIdxVector.push_back(static_cast<int>(ic));
  }

  auto pfHandle = iEvent.put(std::move(outputReco), "recoCands");
  assert(mapping.size() == pfHandle->size());
  auto oh = iEvent.put(std::move(output));
  auto pf2pc = std::make_unique<edm::Association<pat::PackedCandidateCollection>>(oh);
  edm::Association<pat::PackedCandidateCollection>::Filler pf2pcFiller(*pf2pc);
  pf2pcFiller.insert(pfHandle, mapping.begin(), mapping.end());
  pf2pcFiller.insert(trackHandle, mappingTk.begin(), mappingTk.end());

  pf2pcFiller.fill();
  iEvent.put(std::move(pf2pc));

  std::unique_ptr<edm::ValueMap<int>> quality_VM(new edm::ValueMap<int>());
  edm::ValueMap<int>::Filler filler_quality(*quality_VM);
  filler_quality.insert(pfHandle, qual.begin(), qual.end());
  filler_quality.fill();
  iEvent.put(std::move(quality_VM), "quality");

  std::unique_ptr<edm::ValueMap<int>> origIdx_VM(new edm::ValueMap<int>());
  edm::ValueMap<int>::Filler filler_origIdx(*origIdx_VM);
  filler_origIdx.insert(pfHandle, origIdxVector.begin(), origIdxVector.end());
  filler_origIdx.fill();
  iEvent.put(std::move(origIdx_VM), "origIdx");

  std::unique_ptr<edm::ValueMap<int>> vtx_ass_VM(new edm::ValueMap<int>());
  edm::ValueMap<int>::Filler filler_vtx_ass(*vtx_ass_VM);
  filler_vtx_ass.insert(pfHandle, vtx_ass.begin(), vtx_ass.end());
  filler_vtx_ass.fill();
  iEvent.put(std::move(vtx_ass_VM), "vtxass");  

  std::unique_ptr<CandToVertex> pfCandToOriginalVertexOutput(new CandToVertex(vertexRefProd));
  CandToVertex::Filler cand2VertexFiller(*pfCandToOriginalVertexOutput);
  cand2VertexFiller.insert(pfHandle, pfToPVVector.begin(), pfToPVVector.end());
  cand2VertexFiller.fill();
  iEvent.put(std::move(pfCandToOriginalVertexOutput), "vtxass");

  std::unique_ptr<edm::ValueMap<float>> dzToPV_VM(new edm::ValueMap<float>());
  edm::ValueMap<float>::Filler filler_dzToPV(*dzToPV_VM);
  filler_dzToPV.insert(pfHandle, dzToPVVector.begin(), dzToPVVector.end());
  filler_dzToPV.fill();
  iEvent.put(std::move(dzToPV_VM), "dzToPV");

  std::unique_ptr<edm::ValueMap<float>> dzSigToPV_VM(new edm::ValueMap<float>());
  edm::ValueMap<float>::Filler filler_dzSigToPV(*dzSigToPV_VM);
  filler_dzSigToPV.insert(pfHandle, dzSigToPVVector.begin(), dzSigToPVVector.end());
  filler_dzSigToPV.fill();
  iEvent.put(std::move(dzSigToPV_VM), "dzSigToPV");

  std::unique_ptr<edm::ValueMap<float>> runnerUpDzSig_VM(new edm::ValueMap<float>());
  edm::ValueMap<float>::Filler filler_runnerUpDzSig(*runnerUpDzSig_VM);
  filler_runnerUpDzSig.insert(pfHandle, runnerUpDzSigVector.begin(), runnerUpDzSigVector.end());
  filler_runnerUpDzSig.fill();
  iEvent.put(std::move(runnerUpDzSig_VM), "runnerUpDzSig");
}

void Run3ScoutingParticleToPackedCandidateProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("hltScoutingPFPacker"))
      ->setComment("Input scouting particle collection");
  desc.add<edm::InputTag>("vertices", edm::InputTag("offlineSlimmedPrimaryVertices"))
      ->setComment("Input vertex collection for vertex references");
  desc.add<edm::InputTag>("tracks", edm::InputTag("scoutingTracks"))
      ->setComment("Input reco::Track collection for embedding track details");
  desc.add<bool>("CHS", false)->setComment("Apply Charged Hadron Subtraction (skip vtx > 0)");
  desc.add<int>("covarianceVersion", 1)->setComment("Covariance parameterization version (0=Phase0, 1=Phase1)");
  desc.add<int>("covarianceSchema", 520)->setComment("Covariance packing schema");
  desc.add<bool>("useImprovedVertexAssociation", false)
      ->setComment(
          "Default off, existing consumers unaffected. When true, ignore particle.vertex() for charged "
          "candidates (see comment at its use in produce()) and instead redo a nearest-vertex-in-dz search "
          "from particle.dz()/dzsig(), mirroring CommonTools/RecoAlgos/PrimaryVertexAssignment's dz+dzSig "
          "window test.");
  desc.add<double>("maxDzForPrimaryAssignment", 0.1)
      ->setComment("cm; only used if useImprovedVertexAssociation=True. Matches PrimaryVertexAssignment default.");
  desc.add<double>("maxDzSigForPrimaryAssignment", 5.0)
      ->setComment("only used if useImprovedVertexAssociation=True. Matches PrimaryVertexAssignment default.");
  desc.add<bool>("useTrackMatchedVertexAssociation", false)
      ->setComment(
          "Default off. Only has an effect when useImprovedVertexAssociation=True. When true, for "
          "charged candidates with a confident kinematic match to a 'tracks' entry, use that "
          "reco::Track's own dz(Point)/dxy(Point)/dzError() for the nearest-vertex-in-dz search "
          "(genuine, x/y/z-dependent impact parameter) instead of approximating dz to a vertex "
          "other than 0 with a z-only linear shift. Falls back to the linear-shift approximation "
          "when no confident match exists.");
  desc.add<edm::InputTag>("dzReferenceVertices", edm::InputTag(""))
      ->setComment(
          "Optional. Set to the scouting vertices in ONLINE order when 'vertices' is a re-sorted copy "
          "(ScoutingPrimaryVertexSorter): particle.dz() is then shifted relative to the online vertex 0 "
          "and particle.vertex() indices are translated into the sorted collection. Empty = 'vertices' "
          "is in online order.");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(Run3ScoutingParticleToPackedCandidateProducer);

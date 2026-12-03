#ifndef PhysicsTools_PatFromScouting_ScoutingVertexAssociation_h
#define PhysicsTools_PatFromScouting_ScoutingVertexAssociation_h

/**
 * Track matching and vertex association of Run3ScoutingParticles, shared by
 * Run3ScoutingParticleToPackedCandidateProducer (vertex association of the
 * candidates) and ScoutingPrimaryVertexSorter (vertex scores), which must
 * associate the particles in exactly the same way.
 */

#include <cmath>
#include <limits>
#include <vector>

#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/Scouting/interface/Run3ScoutingParticle.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"

namespace scoutingvtx {

  // track pt/eta/phi of a scouting particle, also when stored relative to the particle's
  struct TrackKinematics {
    float pt, eta, phi;
  };

  inline TrackKinematics trackKinematics(const Run3ScoutingParticle& particle) {
    if (particle.relative_trk_vars())
      return {
          particle.trk_pt() + particle.pt(), particle.trk_eta() + particle.eta(), particle.trk_phi() + particle.phi()};
    return {particle.trk_pt(), particle.trk_eta(), particle.trk_phi()};
  }

  // Greedy kinematic match to a not yet used reco::Track: the track with the smallest
  // dEta^2 + dPhi^2 + (dpT/pT)^2. Accepted, and its track marked as used, if that is below 0.01.
  // Returns the index of the accepted track, or -1.
  inline int matchTrack(const TrackKinematics& trk, const reco::TrackCollection& tracks, std::vector<bool>& trackUsed) {
    constexpr float kMaxMetric = 0.01f;
    int best = -1;
    float bestMetric = 999.f;
    for (size_t iTk = 0; iTk < tracks.size(); ++iTk) {
      if (trackUsed[iTk])
        continue;
      const auto& tk = tracks[iTk];
      const float dEta = trk.eta - tk.eta();
      const float dPhi = reco::deltaPhi(trk.phi, tk.phi());
      const float dPtRel = std::abs(trk.pt - tk.pt()) / trk.pt;
      const float metric = dEta * dEta + dPhi * dPhi + dPtRel * dPtRel;
      if (metric < bestMetric) {
        bestMetric = metric;
        best = static_cast<int>(iTk);
      }
    }
    if (best < 0 || !(bestMetric < kMaxMetric))
      return -1;
    trackUsed[best] = true;
    return best;
  }

  struct DzScan {
    bool valid = false;  // false without a usable dz uncertainty
    int bestVtx = -1;    // vertex nearest in dz significance
    double bestDz = 0.;
    double bestDzError = 0.;
    double bestDzSig2 = std::numeric_limits<double>::max();
    double secondDzSig2 = std::numeric_limits<double>::max();
    double dzSigToVertex0 = std::numeric_limits<double>::quiet_NaN();

    // dz/dz-significance window of CommonTools/RecoAlgos/PrimaryVertexAssignment
    bool passes(double maxDz, double maxDzSig) const {
      return bestVtx >= 0 && std::abs(bestDz) < maxDz && std::abs(bestDz) / bestDzError < maxDzSig;
    }
  };

  // dz significance of a charged particle to every vertex. The dz to a vertex comes from the matched
  // track if there is one (track != nullptr; exact closest approach to the vertex position), else from the
  // stored particle.dz(), measured from the online vertex 0 at z = dzReferenceZ, shifted by the z difference.
  inline DzScan scanVertices(const Run3ScoutingParticle& particle,
                             const reco::Track* track,
                             const reco::VertexCollection& vertices,
                             double dzReferenceZ) {
    DzScan scan;
    const double dz = particle.dz();
    const float dzSig0 = particle.dzsig();
    const double dzError = track ? track->dzError() : (dzSig0 != 0.f ? std::abs(dz / dzSig0) : 0.);
    if (vertices.empty() || !(dzError > 0. && std::isfinite(dzError)))
      return scan;
    scan.valid = true;
    for (size_t iv = 0; iv < vertices.size(); ++iv) {
      const auto& position = vertices[iv].position();
      const double dzI = track ? track->dz(position) : dz - (position.z() - dzReferenceZ);
      const double dzE = std::hypot(dzError, static_cast<double>(vertices[iv].zError()));
      const double dist = (dzI / dzE) * (dzI / dzE);
      if (iv == 0)
        scan.dzSigToVertex0 = std::sqrt(dist);
      if (dist < scan.bestDzSig2) {
        scan.secondDzSig2 = scan.bestDzSig2;
        scan.bestDzSig2 = dist;
        scan.bestVtx = static_cast<int>(iv);
        scan.bestDz = dzI;
        scan.bestDzError = dzE;
      } else if (dist < scan.secondDzSig2) {
        scan.secondDzSig2 = dist;
      }
    }
    return scan;
  }

}  // namespace scoutingvtx

#endif

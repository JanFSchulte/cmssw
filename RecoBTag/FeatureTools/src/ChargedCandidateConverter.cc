#include "RecoBTag/FeatureTools/interface/ChargedCandidateConverter.h"

namespace {
  // categorical particle-type input of the (U)ParT taggers
  float pdgIdToFeature(const int pdgId, const int charge) {
    const int absId = std::abs(pdgId);
    if (absId == 11 and charge != 0)
      return 0;
    if (absId == 13 and charge != 0)
      return 1;
    if (absId == 22 and charge == 0)
      return 2;
    if (absId != 22 and charge == 0 and absId != 1 and absId != 2)
      return 3;
    if (absId != 11 and absId != 13 and charge != 0)
      return 4;
    if (charge == 0 and absId == 1)
      return 5;
    if (charge == 0 and absId == 2)
      return 6;
    return 7;
  }
}  // namespace

namespace btagbtvdeep {

  void packedCandidateToFeatures(const pat::PackedCandidate* c_pf,
                                 const pat::Jet& jet,
                                 const TrackInfoBuilder& track_info,
                                 const bool isWeightedJet,
                                 const float drminpfcandsv,
                                 const float jetR,
                                 const float puppiw,
                                 ChargedCandidateFeatures& c_pf_features,
                                 const bool flip,
                                 const float distminpfcandsv) {
    commonCandidateToFeatures(
        c_pf, jet, track_info, isWeightedJet, drminpfcandsv, jetR, puppiw, c_pf_features, flip, distminpfcandsv);

    c_pf_features.vtx_ass = c_pf->pvAssociationQuality();

    c_pf_features.puppiw = puppiw;
    c_pf_features.charge = c_pf->charge();

    c_pf_features.CaloFrac = c_pf->caloFraction();
    c_pf_features.HadFrac = c_pf->hcalFraction();
    c_pf_features.lostInnerHits = catch_infs(c_pf->lostInnerHits(), 2);
    c_pf_features.numberOfPixelHits = catch_infs(c_pf->numberOfPixelHits(), -1);
    c_pf_features.numberOfStripHits = catch_infs(c_pf->stripLayersWithMeasurement(), -1);

    // if PackedCandidate does not have TrackDetails this gives an Exception
    // because unpackCovariance might be called for pseudoTrack/bestTrack
    if (c_pf->hasTrackDetails()) {
      const auto& pseudo_track = c_pf->pseudoTrack();
      c_pf_features.chi2 = catch_infs_and_bound(pseudo_track.normalizedChi2(), 300, -1, 300);
      // this returns the quality enum not a mask.
      c_pf_features.quality = pseudo_track.qualityMask();
    } else {
      // default negative chi2 and loose track if notTrackDetails
      c_pf_features.chi2 = catch_infs_and_bound(-1, 300, -1, 300);
      c_pf_features.quality = (1 << reco::TrackBase::loose);
    }

    c_pf_features.dxy = catch_infs(c_pf->dxy());
    c_pf_features.dz = catch_infs(c_pf->dz());
    c_pf_features.dxysig = c_pf->bestTrack() ? catch_infs(c_pf->dxy() / c_pf->dxyError()) : 0;
    c_pf_features.dzsig = c_pf->bestTrack() ? catch_infs(c_pf->dz() / c_pf->dzError()) : 0;

    c_pf_features.qdotp = c_pf->charge() * c_pf->pt();
    c_pf_features.qoverp = c_pf->charge() / c_pf->pt();
    c_pf_features.tau_signal = 0;

    c_pf_features.pdgID = pdgIdToFeature(c_pf->pdgId(), c_pf->charge());
  }

  void recoCandidateToFeatures(const reco::PFCandidate* c_pf,
                               const reco::Jet& jet,
                               const TrackInfoBuilder& track_info,
                               const bool isWeightedJet,
                               const float drminpfcandsv,
                               const float jetR,
                               const float puppiw,
                               const int pv_ass_quality,
                               const reco::VertexRef& pv,
                               ChargedCandidateFeatures& c_pf_features,
                               const bool flip,
                               const float distminpfcandsv,
                               const bool scouting,
                               const int quality) {
    commonCandidateToFeatures(
        c_pf, jet, track_info, isWeightedJet, drminpfcandsv, jetR, puppiw, c_pf_features, flip, distminpfcandsv);

    c_pf_features.puppiw = puppiw;
    const auto& pseudo_track = (c_pf->bestTrack()) ? *c_pf->bestTrack() : reco::Track();

    if (!scouting) {
      c_pf_features.vtx_ass = vtx_ass_from_pfcand(*c_pf, pv_ass_quality, pv);
      c_pf_features.chi2 = catch_infs_and_bound(std::floor(pseudo_track.normalizedChi2()), 300, -1, 300);
      c_pf_features.quality = quality_from_pfcand(*c_pf);
      return;
    }

    // reco::PFCandidates built from HLT scouting particles: the vertex association quality and the
    // track quality come pre-computed from the scouting conversion (ValueMaps), and the
    // track-related features are filled as for pat::PackedCandidates, with the impact parameters
    // computed with respect to the associated primary vertex.
    c_pf_features.vtx_ass = pv_ass_quality;
    c_pf_features.quality = (quality < 0) ? quality_from_pfcand(*c_pf) : quality;
    c_pf_features.chi2 =
        c_pf->bestTrack() ? catch_infs_and_bound(std::floor(pseudo_track.normalizedChi2()), 300, -1, 300) : -1;
    c_pf_features.charge = c_pf->charge();

    // fixed value used for the scouting UParT inputs
    c_pf_features.lostInnerHits = 2;
    c_pf_features.numberOfPixelHits = catch_infs(pseudo_track.hitPattern().numberOfValidPixelHits(), -1);
    c_pf_features.numberOfStripHits = catch_infs(pseudo_track.hitPattern().stripLayersWithMeasurement(), -1);

    const double dxy = pseudo_track.dxy(pv->position());
    const double dz = pseudo_track.dz(pv->position());
    c_pf_features.dxy = catch_infs(dxy);
    c_pf_features.dz = catch_infs(dz);
    c_pf_features.dxysig = c_pf->bestTrack() ? catch_infs(dxy / c_pf->dxyError()) : 0;
    c_pf_features.dzsig = c_pf->bestTrack() ? catch_infs(dz / c_pf->dzError()) : 0;

    c_pf_features.qdotp = c_pf->charge() * c_pf->pt();
    c_pf_features.qoverp = c_pf->charge() / c_pf->pt();
    c_pf_features.tau_signal = 0;
    c_pf_features.pdgID = pdgIdToFeature(c_pf->pdgId(), c_pf->charge());
  }

}  // namespace btagbtvdeep

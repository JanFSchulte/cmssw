#ifndef CommonTools_PileupAlgos_PUPPI_RECOOBJ_HH
#define CommonTools_PileupAlgos_PUPPI_RECOOBJ_HH

class RecoObj {
public:
  RecoObj()
      : pt(0),
        eta(0),
        phi(0),
        m(0),
        id(0),
        pdgId(-1),
        vtxId(-1),
        trkChi2(0),
        vtxChi2(0),
        time(0),
        depth(0),
        expProb(0),
        expChi2PU(0),
        expChi2(0),
        dZ(0),
        d0(0),
        charge(0),
        puTierRescueWeight(0) {}
  ~RecoObj() {}

  float pt, eta, phi, m, rapidity;  // kinematics
  int id;
  int pdgId;
  int vtxId;          // Vertex Id from Vertex Collection
  float trkChi2;      // Track Chi2
  float vtxChi2;      // Vertex Chi2
  float time, depth;  // Usefule Info
  float expProb;
  float expChi2PU;
  float expChi2;
  float dZ;
  float d0;
  int charge;
  // Per-candidate blend factor in [0,1] for id==2 ("PU-tier") candidates only:
  // 0 (default) reproduces the standard hard weight=0; >0 blends toward the
  // same continuous alpha/chi2-based weight id==0 candidates get, in
  // proportion to independent evidence that this specific hard PU
  // classification may be wrong (e.g. genuine secondary-vertex daughter, or
  // an ambiguous dz-based vertex call) -- see PuppiProducer's
  // usePUTierRescue option. Never touches id_ itself or the PU-reference
  // population used to build the chi2 distribution.
  float puTierRescueWeight;
};
#endif

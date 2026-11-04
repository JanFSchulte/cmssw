/**
 * ScoutingRhoProducer
 *
 * Simple producer that copies the rho value from scouting data
 * to produce it with standard module names expected by downstream code.
 *
 * Optional "scale" (default 1, i.e. a plain copy): multiplies rho by a
 * constant. Used to feed L1FastJet a reduced rho for CHS and PUPPI jets. The
 * AK4PFHLT/AK8PFHLT L1 offset is derived for plain PF jets, while CHS and
 * PUPPI jets only carry a fraction of that pileup energy; the offset is
 * p0 + p1*rho*(1 + p2*log(pT)) with a small p0, so scaling rho scales the
 * subtracted offset by the same factor.
 */

#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"

class ScoutingRhoProducer : public edm::stream::EDProducer<> {
public:
  explicit ScoutingRhoProducer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::Event&, const edm::EventSetup&) override;

  const edm::EDGetTokenT<double> rhoToken_;
  const double scale_;
};

ScoutingRhoProducer::ScoutingRhoProducer(const edm::ParameterSet& iConfig)
    : rhoToken_(consumes<double>(iConfig.getParameter<edm::InputTag>("src"))),
      scale_(iConfig.getParameter<double>("scale")) {
  produces<double>();
}

void ScoutingRhoProducer::produce(edm::Event& iEvent, const edm::EventSetup&) {
  iEvent.put(std::make_unique<double>(scale_ * iEvent.get(rhoToken_)));
}

void ScoutingRhoProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("hltScoutingPFPacker", "rho"));
  desc.add<double>("scale", 1.0)->setComment("Multiplies rho; 1 = plain copy");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(ScoutingRhoProducer);

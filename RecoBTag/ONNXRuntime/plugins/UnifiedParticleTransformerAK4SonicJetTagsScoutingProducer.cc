#include "FWCore/Framework/interface/Frameworkfwd.h"

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"

#include "FWCore/Framework/interface/makeRefToBaseProdFrom.h"

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/StreamID.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/BTauReco/interface/JetTag.h"

#include "DataFormats/BTauReco/interface/UnifiedParticleTransformerAK4TagInfo.h"
#include "DataFormats/BTauReco/interface/UnifiedParticleTransformerAK4Features.h"

#include "HeterogeneousCore/SonicTriton/interface/TritonEDProducer.h"
#include "HeterogeneousCore/SonicTriton/interface/TritonData.h"

#include "RecoBTag/ONNXRuntime/interface/tensor_fillers.h"
#include "RecoBTag/ONNXRuntime/interface/tensor_configs.h"

class UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer : public TritonEDProducer<> {
public:
  explicit UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer(const edm::ParameterSet &);
  ~UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer() override;

  void acquire(edm::Event const &iEvent, edm::EventSetup const &iSetup, Input &iInput) override;

  void produce(edm::Event &iEvent, edm::EventSetup const &iSetup, Output const &iOutput) override;
  static void fillDescriptions(edm::ConfigurationDescriptions &);

private:
  typedef std::vector<reco::UnifiedParticleTransformerAK4TagInfo> TagInfoCollection;
  typedef reco::JetTagCollection JetTagCollection;

  const edm::EDGetTokenT<TagInfoCollection> src_;
  std::vector<std::string> flav_names_;
  std::vector<std::string> input_names_;
  const bool extended_inputs_;

  bool skippedInference_ = false;

  // the scouting models only take 4 real inputs (charged candidates, neutral candidates,
  // vertices, lost tracks) -- the *4Vec groups defined in ScoutingUparT::InputFeatures are unused,
  // matching UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer.cc
  static const std::vector<ScoutingUparT::InputFeatures> active_features_;
};

const std::vector<ScoutingUparT::InputFeatures>
    UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::active_features_{ScoutingUparT::kChargedCandidates,
                                                                                ScoutingUparT::kNeutralCandidates,
                                                                                ScoutingUparT::kVertices,
                                                                                ScoutingUparT::kLostTracks};

UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer(
    const edm::ParameterSet &iConfig)
    : TritonEDProducer<>(iConfig),
      src_(consumes<TagInfoCollection>(iConfig.getParameter<edm::InputTag>("src"))),
      flav_names_(iConfig.getParameter<std::vector<std::string>>("flav_names")),
      input_names_(iConfig.getParameter<std::vector<std::string>>("input_names")),
      extended_inputs_(iConfig.getParameter<bool>("extended_inputs")) {
  if (input_names_.size() != active_features_.size())
    throw cms::Exception("Configuration") << "UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer: expected "
                                          << active_features_.size() << " input_names, got " << input_names_.size();
  // get output names from flav_names
  for (const auto &flav_name : flav_names_) {
    produces<JetTagCollection>(flav_name);
  }
}

UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::~UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer() {
}

void UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::fillDescriptions(
    edm::ConfigurationDescriptions &descriptions) {
  edm::ParameterSetDescription desc;
  TritonClient::fillPSetDescription(desc);
  desc.add<edm::InputTag>("src", edm::InputTag("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos"));
  desc.add<std::vector<std::string>>("input_names", {"input_1", "input_2", "input_3", "input_4"})
      ->setComment("model inputs for charged candidates, neutral candidates, secondary vertices and lost tracks");
  desc.add<std::vector<std::string>>("flav_names", {"probb", "probbb", "probleptonicB", "probc", "probuds", "probg"})
      ->setComment("labels of the model output classes, in output order");
  desc.add<bool>("extended_inputs", false)
      ->setComment(
          "the model takes the extended feature set (30/12/20/23 features per charged candidate/neutral "
          "candidate/SV/lost track) instead of the base one (27/11/18/21)");
  descriptions.addWithDefaultLabel(desc);
}

void UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::acquire(edm::Event const &iEvent,
                                                                        edm::EventSetup const &iSetup,
                                                                        Input &iInput) {
  edm::Handle<TagInfoCollection> tag_infos;
  iEvent.getByToken(src_, tag_infos);
  client_->setBatchSize(tag_infos->size());
  skippedInference_ = false;
  if (tag_infos->empty())
    return;

  // The scouting models have fixed input sizes (32/32/4/8 candidates, see the Triton config.pbtxt in
  // RecoBTag/CombinedScouting/data/models/), so the tensors are always padded to the full accepted size,
  // unlike the non-scouting Sonic producer, which sizes them per event.
  bool any_candidates = false;
  for (unsigned jet_n = 0; jet_n < tag_infos->size(); ++jet_n) {
    const auto &features = ((*tag_infos)[jet_n]).features();
    if (!features.c_pf_features.empty() || !features.n_pf_features.empty() || !features.sv_features.empty() ||
        !features.lt_features.empty()) {
      any_candidates = true;
      break;
    }
  }

  // If an event has no jet, or all jets have zero n_cpf, n_npf, n_vtx and n_lt, the inference is skipped.
  if (!any_candidates) {
    client_->setBatchSize(0);
    skippedInference_ = true;
    return;
  }

  const unsigned int target_n_cpf = ScoutingUparT::n_cpf_accept;
  const unsigned int target_n_npf = ScoutingUparT::n_npf_accept;
  const unsigned int target_n_vtx = ScoutingUparT::n_sv_accept;
  const unsigned int target_n_lt = ScoutingUparT::n_lt_accept;
  const std::map<ScoutingUparT::InputFeatures, unsigned int> target_n{{ScoutingUparT::kChargedCandidates, target_n_cpf},
                                                                      {ScoutingUparT::kNeutralCandidates, target_n_npf},
                                                                      {ScoutingUparT::kVertices, target_n_vtx},
                                                                      {ScoutingUparT::kLostTracks, target_n_lt}};

  for (const auto ifeature : active_features_) {
    const auto &group_name = input_names_[ifeature];
    auto &input = iInput.at(group_name);
    input.setShape(0, target_n.at(ifeature));
    auto tdata = input.allocate<float>(true);
    for (unsigned jet_n = 0; jet_n < tag_infos->size(); ++jet_n) {
      const auto &taginfo = (*tag_infos)[jet_n];
      const auto &features = taginfo.features();
      auto &vdata = (*tdata)[jet_n];

      if (ifeature == ScoutingUparT::kChargedCandidates)
        ScoutingUparT_tensor_filler(vdata, ifeature, features.c_pf_features, target_n_cpf, extended_inputs_);
      else if (ifeature == ScoutingUparT::kNeutralCandidates)
        ScoutingUparT_tensor_filler(vdata, ifeature, features.n_pf_features, target_n_npf, extended_inputs_);
      else if (ifeature == ScoutingUparT::kVertices)
        ScoutingUparT_tensor_filler(vdata, ifeature, features.sv_features, target_n_vtx, extended_inputs_);
      else if (ifeature == ScoutingUparT::kLostTracks)
        ScoutingUparT_tensor_filler(vdata, ifeature, features.lt_features, target_n_lt, extended_inputs_);
    }
    input.toServer(tdata);
  }
}

void UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer::produce(edm::Event &iEvent,
                                                                        const edm::EventSetup &iSetup,
                                                                        Output const &iOutput) {
  edm::Handle<TagInfoCollection> tag_infos;
  iEvent.getByToken(src_, tag_infos);

  // initialize output collection
  std::vector<std::unique_ptr<JetTagCollection>> output_tags;
  if (!tag_infos->empty()) {
    auto jet_ref = tag_infos->begin()->jet();
    auto ref2prod = edm::makeRefToBaseProdFrom(jet_ref, iEvent);
    for (std::size_t i = 0; i < flav_names_.size(); i++) {
      output_tags.emplace_back(std::make_unique<JetTagCollection>(ref2prod));
    }
  } else {
    for (std::size_t i = 0; i < flav_names_.size(); i++) {
      output_tags.emplace_back(std::make_unique<JetTagCollection>());
    }
  }
  if (!tag_infos->empty()) {
    if (!skippedInference_) {
      const auto &output1 = iOutput.begin()->second;
      const auto &outputs_from_server = output1.fromServer<float>();

      for (unsigned jet_n = 0; jet_n < tag_infos->size(); ++jet_n) {
        const auto &taginfo = (*tag_infos)[jet_n];
        const auto &jet_ref = tag_infos->at(jet_n).jet();

        if (taginfo.features().is_filled) {
          for (std::size_t flav_n = 0; flav_n < flav_names_.size(); flav_n++) {
            (*(output_tags[flav_n]))[jet_ref] = outputs_from_server[jet_n][flav_n];
          }
        } else {
          for (std::size_t flav_n = 0; flav_n < flav_names_.size(); flav_n++) {
            (*(output_tags[flav_n]))[jet_ref] = -1.0;
          }
        }
      }
    } else {
      for (unsigned jet_n = 0; jet_n < tag_infos->size(); ++jet_n) {
        const auto &jet_ref = tag_infos->at(jet_n).jet();
        for (std::size_t flav_n = 0; flav_n < flav_names_.size(); flav_n++) {
          (*(output_tags[flav_n]))[jet_ref] = -1.0;
        }
      }
    }
  }
  // put into the event
  for (std::size_t flav_n = 0; flav_n < flav_names_.size(); ++flav_n) {
    iEvent.put(std::move(output_tags[flav_n]), flav_names_[flav_n]);
  }
}

//define this as a plug-in
DEFINE_FWK_MODULE(UnifiedParticleTransformerAK4SonicJetTagsScoutingProducer);

// UParT AK4 jet tagger for jets built from Run-3 HLT scouting candidates (ONNX Runtime inference).
//
// The scouting models take four fixed-size inputs (charged candidates, neutral candidates, secondary
// vertices, lost tracks; see ScoutingUparT in tensor_configs.h) and return one output vector.
// extended_inputs selects the extended feature set (see ScoutingUparT::N_InputFeaturesExtended).

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"

#include "FWCore/Framework/interface/makeRefToBaseProdFrom.h"

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/BTauReco/interface/JetTag.h"

#include "DataFormats/BTauReco/interface/UnifiedParticleTransformerAK4TagInfo.h"
#include "DataFormats/BTauReco/interface/UnifiedParticleTransformerAK4Features.h"

#include "PhysicsTools/ONNXRuntime/interface/ONNXRuntime.h"

#include "RecoBTag/ONNXRuntime/interface/tensor_fillers.h"
#include "RecoBTag/ONNXRuntime/interface/tensor_configs.h"

using namespace cms::Ort;

class UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer
    : public edm::stream::EDProducer<edm::GlobalCache<ONNXRuntime>> {
public:
  explicit UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer(const edm::ParameterSet&, const ONNXRuntime*);
  ~UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions&);

  static std::unique_ptr<ONNXRuntime> initializeGlobalCache(const edm::ParameterSet&);
  static void globalEndJob(const ONNXRuntime*);

private:
  typedef std::vector<reco::UnifiedParticleTransformerAK4TagInfo> TagInfoCollection;
  typedef reco::JetTagCollection JetTagCollection;

  void produce(edm::Event&, const edm::EventSetup&) override;

  void make_inputs(const btagbtvdeep::UnifiedParticleTransformerAK4Features& features);

  // input groups of the scouting models, in the order of input_names
  static constexpr std::array<ScoutingUparT::InputFeatures, 4> kInputGroups{{ScoutingUparT::kChargedCandidates,
                                                                             ScoutingUparT::kNeutralCandidates,
                                                                             ScoutingUparT::kVertices,
                                                                             ScoutingUparT::kLostTracks}};

  const edm::EDGetTokenT<TagInfoCollection> src_;
  const std::vector<std::string> flav_names_;
  const std::vector<std::string> input_names_;
  const std::vector<std::string> output_names_;
  const bool extended_inputs_;
  std::vector<std::vector<int64_t>> input_shapes_;  // fixed: {1, n_accept, n_features} per input group

  // hold the input data
  FloatArrays data_;
};

UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer(
    const edm::ParameterSet& iConfig, const ONNXRuntime* cache)
    : src_(consumes<TagInfoCollection>(iConfig.getParameter<edm::InputTag>("src"))),
      flav_names_(iConfig.getParameter<std::vector<std::string>>("flav_names")),
      input_names_(iConfig.getParameter<std::vector<std::string>>("input_names")),
      output_names_(iConfig.getParameter<std::vector<std::string>>("output_names")),
      extended_inputs_(iConfig.getParameter<bool>("extended_inputs")) {
  if (input_names_.size() != kInputGroups.size())
    throw cms::Exception("Configuration") << "UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer: expected "
                                          << kInputGroups.size() << " input_names, got " << input_names_.size();
  if (output_names_.size() != 1)
    throw cms::Exception("Configuration")
        << "UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer: expected exactly one output name";
  for (const auto group : kInputGroups)
    input_shapes_.push_back({1,
                             static_cast<int64_t>(ScoutingUparT::N_AcceptedFeatures.at(group)),
                             static_cast<int64_t>(ScoutingUparT::nInputFeatures(group, extended_inputs_))});
  for (const auto& flav_name : flav_names_) {
    produces<JetTagCollection>(flav_name);
  }
}

void UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::fillDescriptions(
    edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("src", edm::InputTag("scoutingPFJetReclusterPFUnifiedParticleTransformerAK4TagInfos"));
  desc.add<std::vector<std::string>>("input_names", {"input_1", "input_2", "input_3", "input_4"})
      ->setComment("model inputs for charged candidates, neutral candidates, secondary vertices and lost tracks");
  desc.add<edm::FileInPath>("model_path", edm::FileInPath("RecoBTag/CombinedScouting/data/model_v3.onnx"));
  desc.add<std::vector<std::string>>("output_names", {"ID_pred"});
  desc.add<std::vector<std::string>>("flav_names", {"probb", "probbb", "probleptonicB", "probc", "probuds", "probg"})
      ->setComment("labels of the model output classes, in output order");
  desc.add<bool>("extended_inputs", false)
      ->setComment(
          "the model takes the extended feature set (30/12/20/23 features per charged candidate/neutral "
          "candidate/SV/lost track) instead of the base one (27/11/18/21)");
  descriptions.addWithDefaultLabel(desc);
}

std::unique_ptr<ONNXRuntime> UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::initializeGlobalCache(
    const edm::ParameterSet& iConfig) {
  return std::make_unique<ONNXRuntime>(iConfig.getParameter<edm::FileInPath>("model_path").fullPath());
}

void UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::globalEndJob(const ONNXRuntime* cache) {}

void UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::produce(edm::Event& iEvent,
                                                                       const edm::EventSetup& iSetup) {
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

  for (unsigned jet_n = 0; jet_n < tag_infos->size(); ++jet_n) {
    const auto& taginfo = (*tag_infos)[jet_n];
    std::vector<float> outputs(flav_names_.size(), -1.0);
    if (taginfo.features().is_filled) {
      make_inputs(taginfo.features());
      outputs = globalCache()->run(input_names_, data_, input_shapes_, output_names_, 1)[0];
      if (outputs.size() != flav_names_.size())
        throw cms::Exception("Configuration")
            << "UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer: the model returns " << outputs.size()
            << " outputs, but " << flav_names_.size() << " flav_names are configured";
    }

    const auto& jet_ref = taginfo.jet();
    for (std::size_t flav_n = 0; flav_n < flav_names_.size(); flav_n++) {
      (*(output_tags[flav_n]))[jet_ref] = outputs[flav_n];
    }
  }

  // put into the event
  for (std::size_t flav_n = 0; flav_n < flav_names_.size(); ++flav_n) {
    iEvent.put(std::move(output_tags[flav_n]), flav_names_[flav_n]);
  }
}

void UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer::make_inputs(
    const btagbtvdeep::UnifiedParticleTransformerAK4Features& features) {
  // zero-padded input tensors of fixed size
  data_.clear();
  for (const auto& shape : input_shapes_)
    data_.emplace_back(shape[1] * shape[2], 0);

  const float* start = nullptr;
  unsigned offset = 0;
  const auto max_c_pf_n = std::min(features.c_pf_features.size(), std::size_t{ScoutingUparT::n_cpf_accept});
  const auto max_n_pf_n = std::min(features.n_pf_features.size(), std::size_t{ScoutingUparT::n_npf_accept});
  const auto max_sv_n = std::min(features.sv_features.size(), std::size_t{ScoutingUparT::n_sv_accept});
  const auto max_lt_n = std::min(features.lt_features.size(), std::size_t{ScoutingUparT::n_lt_accept});

  ScoutingUparT_tensor_filler(
      data_, ScoutingUparT::kChargedCandidates, features.c_pf_features, max_c_pf_n, start, offset, extended_inputs_);
  ScoutingUparT_tensor_filler(
      data_, ScoutingUparT::kNeutralCandidates, features.n_pf_features, max_n_pf_n, start, offset, extended_inputs_);
  ScoutingUparT_tensor_filler(
      data_, ScoutingUparT::kVertices, features.sv_features, max_sv_n, start, offset, extended_inputs_);
  ScoutingUparT_tensor_filler(
      data_, ScoutingUparT::kLostTracks, features.lt_features, max_lt_n, start, offset, extended_inputs_);
}

//define this as a plug-in
DEFINE_FWK_MODULE(UnifiedParticleTransformerAK4ONNXJetTagsScoutingProducer);

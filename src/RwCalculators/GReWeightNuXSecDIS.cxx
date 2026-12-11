#include "RwCalculators/GReWeightNuXSecDIS.hxx"
#include <Framework/Algorithm/AlgConfigPool.h>
#include <Framework/Algorithm/AlgFactory.h>
#include <Framework/Algorithm/AlgId.h>
#include <Framework/EventGen/XSecAlgorithmI.h>
#include <Framework/Interaction/ScatteringType.h>
#include <string>

using namespace genie;
using namespace rew;

GReWeightNuXSecDIS::GReWeightNuXSecDIS()
    : GReWeightModel("genie::rew::GReWeightNuXSecDIS") {
  Initialize();
}
//____________________________________________________________________________
GReWeightNuXSecDIS::GReWeightNuXSecDIS(std::string config)
    : GReWeightModel("genie::rew::GReWeightNuXSecDIS", config) {
  Initialize();
}

bool GReWeightNuXSecDIS::AppliesTo(const EventRecord &event) const {
  return event.Summary()->ProcInfo().ScatteringTypeId() == kScDeepInelastic;
}

double GReWeightNuXSecDIS::CalcWeight(const EventRecord &event) {
  return CalcSimpleWeight(event);
}
XSecAlgorithmI *GReWeightNuXSecDIS::GetXSecAlgorithm(const EventRecord &event) {
  return fXSecModelCCDef;
}

void GReWeightNuXSecDIS::Initialize() {
  AlgConfigPool *pool = AlgConfigPool::Instance();
  Registry *global = pool->GlobalParameterList();
  AlgFactory *algf = AlgFactory::Instance();
  fXSecModelCCDef = GetConfiguredDISModel("DIS-CC", algf, global);
  fXSecModelCC = fXSecModelCCDef;
  fXSecModelNCDef = GetConfiguredDISModel("DIS-NC", algf, global);
  fXSecModelNC = fXSecModelNCDef;
  fXSecModelEMDef = GetConfiguredDISModel("DIS-EM", algf, global);
  fXSecModelEM = fXSecModelEMDef;
}

XSecAlgorithmI *
GReWeightNuXSecDIS::GetConfiguredDISModel(const std::string &process,
                                          AlgFactory *algf, Registry *global) {
  std::string key = "XSecModel@genie::EventGenerator/" + process;

  RgAlg disAlgId = global->GetAlg(key);
  AlgId disId(disAlgId);
#ifdef DEBUG_MESSAGES
  LOG("GReWeightNuXSecDIS", pINFO)
      << "Selected cross-section algorithm: " << disId.Name() << "/"
      << disId.Config();
#endif
  // Instantiate an independently owned cross-section algorithm
  Algorithm *disXSec = algf->AdoptAlgorithm(disId.Name(), disId.Config());

  if (!disXSec) {
    LOG("GReWeightNuXSecDIS", pERROR) << "Could not instantiate " << process;
    return nullptr;
  }

  // Extract the configured DIS model
  RgAlg modelId = disXSec->GetConfig().GetAlg("DISModel");
  AlgId modelAlgId(modelId);
#ifdef DEBUG_MESSAGES
  LOG("GReWeightNuXSecDIS", pINFO)
      << "Selected DIS model: " << modelAlgId.Name() << "/"
      << modelAlgId.Config();
#endif
  // Instantiate the selected model
  Algorithm *model =
      algf->AdoptAlgorithm(modelAlgId.Name(), modelAlgId.Config());

  delete disXSec;

  if (!model) {
    LOG("GReWeightNuXSecDIS", pERROR)
        << "Could not instantiate DIS model for " << process;
    return nullptr;
  }

  // Adopt nested algorithms and configuration
  model->AdoptSubstructure();

  XSecAlgorithmI *xsecModel = dynamic_cast<XSecAlgorithmI *>(model);

  if (!xsecModel) {
    LOG("GReWeightNuXSecDIS", pERROR)
        << "Selected model does not implement XSecAlgorithmI: "
        << modelAlgId.Name();

    delete model;
    return nullptr;
  }

  return xsecModel;
}
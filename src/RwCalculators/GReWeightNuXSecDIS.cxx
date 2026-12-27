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
}
//____________________________________________________________________________
GReWeightNuXSecDIS::GReWeightNuXSecDIS(const std::string &config)
    : GReWeightModel("genie::rew::GReWeightNuXSecDIS", config) {
}

bool GReWeightNuXSecDIS::AppliesTo(const EventRecord &event) const {
  return event.Summary()->ProcInfo().IsDeepInelastic() &&
         (!event.Summary()->ExclTag().IsCharmEvent() || fhandleCharm);
}

double GReWeightNuXSecDIS::CalcWeight(const EventRecord &event) {
  return CalcSimpleWeight(event);
}
XSecAlgorithmI *GReWeightNuXSecDIS::GetXSecAlgorithm(const EventRecord &event) {
  Interaction *interaction = event.Summary();
  if (interaction->ProcInfo().IsWeakCC() ||
      interaction->ProcInfo().IsWeakNC() || interaction->ProcInfo().IsEM())
    return fXSecModel;
  else if (interaction->ExclTag().IsCharmEvent() && fhandleCharm)
    return fXSecModelCharm;
  else if (AppliesTo(event)) {
    SLOG("GReWeightNuXSecDIS", pFATAL)
        << "Could not find XSecAlgorithm for an handled event, aborting";
    gAbortingInErr = true;
    exit(1);
  } else
    return nullptr;
}

void GReWeightNuXSecDIS::LoadConfig() {
  GetParam("IncludeBYCharm", IncludeBYCharm);
#ifdef DEBUG_MESSAGES
  GetConfig().Print(std::cout);
#endif
  AlgConfigPool *pool = AlgConfigPool::Instance();
  Registry *global = pool->GlobalParameterList();
  AlgFactory *algf = AlgFactory::Instance();
  fXSecModelDef = GetConfiguredDISModel("DIS-CC", algf, global);
  fXSecModel = GetConfiguredDISModel("DIS-CC", algf, global);
  fXSecModelReg = new Registry(fXSecModelDef->GetConfig());
  fXSecModelRegDef = new Registry(fXSecModelDef->GetConfig());
#ifdef DEBUG_MESSAGES
  fXSecModelReg->Print(std::cout);
#endif
  std::string key = "XSecModel@genie::EventGenerator/DIS-CC-CHARM";
  AlgId disId(global->GetAlg(key));
  if (disId.Name() == "genie::BYCharmXSec" && IncludeBYCharm) {
    Algorithm *disXSec = algf->AdoptAlgorithm(disId.Name(), disId.Config());
    disXSec->AdoptSubstructure();
    fhandleCharm = true;
    fXSecModelCharm = dynamic_cast<XSecAlgorithmI *>(disXSec);
    fXSecModelCharmDef = dynamic_cast<XSecAlgorithmI *>(disXSec);
    fXSecModelCharmReg = new Registry(fXSecModelCharm->GetConfig());
    fXSecModelCharmRegDef = new Registry(fXSecModelCharm->GetConfig());
#ifdef DEBUG_MESSAGES
    fXSecModelCharmReg->Print(std::cout);
#endif
  }
#ifdef DEBUG_MESSAGES
  SLOG("GReWeightNuXSecDIS", pDEBUG) << "Checking configuration";
#endif
  CheckConfiguration();
}

void GReWeightNuXSecDIS::CheckConfiguration() {
  std::string key = "XSecModel@genie::EventGenerator/";
  RgAlg disAlgIdCC =
      AlgConfigPool::Instance()->GlobalParameterList()->GetAlg(key + "DIS-CC");
  AlgId disIdCC(disAlgIdCC);
  RgAlg disAlgIdNC =
      AlgConfigPool::Instance()->GlobalParameterList()->GetAlg(key + "DIS-NC");
  AlgId disIdNC(disAlgIdNC);
  RgAlg disAlgIdEM =
      AlgConfigPool::Instance()->GlobalParameterList()->GetAlg(key + "DIS-EM");
  AlgId disIdEM(disAlgIdEM);
  if (!(disIdCC.Config() == disIdNC.Config() &&
        disIdCC.Config() == disIdEM.Config())) {
    SLOG("GReWeightNuXSecDIS", pNOTICE)
        << "Tuning configuration can not be handled, DIS-CC, DIS-NC and DIS-EM "
           "have to use the same configuration.";
    gAbortingInErr = true;
    exit(1);
  }
}
XSecAlgorithmI *
GReWeightNuXSecDIS::GetConfiguredDISModel(const std::string &process,
                                          AlgFactory *algf, Registry *global) {
  std::string key = "XSecModel@genie::EventGenerator/" + process;

  RgAlg disAlgId = global->GetAlg(key);
  AlgId disId(disAlgId);
#ifdef DEBUG_MESSAGES
  SLOG("GReWeightNuXSecDIS", pNOTICE)
      << "Selected cross-section algorithm: " << disId.Name() << "/"
      << disId.Config();
#endif
  //  Instantiate an independently owned cross-section algorithm
  Algorithm *disXSec = algf->AdoptAlgorithm(disId.Name(), disId.Config());

  if (!disXSec) {
    SLOG("GReWeightNuXSecDIS", pERROR) << "Could not instantiate " << process;
    return nullptr;
  }

  // Extract the configured DIS model
  RgAlg modelId = disXSec->GetConfig().GetAlg("DISModel");
  AlgId modelAlgId(modelId);
#ifdef DEBUG_MESSAGES
  SLOG("GReWeightNuXSecDIS", pINFO)
      << "Selected DIS model: " << modelAlgId.Name() << "/"
      << modelAlgId.Config();
#endif
  // Instantiate the selected model
  Algorithm *model =
      algf->AdoptAlgorithm(modelAlgId.Name(), modelAlgId.Config());

  delete disXSec;

  if (!model) {
    SLOG("GReWeightNuXSecDIS", pERROR)
        << "Could not instantiate DIS model for " << process;
    return nullptr;
  }

  // Adopt nested algorithms and configuration
  model->AdoptSubstructure();

  XSecAlgorithmI *xsecModel = dynamic_cast<XSecAlgorithmI *>(model);

  if (!xsecModel) {
    SLOG("GReWeightNuXSecDIS", pERROR)
        << "Selected model does not implement XSecAlgorithmI: "
        << modelAlgId.Name();

    delete model;
    return nullptr;
  }

  return xsecModel;
}

void GReWeightNuXSecDIS::Reconfigure() {
  if (fCurrSyst->GetBinaryDial()) {
    std::string p = fCurrSyst->GetPath().size() > 0
                        ? fCurrSyst->GetPath() + "/" + fCurrSyst->GetMainDial()
                        : fCurrSyst->GetMainDial();
    bool val = fCurrSyst->GetCurrentSigma() > 0;
    fXSecModelReg->Set(p, val);
    if (fhandleCharm)
      fXSecModelCharmReg->Set(p, val);
  } else {
    for (std::pair<std::string, double> covEntry : fCurrSyst->GetCovariance()) {
      std::string p = fCurrSyst->GetPath().size() > 0
                          ? fCurrSyst->GetPath() + "/" + covEntry.first
                          : covEntry.first;
      double val = fCurrSyst->GetCurrentSigma() * covEntry.second /
                   fCurrSyst->GetOneSigma();
#ifdef DEBUG_MESSAGES
      SLOG("GReWeightNuXSecDIS", pNOTICE)
          << "Setting path " << p << " to value "
          << fXSecModelRegDef->GetDouble(p) + val;
#endif
      fXSecModelReg->Set(p, fXSecModelRegDef->GetDouble(p) + val);
      if (fhandleCharm)
        fXSecModelCharmReg->Set(p, fXSecModelCharmRegDef->GetDouble(p) + val);
    }
  }
  fXSecModel->Configure(*fXSecModelReg);
  if (fhandleCharm)
    fXSecModelCharm->Configure(*fXSecModelCharmReg);
}

void GReWeightNuXSecDIS::Reset() {
  fXSecModelReg = new Registry(fXSecModelDef->GetConfig());
  fXSecModel->Configure(*fXSecModelReg);
  if (fhandleCharm) {
    fXSecModelCharmReg = new Registry(fXSecModelCharmDef->GetConfig());
    fXSecModelCharm->Configure(*fXSecModelCharmReg);
  }
}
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
  return event.Summary()->ProcInfo().IsDeepInelastic() ||
         (event.Summary()->ExclTag().IsCharmEvent() && fhandleCharm &&
          event.Summary()->ProcInfo().IsDeepInelastic());
}

double GReWeightNuXSecDIS::CalcWeight(const EventRecord &event) {
  return CalcSimpleWeight(event);
}
XSecAlgorithmI *GReWeightNuXSecDIS::GetXSecAlgorithm(const EventRecord &event) {
  Interaction *interaction = event.Summary();
  if (interaction->ProcInfo().IsWeakCC())
    return fXSecModelCC;
  else if (interaction->ProcInfo().IsWeakNC())
    return fXSecModelNC;
  else if (interaction->ProcInfo().IsEM())
    return fXSecModelEM;
  else if (interaction->ExclTag().IsCharmEvent())
    return fXSecModelCharm;
  else if (AppliesTo(event)) {
    LOG("GReWeightNuXSecDIS", pFATAL)
        << "Could not find XSecAlgorithm for an handled event, aborting";
    gAbortingInErr = true;
    exit(1);
  } else
    return nullptr;
}

void GReWeightNuXSecDIS::Initialize() {
  AlgConfigPool *pool = AlgConfigPool::Instance();
  Registry *global = pool->GlobalParameterList();
  AlgFactory *algf = AlgFactory::Instance();
  fXSecModelCCDef = GetConfiguredDISModel("DIS-CC", algf, global);
  fXSecModelCC = GetConfiguredDISModel("DIS-CC", algf, global);
  fXSecModelCCReg = new Registry(fXSecModelCC->GetConfig());
  fXSecModelNCDef = GetConfiguredDISModel("DIS-NC", algf, global);
  fXSecModelNC = GetConfiguredDISModel("DIS-NC", algf, global);
  fXSecModelNCReg = new Registry(fXSecModelNC->GetConfig());
  fXSecModelEMDef = GetConfiguredDISModel("DIS-EM", algf, global);
  fXSecModelEM = GetConfiguredDISModel("DIS-EM", algf, global);
  fXSecModelEMReg = new Registry(fXSecModelEM->GetConfig());

  std::string key = "XSecModel@genie::EventGenerator/DIS-CC-CHARM";
  AlgId disId(global->GetAlg(key));
  if (disId.Name() == "genie::BYCharmXSec") {
    Algorithm *disXSec = algf->AdoptAlgorithm(disId.Name(), disId.Config());
    fhandleCharm = true;
    fXSecModelCharm = dynamic_cast<XSecAlgorithmI *>(disXSec);
    fXSecModelCharmDef = dynamic_cast<XSecAlgorithmI *>(disXSec);
    fXSecModelCharmReg = new Registry(fXSecModelCharm->GetConfig());
  }
}

XSecAlgorithmI *
GReWeightNuXSecDIS::GetConfiguredDISModel(const std::string &process,
                                          AlgFactory *algf, Registry *global) {
  std::string key = "XSecModel@genie::EventGenerator/" + process;

  RgAlg disAlgId = global->GetAlg(key);
  AlgId disId(disAlgId);
  // #ifdef DEBUG_MESSAGES
  LOG("GReWeightNuXSecDIS", pNOTICE)
      << "Selected cross-section algorithm: " << disId.Name() << "/"
      << disId.Config();
  // #endif
  //  Instantiate an independently owned cross-section algorithm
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

void GReWeightNuXSecDIS::Reconfigure() {
  fXSecModelCCReg->Set(
      fCurrSyst->GetPath(),
      fCurrSyst->GetNominalValue() *
          (1 + fCurrSyst->GetCurrentSigma() * fCurrSyst->GetPlusOneSigma()));
  // #ifdef DEBUG_MESSAGES
  LOG("GReWeightNuXSecDIS", pNOTICE)
      << "Setting dial " << fCurrSyst->GetPath() << " to "
      << fCurrSyst->GetNominalValue() *
             (1 + fCurrSyst->GetCurrentSigma() * fCurrSyst->GetPlusOneSigma());
  // #endif
  fXSecModelCC->Configure(*fXSecModelCCReg);

  fXSecModelEMReg->Set(
      fCurrSyst->GetPath(),
      fCurrSyst->GetNominalValue() *
          (1 + fCurrSyst->GetCurrentSigma() * fCurrSyst->GetPlusOneSigma()));
  fXSecModelEM->Configure(*fXSecModelEMReg);

  fXSecModelNCReg->Set(
      fCurrSyst->GetPath(),
      fCurrSyst->GetNominalValue() *
          (1 + fCurrSyst->GetCurrentSigma() * fCurrSyst->GetPlusOneSigma()));
  fXSecModelNC->Configure(*fXSecModelEMReg);
}
void GReWeightNuXSecDIS::InitDial(){
  assert(fXSecModelCCReg->GetDouble(fCurrSyst->GetPath()) ==
             fXSecModelEMReg->GetDouble(fCurrSyst->GetPath()) &&
         fXSecModelCCReg->GetDouble(fCurrSyst->GetPath()) ==
             fXSecModelNCReg->GetDouble(fCurrSyst->GetPath()) &&
         (!fhandleCharm ||
          fXSecModelCCReg->GetDouble(fCurrSyst->GetPath()) ==
              fXSecModelCharmReg->GetDouble(fCurrSyst->GetPath())));
  fCurrSyst->SetNominalValue(fXSecModelCCReg->GetDouble(fCurrSyst->GetPath()));
}
void GReWeightNuXSecDIS::Reset() {
  fXSecModelEMReg = new Registry(fXSecModelEMDef->GetConfig());
  fXSecModelCCReg = new Registry(fXSecModelCCDef->GetConfig());
  fXSecModelNCReg = new Registry(fXSecModelNCDef->GetConfig());
  fXSecModelCharmReg = new Registry(fXSecModelCharmDef->GetConfig());

  fXSecModelNC->Configure(*fXSecModelNCReg);
  fXSecModelEM->Configure(*fXSecModelEMReg);
  fXSecModelCC->Configure(*fXSecModelCCReg);
  fXSecModelCharm->Configure(*fXSecModelCharmReg);
  InitDial();
}
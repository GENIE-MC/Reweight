#ifndef G_REWEIGHT_DIS_H
#define G_REWEIGHT_DIS_H

#include "RwCalculators/GReWeightModel.hxx"
#include "RwFramework/GSystDial.hxx"
#include <Framework/EventGen/EventRecord.h>

namespace genie {

namespace rew {

class GReWeightNuXSecDIS : public GReWeightModel {
public:
  GReWeightNuXSecDIS();
  GReWeightNuXSecDIS(std::string config);
  ~GReWeightNuXSecDIS() = default;
  void Configure(const Registry & /*config*/) {};
  void Configure(std::string /*param_set*/){};
  // implement the GReWeightI interface
  bool AppliesTo(const EventRecord &event) const;
  void Reset(void);
  void Reconfigure(void);
  double CalcWeight(const EventRecord &event);
  XSecAlgorithmI *GetXSecAlgorithm(const EventRecord &event);
  void InitDial();

private:
  XSecAlgorithmI *GetConfiguredDISModel(const std::string &process,
                                        AlgFactory *algf, Registry *global);
  void LoadConfig(void) {};
  void Initialize();
  bool fhandleCharm = false;
  XSecAlgorithmI *fXSecModelCCDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModelCC = nullptr;    ///< tweaked model
  Registry *fXSecModelCCReg = nullptr;
  XSecAlgorithmI *fXSecModelNCDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModelNC = nullptr;    ///< tweaked model
  Registry *fXSecModelNCReg = nullptr;
  XSecAlgorithmI *fXSecModelEMDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModelEM = nullptr;    ///< tweaked model
  Registry *fXSecModelEMReg = nullptr;

  XSecAlgorithmI *fXSecModelCharmDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModelCharm = nullptr;    ///< tweaked model
  Registry *fXSecModelCharmReg = nullptr;

  //  XSecAlgorithmI * fXSecModelCharmDef;    ///< default model
  //  XSecAlgorithmI * fXSecModelCharm;       ///< tweaked model
};
} // namespace rew
} // namespace genie

#endif
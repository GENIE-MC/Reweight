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

private:
  XSecAlgorithmI *GetConfiguredDISModel(const std::string &process,
                                        AlgFactory *algf, Registry *global);
  void LoadConfig(void) {};
  void Initialize();
  bool fhandleCharm = false;
  XSecAlgorithmI *fXSecModelCCDef; ///< default model
  XSecAlgorithmI *fXSecModelCC;    ///< tweaked model
  Registry *fXSecModelCCReg;
  XSecAlgorithmI *fXSecModelNCDef; ///< default model
  XSecAlgorithmI *fXSecModelNC;    ///< tweaked model
  Registry *fXSecModelNCReg;
  XSecAlgorithmI *fXSecModelEMDef; ///< default model
  XSecAlgorithmI *fXSecModelEM;    ///< tweaked model
  Registry *fXSecModelEMReg;

  XSecAlgorithmI *fXSecModelCharmDef; ///< default model
  XSecAlgorithmI *fXSecModelCharm;    ///< tweaked model
  Registry *fXSecModelCharmReg; 

  //  XSecAlgorithmI * fXSecModelCharmDef;    ///< default model
  //  XSecAlgorithmI * fXSecModelCharm;       ///< tweaked model
};
} // namespace rew
} // namespace genie

#endif
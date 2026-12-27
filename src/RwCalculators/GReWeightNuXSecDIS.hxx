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
  explicit GReWeightNuXSecDIS(const std::string &config);
  ~GReWeightNuXSecDIS() = default;
  // implement the GReWeightI interface
  bool AppliesTo(const EventRecord &event) const override;
  void Reset(void) override;
  void Reconfigure(void) override;
  double CalcWeight(const EventRecord &event) override;
  XSecAlgorithmI *GetXSecAlgorithm(const EventRecord &event) override;

protected:
  void LoadConfig() override;
  
private:
  void CheckConfiguration();
  mutable bool IncludeBYCharm = false;
  XSecAlgorithmI *GetConfiguredDISModel(const std::string &process,
                                        AlgFactory *algf, Registry *global);
  bool fhandleCharm = false;
  XSecAlgorithmI *fXSecModelDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModel = nullptr;    ///< tweaked model
  Registry *fXSecModelReg = nullptr;
  Registry *fXSecModelRegDef = nullptr;

  XSecAlgorithmI *fXSecModelCharmDef = nullptr; ///< default model
  XSecAlgorithmI *fXSecModelCharm = nullptr;    ///< tweaked model
  Registry *fXSecModelCharmReg = nullptr;
  Registry *fXSecModelCharmRegDef = nullptr;

};
} // namespace rew
} // namespace genie

#endif
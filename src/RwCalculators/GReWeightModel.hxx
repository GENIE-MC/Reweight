//____________________________________________________________________________
/*!

\class    genie::rew::GReWeightModel

\brief    GENIE event reweighting engine common parameters

\author   Steve Dennis <s.r.dennis \at liverpool.ac.uk>
          University of Liverpool

\created  April 2018

\cpright  Copyright (c) 2003-2025, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#ifndef _G_REWEIGHT_MODEL_BASE_H_
#define _G_REWEIGHT_MODEL_BASE_H_

// GENIE includes
#include <Framework/EventGen/EventRecord.h>
#include <Framework/EventGen/XSecAlgorithmI.h>
// Reweight includes
#include "RwFramework/GReWeightI.h"

namespace genie {
namespace rew {

class GReWeightModel : public GReWeightI {
public:
  GReWeightModel(const std::string &name);
  GReWeightModel(const std::string &name, const std::string &config);
  ~GReWeightModel();

  virtual XSecAlgorithmI *GetXSecAlgorithm(const genie::EventRecord &event) = 0;

  double CalcSimpleWeight(const genie::EventRecord &event);
  //! Should we calculate the old weight ourselves, or use the one from the
  //! input tree? Default on.
  void UseOldWeightFromFile(bool) override;

  //! If using the weight from the file, how many times should we check by
  //! calculating it ourself?
  void SetNWeightChecks(int) override;
  void Configure (const Registry & config) override;
  void Configure (std::string param_set) override;
protected:
  virtual void LoadConfig() = 0;

  std::string fName = "";
};

} // namespace rew
} // namespace genie

#endif

//____________________________________________________________________________
/*!

\class    genie::rew::GReWeightI

\brief    GENIE event reweighting engine ABC

\author   Costas Andreopoulos <c.andreopoulos \at cern.ch>
          University of Liverpool

\created  Aug 1, 2009

\cpright  Copyright (c) 2003-2025, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#ifndef _G_REWEIGHT_ABC_H_
#define _G_REWEIGHT_ABC_H_

// GENIE/Generator includes
#include <Framework/Algorithm/Algorithm.h>
#include <Framework/EventGen/EventRecord.h>
#include <Framework/Interaction/ScatteringType.h>

#include "RwFramework/GSystDial.hxx"
namespace genie {

class EventRecord;

namespace rew {

class GReWeightI : public Algorithm {
public:
  GReWeightI(std::string name) : Algorithm(name), fCurrSyst(nullptr) {};
  GReWeightI(std::string name, std::string config) : Algorithm(name, config), fCurrSyst(nullptr) {};

  //! does the current weight calculator handle this type of event?
  virtual bool AppliesTo(const EventRecord &event) const = 0;

  //! does the current weight calculator handle the input nuisance param?
  bool IsHandled(const GSystDial *syst) const {
    return syst->GetCalculatorWoConf() == Id().Name();
  };

  //! update the value for the specified nuisance param
  void SetSystematic(GSystDial *syst) {
    fCurrSyst = syst;
  };
  GSystDial *GetDial() { return fCurrSyst; };

  //!  set all nuisance parameters to default values
  virtual void Reset(void) = 0;

  //! propagate updated nuisance parameter values to actual MC, etc
  virtual void Reconfigure(void) = 0;

  //! calculate a weight for the input event using the current nuisance param
  //! values
  virtual double CalcWeight(const genie::EventRecord &event) = 0;

  //! Should we calculate the old weight ourselves, or use the one from the
  //! input tree? Default on.
  virtual void UseOldWeightFromFile(bool) = 0;

  //! If using the weight from the file, how many times should we check by
  //! calculating it ourself?
  virtual void SetNWeightChecks(int) = 0;

protected:
  GReWeightI() {};
  bool fUseOldWeightFromFile = false;
  int fNWeightChecksToDo = 0;
  int fNWeightChecksDone = 0;
  bool fFailedWeightCheck = false;
  GSystDial *fCurrSyst;
};

} // namespace rew
} // namespace genie

#endif

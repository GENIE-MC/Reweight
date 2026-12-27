//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Authors: Costas Andreopoulos <c.andreopoulos \at cern.ch>
          University of Liverpool

 For the class documentation see the corresponding header file.
*/
//____________________________________________________________________________

// GENIE/Generator includes
#include <Framework/Messenger/Messenger.h>
// GENIE/Reweight includes
#include "RwCalculators/GReWeightModel.hxx"

using namespace genie;
using namespace genie::rew;

//_______________________________________________________________________________________
GReWeightModel::GReWeightModel(const std::string &name) : GReWeightI(name) {}
GReWeightModel::GReWeightModel(const std::string &name, const std::string &config)
    : GReWeightI(name, config) {}
void GReWeightModel::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
void GReWeightModel::Configure(std::string param_set)
{
  Algorithm::Configure(param_set);
  this->LoadConfig();
}
//_______________________________________________________________________________________
GReWeightModel::~GReWeightModel() {
  if (fFailedWeightCheck && fUseOldWeightFromFile) {
    SLOG("GReWeightModel", pWARN)
        << fName << ": You used the weights from the files but the"
        << " check against the calculated weights failed. Your "
           "weights are probably wrong!";
  }
}
//_______________________________________________________________________________________
void GReWeightModel::SetNWeightChecks(int n) { fNWeightChecksToDo = n; }
//_______________________________________________________________________________________
void GReWeightModel::UseOldWeightFromFile(bool should_we) {
  fUseOldWeightFromFile = should_we;
}
//_______________________________________________________________________________________

double GReWeightModel::CalcSimpleWeight(const genie::EventRecord &event) {
  if (!AppliesTo(event))
    return 1;
  Interaction *interaction = event.Summary();
  interaction->KinePtr()->UseSelectedKinematics();
#ifdef DEBUG_MESSAGES
  SLOG("GReWeightModel", pWARN)
      << "Old xsec: " << event.DiffXSec()
      << ", new: " << GetXSecAlgorithm(event)->XSec(interaction, kPSxyfE);
#endif
  double wght =
      GetXSecAlgorithm(event)->XSec(interaction, kPSxyfE) / event.DiffXSec();
  interaction->KinePtr()->ClearRunningValues();
  return wght;
}
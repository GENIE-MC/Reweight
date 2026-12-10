//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Authors: Jim Dobson <J.Dobson07 \at imperial.ac.uk>
          Imperial College London

          Costas Andreopoulos <c.andreopoulos \at cern.ch>
          University of Liverpool
*/
//____________________________________________________________________________

#include <algorithm>
#include <vector>

#include <TMath.h>
#include <TString.h>

// GENIE/Generator includes
#include "Framework/EventGen/EventRecord.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/Utils/RunOpt.h"
// GENIE/Reweight includes
#include "RwFramework/GReWeight.hxx"

using std::vector;

using namespace genie;
using namespace genie::rew;

//____________________________________________________________________________
GReWeight::GReWeight() {
  // Disable cacheing that interferes with event reweighting
  RunOpt::Instance()->EnableBareXSecPreCalc(false);
}
//____________________________________________________________________________
GReWeight::~GReWeight() { this->CleanUp(); }
//____________________________________________________________________________
void GReWeight::AdoptWghtCalc(string name, GReWeightI *wcalc) {
  if (!wcalc)
    return;

  fWghtCalc.insert(map<string, GReWeightI *>::value_type(name, wcalc));

  if (std::find(fWghtCalcNames.begin(), fWghtCalcNames.end(), name) ==
      fWghtCalcNames.end()) {
    fWghtCalcNames.push_back(name);
  }
}
//____________________________________________________________________________
GReWeightI *GReWeight::WghtCalc(string name) {
  map<string, GReWeightI *>::iterator iter = fWghtCalc.find(name);
  if (iter != fWghtCalc.end())
    return iter->second;

  return 0;
}


//____________________________________________________________________________
double GReWeight::CalcWeight(const genie::EventRecord &event) {
  // calculate weight for all tweaked physics parameters
  //
  double weight = 1.0;
  map<string, GReWeightI *>::iterator it = fWghtCalc.begin();
  for (; it != fWghtCalc.end(); ++it) {
    GReWeightI *wcalc = it->second;
    double w = wcalc->CalcWeight(event);
    LOG("ReW", pNOTICE) << "Calculator: " << it->first << " => wght = " << w;
    weight *= w;
  }
  return weight;
}
//____________________________________________________________________________
void GReWeight::CleanUp(void) {
  map<string, GReWeightI *>::iterator it = fWghtCalc.begin();
  for (; it != fWghtCalc.end(); ++it) {
    GReWeightI *rw = it->second;
    if (rw) {
      delete rw;
      rw = 0;
    }
  }
  fWghtCalc.clear();
}
//____________________________________________________________________________

//____________________________________________________________________________
const std::vector<std::string> &GReWeight::WghtCalcNames() const {
  return fWghtCalcNames;
}
//____________________________________________________________________________

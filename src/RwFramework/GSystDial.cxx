//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org
 or see $GENIE/LICENSE

 Author: Steven Gardiner <gardiner \at fnal.gov>
         Fermi National Accelerator Laboratory

 For the class documentation see the corresponding header file.
*/
//____________________________________________________________________________

#include "RwFramework/GSystDial.hxx"
#include "RwFramework/GSyst.hxx"
#include <Framework/Algorithm/AlgConfigPool.h>
#include <Framework/Messenger/Messenger.h>

using namespace genie;
using namespace genie::rew;

//____________________________________________________________________________
GSystDial::GSystDial(const std::string dial) {
  copy(rew::GSyst::Instance()->GetDial(dial));
}
//____________________________________________________________________________
GSystDial::~GSystDial() {}
//____________________________________________________________________________

void GSystDial::copy(const GSystDial &dial) {
  SetPath(dial.GetPath());
  SetCalculator(dial.GetCalculator());
  SetPlusOneSigma(dial.GetPlusOneSigma());
  SetMinusOneSigma(dial.GetMinusOneSigma());
  SetNominalValue(dial.GetNominalValue());
  SetReweightMethod(dial.GetReweightMethod());
}
void GSystDial::SetPath(std::string path) { fpath = path; }

void GSystDial::SetCalculator(std::string calculator) {
  fcalculator = calculator;
}
void GSystDial::SetPlusOneSigma(double p) { fp1sigma = p > 0 ? p : -p; }
void GSystDial::SetMinusOneSigma(double n) { fn1sigma = n > 0 ? n : -n; }
void GSystDial::SetNominalValue(double value) { fnominalValue = value; }
void GSystDial::SetReweightMethod(std::string method) { fMethod = method; }

std::string GSystDial::GetPath() const { return fpath; }

std::string GSystDial::GetCalculator() const { return fcalculator; }

double GSystDial::GetPlusOneSigma() const { return fp1sigma; }

double GSystDial::GetMinusOneSigma() const { return fn1sigma; }

double GSystDial::GetNominalValue() const { return fnominalValue; }

std::string GSystDial::GetReweightMethod() const { return fMethod; }
/*
GReWeightModel *GSystDial::GetCalculatorInstance() const {
  AlgId id(GetCalculator(),"Default");
  Algorithm * algdef = AlgFactory::Instance()->AdoptAlgorithm(id);
  if (!algdef) {
      LOG("GSyst", pERROR) << "Cannot instantiate calculator " <<
GetCalculator(); exit(1);
  }
  return dynamic_cast<GReWeightModel*>(algdef);
}
*/
void GSystDial::Print() const {
  LOG("GReweigthDial", pNOTICE)
      << "GReweigthDial:\n"
         "  Path          : "
      << fpath
      << "\n"
         "  Calculator    : "
      << fcalculator
      << "\n"
         "  Nominal value : "
      << fnominalValue << " + " << fp1sigma << " - " << fn1sigma
      << "\n"
         "  Method        : "
      << fMethod;
}
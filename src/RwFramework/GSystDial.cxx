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
#include <Framework/Utils/StringUtils.h>
#include <TMath.h>
using namespace genie;
using namespace genie::rew;

//____________________________________________________________________________
GSystDial::GSystDial(const std::string &dial) {
  copy(rew::GSyst::Instance()->GetDial(dial));
}
//____________________________________________________________________________
GSystDial::~GSystDial() {}
//____________________________________________________________________________

void GSystDial::copy(const GSystDial &dial) {
  SetPath(dial.GetPath());
  SetCalculator(dial.GetCalculator());
  SetOneSigma(dial.GetOneSigma());
  SetNominalValue(dial.GetNominalValue());
  SetReweightMethod(dial.GetReweightMethod());
}
void GSystDial::SetPath(const std::string &path) { fpath = path; }

void GSystDial::SetCalculator(const std::string &calculator) {
  std::vector<std::string> calc = (calculator.find("/") != std::string::npos)
                                      ? genie::utils::str::Split(calculator, "/")
                                      : std::vector<std::string>{calculator};
  fcalcWoConf = calc[0];
  fcalculator = calculator;
}
void GSystDial::SetOneSigma(double p) { fsigma = p > 0 ? p : -p; }
void GSystDial::SetNominalValue(double value) { fnominalValue = value; }
void GSystDial::SetCurrentSigma(double value) { fCurrValue = value; }
void GSystDial::SetReweightMethod(const std::string &method) { fMethod = method; }
void GSystDial::SetMainDial(const std::string &MainDial) { fMainDial = MainDial; }
void GSystDial::SetCovariance(const std::unordered_map<std::string, double> &cov) {
  covariance = cov;
}
void GSystDial::SetVariance(double p) { SetOneSigma(TMath::Sqrt(p)); };
const std::string &GSystDial::GetPath() const { return fpath; }
std::string GSystDial::GetDialLocation() const {
  return fpath.size() == 0 ? fMainDial : fpath + "/" + fMainDial;
}
const std::string &GSystDial::GetCalculator() const { return fcalculator; }
const std::string &GSystDial::GetCalculatorWoConf() const {return fcalcWoConf;}
const std::string &GSystDial::GetMainDial() const { return fMainDial; }
double GSystDial::GetCurrentSigma() const { return fCurrValue; }
double GSystDial::GetOneSigma() const { return fsigma; }
double GSystDial::GetNominalValue() const { return fnominalValue; }
bool GSystDial::GetBinaryDial() const { return fBinaryDial; }
void GSystDial::SetBinaryDial(bool b) { fBinaryDial = b; }
const std::unordered_map<std::string, double> &GSystDial::GetCovariance() const {
  return covariance;
}

const std::string &GSystDial::GetReweightMethod() const { return fMethod; }

void GSystDial::Print() const {
  std::string msg = "Covariance: \n";
  for (std::pair<std::string, double> kv : covariance) {
    msg += "  Parameter: " + kv.first + ", cov : " + kv.second + "\n";
  }
  SLOG("GReweigthDial", pNOTICE) << "GReweigthDial:\n"
                                    "  Path          : "
                                 << fpath
                                 << "\n"
                                    "  Dial          : "
                                 << fMainDial
                                 << "\n"
                                    "  Calculator    : "
                                 << fcalculator
                                 << "\n"
                                    "  Nominal value : "
                                 << fnominalValue << " pm " << fsigma
                                 << "\n"
                                    "  Method        : "
                                 << fMethod << "\n"
                                 << msg;
}

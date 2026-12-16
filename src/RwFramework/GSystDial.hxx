#ifndef GRWDIAL_H
#define GRWDIAL_H
#include <Framework/Algorithm/Algorithm.h>
#include <Framework/Messenger/Messenger.h>
#include <string>
#include <vector>

namespace genie {
namespace rew {
class GSystDial {
public:
  GSystDial() {};
  GSystDial(const std::string dial);
  GSystDial(const GSystDial &dial) { copy(dial); };
  virtual ~GSystDial();

  void Configure(const Registry &config);
  void Configure(string param_set);

  void SetPath(std::string path);
  void SetCalculator(std::string calculator);
  void SetReweightMethod(std::string method);
  void SetPlusOneSigma(double p);
  void SetMinusOneSigma(double n);
  void SetCurrentSigma(double value);
  void SetNominalValue(double value);

  std::string GetPath() const;
  std::string GetCalculator() const;
  double GetPlusOneSigma() const;
  double GetCurrentSigma() const;
  double GetMinusOneSigma() const;
  double GetNominalValue() const;
  double GetValue() const;
  std::string GetReweightMethod() const;
  // GReWeightModel *GetCalculatorInstance    () const ;

  void copy(const GSystDial &dial);
  // Print the dial information
  void Print() const;

private:
  std::string fpath = "";
  std::string fcalculator = "";
  std::string fMethod = "simple";
  double fCurrValue = 0.0;
  double fnominalValue = 1.0;
  double fp1sigma = 0.0;
  double fn1sigma = 0.0;
};

}; // namespace rew

}; // namespace genie

#endif
#ifndef GRWDIAL_H
#define GRWDIAL_H
#include <Framework/Messenger/Messenger.h>
#include <string>
#include <unordered_map>
#include <vector>

namespace genie {
namespace rew {
class GSystDial {
public:
  GSystDial() {};
  explicit GSystDial(const std::string &dial);
  GSystDial(const GSystDial &dial) { copy(dial); };
  ~GSystDial();

  void SetPath(const std::string &path);
  void SetCalculator(const std::string &calculator);
  void SetReweightMethod(const std::string &method);
  void SetOneSigma(double p);
  void SetVariance(double p);
  void SetCurrentSigma(double value);
  void SetNominalValue(double value);
  void SetCovariance(const std::unordered_map<std::string, double> &cov);
  void SetMainDial(const std::string &name);

  const std::string &GetPath() const;
  const std::string &GetCalculator() const;
  const std::string &GetCalculatorWoConf() const;
  const std::string &GetMainDial() const;
  std::string GetDialLocation() const;
  double GetOneSigma() const;
  double GetCurrentSigma() const;
  double GetNominalValue() const;
  bool GetBinaryDial() const;
  void SetBinaryDial(bool b);
  const std::string &GetReweightMethod() const;
  const std::unordered_map<std::string, double> &GetCovariance() const;
  void copy(const GSystDial &dial);
  // Print the dial information
  void Print() const;

private:
  std::string fMainDial = "";
  std::string fpath = "";
  std::string fcalculator = "";
  std::string fcalcWoConf = "";
  std::string fMethod = "simple";
  double fCurrValue = 0.0;
  double fnominalValue = 1.0;
  double fsigma = 0.0;
  bool fBinaryDial = false;
  std::unordered_map<std::string, double> covariance;
};

}; // namespace rew

}; // namespace genie

#endif
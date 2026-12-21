#ifndef GRWDIAL_H
#define GRWDIAL_H
#include <Framework/Messenger/Messenger.h>
#include <string>
#include <vector>
#include <unordered_map>

namespace genie {
namespace rew {
class GSystDial {
public:
  GSystDial() {};
  GSystDial(const std::string dial);
  GSystDial(const GSystDial &dial) { copy(dial); };
  virtual ~GSystDial();


  void SetPath(std::string path);
  void SetCalculator(std::string calculator);
  void SetReweightMethod(std::string method);
  void SetOneSigma(double p);
  void SetCurrentSigma(double value);
  void SetNominalValue(double value);
  void SetCovariance( std::unordered_map<std::string, double> cov);
  void SetMainDial(std::string name);

  std::string GetPath() const;
  std::string GetCalculator() const;
  std::string GetMainDial() const;
  double GetOneSigma() const;
  double GetCurrentSigma() const;
  double GetNominalValue() const;
  double GetValue() const;
  std::string GetReweightMethod() const;
  std::unordered_map<std::string, double> GetCovariance() const;
  void copy(const GSystDial &dial);
  // Print the dial information
  void Print() const;

private:
  std::string fMainDial;
  std::string fpath = "";
  std::string fcalculator = "";
  std::string fMethod = "simple";
  double fCurrValue = 0.0;
  double fnominalValue = 1.0;
  double fsigma = 0.0;
  std::unordered_map<std::string, double> covariance;
};

}; // namespace rew

}; // namespace genie

#endif
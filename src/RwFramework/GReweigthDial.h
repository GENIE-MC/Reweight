#ifndef GRWDIAL_H
#define GRWDIAL_H
#include <string>
#include <vector>
#include <Framework/Messenger/Messenger.h>

namespace genie {
namespace rew {
struct GReweigthDial {
public:
  std::string fpath;
  std::string fmodel;
  std::string finteraction;
  double fnominalValue = 0.0;
  double fp1sigma = 0.0;
  double fn1sigma = 0.0;
  bool fshape;

  void SetPath(std::string path) {fpath = path;}
  void SetModel(std::string model) {fmodel = model;}
  void SetInteraction(std::string interaction) {finteraction = interaction;}
  void SetPlusOneSigma(double p) {fp1sigma = p > 0 ? p : -p;}
  void SetMinusOneSigma(double n) {fn1sigma = n > 0 ? n : -n;}
  void SetNominalValue(double value) {fnominalValue = value;}
  void SetShapeReweight(bool shape) {fshape = shape;}
  // Print the dial information
  void Print() const {
     LOG("GReweigthDial", pNOTICE) << "GReweigthDial:\n"
        "  Path         : " << fpath << "\n"
        "  Model        : " << fmodel << "\n"
        "  Interaction  : " << finteraction << "\n"
        "  Nominal value: " << fnominalValue << " + " << fp1sigma << " - " << fn1sigma;
  }
};

}; // namespace rew

}; // namespace genie

#endif
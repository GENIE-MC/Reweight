#include <string>
#include <vector>

namespace genie {
namespace rew {
struct GReweigthDial {
public:
  std::string path;
  std::vector<std::string> model;
  double nominalValue;
  double p1sigma;
  double n1sigma;
};

}; // namespace rew

}; // namespace genie

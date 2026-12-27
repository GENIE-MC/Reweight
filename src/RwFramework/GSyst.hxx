#ifndef _G_SYST_H_
#define _G_SYST_H_
#include "RwCalculators/GReWeightModel.hxx"
#include "RwFramework/GSystDial.hxx"
#include <map>
#include <string>
#include <unordered_map>

namespace genie {
namespace rew {

class GSyst {
public:
  static GSyst *Instance(void);
  bool InsertDial(std::string dial, std::string location);
  bool DialExists(std::string dial);
  bool InsertMap(std::map<std::string, std::string> dialMap);
  std::string GetLocation(std::string);
  void Print() const;
  GSystDial GetDial(std::string dial);
  GReWeightModel *GetCalculator(const GSystDial *dial);
  GReWeightModel *GetCalculator(const std::string &dial);

private:
  static GSyst *fInstance;
  std::unordered_map<std::string, std::string> fDialLocations;
};
}; // namespace rew
}; // namespace genie
#endif
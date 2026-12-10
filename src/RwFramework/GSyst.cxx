#include "RwFramework/GSyst.hxx"

namespace genie {
namespace rew {
GSyst *GSyst::fInstance = nullptr;

GSyst *GSyst::Instance(void) {
  if (!fInstance) {
    static GSyst instance;
    fInstance = &instance;
  }

  return fInstance;
}

bool GSyst::InsertDial(std::string dial, std::string location) {
  std::pair<std::unordered_map<std::string, std::string>::iterator, bool>
      result = fDialLocations.emplace(dial, location);

  return result.second;
}

bool GSyst::DialExists(std::string dial) {
  return fDialLocations.find(dial) != fDialLocations.end();
}

std::string GSyst::GetLocation(std::string dial) {
  std::unordered_map<std::string, std::string>::const_iterator it =
      fDialLocations.find(dial);
  if (it != fDialLocations.end()) {
    return it->second;
  }

  return "";
}
bool GSyst::InsertMap(std::map<std::string, std::string> dialMap) {
  std::map<std::string, std::string>::const_iterator it;

  for (it = dialMap.begin(); it != dialMap.end(); ++it) {
    if (!InsertDial(it->first, it->second)) {
      return false;
    }
  }

  return true;
}

} // namespace rew
} // namespace genie
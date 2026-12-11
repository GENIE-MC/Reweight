#include "RwFramework/GSyst.hxx"
#include "RwFramework/GReweigthDial.h"
#include <Framework/Messenger/Messenger.h>
#include <Framework/Utils/XmlParserUtils.h>
#include <iomanip>
#include <Framework/Utils/StringUtils.h>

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
      result = fDialLocations.emplace(genie::utils::str::TrimSpaces(dial), genie::utils::str::TrimSpaces(location));

  return result.second;
}

bool GSyst::DialExists(std::string dial) {
  return fDialLocations.find(genie::utils::str::TrimSpaces(dial)) != fDialLocations.end();
}

std::string GSyst::GetLocation(std::string dial) {
  std::unordered_map<std::string, std::string>::const_iterator it =
      fDialLocations.find(genie::utils::str::TrimSpaces(dial));
  if (it != fDialLocations.end()) {
    return it->second;
  }

  return "";
}
bool GSyst::InsertMap(std::map<std::string, std::string> dialMap) {
  std::map<std::string, std::string>::const_iterator it;

  for (it = dialMap.begin(); it != dialMap.end(); ++it) {
    if (!InsertDial(genie::utils::str::TrimSpaces(it->first), genie::utils::str::TrimSpaces(it->second))) {
      return false;
    }
  }

  return true;
}

void GSyst::Print(void) const {
    std::unordered_map<std::string, std::string>::const_iterator it;

    LOG("GSyst", pNOTICE)
        << "Registered systematic dials: " << fDialLocations.size();

    for (it = fDialLocations.begin(); it != fDialLocations.end(); ++it) {
        LOG("GSyst", pNOTICE)
            << "Dial: " << std::setw(30) << std::left << it->first
            << " Location: " << it->second;
    }
}


GReweigthDial GSyst::GetDial(std::string dial){
    dial = genie::utils::str::TrimSpaces(dial);
    GReweigthDial rval;
    std::string RW = std::getenv("GENIE_REWEIGHT");
    if (!DialExists(dial)) {
        LOG("GSyst", pERROR)
            << "Trying to load non existing dial " << dial
            << " check your configs";

        gAbortingInErr = true;
        exit(1);
    }
    std::string xmlFile = RW + "/config/" + GetLocation(dial);
#ifdef DEBUG_MESSAGES
    LOG("GSyst", pNOTICE) << "Opening File " << xmlFile;
#endif
    xmlDocPtr xmlDoc = xmlParseFile(xmlFile.c_str());
    if (!xmlDoc) {
        LOG("GSyst", pERROR)
            << "Could not load XML file: " << xmlFile;

        gAbortingInErr = true;
        exit(1);
    }
    std::string path = genie::utils::xml::GetString(xmlDoc, "Dials/path");
#ifdef DEBUG_MESSAGES
    LOG("GSyst", pNOTICE) << "Found path " << path;
#endif
    std::string model =
        genie::utils::xml::GetString(xmlDoc, "Dials/model");
#ifdef DEBUG_MESSAGES
    LOG("GSyst", pNOTICE) << "Found path " << model;
#endif    
    std::string interaction =
        genie::utils::xml::GetString(xmlDoc, "Dials/interaction");
#ifdef DEBUG_MESSAGES
    LOG("GSyst", pNOTICE) << "Found path " << interaction;
#endif
    std::string dialNode = "Dials/" + dial;
    double plusOneSigma =
        genie::utils::xml::GetDouble(xmlDoc, dialNode + "/PlusOneSigma");
    double minusOneSigma =
        genie::utils::xml::GetDouble(xmlDoc, dialNode + "/MinusOneSigma");
    bool shape = genie::utils::xml::GetBool(xmlDoc, dialNode + "/shape");
    if (plusOneSigma == -999999 || minusOneSigma == -999999) {
        LOG("GSyst", pERROR) << "Could not read PlusOneSigma or MinusOneSigma range for " << dial << ", check your config";
        // ToDo, use some standard values in this case
        gAbortingInErr = true;
        exit(1);
    }
    rval.SetPath(path + "/" + dial);
    rval.SetModel(model);
    rval.SetInteraction(interaction);
    rval.SetPlusOneSigma(plusOneSigma);
    rval.SetMinusOneSigma(minusOneSigma);
    rval.SetShapeReweight(shape);
    xmlFreeDoc(xmlDoc);

    return rval;
}
} // namespace rew
} // namespace genie
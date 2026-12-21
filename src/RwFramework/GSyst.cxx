#include "RwFramework/GSyst.hxx"
#include "RwFramework/GSystDial.hxx"
#include <Framework/Messenger/Messenger.h>
#include <Framework/Utils/StringUtils.h>
#include <Framework/Utils/XmlParserUtils.h>
#include <iomanip>
#include <TMath.h>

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
      result = fDialLocations.emplace(genie::utils::str::TrimSpaces(dial),
                                      genie::utils::str::TrimSpaces(location));

  return result.second;
}

bool GSyst::DialExists(std::string dial) {
  return fDialLocations.find(genie::utils::str::TrimSpaces(dial)) !=
         fDialLocations.end();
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
    if (!InsertDial(genie::utils::str::TrimSpaces(it->first),
                    genie::utils::str::TrimSpaces(it->second))) {
      return false;
    }
  }

  return true;
}

void GSyst::Print(void) const {
  std::unordered_map<std::string, std::string>::const_iterator it;

  LOG("GSyst", pNOTICE) << "Registered systematic dials: "
                        << fDialLocations.size();

  for (it = fDialLocations.begin(); it != fDialLocations.end(); ++it) {
    LOG("GSyst", pNOTICE) << "Dial: " << std::setw(30) << std::left << it->first
                          << " Location: " << it->second;
  }
}

GSystDial GSyst::GetDial(std::string dial) {
  dial = genie::utils::str::TrimSpaces(dial);
  GSystDial rval;
  std::string RW = std::getenv("GENIE_REWEIGHT");
  if (!DialExists(dial)) {
    LOG("GSyst", pERROR) << "Trying to load non existing dial " << dial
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
    LOG("GSyst", pERROR) << "Could not load XML file: " << xmlFile;

    gAbortingInErr = true;
    exit(1);
  }
  std::string path = genie::utils::xml::GetString(xmlDoc, "Dials/path");
#ifdef DEBUG_MESSAGES
  LOG("GSyst", pNOTICE) << "Found path " << path;
#endif

  std::string calculator =
      genie::utils::xml::GetString(xmlDoc, "Dials/calculator");
#ifdef DEBUG_MESSAGES
  LOG("GSyst", pNOTICE) << "Found calculator " << calculator;
#endif
  std::string dialNode = "Dials/" + dial;
  double OneSigma =
      genie::utils::xml::GetDouble(xmlDoc, dialNode + "/" + dial);
#ifdef DEBUG_MESSAGES
  LOG("GSyst", pNOTICE) << "Loading map ";
#endif
  rval.SetCovariance(genie::utils::xml::GetMap<
        std::unordered_map<std::string, double> >(
            xmlDoc,
            dialNode,
            [](const string &s) { return std::stod(s); }));
  std::string method =
      genie::utils::xml::GetString(xmlDoc, dialNode + "/Method");
  if (OneSigma < 0) {
    LOG("GSyst", pERROR)
        << "Could not read OneSigma range for " << dial
        << ", check your config";
    gAbortingInErr = true;
    exit(1);
  }
  if (path == "") {
    rval.SetPath(dial);
  } else {
    rval.SetPath(path + "/" + dial);
  }
  rval.SetCalculator(calculator);
  rval.SetOneSigma(TMath::Sqrt(OneSigma));
  rval.SetReweightMethod(method);

  xmlFreeDoc(xmlDoc);

  return rval;
}

GReWeightModel *GSyst::GetCalculator(GSystDial *dial) {
  return GetCalculator(dial->GetCalculator());
}

GReWeightModel *GSyst::GetCalculator(std::string dial) {
    std::vector<std::string> calc =
        (dial.find("/") != std::string::npos)
            ? genie::utils::str::Split(dial, "/")
            : std::vector<std::string>{dial};
  std::string calculator = calc[0];
  std::string config = 1 < calc.size() ? calc[1] : "Default";
  AlgId id(calculator, config);
  Algorithm *algdef = AlgFactory::Instance()->AdoptAlgorithm(id);
  if (!algdef) {
    LOG("GSyst", pERROR) << "Cannot instantiate calculator " << calculator << "/" << config;
    exit(1);
  }
  return dynamic_cast<GReWeightModel *>(algdef);
}

} // namespace rew
} // namespace genie
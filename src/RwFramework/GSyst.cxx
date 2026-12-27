#include "RwFramework/GSyst.hxx"
#include "RwFramework/GSystDial.hxx"
#include <Framework/Messenger/Messenger.h>
#include <Framework/Utils/StringUtils.h>
#include <Framework/Utils/XmlParserUtils.h>
#include <iomanip>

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

  SLOG("GSyst", pNOTICE) << "Registered systematic dials: "
                         << fDialLocations.size();

  for (it = fDialLocations.begin(); it != fDialLocations.end(); ++it) {
    SLOG("GSyst", pNOTICE) << "Dial: " << std::setw(30) << std::left
                           << it->first << " Location: " << it->second;
  }
}

GSystDial GSyst::GetDial(std::string dial) {
  dial = genie::utils::str::TrimSpaces(dial);
  GSystDial rval;
  std::string RW = std::getenv("GENIE_REWEIGHT");
  if (!DialExists(dial)) {
    SLOG("GSyst", pERROR) << "Trying to load non existing dial " << dial
                          << " check your configs";

    gAbortingInErr = true;
    exit(1);
  }
  std::string xmlFile = RW + "/config/" + GetLocation(dial);
  SLOG("GSyst", pINFO) << "Opening File " << xmlFile;
  xmlDocPtr xmlDoc = xmlParseFile(xmlFile.c_str());
  if (!xmlDoc) {
    SLOG("GSyst", pERROR) << "Could not load XML file: " << xmlFile;

    gAbortingInErr = true;
    exit(1);
  }
  std::string path = genie::utils::xml::GetString(xmlDoc, "Dials/path");
#ifdef DEBUG_MESSAGES
  SLOG("GSyst", pNOTICE) << "Found path " << path << "(size = " << path.size()
                         << ")";
#endif
  rval.SetPath(path);
  std::string dialNode = "Dials/" + dial;
  std::string calc =
      genie::utils::xml::GetString(xmlDoc, dialNode + "/calculator").size() > 0
          ? genie::utils::xml::GetString(xmlDoc, dialNode + "/calculator")
          : genie::utils::xml::GetString(xmlDoc, "Dials/calculator");
  rval.SetCalculator(calc);
#ifdef DEBUG_MESSAGES
  SLOG("GSyst", pNOTICE) << "Found calculator " << rval.GetCalculator();
#endif

  rval.SetMainDial(genie::utils::xml::GetString(xmlDoc, dialNode + "/Dial"));
  std::string method = genie::utils::xml::GetAttribute(
      genie::utils::xml::FindNode(xmlDoc, dialNode + "/Dial"), "type");
  if (method.size() > 0)
    rval.SetReweightMethod(method);

  rval.SetBinaryDial(method == "bool");
  if (rval.GetBinaryDial()) {
    xmlFreeDoc(xmlDoc);
    return rval;
  }
#ifdef DEBUG_MESSAGES
  SLOG("GSyst", pNOTICE) << "Loading map ";
#endif
  rval.SetCovariance(
      genie::utils::xml::GetMap<std::unordered_map<std::string, double>>(
          xmlDoc, dialNode, "cov", "name",
          [](const string &s) { return std::stod(s); }));

  double Variance = rval.GetCovariance().at(rval.GetMainDial());
  rval.SetVariance(Variance);

  xmlFreeDoc(xmlDoc);

  return rval;
}

GReWeightModel *GSyst::GetCalculator(const GSystDial *dial) {
  return GetCalculator(dial->GetCalculator());
}

GReWeightModel *GSyst::GetCalculator(const std::string &dial) {
  std::vector<std::string> calc = (dial.find("/") != std::string::npos)
                                      ? genie::utils::str::Split(dial, "/")
                                      : std::vector<std::string>{dial};

  std::string config = 1 < calc.size() ? calc[1] : "Default";
  SLOG("GSyst", pINFO) << "Loaing calculator " << calc[0] << ", with config: " << config;
  Algorithm *algdef = AlgFactory::Instance()->AdoptAlgorithm(calc[0], config);
  if (!algdef) {
    SLOG("GSyst", pERROR) << "Cannot instantiate calculator " << calc[0]
                          << "/" << config;
    exit(1);
  }
  GReWeightModel* rval = dynamic_cast<GReWeightModel *>(algdef);
  rval->Configure(config);
  return rval;
}

} // namespace rew
} // namespace genie
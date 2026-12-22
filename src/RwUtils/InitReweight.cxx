
#include "RwUtils/InitReweight.hxx"
#include "RwFramework/GSyst.hxx"
#include <Framework/Algorithm/AlgConfigPool.h>
#include <Framework/Messenger/Messenger.h>
#include <Framework/Utils/AppInit.h>
#include <Framework/Utils/CmdLnArgParser.h>
#include <Framework/Utils/RunOpt.h>
#include <Framework/Utils/XmlParserUtils.h>

using namespace genie;

void rew::rwutils::InitGenieReweight(int argc, char **argv) {
  RunOpt::Instance()->ReadFromCommandLine(argc, argv);
  std::string RW = std::getenv("GENIE_REWEIGHT");
  if (!std::getenv("GENIE_REWEIGHT")) {
    SLOG("InitReweight", pFATAL)
        << "Environment variable GENIE_REWEIGHT not defined";
    exit(1);
  }
  utils::app_init::MesgThresholds(RW + "/config/GRWMessenger.xml");
  utils::app_init::MesgThresholds(RunOpt::Instance()->MesgThresholdFiles());
  if (!RunOpt::Instance()->Tune()) {
    SLOG("InitReweight", pFATAL) << " No TuneId in RunOption";
    exit(-1);
  }
  RunOpt::Instance()->BuildTune();
  rew::rwutils::LoadDialsOverview();
}

bool rew::rwutils::LoadDialsOverview() {
  std::string RW = std::getenv("GENIE_REWEIGHT");
  for (const std::filesystem::directory_entry &entry :
       std::filesystem::directory_iterator(std::filesystem::path(RW) /
                                           "config")) {
    if (entry.is_directory() &&
        !rew::rwutils::LoadDialsOverview(
            std::filesystem::path(entry.path().string()) / "Dials.xml")) {
      SLOG("InitReweight", pFATAL) << "Could not parse xml files.";
    }
  }
  return true;
}

bool rew::rwutils::LoadDialsOverview(std::filesystem::path filename) {
  xmlDocPtr doc = xmlReadFile(filename.c_str(), nullptr, 0);
  if (!doc) {
    SLOG("InitReweight", pERROR) << "Could not parse XML file: " << filename;
    return false;
  }
  xmlNodePtr root = xmlDocGetRootElement(doc);
  if (!root) {
    SLOG("InitReweight", pERROR) << "XML document has no root element";
    xmlFreeDoc(doc);
    return false;
  }
  if (xmlStrcmp(root->name, BAD_CAST "dials") != 0) {
    SLOG("InitReweight", pERROR) << "Invalid root element: " << root->name;
    xmlFreeDoc(doc);
    return false;
  }

  std::map<std::string, std::string> dialMap =
      genie::utils::xml::GetMap<std::map<std::string, std::string>>(
          doc, "dials", "dial", "name", [](const string &s) { return s; });

  xmlFreeDoc(doc);
  xmlCleanupParser();
  return GSyst::Instance()->InsertMap(dialMap);
}

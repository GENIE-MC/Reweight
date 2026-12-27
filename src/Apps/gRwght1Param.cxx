
#include <cassert>
#include <sstream>
#include <string>

#include <TArrayF.h>
#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

// GENIE/Generator includes
#include <Framework/EventGen/EventRecord.h>
#include <Framework/GHEP/GHepParticle.h>
#include <Framework/Messenger/Messenger.h>
#include <Framework/Ntuple/NtpMCEventRecord.h>
#include <Framework/Ntuple/NtpMCFormat.h>
#include <Framework/Ntuple/NtpMCTreeHeader.h>
#include <Framework/Numerical/RandomGen.h>
#include <Framework/ParticleData/PDGCodeList.h>
#include <Framework/ParticleData/PDGCodes.h>
#include <Framework/Utils/AppInit.h>
#include <Framework/Utils/CmdLnArgParser.h>
#include <Framework/Utils/StringUtils.h>
#include <Framework/Utils/XSecSplineList.h>
// Reweight includes
#include "RwCalculators/GReWeightModel.hxx"
#include "RwFramework/GSyst.hxx"
#include "RwFramework/GSystDial.hxx"
#include "RwUtils/InitReweight.hxx"

using namespace genie;

void GetCommandLineArgs(int argc, char **argv);
void PrintSyntax(log4cpp::Priority::PriorityLevel p = pFATAL);
void GetEventRange(Long64_t nev_in_file, Long64_t &nfirst, Long64_t &nlast);

std::string gOptInpFilename =
    "../test.root"; ///< name for input file (contains input event tree)
std::string
    gOptOutFilename; ///< name for output file (contains the output weight tree)
std::string selectedDial;
Long64_t gOptNEvt1; ///< range of events to process (1st input, if any)
Long64_t gOptNEvt2; ///< range of events to process (2nd input, if any)

int gOptInpNTwk;      ///< # of tweaking dial values in the specified range
long int gOptRanSeed; ///< random number seed
double gOptFDDelta;   ///< finite-diff step for cov-propagation calcs (<=0: use
                      ///< built-in default)
int gOptSigmaMethod; ///< sigma estimator: -1 default, 0 propagation, 1 cholesky
int gOptNUniverses;  ///< universes for cholesky sigma (<=0: use built-in
                     ///< default)

//___________________________________________________________________
int main(int argc, char **argv) {

  rew::rwutils::InitGenieReweight(argc, argv);
  GetCommandLineArgs(argc, argv);
  utils::app_init::RandGen(gOptRanSeed);
  // Summarize
  SLOG("grwht", pNOTICE) << "Checking if dial exists: " << selectedDial;
  if (!rew::GSyst::Instance()->DialExists(selectedDial)) {
    SLOG("grwht", pNOTICE) << "Dia does not exist";
    rew::GSyst::Instance()->Print();
    gAbortingInErr = true;
    exit(1);
  }
  rew::GSystDial dial = rew::GSyst::Instance()->GetDial(selectedDial);
  rew::GReWeightModel *calc = rew::GSyst::Instance()->GetCalculator(&dial);
  calc->SetSystematic(&dial);
  SLOG("grwht", pNOTICE) << "Dial is handled " << calc->IsHandled(&dial);
  TTree *tree = 0;
  const NtpMCTreeHeader *thdr = 0;
  TFile file(gOptInpFilename.c_str(), "READ");
  tree = dynamic_cast<TTree *>(file.Get("gtree"));
  thdr = dynamic_cast<const NtpMCTreeHeader *>(file.Get("header"));
  SLOG("grwght1scan", pNOTICE) << "Input tree header: " << *thdr;
  if (!tree) {
    SLOG("grwght1scan", pFATAL)
        << "Can't find a GHEP tree in input file: " << file.GetName();
    gAbortingInErr = true;
    PrintSyntax();
    exit(1);
  }
  NtpMCEventRecord *mcrec = 0;
  tree->SetBranchAddress("gmcrec", &mcrec);
  tree->GetEntry(0);
  const EventRecord &event = *(mcrec->event);

  Long64_t nev_in_file = tree->GetEntries();
  calc->GetDial()->Print();
  SLOG("grwht", pNOTICE) << "Baseline Weight: " << calc->CalcWeight(event)
                         << ", for sigma "
                         << calc->GetDial()->GetCurrentSigma();
  for (int i = 0; i < 10; i++) {
    double currsyst = RandomGen::Instance()->RndGen().Gaus(0, 2);
    calc->GetDial()->SetCurrentSigma(currsyst);
    calc->Reconfigure();

    SLOG("grwht", pNOTICE) << "Weight: " << calc->CalcWeight(event)
                           << ", for sigma "
                           << calc->GetDial()->GetCurrentSigma();
  }
  calc->Reset();
  calc->GetDial()->SetCurrentSigma(0);
  calc->Reconfigure();
  SLOG("grwht", pNOTICE) << "Baseline Weight: " << calc->CalcWeight(event)
                         << ", for sigma "
                         << calc->GetDial()->GetCurrentSigma();
  return 0;
}
//___________________________________________________________________
void GetCommandLineArgs(int argc, char **argv) {
  SLOG("grwght1scan", pNOTICE) << "*** Parsing command line arguments";

  // Common run options. Set defaults and read.
  CmdLnArgParser parser(argc, argv);
  if (parser.OptionExists('h') || parser.OptionExists("help")) {
    PrintSyntax(pNOTICE);
    exit(0);
  }
  // random number seed
  if (parser.OptionExists("seed")) {
    SLOG("grwght1scan", pINFO) << "Reading random number seed";
    gOptRanSeed = parser.ArgAsLong("seed");
  } else {
    SLOG("grwght1scan", pINFO)
        << "Unspecified random number seed - Using default";
    gOptRanSeed = -1;
  }
  if (parser.OptionExists('f')) {
    SLOG("grwght1scan", pINFO) << "Reading event sample filename";
    gOptInpFilename = parser.ArgAsString('f');
  }

  if (parser.OptionExists("dial")) {
    selectedDial = parser.ArgAsString("dial");
  } else {
    exit(1);
  }

  // Get the splines file
  if (parser.OptionExists("cross-sections")) {
    SLOG("grwght1scan", pINFO) << "Loading cross-section splines";
    std::string spl_file_names = parser.ArgAsString("cross-sections");
    genie::XSecSplineList *xssl = genie::XSecSplineList::Instance();
    std::vector<std::string> files = utils::str::Split(spl_file_names, ",");
    for (size_t i = 0; i < files.size(); ++i) {
      std::string trimmed = utils::str::TrimSpaces(files[i]);
      SLOG("grwght1scan", pINFO) << "Loading spline file: " << trimmed;
      // NOTE: the second argument below is used to merge splines from
      // all input files into a single list. On the first iteration,
      // keep == true, and the contents of the spline list are reset
      // before loading new splines from the XML file. On subsequent
      // iterations, the new splines are added to the existing list.
      xssl->LoadFromXml(trimmed, /*keep=*/i > 0);
    }
  }
  SLOG("grwght1scan", pNOTICE) << "Finished command line";
}

//_________________________________________________________________________________
void PrintSyntax(log4cpp::Priority::PriorityLevel p) {
  SLOG("grwght1scan", p) << "\n\n"
                         << "grwght1scan                  \n";
}
//_________________________________________________________________________________

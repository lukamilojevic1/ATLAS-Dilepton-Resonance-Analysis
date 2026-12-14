#include <TChain.h>
#include <TFile.h>
#include <TH1F.h>
#include <TLorentzVector.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kHistogramLowGeV = 150.0;
constexpr double kHistogramHighGeV = 7000.0;
constexpr int kHistogramBins = 137;
constexpr double kInspectionLowGeV = 1500.0;
constexpr double kInspectionHighGeV = 2600.0;
constexpr double kCandidateLowGeV = 2350.0;
constexpr double kCandidateHighGeV = 2400.0;

struct LeptonValues {
  unsigned int index;
  double ptGeV;
  double eta;
  double phi;
  double energyGeV;
  int charge;
  unsigned int type;
  double ptIsolation;
  double etIsolation;
  double d0Significance;
  double absZ0SinThetaMm;
};

void EnableBranch(TChain &chain, const char *name) {
  chain.SetBranchStatus(name, 1);
  if (!chain.GetBranch(name))
    std::cerr << "ERROR: missing required branch " << name << std::endl;
}

bool CompareWithProcessedHistogram(const std::string &processedDirectory,
                                   const char *histogramName,
                                   TH1F &recomputed) {
  const std::string path = processedDirectory + "/data.root";
  TFile file(path.c_str(), "READ");
  if (file.IsZombie()) {
    std::cerr << "WARNING: cannot open processed file " << path << std::endl;
    return false;
  }
  TH1F *reference = dynamic_cast<TH1F *>(file.Get(histogramName));
  if (!reference) {
    std::cerr << "WARNING: missing " << histogramName << " in " << path
              << std::endl;
    return false;
  }
  if (reference->GetNbinsX() != recomputed.GetNbinsX()) {
    std::cerr << "FAIL: different number of bins for " << histogramName
              << std::endl;
    return false;
  }

  int mismatches = 0;
  for (int bin = 0; bin <= reference->GetNbinsX() + 1; ++bin) {
    const double expected = reference->GetBinContent(bin);
    const double found = recomputed.GetBinContent(bin);
    if (std::fabs(expected - found) > 1.0e-9) {
      if (mismatches < 12)
        std::cerr << "  mismatch bin " << bin << ": data.root=" << expected
                  << ", recomputed=" << found << std::endl;
      ++mismatches;
    }
  }
  if (mismatches == 0) {
    std::cout << "PASS: recomputed " << histogramName
              << " exactly matches processed data.root" << std::endl;
    return true;
  }
  std::cerr << "FAIL: " << histogramName << " has " << mismatches
            << " mismatched bins" << std::endl;
  return false;
}

} // namespace

void InspectZPrimeCandidateEvents(
    const char *dataDirectory =
        "/mnt/c/Users/Pc Indigo 037/Desktop/Z_bozon/2lep/Data",
    const char *processedDirectory =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  std::string dataPath = dataDirectory;
  if (!dataPath.empty() && dataPath.back() != '/')
    dataPath += '/';

  TChain chain("mini");
  const char *periodFiles[4] = {"data_A.2lep.root", "data_B.2lep.root",
                                "data_C.2lep.root", "data_D.2lep.root"};
  const char *periodNames[4] = {"A", "B", "C", "D"};
  for (const char *fileName : periodFiles) {
    const std::string fullPath = dataPath + fileName;
    if (chain.Add(fullPath.c_str()) == 0)
      std::cerr << "ERROR: failed to add " << fullPath << std::endl;
  }
  if (chain.GetEntries() <= 0) {
    std::cerr << "ERROR: no data entries were loaded from " << dataPath
              << std::endl;
    return;
  }

  Int_t runNumber = 0;
  Int_t eventNumber = 0;
  Bool_t trigE = false;
  Bool_t trigM = false;
  UInt_t lep_n = 0;
  std::vector<float> *lep_pt = nullptr;
  std::vector<float> *lep_eta = nullptr;
  std::vector<float> *lep_phi = nullptr;
  std::vector<float> *lep_E = nullptr;
  std::vector<float> *lep_z0 = nullptr;
  std::vector<int> *lep_charge = nullptr;
  std::vector<unsigned int> *lep_type = nullptr;
  std::vector<bool> *lep_isTightID = nullptr;
  std::vector<float> *lep_ptcone30 = nullptr;
  std::vector<float> *lep_etcone20 = nullptr;
  std::vector<float> *lep_trackd0pvunbiased = nullptr;
  std::vector<float> *lep_tracksigd0pvunbiased = nullptr;

  chain.SetBranchStatus("*", 0);
  const char *requiredBranches[] = {
      "runNumber", "eventNumber", "trigE", "trigM", "lep_n", "lep_pt",
      "lep_eta", "lep_phi", "lep_E", "lep_z0", "lep_charge", "lep_type",
      "lep_isTightID", "lep_ptcone30", "lep_etcone20",
      "lep_trackd0pvunbiased", "lep_tracksigd0pvunbiased"};
  chain.LoadTree(0);
  for (const char *branch : requiredBranches)
    EnableBranch(chain, branch);

  chain.SetBranchAddress("runNumber", &runNumber);
  chain.SetBranchAddress("eventNumber", &eventNumber);
  chain.SetBranchAddress("trigE", &trigE);
  chain.SetBranchAddress("trigM", &trigM);
  chain.SetBranchAddress("lep_n", &lep_n);
  chain.SetBranchAddress("lep_pt", &lep_pt);
  chain.SetBranchAddress("lep_eta", &lep_eta);
  chain.SetBranchAddress("lep_phi", &lep_phi);
  chain.SetBranchAddress("lep_E", &lep_E);
  chain.SetBranchAddress("lep_z0", &lep_z0);
  chain.SetBranchAddress("lep_charge", &lep_charge);
  chain.SetBranchAddress("lep_type", &lep_type);
  chain.SetBranchAddress("lep_isTightID", &lep_isTightID);
  chain.SetBranchAddress("lep_ptcone30", &lep_ptcone30);
  chain.SetBranchAddress("lep_etcone20", &lep_etcone20);
  chain.SetBranchAddress("lep_trackd0pvunbiased", &lep_trackd0pvunbiased);
  chain.SetBranchAddress("lep_tracksigd0pvunbiased",
                         &lep_tracksigd0pvunbiased);

  gSystem->mkdir(outputDirectory, true);
  const std::string csvPath =
      std::string(outputDirectory) + "/ZPrime_candidate_events.csv";
  std::ofstream csv(csvPath);
  if (!csv) {
    std::cerr << "ERROR: cannot create " << csvPath << std::endl;
    return;
  }
  csv << "period,source_file,global_entry,local_entry,runNumber,eventNumber,"
         "channel,mass_GeV,is_2350_2400_candidate,duplicate_run_event,"
         "trigE,trigM,lep1_index,lep1_pt_GeV,lep1_eta,lep1_phi,lep1_E_GeV,"
         "lep1_charge,lep1_ptiso,lep1_etiso,lep1_d0sig,lep1_abs_z0sintheta_mm,"
         "lep2_index,lep2_pt_GeV,lep2_eta,lep2_phi,lep2_E_GeV,lep2_charge,"
         "lep2_ptiso,lep2_etiso,lep2_d0sig,lep2_abs_z0sintheta_mm\n";
  csv << std::setprecision(10);

  TH1F recomputedEE("recomputed_ee", "", kHistogramBins, kHistogramLowGeV,
                    kHistogramHighGeV);
  TH1F recomputedMuMu("recomputed_mumu", "", kHistogramBins,
                      kHistogramLowGeV, kHistogramHighGeV);

  std::set<std::pair<int, int>> seenRunEvent;
  Long64_t selectedEE = 0;
  Long64_t selectedMuMu = 0;
  int inspectionRows = 0;
  int targetCandidates = 0;
  int duplicateCandidates = 0;

  std::cout << "Loaded " << chain.GetEntries() << " raw data entries.\n";
  std::cout << "\n=== Exact selected candidates from 1500 to 2600 GeV ===\n";
  std::cout << "period  run       event       channel  mass_GeV   pT1      pT2"
               "      eta1      eta2      target\n";

  for (Long64_t globalEntry = 0; globalEntry < chain.GetEntries(); ++globalEntry) {
    const Long64_t localEntry = chain.LoadTree(globalEntry);
    if (localEntry < 0)
      break;
    chain.GetEntry(globalEntry);

    if (!(trigE || trigM))
      continue;

    std::vector<unsigned int> goodLeptonIndices;
    for (unsigned int i = 0; i < lep_n; ++i) {
      TLorentzVector temporaryLepton;
      temporaryLepton.SetPtEtaPhiE(lep_pt->at(i) / 1000.0, lep_eta->at(i),
                                   lep_phi->at(i), lep_E->at(i) / 1000.0);
      if (!lep_isTightID->at(i))
        continue;
      if (!(lep_pt->at(i) > 25000.0))
        continue;
      if (!((lep_ptcone30->at(i) / lep_pt->at(i)) < 0.15))
        continue;
      if (!((lep_etcone20->at(i) / lep_pt->at(i)) < 0.15))
        continue;

      bool isGood = false;
      if (lep_type->at(i) == 11 && std::fabs(lep_eta->at(i)) < 2.47 &&
          (std::fabs(lep_eta->at(i)) < 1.37 ||
           std::fabs(lep_eta->at(i)) > 1.52)) {
        if (std::fabs(lep_trackd0pvunbiased->at(i)) /
                    lep_tracksigd0pvunbiased->at(i) <
                5.0 &&
            std::fabs(lep_z0->at(i) * std::sin(temporaryLepton.Theta())) < 0.5)
          isGood = true;
      }
      if (lep_type->at(i) == 13 && std::fabs(lep_eta->at(i)) < 2.5) {
        if (std::fabs(lep_trackd0pvunbiased->at(i)) /
                    lep_tracksigd0pvunbiased->at(i) <
                3.0 &&
            std::fabs(lep_z0->at(i) * std::sin(temporaryLepton.Theta())) < 0.5)
          isGood = true;
      }
      if (isGood)
        goodLeptonIndices.push_back(i);
    }

    if (goodLeptonIndices.size() != 2)
      continue;
    const unsigned int firstIndex = goodLeptonIndices[0];
    const unsigned int secondIndex = goodLeptonIndices[1];
    if (lep_charge->at(firstIndex) * lep_charge->at(secondIndex) >= 0)
      continue;
    if (lep_type->at(firstIndex) != lep_type->at(secondIndex))
      continue;

    TLorentzVector firstLepton;
    TLorentzVector secondLepton;
    firstLepton.SetPtEtaPhiE(lep_pt->at(firstIndex), lep_eta->at(firstIndex),
                             lep_phi->at(firstIndex), lep_E->at(firstIndex));
    secondLepton.SetPtEtaPhiE(lep_pt->at(secondIndex), lep_eta->at(secondIndex),
                              lep_phi->at(secondIndex), lep_E->at(secondIndex));
    const double massGeV = (firstLepton + secondLepton).Mag() / 1000.0;
    if (massGeV < 150.0)
      continue;

    std::string channel;
    if (lep_type->at(firstIndex) == 11) {
      channel = "ee";
      recomputedEE.Fill(massGeV);
      ++selectedEE;
    } else if (lep_type->at(firstIndex) == 13) {
      channel = "mumu";
      recomputedMuMu.Fill(massGeV);
      ++selectedMuMu;
    } else {
      continue;
    }

    if (massGeV < kInspectionLowGeV || massGeV >= kInspectionHighGeV)
      continue;

    const int treeNumber = chain.GetTreeNumber();
    const std::string period =
        treeNumber >= 0 && treeNumber < 4 ? periodNames[treeNumber] : "unknown";
    const std::string sourceFile =
        chain.GetCurrentFile() ? chain.GetCurrentFile()->GetName() : "unknown";
    const bool isTarget = channel == "ee" && massGeV >= kCandidateLowGeV &&
                          massGeV < kCandidateHighGeV;
    const bool duplicate =
        !seenRunEvent.insert(std::make_pair(runNumber, eventNumber)).second;
    if (isTarget)
      ++targetCandidates;
    if (isTarget && duplicate)
      ++duplicateCandidates;
    ++inspectionRows;

    auto values = [&](unsigned int i) {
      TLorentzVector lepton;
      lepton.SetPtEtaPhiE(lep_pt->at(i) / 1000.0, lep_eta->at(i), lep_phi->at(i),
                          lep_E->at(i) / 1000.0);
      return LeptonValues{
          i,
          lep_pt->at(i) / 1000.0,
          lep_eta->at(i),
          lep_phi->at(i),
          lep_E->at(i) / 1000.0,
          lep_charge->at(i),
          lep_type->at(i),
          lep_ptcone30->at(i) / lep_pt->at(i),
          lep_etcone20->at(i) / lep_pt->at(i),
          std::fabs(lep_trackd0pvunbiased->at(i)) /
              lep_tracksigd0pvunbiased->at(i),
          std::fabs(lep_z0->at(i) * std::sin(lepton.Theta()))};
    };
    const LeptonValues first = values(firstIndex);
    const LeptonValues second = values(secondIndex);

    std::cout << std::left << std::setw(8) << period << std::setw(10)
              << runNumber << std::setw(12) << eventNumber << std::setw(9)
              << channel << std::setw(11) << std::fixed << std::setprecision(3)
              << massGeV << std::setw(9) << first.ptGeV << std::setw(9)
              << second.ptGeV << std::setw(10) << first.eta << std::setw(10)
              << second.eta << (isTarget ? "YES" : "")
              << (duplicate ? " DUPLICATE" : "") << '\n';

    csv << period << ',' << sourceFile << ',' << globalEntry << ',' << localEntry
        << ',' << runNumber << ',' << eventNumber << ',' << channel << ','
        << massGeV << ',' << (isTarget ? "YES" : "NO") << ','
        << (duplicate ? "YES" : "NO") << ',' << static_cast<int>(trigE) << ','
        << static_cast<int>(trigM) << ',' << first.index << ',' << first.ptGeV
        << ',' << first.eta << ',' << first.phi << ',' << first.energyGeV << ','
        << first.charge << ',' << first.ptIsolation << ',' << first.etIsolation
        << ',' << first.d0Significance << ',' << first.absZ0SinThetaMm << ','
        << second.index << ',' << second.ptGeV << ',' << second.eta << ','
        << second.phi << ',' << second.energyGeV << ',' << second.charge << ','
        << second.ptIsolation << ',' << second.etIsolation << ','
        << second.d0Significance << ',' << second.absZ0SinThetaMm << '\n';
  }
  csv.close();

  std::cout << "\nSelected events above 150 GeV: ee=" << selectedEE
            << ", mumu=" << selectedMuMu << std::endl;
  std::cout << "Rows written from 1500 to 2600 GeV: " << inspectionRows
            << std::endl;
  std::cout << "ee candidates from 2350 to 2400 GeV: " << targetCandidates
            << std::endl;
  std::cout << "Duplicate run/event IDs among target candidates: "
            << duplicateCandidates << std::endl;
  std::cout << "Saved: " << csvPath << "\n\n";

  const bool eeMatch = CompareWithProcessedHistogram(
      processedDirectory, "hist_ee_mLL", recomputedEE);
  const bool mumuMatch = CompareWithProcessedHistogram(
      processedDirectory, "hist_mumu_mLL", recomputedMuMu);
  std::cout << "Overall processed-histogram cross-check: "
            << (eeMatch && mumuMatch ? "PASS" : "FAIL") << std::endl;
  std::cout << "This diagnostic does not assign discovery significance.\n";
}

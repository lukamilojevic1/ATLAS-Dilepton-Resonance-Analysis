#include <TFile.h>
#include <TH1F.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <Math/QuantFuncMathCore.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace {

constexpr double kLumiPb = 10064.0;

struct Sample {
  const char *name;
  double crossSectionPb;
  double sumWeights;
};

const Sample kBackgrounds[] = {
    {"Zee", 1950.5295, 150277594200.0},
    {"Zmumu", 1950.6321, 147334691090.0},
    {"Ztautau", 1950.6321, 56171652547.3},
    {"Wplusenu", 11500.4632, 473389396815.0},
    {"Wplusmunu", 11500.4632, 446507925520.0},
    {"Wplustaunu", 11500.4632, 670928468875.0},
    {"Wminusenu", 8579.63498, 247538642447.0},
    {"Wminusmunu", 8579.63498, 264338188182.0},
    {"Wminustaunu", 8579.63498, 165195850954.0},
    {"ZqqZll", 2.20355112, 3439266.11559},
    {"WqqZll", 3.4328, 241438.72705},
    {"WpqqWmlv", 24.708, 998250.783475},
    {"WplvWmqq", 24.724, 1069526.41899},
    {"WlvZqq", 11.42, 1111991.15979},
    {"llll", 1.2578, 7538705.8077},
    {"lllv", 4.6049, 5441475.00407},
    {"llvv", 12.466, 5039259.9696},
    {"lvvv", 3.2286, 1727991.07441},
    {"ttbar_lep", 452.693559, 49386600.0},
    {"single_top_tchan", 44.152, 4986200.0},
    {"single_antitop_tchan", 26.276, 4989800.0},
    {"single_top_schan", 2.06121, 997800.0},
    {"single_antitop_schan", 1.288662, 995400.0},
    {"single_top_wtchan", 35.845486, 4865800.0},
    {"single_antitop_wtchan", 35.824406, 4945600.0},
};

struct SignalSample {
  const char *name;
  int massGeV;
  double crossSectionPb;
  double sumWeights;
};

const SignalSample kElectronSignals[] = {
    {"ZPrime2000_ee", 2000, 0.0088422, 19800.0},
    {"ZPrime3000_ee", 3000, 0.00080617, 19600.0},
    {"ZPrime4000_ee", 4000, 0.00010351, 19800.0},
    {"ZPrime5000_ee", 5000, 0.0000183, 18000.0},
};

// DSID 301223 has no published event count or sumWeights in the official table.
const SignalSample kMuonSignals[] = {
    {"ZPrime2000_mumu", 2000, 0.0088408, 983000.0},
    {"ZPrime3000_mumu", 3000, 0.0008045, 988000.0},
    {"ZPrime4000_mumu", 4000, 0.0001039, 986000.0},
    {"ZPrime5000_mumu", 5000, 0.0000184, 0.0},
};

int gCloneCounter = 0;

TH1F *LoadHistogram(const std::string &directory, const std::string &sample,
                    const std::string &histogramName) {
  const std::string path = directory + "/" + sample + ".root";
  TFile *file = TFile::Open(path.c_str(), "READ");
  if (!file || file->IsZombie()) {
    std::cerr << "ERROR: cannot open " << path << std::endl;
    delete file;
    return nullptr;
  }

  TH1F *source = dynamic_cast<TH1F *>(file->Get(histogramName.c_str()));
  if (!source) {
    std::cerr << "ERROR: missing " << histogramName << " in " << path << std::endl;
    file->Close();
    delete file;
    return nullptr;
  }

  const std::string cloneName = sample + "_" + histogramName + "_stats_" +
                                std::to_string(gCloneCounter++);
  TH1F *histogram = dynamic_cast<TH1F *>(source->Clone(cloneName.c_str()));
  histogram->SetDirectory(nullptr);
  file->Close();
  delete file;
  return histogram;
}

TH1F *BuildTotalBackground(const std::string &directory,
                           const std::string &histogramName) {
  TH1F *total = nullptr;
  for (const Sample &sample : kBackgrounds) {
    TH1F *histogram = LoadHistogram(directory, sample.name, histogramName);
    if (!histogram)
      continue;
    histogram->Scale(kLumiPb * sample.crossSectionPb / sample.sumWeights);
    if (!total) {
      total = dynamic_cast<TH1F *>(histogram->Clone(("total_" + histogramName).c_str()));
      total->SetDirectory(nullptr);
    } else {
      total->Add(histogram);
    }
    delete histogram;
  }
  return total;
}

double PoissonUpperTail(int observed, double mean) {
  if (observed <= 0)
    return 1.0;
  if (mean <= 0.0)
    return 0.0;

  double cdfBelowObserved = 0.0;
  for (int n = 0; n < observed; ++n) {
    const double logProbability = -mean + n * std::log(mean) - std::lgamma(n + 1.0);
    cdfBelowObserved += std::exp(logProbability);
  }
  return std::clamp(1.0 - cdfBelowObserved, 0.0, 1.0);
}

double LocalZFromP(double pValue) {
  if (pValue <= 0.0)
    return std::numeric_limits<double>::infinity();
  if (pValue >= 0.5)
    return 0.0;
  return ROOT::Math::normal_quantile_c(pValue, 1.0);
}

double AsimovExpectedZ(double signal, double background) {
  if (signal <= 0.0)
    return 0.0;
  if (background <= 0.0)
    return std::sqrt(2.0 * signal);
  const double value = 2.0 * ((signal + background) *
                                  std::log(1.0 + signal / background) -
                              signal);
  return value > 0.0 ? std::sqrt(value) : 0.0;
}

struct PeakWindow {
  int firstBin;
  int lastBin;
  int peakBin;
  double signalFraction;
};

PeakWindow FindLocalFwhmWindow(TH1F *signal, double nominalMassGeV) {
  const int numberOfBins = signal->GetNbinsX();
  int peakBin = signal->GetXaxis()->FindFixBin(nominalMassGeV);
  peakBin = std::clamp(peakBin, 1, numberOfBins);

  // Starting at the generated mass, climb to the adjacent local maximum.
  // This deliberately avoids selecting a distant low-mass tail.
  while (true) {
    const double centre = signal->GetBinContent(peakBin);
    const double left = peakBin > 1 ? signal->GetBinContent(peakBin - 1) : -1.0;
    const double right = peakBin < numberOfBins
                             ? signal->GetBinContent(peakBin + 1)
                             : -1.0;
    if (left > centre && left >= right) {
      --peakBin;
      continue;
    }
    if (right > centre && right > left) {
      ++peakBin;
      continue;
    }
    break;
  }

  const double halfMaximum = 0.5 * std::max(0.0, signal->GetBinContent(peakBin));
  int firstBin = peakBin;
  int lastBin = peakBin;
  while (firstBin > 1 && signal->GetBinContent(firstBin - 1) >= halfMaximum)
    --firstBin;
  while (lastBin < numberOfBins &&
         signal->GetBinContent(lastBin + 1) >= halfMaximum)
    ++lastBin;

  const double totalSignal = signal->Integral(1, numberOfBins);
  const double windowSignal = signal->Integral(firstBin, lastBin);
  const double fraction = totalSignal > 0.0 ? windowSignal / totalSignal : 0.0;
  return {firstBin, lastBin, peakBin, fraction};
}

void AnalyseChannel(const std::string &directory, const std::string &channel,
                    const std::string &histogramName,
                    const SignalSample signals[4], std::ofstream &csv) {
  TH1F *data = LoadHistogram(directory, "data", histogramName);
  TH1F *background = BuildTotalBackground(directory, histogramName);
  if (!data || !background) {
    std::cerr << "ERROR: cannot analyse channel " << channel << std::endl;
    delete data;
    delete background;
    return;
  }

  std::cout << "\n=== " << channel << " channel: local-peak FWHM windows ===\n";
  std::cout << std::left << std::setw(7) << "mass" << std::setw(18) << "window_GeV"
            << std::setw(8) << "data" << std::setw(14) << "SM"
            << std::setw(14) << "SM_stat" << std::setw(10) << "sig_frac"
            << std::setw(14) << "signal"
            << std::setw(14) << "p_local" << "Z_local\n";

  for (int i = 0; i < 4; ++i) {
    TH1F *signalShape = LoadHistogram(directory, signals[i].name, histogramName);
    if (!signalShape || signalShape->Integral() <= 0.0) {
      std::cerr << "ERROR: empty signal " << signals[i].name << std::endl;
      delete signalShape;
      continue;
    }

    const PeakWindow peakWindow =
        FindLocalFwhmWindow(signalShape, signals[i].massGeV);
    const int firstBin = peakWindow.firstBin;
    const int lastBin = peakWindow.lastBin;

    const double windowLow = signalShape->GetXaxis()->GetBinLowEdge(firstBin);
    const double windowHigh = signalShape->GetXaxis()->GetBinUpEdge(lastBin);
    const double observedDouble = data->Integral(firstBin, lastBin);
    const int observed = static_cast<int>(std::llround(observedDouble));

    double backgroundStat = 0.0;
    const double expectedBackground =
        background->IntegralAndError(firstBin, lastBin, backgroundStat);

    const bool hasPhysicalNormalisation = signals[i].sumWeights > 0.0;
    double expectedSignal = -1.0;
    double expectedZ = -1.0;
    const bool backgroundModelValid = expectedBackground > 0.0;
    if (hasPhysicalNormalisation) {
      expectedSignal = signalShape->Integral(firstBin, lastBin) *
                       kLumiPb * signals[i].crossSectionPb / signals[i].sumWeights;
      if (backgroundModelValid)
        expectedZ = AsimovExpectedZ(expectedSignal, expectedBackground);
    }

    const bool localTestValid = backgroundModelValid;
    const double pLocal = localTestValid
                              ? PoissonUpperTail(observed, expectedBackground)
                              : std::numeric_limits<double>::quiet_NaN();
    const double zLocal = localTestValid
                              ? LocalZFromP(pLocal)
                              : std::numeric_limits<double>::quiet_NaN();

    const std::string windowText = std::to_string(static_cast<int>(windowLow)) + "-" +
                                   std::to_string(static_cast<int>(windowHigh));
    std::cout << std::left << std::setw(7) << signals[i].massGeV
              << std::setw(18) << windowText << std::setw(8) << observed
              << std::setw(14) << std::fixed << std::setprecision(3)
              << expectedBackground << std::setw(14) << backgroundStat
              << std::setw(10) << peakWindow.signalFraction;
    if (hasPhysicalNormalisation)
      std::cout << std::setw(14) << expectedSignal;
    else
      std::cout << std::setw(14) << "NA";
    if (localTestValid)
      std::cout << std::setw(14) << pLocal << zLocal << "\n";
    else
      std::cout << std::setw(14) << "NA" << "NA\n";

    csv << channel << ',' << signals[i].massGeV << ',' << windowLow << ','
        << windowHigh << ',' << observed << ',' << expectedBackground << ','
        << backgroundStat << ',' << peakWindow.signalFraction << ',';
    if (hasPhysicalNormalisation) {
      csv << expectedSignal << ',';
      if (backgroundModelValid)
        csv << expectedZ;
      else
        csv << "NA";
    } else {
      csv << "NA,NA";
    }
    if (localTestValid)
      csv << ',' << pLocal << ',' << zLocal << '\n';
    else
      csv << ",NA,NA\n";

    delete signalShape;
  }

  delete data;
  delete background;
}

} // namespace

void ZPrimeWindowStats(
    const char *inputDirectory =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gSystem->mkdir(outputDirectory, true);
  const std::string csvPath =
      std::string(outputDirectory) + "/ZPrime_window_statistics.csv";
  std::ofstream csv(csvPath);
  if (!csv) {
    std::cerr << "ERROR: cannot create " << csvPath << std::endl;
    return;
  }

  csv << "channel,mass_GeV,window_low_GeV,window_high_GeV,data,SM,SM_stat,"
         "signal_fraction_in_FWHM,signal,expected_Asimov_Z,local_p_data_vs_SM,"
         "local_Z_data_vs_SM\n";

  AnalyseChannel(inputDirectory, "ee", "hist_ee_mLL", kElectronSignals, csv);
  AnalyseChannel(inputDirectory, "mumu", "hist_mumu_mLL", kMuonSignals, csv);
  csv.close();

  std::cout << "\nSaved: " << csvPath << std::endl;
  std::cout << "Note: local p/Z use a Poisson count with nominal SM only; "
               "this is not a formal ATLAS exclusion or discovery result.\n";
}

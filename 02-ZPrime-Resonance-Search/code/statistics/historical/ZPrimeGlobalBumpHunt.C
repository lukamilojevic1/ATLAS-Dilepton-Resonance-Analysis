#include <Math/DistFunc.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double kSqrtSGeV = 13000.0;
constexpr double kFitLowGeV = 500.0;
constexpr double kFitHighGeV = 3000.0;
constexpr double kSearchLowGeV = 500.0;
constexpr double kSearchHighGeV = 3000.0;
constexpr double kCandidateLowGeV = 2350.0;
constexpr double kCandidateHighGeV = 2400.0;
constexpr double kBinWidthGeV = 50.0;
bool gRejectCandidateWindow = true;

double Background4(double *coordinate, double *parameters) {
  const double massGeV = coordinate[0];
  if (gRejectCandidateWindow && massGeV >= kCandidateLowGeV &&
      massGeV < kCandidateHighGeV) {
    TF1::RejectPoint();
    return 0.0;
  }

  const double x = massGeV / kSqrtSGeV;
  if (!(x > 0.0 && x < 1.0))
    return 0.0;
  const double logX = std::log(x);
  double logValue = parameters[0] + parameters[1] * std::log1p(-x) +
                    (parameters[2] + parameters[3] * logX) * logX;
  logValue = std::clamp(logValue, -700.0, 700.0);
  return std::exp(logValue);
}

double PoissonUpperTail(int observed, double mean) {
  if (observed <= 0)
    return 1.0;
  if (!(mean > 0.0) || !std::isfinite(mean))
    return 0.0;
  return std::clamp(
      ROOT::Math::poisson_cdf_c(static_cast<unsigned int>(observed - 1), mean),
      0.0, 1.0);
}

double SafeMinusLog10(double probability) {
  return -std::log10(std::max(probability, 1.0e-12));
}

struct ScanBin {
  int histogramBin = 0;
  double lowGeV = 0.0;
  double highGeV = 0.0;
  double centerGeV = 0.0;
  int observed = 0;
  double expected = 0.0;
  double localP = 1.0;
  std::vector<double> toyTail;
};

std::vector<double> BuildTailTable(double mean) {
  const int maximumCount = std::max(
      30, static_cast<int>(std::ceil(mean + 12.0 * std::sqrt(mean + 1.0) + 20.0)));
  std::vector<double> table(static_cast<std::size_t>(maximumCount + 1), 1.0);
  for (int count = 1; count <= maximumCount; ++count)
    table[static_cast<std::size_t>(count)] = PoissonUpperTail(count, mean);
  return table;
}

double ToyTail(const ScanBin &bin, int count) {
  if (count >= 0 && static_cast<std::size_t>(count) < bin.toyTail.size())
    return bin.toyTail[static_cast<std::size_t>(count)];
  return PoissonUpperTail(count, bin.expected);
}

void WilsonInterval(std::uint64_t successes, std::uint64_t trials,
                    double &low, double &high) {
  if (trials == 0) {
    low = high = std::numeric_limits<double>::quiet_NaN();
    return;
  }
  constexpr double z = 1.959963984540054;
  const double n = static_cast<double>(trials);
  const double p = static_cast<double>(successes) / n;
  const double denominator = 1.0 + z * z / n;
  const double center = (p + z * z / (2.0 * n)) / denominator;
  const double halfWidth =
      z * std::sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) /
      denominator;
  low = std::max(0.0, center - halfWidth);
  high = std::min(1.0, center + halfWidth);
}

void DrawCommonLabels(const char *thirdLine) {
  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.043);
  label.DrawLatex(0.15, 0.89, "ATLAS Open Data");
  label.SetTextSize(0.031);
  label.DrawLatex(0.15, 0.83, "for education; dielectron channel");
  label.DrawLatex(0.15, 0.77, thirdLine);
}

void MakeLocalScanPlot(const std::vector<ScanBin> &bins, int bestIndex,
                       const std::string &outputPath) {
  std::vector<double> x(bins.size());
  std::vector<double> y(bins.size());
  for (std::size_t index = 0; index < bins.size(); ++index) {
    x[index] = bins[index].centerGeV;
    y[index] = bins[index].localP;
  }

  TCanvas *canvas = new TCanvas("c_global_local_scan", "", 1050, 700);
  canvas->SetLeftMargin(0.12);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);
  canvas->SetLogy();

  TGraph *scan = new TGraph(static_cast<int>(bins.size()), x.data(), y.data());
  scan->SetTitle("");
  scan->SetMarkerStyle(20);
  scan->SetMarkerSize(0.95);
  scan->SetMarkerColor(kBlack);
  scan->SetLineColor(kGray + 2);
  scan->GetXaxis()->SetTitle("m_{ee} [GeV]");
  scan->GetYaxis()->SetTitle("Local Poisson p-value");
  scan->GetYaxis()->SetTitleOffset(1.35);
  scan->GetXaxis()->SetLimits(kSearchLowGeV, kSearchHighGeV);
  scan->SetMinimum(1.0e-5);
  scan->SetMaximum(1.4);
  scan->Draw("APL");

  double bestX = bins[static_cast<std::size_t>(bestIndex)].centerGeV;
  double bestY = bins[static_cast<std::size_t>(bestIndex)].localP;
  TGraph *best = new TGraph(1, &bestX, &bestY);
  best->SetMarkerStyle(29);
  best->SetMarkerSize(2.0);
  best->SetMarkerColor(kRed + 1);
  best->Draw("P SAME");

  TLegend *legend = new TLegend(0.61, 0.72, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(scan, "All 50 GeV bins", "lp");
  legend->AddEntry(best, "Smallest local p-value", "p");
  legend->Draw();
  DrawCommonLabels("Fixed sideband-fit background; 500-3000 GeV scan");

  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << '\n';
  delete legend;
  delete best;
  delete scan;
  delete canvas;
}

void MakeToyPlot(TH1D &toyStatistic, double observedStatistic,
                 std::uint64_t toys, std::uint64_t exceedances,
                 double globalP, double intervalLow, double intervalHigh,
                 const std::string &outputPath) {
  TCanvas *canvas = new TCanvas("c_global_toys", "", 1050, 700);
  canvas->SetLeftMargin(0.12);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);
  canvas->SetLogy();

  toyStatistic.SetTitle("");
  toyStatistic.SetLineColor(kAzure + 2);
  toyStatistic.SetLineWidth(2);
  toyStatistic.SetFillColorAlpha(kAzure - 9, 0.70);
  toyStatistic.GetXaxis()->SetTitle("max[-log_{10}(local p)] in each toy");
  toyStatistic.GetYaxis()->SetTitle("Background-only toys");
  toyStatistic.GetYaxis()->SetTitleOffset(1.35);
  toyStatistic.SetMinimum(0.5);
  toyStatistic.SetMaximum(std::max(10.0, toyStatistic.GetMaximum() * 4.0));
  toyStatistic.Draw("HIST");

  TLine *observedLine = new TLine(observedStatistic, 0.5, observedStatistic,
                                  toyStatistic.GetMaximum());
  observedLine->SetLineColor(kRed + 1);
  observedLine->SetLineWidth(3);
  observedLine->SetLineStyle(2);
  observedLine->Draw("SAME");

  TLegend *legend = new TLegend(0.57, 0.70, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(&toyStatistic, "Background-only toy experiments", "f");
  legend->AddEntry(observedLine, "Observed maximum", "l");
  legend->Draw();

  DrawCommonLabels("Look-elsewhere test over all 50 GeV mass bins");
  TLatex result;
  result.SetNDC();
  result.SetTextFont(42);
  result.SetTextSize(0.029);
  const std::string toyText =
      "Toys: " + std::to_string(toys) + ", exceedances: " +
      std::to_string(exceedances);
  result.DrawLatex(0.15, 0.69, toyText.c_str());
  const std::string pText =
      "Global p_{ee} = " + std::to_string(globalP) + "  (95% CI " +
      std::to_string(intervalLow) + "-" + std::to_string(intervalHigh) + ")";
  result.DrawLatex(0.15, 0.64, pText.c_str());

  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << '\n';
  delete legend;
  delete observedLine;
  delete canvas;
}

} // namespace

void ZPrimeGlobalBumpHunt(
    std::uint64_t numberOfToys = 500000,
    unsigned int randomSeed = 526447,
    const char *inputFile =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis/data.root",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);

  if (numberOfToys == 0) {
    std::cerr << "ERROR: numberOfToys must be positive.\n";
    return;
  }

  TFile file(inputFile, "READ");
  if (file.IsZombie()) {
    std::cerr << "ERROR: cannot open " << inputFile << '\n';
    return;
  }
  TH1F *source = dynamic_cast<TH1F *>(file.Get("hist_ee_mLL"));
  if (!source) {
    std::cerr << "ERROR: missing hist_ee_mLL in " << inputFile << '\n';
    return;
  }
  TH1F *data = dynamic_cast<TH1F *>(source->Clone("global_bump_data_ee"));
  data->SetDirectory(nullptr);
  file.Close();

  const double referenceMass = 1000.0;
  const double referenceX = referenceMass / kSqrtSGeV;
  const double referenceYield = std::max(
      0.1, data->GetBinContent(data->GetXaxis()->FindFixBin(referenceMass)));
  const double initialB = 5.0;
  const double initialPower = -4.0;
  const double initialLogNormalisation =
      std::log(referenceYield) - initialB * std::log1p(-referenceX) -
      initialPower * std::log(referenceX);

  TF1 background("global_background4", Background4, kFitLowGeV,
                 kFitHighGeV, 4);
  background.SetParameter(0, initialLogNormalisation);
  background.SetParameter(1, initialB);
  background.SetParameter(2, initialPower);
  background.SetParameter(3, 0.0);
  background.SetParLimits(0, -100.0, 100.0);
  background.SetParLimits(1, 0.0, 100.0);
  background.SetParLimits(2, -20.0, 10.0);
  background.SetParLimits(3, -5.0, 5.0);
  gRejectCandidateWindow = true;
  TFitResultPtr fitResult = data->Fit(&background, "SLRQ0");
  const int fitStatus = static_cast<int>(fitResult);
  if (fitStatus != 0 || !fitResult.Get() || !fitResult->IsValid()) {
    std::cerr << "ERROR: nominal 4-parameter sideband fit failed (status "
              << fitStatus << ").\n";
    delete data;
    return;
  }
  gRejectCandidateWindow = false;

  std::vector<ScanBin> bins;
  const int firstBin = data->GetXaxis()->FindFixBin(kSearchLowGeV + 0.001);
  const int lastBin = data->GetXaxis()->FindFixBin(kSearchHighGeV - 0.001);
  int bestIndex = -1;
  double observedMinimumP = 1.0;
  for (int histogramBin = firstBin; histogramBin <= lastBin; ++histogramBin) {
    ScanBin bin;
    bin.histogramBin = histogramBin;
    bin.lowGeV = data->GetXaxis()->GetBinLowEdge(histogramBin);
    bin.highGeV = data->GetXaxis()->GetBinUpEdge(histogramBin);
    bin.centerGeV = data->GetXaxis()->GetBinCenter(histogramBin);
    bin.observed =
        static_cast<int>(std::llround(data->GetBinContent(histogramBin)));
    bin.expected = std::max(
        1.0e-12, background.Integral(bin.lowGeV, bin.highGeV) / kBinWidthGeV);
    bin.localP = PoissonUpperTail(bin.observed, bin.expected);
    bin.toyTail = BuildTailTable(bin.expected);
    bins.push_back(bin);
    if (bin.localP < observedMinimumP) {
      observedMinimumP = bin.localP;
      bestIndex = static_cast<int>(bins.size()) - 1;
    }
  }

  if (bestIndex < 0 || bins.empty()) {
    std::cerr << "ERROR: no scan bins were constructed.\n";
    delete data;
    return;
  }

  const double observedStatistic = SafeMinusLog10(observedMinimumP);
  TH1D toyStatistic("global_toy_statistic", "", 100, 0.0, 10.0);
  toyStatistic.SetDirectory(nullptr);
  TRandom3 random(randomSeed);
  std::uint64_t exceedances = 0;
  for (std::uint64_t toy = 0; toy < numberOfToys; ++toy) {
    double toyMinimumP = 1.0;
    for (const ScanBin &bin : bins) {
      const int toyCount = static_cast<int>(random.Poisson(bin.expected));
      toyMinimumP = std::min(toyMinimumP, ToyTail(bin, toyCount));
    }
    if (toyMinimumP <= observedMinimumP * (1.0 + 1.0e-12))
      ++exceedances;
    toyStatistic.Fill(SafeMinusLog10(toyMinimumP));
  }

  const double globalP =
      static_cast<double>(exceedances) / static_cast<double>(numberOfToys);
  double intervalLow = 0.0;
  double intervalHigh = 0.0;
  WilsonInterval(exceedances, numberOfToys, intervalLow, intervalHigh);
  const double approximateTwoChannelP = 1.0 - (1.0 - globalP) * (1.0 - globalP);

  const ScanBin &bestBin = bins[static_cast<std::size_t>(bestIndex)];
  std::cout << std::setprecision(10);
  std::cout << "\n=== Global dielectron bump hunt ===\n";
  std::cout << "Fit status: " << fitStatus << '\n';
  std::cout << "Predefined search: " << kSearchLowGeV << "-"
            << kSearchHighGeV << " GeV in " << bins.size()
            << " non-overlapping 50 GeV bins\n";
  std::cout << "Most discrepant observed bin: " << bestBin.lowGeV << "-"
            << bestBin.highGeV << " GeV\n";
  std::cout << "Observed / expected: " << bestBin.observed << " / "
            << bestBin.expected << '\n';
  std::cout << "Minimum local p: " << observedMinimumP << '\n';
  std::cout << "Background-only toys: " << numberOfToys << '\n';
  std::cout << "Toys at least as discrepant: " << exceedances << '\n';
  std::cout << "Global dielectron p: " << globalP << " (95% toy CI "
            << intervalLow << "-" << intervalHigh << ")\n";
  std::cout << "Approximate two-channel trial correction: "
            << approximateTwoChannelP << '\n';

  const std::string scanCsvPath =
      std::string(outputDirectory) + "/ZPrime_global_scan.csv";
  std::ofstream scanCsv(scanCsvPath);
  scanCsv << "bin_low_GeV,bin_high_GeV,bin_center_GeV,data,background_fit4,"
             "local_poisson_p,is_most_discrepant\n";
  scanCsv << std::setprecision(12);
  for (std::size_t index = 0; index < bins.size(); ++index) {
    const ScanBin &bin = bins[index];
    scanCsv << bin.lowGeV << ',' << bin.highGeV << ',' << bin.centerGeV << ','
            << bin.observed << ',' << bin.expected << ',' << bin.localP << ','
            << (static_cast<int>(index) == bestIndex ? "YES" : "NO") << '\n';
  }
  scanCsv.close();

  const std::string resultCsvPath =
      std::string(outputDirectory) + "/ZPrime_global_result.csv";
  std::ofstream resultCsv(resultCsvPath);
  resultCsv
      << "fit_status,search_low_GeV,search_high_GeV,number_of_bins,best_low_GeV,"
         "best_high_GeV,best_data,best_background,minimum_local_p,toys,seed,"
         "exceedances,global_p_ee,global_p_ee_CI95_low,global_p_ee_CI95_high,"
         "approx_two_channel_p\n";
  resultCsv << std::setprecision(12) << fitStatus << ',' << kSearchLowGeV << ','
            << kSearchHighGeV << ',' << bins.size() << ',' << bestBin.lowGeV
            << ',' << bestBin.highGeV << ',' << bestBin.observed << ','
            << bestBin.expected << ',' << observedMinimumP << ','
            << numberOfToys << ',' << randomSeed << ',' << exceedances << ','
            << globalP << ',' << intervalLow << ',' << intervalHigh << ','
            << approximateTwoChannelP << '\n';
  resultCsv.close();

  MakeLocalScanPlot(
      bins, bestIndex,
      std::string(outputDirectory) + "/ZPrime_global_local_p_scan.png");
  MakeToyPlot(toyStatistic, observedStatistic, numberOfToys, exceedances,
              globalP, intervalLow, intervalHigh,
              std::string(outputDirectory) + "/ZPrime_global_toys.png");

  std::cout << "Saved: " << scanCsvPath << '\n';
  std::cout << "Saved: " << resultCsvPath << '\n';
  std::cout << "IMPORTANT: fixed fitted background only. No fit refit in each "
               "toy, no detector/theory systematics, and no spurious-signal "
               "study. This is an educational global diagnostic, not an "
               "ATLAS discovery result.\n";

  delete data;
}

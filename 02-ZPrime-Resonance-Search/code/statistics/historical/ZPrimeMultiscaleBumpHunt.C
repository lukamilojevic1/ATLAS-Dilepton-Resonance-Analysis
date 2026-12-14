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
#include <array>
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
constexpr double kBaseBinWidthGeV = 50.0;
constexpr int kNumberOfBaseBins = 50;
constexpr std::array<int, 4> kWindowWidthsInBins = {1, 2, 3, 4};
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

std::vector<double> BuildTailTable(double mean) {
  const int maximumCount = std::max(
      40, static_cast<int>(std::ceil(mean + 12.0 * std::sqrt(mean + 1.0) + 25.0)));
  std::vector<double> table(static_cast<std::size_t>(maximumCount + 1), 1.0);
  for (int count = 1; count <= maximumCount; ++count)
    table[static_cast<std::size_t>(count)] = PoissonUpperTail(count, mean);
  return table;
}

struct SearchWindow {
  int id = 0;
  int startBaseBin = 0;
  int widthInBins = 0;
  double lowGeV = 0.0;
  double highGeV = 0.0;
  double centerGeV = 0.0;
  int observed = 0;
  double expected = 0.0;
  double localP = 1.0;
  std::vector<double> toyTail;
};

double ToyTail(const SearchWindow &window, int count) {
  if (count >= 0 && static_cast<std::size_t>(count) < window.toyTail.size())
    return window.toyTail[static_cast<std::size_t>(count)];
  return PoissonUpperTail(count, window.expected);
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

void DrawLabels(const char *thirdLine) {
  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.043);
  label.DrawLatex(0.14, 0.89, "ATLAS Open Data");
  label.SetTextSize(0.031);
  label.DrawLatex(0.14, 0.83, "for education; dielectron channel");
  label.DrawLatex(0.14, 0.77, thirdLine);
}

void MakeWindowScanPlot(const std::vector<SearchWindow> &windows,
                        int bestIndex, const std::string &outputPath) {
  const int colors[4] = {kBlack, kRed + 1, kOrange + 7, kBlue + 1};
  const int markers[4] = {20, 21, 22, 23};
  std::array<TGraph *, 4> graphs{};

  TCanvas *canvas = new TCanvas("c_multiscale_scan", "", 1100, 720);
  canvas->SetLeftMargin(0.12);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);
  canvas->SetLogy();

  for (std::size_t widthIndex = 0; widthIndex < kWindowWidthsInBins.size();
       ++widthIndex) {
    const int width = kWindowWidthsInBins[widthIndex];
    std::vector<double> x;
    std::vector<double> y;
    for (const SearchWindow &window : windows) {
      if (window.widthInBins == width) {
        x.push_back(window.centerGeV);
        y.push_back(window.localP);
      }
    }
    graphs[widthIndex] =
        new TGraph(static_cast<int>(x.size()), x.data(), y.data());
    graphs[widthIndex]->SetTitle("");
    graphs[widthIndex]->SetMarkerStyle(markers[widthIndex]);
    graphs[widthIndex]->SetMarkerSize(0.85);
    graphs[widthIndex]->SetMarkerColor(colors[widthIndex]);
    graphs[widthIndex]->SetLineColor(colors[widthIndex]);
    if (widthIndex == 0) {
      graphs[widthIndex]->GetXaxis()->SetTitle("Window centre m_{ee} [GeV]");
      graphs[widthIndex]->GetYaxis()->SetTitle("Local Poisson p-value");
      graphs[widthIndex]->GetYaxis()->SetTitleOffset(1.35);
      graphs[widthIndex]->GetXaxis()->SetLimits(kSearchLowGeV,
                                                kSearchHighGeV);
      graphs[widthIndex]->SetMinimum(1.0e-5);
      graphs[widthIndex]->SetMaximum(1.4);
      graphs[widthIndex]->Draw("AP");
    } else {
      graphs[widthIndex]->Draw("P SAME");
    }
  }

  double bestX = windows[static_cast<std::size_t>(bestIndex)].centerGeV;
  double bestY = windows[static_cast<std::size_t>(bestIndex)].localP;
  TGraph *best = new TGraph(1, &bestX, &bestY);
  best->SetMarkerStyle(29);
  best->SetMarkerSize(2.2);
  best->SetMarkerColor(kMagenta + 2);
  best->Draw("P SAME");

  TLegend *legend = new TLegend(0.69, 0.62, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  for (std::size_t index = 0; index < graphs.size(); ++index) {
    const std::string label =
        std::to_string(kWindowWidthsInBins[index] * 50) + " GeV windows";
    legend->AddEntry(graphs[index], label.c_str(), "p");
  }
  legend->AddEntry(best, "Smallest local p", "p");
  legend->Draw();
  DrawLabels("Simultaneous 50, 100, 150 and 200 GeV window scan");

  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << '\n';
  delete legend;
  delete best;
  for (TGraph *graph : graphs)
    delete graph;
  delete canvas;
}

void MakeToyPlot(TH1D &toyStatistic, double observedStatistic,
                 std::uint64_t numberOfToys, std::uint64_t exceedances,
                 double globalP, double intervalLow, double intervalHigh,
                 const std::string &outputPath) {
  TCanvas *canvas = new TCanvas("c_multiscale_toys", "", 1050, 700);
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
  observedLine->SetLineColor(kMagenta + 2);
  observedLine->SetLineWidth(3);
  observedLine->SetLineStyle(2);
  observedLine->Draw("SAME");

  TLegend *legend = new TLegend(0.58, 0.72, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(&toyStatistic, "Background-only toy experiments", "f");
  legend->AddEntry(observedLine, "Observed multiscale maximum", "l");
  legend->Draw();
  DrawLabels("Look-elsewhere test across mass and window width");

  TLatex result;
  result.SetNDC();
  result.SetTextFont(42);
  result.SetTextSize(0.029);
  const std::string toyText =
      "Toys: " + std::to_string(numberOfToys) + ", exceedances: " +
      std::to_string(exceedances);
  result.DrawLatex(0.14, 0.69, toyText.c_str());
  const std::string pText =
      "Multiscale global p_{ee} = " + std::to_string(globalP) +
      "  (95% CI " + std::to_string(intervalLow) + "-" +
      std::to_string(intervalHigh) + ")";
  result.DrawLatex(0.14, 0.64, pText.c_str());

  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << '\n';
  delete legend;
  delete observedLine;
  delete canvas;
}

} // namespace

void ZPrimeMultiscaleBumpHunt(
    std::uint64_t numberOfToys = 500000,
    unsigned int randomSeed = 526448,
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
  TH1F *data = dynamic_cast<TH1F *>(source->Clone("multiscale_data_ee"));
  data->SetDirectory(nullptr);
  file.Close();

  const double referenceMass = 1000.0;
  const double referenceX = referenceMass / kSqrtSGeV;
  const double referenceYield = std::max(
      0.1, data->GetBinContent(data->GetXaxis()->FindFixBin(referenceMass)));
  const double initialLogNormalisation =
      std::log(referenceYield) - 5.0 * std::log1p(-referenceX) -
      (-4.0) * std::log(referenceX);

  TF1 background("multiscale_background4", Background4, kFitLowGeV,
                 kFitHighGeV, 4);
  background.SetParameter(0, initialLogNormalisation);
  background.SetParameter(1, 5.0);
  background.SetParameter(2, -4.0);
  background.SetParameter(3, 0.0);
  background.SetParLimits(0, -100.0, 100.0);
  background.SetParLimits(1, 0.0, 100.0);
  background.SetParLimits(2, -20.0, 10.0);
  background.SetParLimits(3, -5.0, 5.0);
  gRejectCandidateWindow = true;
  TFitResultPtr fitResult = data->Fit(&background, "SLRQ0");
  const int fitStatus = static_cast<int>(fitResult);
  if (fitStatus != 0 || !fitResult.Get() || !fitResult->IsValid()) {
    std::cerr << "ERROR: nominal sideband fit failed (status " << fitStatus
              << ").\n";
    delete data;
    return;
  }
  gRejectCandidateWindow = false;

  const int firstHistogramBin =
      data->GetXaxis()->FindFixBin(kSearchLowGeV + 0.001);
  std::array<int, kNumberOfBaseBins> observedBase{};
  std::array<double, kNumberOfBaseBins> expectedBase{};
  for (int index = 0; index < kNumberOfBaseBins; ++index) {
    const int histogramBin = firstHistogramBin + index;
    const double lowGeV = kSearchLowGeV + index * kBaseBinWidthGeV;
    const double highGeV = lowGeV + kBaseBinWidthGeV;
    observedBase[static_cast<std::size_t>(index)] =
        static_cast<int>(std::llround(data->GetBinContent(histogramBin)));
    expectedBase[static_cast<std::size_t>(index)] =
        std::max(1.0e-12,
                 background.Integral(lowGeV, highGeV) / kBaseBinWidthGeV);
  }

  std::vector<SearchWindow> windows;
  int windowId = 0;
  int bestIndex = -1;
  double observedMinimumP = 1.0;
  for (int width : kWindowWidthsInBins) {
    for (int start = 0; start + width <= kNumberOfBaseBins; ++start) {
      SearchWindow window;
      window.id = windowId++;
      window.startBaseBin = start;
      window.widthInBins = width;
      window.lowGeV = kSearchLowGeV + start * kBaseBinWidthGeV;
      window.highGeV = window.lowGeV + width * kBaseBinWidthGeV;
      window.centerGeV = 0.5 * (window.lowGeV + window.highGeV);
      for (int offset = 0; offset < width; ++offset) {
        window.observed +=
            observedBase[static_cast<std::size_t>(start + offset)];
        window.expected +=
            expectedBase[static_cast<std::size_t>(start + offset)];
      }
      window.localP = PoissonUpperTail(window.observed, window.expected);
      window.toyTail = BuildTailTable(window.expected);
      windows.push_back(window);
      if (window.localP < observedMinimumP) {
        observedMinimumP = window.localP;
        bestIndex = static_cast<int>(windows.size()) - 1;
      }
    }
  }

  if (bestIndex < 0) {
    std::cerr << "ERROR: no search windows constructed.\n";
    delete data;
    return;
  }

  TRandom3 random(randomSeed);
  TH1D toyStatistic("multiscale_toy_statistic", "", 100, 0.0, 10.0);
  toyStatistic.SetDirectory(nullptr);
  std::uint64_t exceedances = 0;
  std::array<int, kNumberOfBaseBins> toyCounts{};
  std::array<int, kNumberOfBaseBins + 1> prefix{};
  for (std::uint64_t toy = 0; toy < numberOfToys; ++toy) {
    prefix[0] = 0;
    for (int index = 0; index < kNumberOfBaseBins; ++index) {
      toyCounts[static_cast<std::size_t>(index)] = static_cast<int>(
          random.Poisson(expectedBase[static_cast<std::size_t>(index)]));
      prefix[static_cast<std::size_t>(index + 1)] =
          prefix[static_cast<std::size_t>(index)] +
          toyCounts[static_cast<std::size_t>(index)];
    }

    double toyMinimumP = 1.0;
    for (const SearchWindow &window : windows) {
      const int toyCount =
          prefix[static_cast<std::size_t>(window.startBaseBin +
                                          window.widthInBins)] -
          prefix[static_cast<std::size_t>(window.startBaseBin)];
      toyMinimumP = std::min(toyMinimumP, ToyTail(window, toyCount));
    }
    if (toyMinimumP <= observedMinimumP * (1.0 + 1.0e-12))
      ++exceedances;
    toyStatistic.Fill(SafeMinusLog10(toyMinimumP));
    if ((toy + 1) % 100000 == 0 || toy + 1 == numberOfToys)
      std::cout << "Toy progress: " << (toy + 1) << "/" << numberOfToys
                << '\n';
  }

  const double globalP =
      static_cast<double>(exceedances) / static_cast<double>(numberOfToys);
  double intervalLow = 0.0;
  double intervalHigh = 0.0;
  WilsonInterval(exceedances, numberOfToys, intervalLow, intervalHigh);
  const double approximateTwoChannelP = 1.0 - (1.0 - globalP) * (1.0 - globalP);
  const SearchWindow &best = windows[static_cast<std::size_t>(bestIndex)];

  std::cout << std::setprecision(10);
  std::cout << "\n=== Multiscale dielectron bump hunt ===\n";
  std::cout << "Fit status: " << fitStatus << '\n';
  std::cout << "Search: 500-3000 GeV; widths 50, 100, 150, 200 GeV\n";
  std::cout << "Total correlated windows: " << windows.size() << '\n';
  std::cout << "Most discrepant window: " << best.lowGeV << "-"
            << best.highGeV << " GeV (width "
            << best.widthInBins * kBaseBinWidthGeV << " GeV)\n";
  std::cout << "Observed / expected: " << best.observed << " / "
            << best.expected << '\n';
  std::cout << "Minimum local p: " << observedMinimumP << '\n';
  std::cout << "Background-only toys: " << numberOfToys << '\n';
  std::cout << "Toys at least as discrepant: " << exceedances << '\n';
  std::cout << "Multiscale global dielectron p: " << globalP
            << " (95% toy CI " << intervalLow << "-" << intervalHigh
            << ")\n";
  std::cout << "Approximate two-channel trial correction: "
            << approximateTwoChannelP << '\n';

  const std::string scanPath =
      std::string(outputDirectory) + "/ZPrime_multiscale_scan.csv";
  std::ofstream scan(scanPath);
  scan << "window_id,width_GeV,low_GeV,high_GeV,center_GeV,data,"
          "background_fit4,local_poisson_p,is_most_discrepant\n";
  scan << std::setprecision(12);
  for (std::size_t index = 0; index < windows.size(); ++index) {
    const SearchWindow &window = windows[index];
    scan << window.id << ',' << window.widthInBins * kBaseBinWidthGeV << ','
         << window.lowGeV << ',' << window.highGeV << ',' << window.centerGeV
         << ',' << window.observed << ',' << window.expected << ','
         << window.localP << ','
         << (static_cast<int>(index) == bestIndex ? "YES" : "NO") << '\n';
  }
  scan.close();

  const std::string resultPath =
      std::string(outputDirectory) + "/ZPrime_multiscale_result.csv";
  std::ofstream result(resultPath);
  result
      << "fit_status,search_low_GeV,search_high_GeV,total_windows,best_width_GeV,"
         "best_low_GeV,best_high_GeV,best_data,best_background,minimum_local_p,"
         "toys,seed,exceedances,multiscale_global_p_ee,global_p_ee_CI95_low,"
         "global_p_ee_CI95_high,approx_two_channel_p\n";
  result << std::setprecision(12) << fitStatus << ',' << kSearchLowGeV << ','
         << kSearchHighGeV << ',' << windows.size() << ','
         << best.widthInBins * kBaseBinWidthGeV << ',' << best.lowGeV << ','
         << best.highGeV << ',' << best.observed << ',' << best.expected << ','
         << observedMinimumP << ',' << numberOfToys << ',' << randomSeed << ','
         << exceedances << ',' << globalP << ',' << intervalLow << ','
         << intervalHigh << ',' << approximateTwoChannelP << '\n';
  result.close();

  MakeWindowScanPlot(
      windows, bestIndex,
      std::string(outputDirectory) + "/ZPrime_multiscale_window_scan.png");
  MakeToyPlot(toyStatistic, SafeMinusLog10(observedMinimumP), numberOfToys,
              exceedances, globalP, intervalLow, intervalHigh,
              std::string(outputDirectory) + "/ZPrime_multiscale_toys.png");
  std::cout << "Saved: " << scanPath << '\n';
  std::cout << "Saved: " << resultPath << '\n';
  std::cout << "IMPORTANT: fixed fitted background only. No refit in each toy, "
               "no full detector/theory systematics, and no spurious-signal "
               "study. Educational result, not an ATLAS discovery claim.\n";

  delete data;
}

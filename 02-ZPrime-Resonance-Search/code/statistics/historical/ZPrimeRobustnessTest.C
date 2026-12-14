#include <Math/DistFunc.h>
#include <Math/QuantFuncMathCore.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double kSqrtSGeV = 13000.0;
constexpr double kHistogramBinWidthGeV = 50.0;
bool gRejectWindow = true;
double gRejectLowGeV = 2350.0;
double gRejectHighGeV = 2400.0;

double SmoothBackground(double massGeV, const double *parameters, int order) {
  if (gRejectWindow && massGeV >= gRejectLowGeV &&
      massGeV < gRejectHighGeV) {
    TF1::RejectPoint();
    return 0.0;
  }
  const double x = massGeV / kSqrtSGeV;
  if (!(x > 0.0 && x < 1.0))
    return 0.0;
  const double logX = std::log(x);
  double exponent = parameters[2];
  if (order >= 4)
    exponent += parameters[3] * logX;
  double logValue = parameters[0] + parameters[1] * std::log1p(-x) +
                    exponent * logX;
  logValue = std::clamp(logValue, -700.0, 700.0);
  return std::exp(logValue);
}

double Background3(double *coordinate, double *parameters) {
  return SmoothBackground(coordinate[0], parameters, 3);
}

double Background4(double *coordinate, double *parameters) {
  return SmoothBackground(coordinate[0], parameters, 4);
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

double OneSidedZ(double probability) {
  const double p = std::clamp(probability, 1.0e-15, 1.0 - 1.0e-15);
  return ROOT::Math::normal_quantile_c(p, 1.0);
}

int CountObserved(TH1F *data, double lowGeV, double highGeV) {
  const int first = data->GetXaxis()->FindFixBin(lowGeV + 0.001);
  const int last = data->GetXaxis()->FindFixBin(highGeV - 0.001);
  double sum = 0.0;
  for (int bin = first; bin <= last; ++bin)
    sum += data->GetBinContent(bin);
  return static_cast<int>(std::llround(sum));
}

struct WindowDefinition {
  const char *name;
  double lowGeV;
  double highGeV;
};

struct ScenarioResult {
  int id = 0;
  int order = 0;
  double fitLowGeV = 0.0;
  double fitHighGeV = 0.0;
  std::string windowName;
  double windowLowGeV = 0.0;
  double windowHighGeV = 0.0;
  int fitStatus = -999;
  bool valid = false;
  int observed = 0;
  double expected = std::numeric_limits<double>::quiet_NaN();
  double localP = std::numeric_limits<double>::quiet_NaN();
  double localZ = std::numeric_limits<double>::quiet_NaN();
};

void ConfigureParameters(TF1 &function, int order,
                         double initialLogNormalisation) {
  function.SetParameter(0, initialLogNormalisation);
  function.SetParameter(1, 5.0);
  function.SetParameter(2, -4.0);
  function.SetParLimits(0, -100.0, 100.0);
  function.SetParLimits(1, 0.0, 100.0);
  function.SetParLimits(2, -20.0, 10.0);
  if (order == 4) {
    function.SetParameter(3, 0.0);
    function.SetParLimits(3, -5.0, 5.0);
  }
}

void DrawLabels(const char *quantity) {
  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.043);
  label.DrawLatex(0.14, 0.89, "ATLAS Open Data");
  label.SetTextSize(0.031);
  label.DrawLatex(0.14, 0.83, "for education; Z' dielectron candidate");
  label.DrawLatex(0.14, 0.77, quantity);
  label.SetTextSize(0.026);
  label.DrawLatex(0.14, 0.71,
                  "Fit ranges, candidate windows and function order varied");
}

void MakeScenarioPlot(const std::vector<ScenarioResult> &results,
                      bool plotSignificance, const std::string &outputPath) {
  std::vector<double> x3;
  std::vector<double> y3;
  std::vector<double> x4;
  std::vector<double> y4;
  double maximum = 0.0;
  for (const ScenarioResult &result : results) {
    if (!result.valid)
      continue;
    const double y = plotSignificance ? result.localZ : result.expected;
    if (result.order == 3) {
      x3.push_back(result.id);
      y3.push_back(y);
    } else {
      x4.push_back(result.id);
      y4.push_back(y);
    }
    maximum = std::max(maximum, y);
  }

  TCanvas *canvas = new TCanvas(
      plotSignificance ? "c_robustness_z" : "c_robustness_background", "",
      1100, 700);
  canvas->SetLeftMargin(0.12);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);

  TGraph *graph3 = new TGraph(static_cast<int>(x3.size()), x3.data(), y3.data());
  TGraph *graph4 = new TGraph(static_cast<int>(x4.size()), x4.data(), y4.data());
  graph3->SetTitle("");
  graph3->SetMarkerStyle(20);
  graph3->SetMarkerSize(1.0);
  graph3->SetMarkerColor(kAzure + 2);
  graph3->SetLineColor(kAzure + 2);
  graph3->GetXaxis()->SetTitle("Robustness scenario ID (see CSV)");
  graph3->GetYaxis()->SetTitle(plotSignificance
                                  ? "Local one-sided significance [#sigma]"
                                  : "Fitted background in candidate window");
  graph3->GetYaxis()->SetTitleOffset(1.35);
  graph3->SetMinimum(0.0);
  graph3->SetMaximum(std::max(plotSignificance ? 4.5 : 0.1, maximum * 1.35));
  graph3->Draw("AP");

  graph4->SetMarkerStyle(21);
  graph4->SetMarkerSize(1.0);
  graph4->SetMarkerColor(kRed + 1);
  graph4->SetLineColor(kRed + 1);
  graph4->Draw("P SAME");

  TLegend *legend = new TLegend(0.68, 0.77, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(graph3, "3-parameter function", "p");
  legend->AddEntry(graph4, "4-parameter function", "p");
  legend->Draw();
  DrawLabels(plotSignificance ? "Local significance stability"
                              : "Background-estimate stability");

  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << '\n';
  delete legend;
  delete graph4;
  delete graph3;
  delete canvas;
}

} // namespace

void ZPrimeRobustnessTest(
    const char *inputFile =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis/data.root",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);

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
  TH1F *data = dynamic_cast<TH1F *>(source->Clone("robustness_data_ee"));
  data->SetDirectory(nullptr);
  file.Close();

  const double referenceMass = 1000.0;
  const double referenceX = referenceMass / kSqrtSGeV;
  const double referenceYield = std::max(
      0.1, data->GetBinContent(data->GetXaxis()->FindFixBin(referenceMass)));
  const double initialLogNormalisation =
      std::log(referenceYield) - 5.0 * std::log1p(-referenceX) -
      (-4.0) * std::log(referenceX);

  const int orders[] = {3, 4};
  const double fitLows[] = {400.0, 500.0, 600.0};
  const double fitHighs[] = {2800.0, 3000.0, 3200.0};
  const WindowDefinition windows[] = {
      {"central_50", 2350.0, 2400.0},
      {"lower_100", 2300.0, 2400.0},
      {"upper_100", 2350.0, 2450.0},
      {"symmetric_150", 2300.0, 2450.0},
  };

  std::vector<ScenarioResult> results;
  int scenarioId = 0;
  for (const WindowDefinition &window : windows) {
    for (int order : orders) {
      for (double fitLowGeV : fitLows) {
        for (double fitHighGeV : fitHighs) {
          ScenarioResult result;
          result.id = scenarioId++;
          result.order = order;
          result.fitLowGeV = fitLowGeV;
          result.fitHighGeV = fitHighGeV;
          result.windowName = window.name;
          result.windowLowGeV = window.lowGeV;
          result.windowHighGeV = window.highGeV;
          result.observed = CountObserved(data, window.lowGeV, window.highGeV);

          gRejectLowGeV = window.lowGeV;
          gRejectHighGeV = window.highGeV;
          gRejectWindow = true;
          const std::string functionName =
              "robustness_fit_" + std::to_string(result.id);
          TF1 function(functionName.c_str(),
                       order == 3 ? Background3 : Background4, fitLowGeV,
                       fitHighGeV, order);
          ConfigureParameters(function, order, initialLogNormalisation);
          TFitResultPtr fitResult = data->Fit(&function, "SLRQ0N");
          result.fitStatus = static_cast<int>(fitResult);
          result.valid = result.fitStatus == 0 && fitResult.Get() &&
                         fitResult->IsValid();
          gRejectWindow = false;
          if (result.valid) {
            result.expected =
                function.Integral(window.lowGeV, window.highGeV) /
                kHistogramBinWidthGeV;
            result.localP = PoissonUpperTail(result.observed, result.expected);
            result.localZ = OneSidedZ(result.localP);
          }
          results.push_back(result);
        }
      }
    }
  }

  int validFits = 0;
  double minimumBackground = std::numeric_limits<double>::infinity();
  double maximumBackground = 0.0;
  double minimumP = 1.0;
  double maximumP = 0.0;
  double minimumZ = std::numeric_limits<double>::infinity();
  double maximumZ = -std::numeric_limits<double>::infinity();
  ScenarioResult baseline;
  bool foundBaseline = false;
  for (const ScenarioResult &result : results) {
    if (!result.valid)
      continue;
    ++validFits;
    minimumBackground = std::min(minimumBackground, result.expected);
    maximumBackground = std::max(maximumBackground, result.expected);
    minimumP = std::min(minimumP, result.localP);
    maximumP = std::max(maximumP, result.localP);
    minimumZ = std::min(minimumZ, result.localZ);
    maximumZ = std::max(maximumZ, result.localZ);
    if (result.order == 4 && result.fitLowGeV == 500.0 &&
        result.fitHighGeV == 3000.0 && result.windowName == "central_50") {
      baseline = result;
      foundBaseline = true;
    }
  }

  const std::string scenariosPath =
      std::string(outputDirectory) + "/ZPrime_robustness_scenarios.csv";
  std::ofstream scenarios(scenariosPath);
  scenarios << "scenario_id,function_parameters,fit_low_GeV,fit_high_GeV,"
               "window_name,window_low_GeV,window_high_GeV,fit_status,valid,"
               "observed,background,local_p,local_Z\n";
  scenarios << std::setprecision(12);
  for (const ScenarioResult &result : results) {
    scenarios << result.id << ',' << result.order << ',' << result.fitLowGeV
              << ',' << result.fitHighGeV << ',' << result.windowName << ','
              << result.windowLowGeV << ',' << result.windowHighGeV << ','
              << result.fitStatus << ',' << (result.valid ? "YES" : "NO")
              << ',' << result.observed << ',';
    if (result.valid)
      scenarios << result.expected << ',' << result.localP << ','
                << result.localZ << '\n';
    else
      scenarios << "NA,NA,NA\n";
  }
  scenarios.close();

  const std::string summaryPath =
      std::string(outputDirectory) + "/ZPrime_robustness_summary.csv";
  std::ofstream summary(summaryPath);
  summary << "total_scenarios,valid_fits,baseline_observed,baseline_background,"
             "baseline_local_p,baseline_local_Z,min_background,max_background,"
             "min_local_p,max_local_p,min_local_Z,max_local_Z\n";
  summary << std::setprecision(12) << results.size() << ',' << validFits << ',';
  if (foundBaseline)
    summary << baseline.observed << ',' << baseline.expected << ','
            << baseline.localP << ',' << baseline.localZ << ',';
  else
    summary << "NA,NA,NA,NA,";
  if (validFits > 0)
    summary << minimumBackground << ',' << maximumBackground << ',' << minimumP
            << ',' << maximumP << ',' << minimumZ << ',' << maximumZ << '\n';
  else
    summary << "NA,NA,NA,NA,NA,NA\n";
  summary.close();

  std::cout << std::setprecision(10);
  std::cout << "\n=== Z' dielectron robustness test ===\n";
  std::cout << "Scenarios: " << results.size() << ", valid fits: " << validFits
            << '\n';
  if (foundBaseline) {
    std::cout << "Baseline (4 par, 500-3000 fit, 2350-2400 window): "
              << baseline.observed << " observed, " << baseline.expected
              << " background, p=" << baseline.localP
              << ", Z=" << baseline.localZ << '\n';
  }
  if (validFits > 0) {
    std::cout << "All valid scenarios background range: [" << minimumBackground
              << ", " << maximumBackground << "]\n";
    std::cout << "All valid scenarios local p range: [" << minimumP << ", "
              << maximumP << "]\n";
    std::cout << "All valid scenarios local Z range: [" << minimumZ << ", "
              << maximumZ << "] sigma\n";
  }

  MakeScenarioPlot(results, false,
                   std::string(outputDirectory) +
                       "/ZPrime_robustness_background.png");
  MakeScenarioPlot(results, true,
                   std::string(outputDirectory) +
                       "/ZPrime_robustness_localZ.png");
  std::cout << "Saved: " << scenariosPath << '\n';
  std::cout << "Saved: " << summaryPath << '\n';
  std::cout << "Educational robustness diagnostic only. These are local "
               "values; no look-elsewhere correction or full systematic "
               "uncertainty is included here.\n";

  delete data;
}

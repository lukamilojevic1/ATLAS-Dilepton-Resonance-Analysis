#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMatrixDSym.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace {

constexpr double kSqrtSGeV = 13000.0;
constexpr double kFitLowGeV = 500.0;
constexpr double kFitHighGeV = 3000.0;
constexpr double kCandidateLowGeV = 2350.0;
constexpr double kCandidateHighGeV = 2400.0;
constexpr double kBinWidthGeV = 50.0;
bool gRejectCandidateWindow = true;

double SmoothBackground(double massGeV, const double *parameters, int order) {
  if (gRejectCandidateWindow && massGeV >= kCandidateLowGeV &&
      massGeV < kCandidateHighGeV) {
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
  if (order >= 5)
    exponent += parameters[4] * logX * logX;
  double logValue = parameters[0] + parameters[1] * std::log1p(-x) +
                    exponent * logX;
  logValue = std::clamp(logValue, -700.0, 700.0);
  return std::exp(logValue);
}

double Background3(double *x, double *p) {
  return SmoothBackground(x[0], p, 3);
}

double Background4(double *x, double *p) {
  return SmoothBackground(x[0], p, 4);
}

double Background5(double *x, double *p) {
  return SmoothBackground(x[0], p, 5);
}

void ConfigureCommonParameters(TF1 &function, double logNormalisation) {
  function.SetParameter(0, logNormalisation);
  function.SetParameter(1, 5.0);
  function.SetParameter(2, -4.0);
  function.SetParLimits(0, -100.0, 100.0);
  function.SetParLimits(1, 0.0, 100.0);
  function.SetParLimits(2, -20.0, 10.0);
}

double ExpectedInCandidateBin(TF1 &function) {
  return function.Integral(kCandidateLowGeV, kCandidateHighGeV) /
         kBinWidthGeV;
}

double PoissonUpperTail(int observed, double mean) {
  if (observed <= 0)
    return 1.0;
  if (mean <= 0.0)
    return 0.0;
  double term = std::exp(-mean);
  double cdfBelow = term;
  for (int n = 1; n < observed; ++n) {
    term *= mean / n;
    cdfBelow += term;
  }
  return std::clamp(1.0 - cdfBelow, 0.0, 1.0);
}

double MaximumInRange(TH1F *histogram, double low, double high) {
  const int first = histogram->GetXaxis()->FindFixBin(low);
  const int last = histogram->GetXaxis()->FindFixBin(high - 0.001);
  double maximum = 0.0;
  for (int bin = first; bin <= last; ++bin)
    maximum = std::max(maximum, histogram->GetBinContent(bin));
  return maximum;
}

void StyleFunction(TF1 &function, int color, int style) {
  function.SetLineColor(color);
  function.SetLineStyle(style);
  function.SetLineWidth(3);
}

void DrawLabels(bool zoomed) {
  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.041);
  label.DrawLatex(0.15, 0.89, "ATLAS Open Data");
  label.SetTextSize(0.031);
  label.DrawLatex(0.15, 0.83,
                  "for education; dielectron data sideband fits");
  label.DrawLatex(0.15, 0.77,
                  zoomed ? "Candidate-region zoom"
                         : "Reduced ATLAS-style smooth-function family");
  label.SetTextSize(0.026);
  label.DrawLatex(0.15, 0.71,
                  "2350-2400 GeV excluded from all background fits");
}

void MakePlot(TH1F *data, TF1 &fit3, TF1 &fit4, TF1 &fit5,
              const std::string &outputPath, bool zoomed) {
  const double xLow = zoomed ? 1900.0 : kFitLowGeV;
  const double xHigh = zoomed ? 2700.0 : kFitHighGeV;
  const double maximum = MaximumInRange(data, xLow, xHigh);

  TCanvas *canvas = new TCanvas(zoomed ? "c_sideband_zoom" : "c_sideband_full",
                                "", 1050, 700);
  canvas->SetLeftMargin(0.11);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);
  if (!zoomed)
    canvas->SetLogy();

  data->SetTitle("");
  data->SetMarkerStyle(20);
  data->SetMarkerSize(1.05);
  data->SetLineColor(kBlack);
  data->GetXaxis()->SetRangeUser(xLow, xHigh);
  data->GetXaxis()->SetTitle("m_{ee} [GeV]");
  data->GetYaxis()->SetTitle("Events / 50 GeV");
  data->GetYaxis()->SetTitleOffset(1.15);
  data->SetMinimum(zoomed ? 0.0 : 0.02);
  data->SetMaximum(zoomed ? std::max(3.5, maximum + 1.0)
                          : std::max(50.0, maximum * 20.0));
  data->Draw("E1");

  TBox *candidateBox =
      new TBox(kCandidateLowGeV, zoomed ? 0.0 : 0.02, kCandidateHighGeV,
               data->GetMaximum());
  candidateBox->SetFillColorAlpha(kRed - 9, 0.45);
  candidateBox->SetLineColor(kRed + 1);
  candidateBox->SetLineStyle(2);
  candidateBox->Draw("SAME");

  fit3.Draw("SAME");
  fit4.Draw("SAME");
  fit5.Draw("SAME");
  data->Draw("E1 SAME");

  TLegend *legend = new TLegend(0.61, 0.61, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(data, "Data", "lep");
  legend->AddEntry(&fit3, "3-parameter sideband fit", "l");
  legend->AddEntry(&fit4, "4-parameter sideband fit (nominal)", "l");
  legend->AddEntry(&fit5, "5-parameter sideband fit", "l");
  legend->AddEntry(candidateBox, "Candidate bin: 2 events", "f");
  legend->Draw();

  DrawLabels(zoomed);
  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << std::endl;

  delete legend;
  delete candidateBox;
  delete canvas;
}

} // namespace

void ZPrimeDielectronSidebandFit(
    const char *inputFile =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis/data.root",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);

  TFile file(inputFile, "READ");
  if (file.IsZombie()) {
    std::cerr << "ERROR: cannot open " << inputFile << std::endl;
    return;
  }
  TH1F *source = dynamic_cast<TH1F *>(file.Get("hist_ee_mLL"));
  if (!source) {
    std::cerr << "ERROR: missing hist_ee_mLL in " << inputFile << std::endl;
    return;
  }
  TH1F *data = dynamic_cast<TH1F *>(source->Clone("ee_sideband_data"));
  data->SetDirectory(nullptr);
  file.Close();

  const double referenceMass = 1000.0;
  const double referenceX = referenceMass / kSqrtSGeV;
  const double referenceYield =
      std::max(0.1, data->GetBinContent(data->GetXaxis()->FindFixBin(referenceMass)));
  const double initialB = 5.0;
  const double initialPower = -4.0;
  const double initialLogNormalisation =
      std::log(referenceYield) - initialB * std::log1p(-referenceX) -
      initialPower * std::log(referenceX);

  TF1 fit3("sideband_fit3", Background3, kFitLowGeV, kFitHighGeV, 3);
  TF1 fit4("sideband_fit4", Background4, kFitLowGeV, kFitHighGeV, 4);
  TF1 fit5("sideband_fit5", Background5, kFitLowGeV, kFitHighGeV, 5);
  ConfigureCommonParameters(fit3, initialLogNormalisation);
  TFitResultPtr result3 = data->Fit(&fit3, "SLRQ0");

  ConfigureCommonParameters(fit4, fit3.GetParameter(0));
  fit4.SetParameter(0, fit3.GetParameter(0));
  fit4.SetParameter(1, fit3.GetParameter(1));
  fit4.SetParameter(2, fit3.GetParameter(2));
  fit4.SetParameter(3, 0.0);
  fit4.SetParLimits(3, -5.0, 5.0);
  TFitResultPtr result4 = data->Fit(&fit4, "SLRQ0");

  ConfigureCommonParameters(fit5, fit4.GetParameter(0));
  for (int parameter = 0; parameter < 4; ++parameter)
    fit5.SetParameter(parameter, fit4.GetParameter(parameter));
  fit5.SetParameter(4, 0.0);
  fit5.SetParLimits(3, -5.0, 5.0);
  fit5.SetParLimits(4, -2.0, 2.0);
  TFitResultPtr result5 = data->Fit(&fit5, "SLRQ0");

  gRejectCandidateWindow = false;
  StyleFunction(fit3, kGreen + 2, 7);
  StyleFunction(fit4, kBlue + 1, 1);
  StyleFunction(fit5, kMagenta + 2, 2);

  const double expected3 = ExpectedInCandidateBin(fit3);
  const double expected4 = ExpectedInCandidateBin(fit4);
  const double expected5 = ExpectedInCandidateBin(fit5);
  const double envelopeLow = std::min({expected3, expected4, expected5});
  const double envelopeHigh = std::max({expected3, expected4, expected5});
  const int candidateBin = data->GetXaxis()->FindFixBin(2375.0);
  const int observed =
      static_cast<int>(std::llround(data->GetBinContent(candidateBin)));
  const double nominalP = PoissonUpperTail(observed, expected4);
  const double envelopePMin = PoissonUpperTail(observed, envelopeLow);
  const double envelopePMax = PoissonUpperTail(observed, envelopeHigh);

  double nominalFitStat = std::numeric_limits<double>::quiet_NaN();
  if (result4.Get() && result4->IsValid()) {
    nominalFitStat = fit4.IntegralError(
                         kCandidateLowGeV, kCandidateHighGeV,
                         result4->GetParams(),
                         result4->GetCovarianceMatrix().GetMatrixArray()) /
                     kBinWidthGeV;
  }

  std::cout << "\n=== Dielectron sideband-fit estimate for 2350-2400 GeV ===\n";
  std::cout << "Observed data events: " << observed << '\n';
  std::cout << "Fit status (3,4,5 parameters): " << static_cast<int>(result3)
            << ", " << static_cast<int>(result4) << ", "
            << static_cast<int>(result5) << '\n';
  std::cout << std::setprecision(8);
  std::cout << "Expected background (3 parameter): " << expected3 << '\n';
  std::cout << "Expected background (4 parameter nominal): " << expected4
            << '\n';
  std::cout << "Expected background (5 parameter): " << expected5 << '\n';
  std::cout << "Function-choice envelope: [" << envelopeLow << ", "
            << envelopeHigh << "]\n";
  if (std::isfinite(nominalFitStat))
    std::cout << "Nominal fit statistical uncertainty: " << nominalFitStat
              << '\n';
  else
    std::cout << "Nominal fit statistical uncertainty: NA\n";
  std::cout << "Nominal local Poisson p (no uncertainties/LEE): " << nominalP
            << '\n';
  std::cout << "p range from function envelope only: [" << envelopePMin << ", "
            << envelopePMax << "]\n";

  const std::string csvPath =
      std::string(outputDirectory) + "/ZPrime_ee_sideband_fit.csv";
  std::ofstream csv(csvPath);
  csv << "observed,fit3_status,fit4_status,fit5_status,background_fit3,"
         "background_fit4_nominal,background_fit5,envelope_low,envelope_high,"
         "nominal_fit_stat,nominal_local_p,p_envelope_low,p_envelope_high\n";
  csv << std::setprecision(10) << observed << ',' << static_cast<int>(result3)
      << ',' << static_cast<int>(result4) << ',' << static_cast<int>(result5)
      << ',' << expected3 << ',' << expected4 << ',' << expected5 << ','
      << envelopeLow << ',' << envelopeHigh << ',';
  if (std::isfinite(nominalFitStat))
    csv << nominalFitStat;
  else
    csv << "NA";
  csv << ',' << nominalP << ',' << envelopePMin << ',' << envelopePMax << '\n';
  csv.close();

  MakePlot(data, fit3, fit4, fit5,
           std::string(outputDirectory) + "/ZPrime_ee_sideband_fit_full.png",
           false);
  MakePlot(data, fit3, fit4, fit5,
           std::string(outputDirectory) + "/ZPrime_ee_sideband_fit_zoom.png",
           true);
  std::cout << "Saved: " << csvPath << std::endl;
  std::cout << "Educational diagnostic only: no systematic, spurious-signal, "
               "or look-elsewhere correction.\n";

  delete data;
}

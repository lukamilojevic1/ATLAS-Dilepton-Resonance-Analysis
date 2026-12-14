#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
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

namespace {

constexpr double kLumiPb = 10064.0;
constexpr double kZoomLowGeV = 1500.0;
constexpr double kZoomHighGeV = 2600.0;

struct BackgroundSample {
  const char *name;
  double crossSectionPb;
  double sumWeights;
};

const BackgroundSample kBackgrounds[] = {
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

  const std::string cloneName = sample + "_" + histogramName + "_candidate_" +
                                std::to_string(gCloneCounter++);
  TH1F *histogram = dynamic_cast<TH1F *>(source->Clone(cloneName.c_str()));
  histogram->SetDirectory(nullptr);
  file->Close();
  delete file;
  return histogram;
}

TH1F *BuildBackground(const std::string &directory,
                      const std::string &histogramName) {
  TH1F *total = nullptr;
  for (const BackgroundSample &sample : kBackgrounds) {
    TH1F *histogram = LoadHistogram(directory, sample.name, histogramName);
    if (!histogram)
      continue;
    histogram->Scale(kLumiPb * sample.crossSectionPb / sample.sumWeights);
    if (!total) {
      total = dynamic_cast<TH1F *>(histogram->Clone(
          ("candidate_SM_" + histogramName).c_str()));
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
    return std::numeric_limits<double>::quiet_NaN();

  double term = std::exp(-mean);
  double cdfBelowObserved = term;
  for (int n = 1; n < observed; ++n) {
    term *= mean / n;
    cdfBelowObserved += term;
  }
  return std::clamp(1.0 - cdfBelowObserved, 0.0, 1.0);
}

void WriteOccupiedBins(const std::string &channel, TH1F *data, TH1F *background,
                       std::ofstream &csv) {
  const int firstBin = data->GetXaxis()->FindFixBin(kZoomLowGeV);
  const int lastBin = data->GetXaxis()->FindFixBin(kZoomHighGeV - 0.001);

  std::cout << "\n=== Occupied " << channel << " bins from "
            << static_cast<int>(kZoomLowGeV) << " to "
            << static_cast<int>(kZoomHighGeV) << " GeV ===\n";
  std::cout << "bin_GeV       data  SM          SM_stat     local_p\n";

  for (int bin = firstBin; bin <= lastBin; ++bin) {
    const int observed = static_cast<int>(std::llround(data->GetBinContent(bin)));
    if (observed <= 0)
      continue;

    const double low = data->GetXaxis()->GetBinLowEdge(bin);
    const double high = data->GetXaxis()->GetBinUpEdge(bin);
    const double expected = background->GetBinContent(bin);
    const double expectedStat = background->GetBinError(bin);
    const double pLocal = PoissonUpperTail(observed, expected);

    std::cout << std::setw(4) << static_cast<int>(low) << "-"
              << std::setw(7) << static_cast<int>(high) << std::setw(6)
              << observed << std::setw(12) << std::fixed << std::setprecision(6)
              << expected << std::setw(12) << expectedStat;
    if (std::isfinite(pLocal))
      std::cout << pLocal << '\n';
    else
      std::cout << "NA\n";

    csv << channel << ',' << low << ',' << high << ','
        << data->GetXaxis()->GetBinCenter(bin) << ',' << observed << ','
        << expected << ',' << expectedStat << ',';
    if (std::isfinite(pLocal))
      csv << pLocal << '\n';
    else
      csv << "NA\n";
  }
}

void MakeChannelPlot(const std::string &channel, TH1F *data, TH1F *background,
                     const std::string &outputDirectory) {
  TH1F *backgroundDisplay = dynamic_cast<TH1F *>(
      background->Clone(("candidate_SM_display_" + channel).c_str()));
  backgroundDisplay->SetDirectory(nullptr);
  for (int bin = 1; bin <= backgroundDisplay->GetNbinsX(); ++bin) {
    if (backgroundDisplay->GetBinContent(bin) < 0.0)
      backgroundDisplay->SetBinContent(bin, 0.0);
  }
  TH1F *backgroundBand = dynamic_cast<TH1F *>(
      backgroundDisplay->Clone(("candidate_SM_band_" + channel).c_str()));
  backgroundBand->SetDirectory(nullptr);

  const int firstBin = data->GetXaxis()->FindFixBin(kZoomLowGeV);
  const int lastBin = data->GetXaxis()->FindFixBin(kZoomHighGeV - 0.001);
  double maximum = 0.0;
  for (int bin = firstBin; bin <= lastBin; ++bin) {
    maximum = std::max(maximum, data->GetBinContent(bin));
    maximum = std::max(maximum, backgroundDisplay->GetBinContent(bin) +
                                    backgroundDisplay->GetBinError(bin));
  }

  TCanvas *canvas = new TCanvas(("c_candidate_" + channel).c_str(), "", 1050, 650);
  canvas->SetLeftMargin(0.11);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);

  data->SetTitle("");
  data->SetMarkerStyle(20);
  data->SetMarkerSize(1.25);
  data->SetLineColor(kBlack);
  data->SetMinimum(0.0);
  data->SetMaximum(std::max(3.5, maximum + 1.2));
  data->GetXaxis()->SetRangeUser(kZoomLowGeV, kZoomHighGeV);
  data->GetXaxis()->SetTitle("m_{ll} [GeV]");
  data->GetYaxis()->SetTitle("Events / 50 GeV");
  data->GetYaxis()->SetTitleOffset(1.15);
  data->Draw("E1");

  backgroundDisplay->SetLineColor(kAzure + 2);
  backgroundDisplay->SetLineWidth(2);
  backgroundDisplay->SetFillColorAlpha(kAzure - 9, 0.55);
  backgroundDisplay->Draw("HIST SAME");
  backgroundBand->SetLineColor(kGray + 2);
  backgroundBand->SetFillColor(kGray + 2);
  backgroundBand->SetFillStyle(3354);
  backgroundBand->Draw("E2 SAME");
  data->Draw("E1 SAME");

  TLatex binLabel;
  binLabel.SetTextAlign(22);
  binLabel.SetTextFont(42);
  binLabel.SetTextSize(0.035);
  for (int bin = firstBin; bin <= lastBin; ++bin) {
    const double count = data->GetBinContent(bin);
    if (count > 0.0)
      binLabel.DrawLatex(data->GetXaxis()->GetBinCenter(bin), count + 0.25,
                         std::to_string(static_cast<int>(std::llround(count))).c_str());
  }

  TLegend *legend = new TLegend(0.69, 0.76, 0.94, 0.91);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(data, "Data", "lep");
  legend->AddEntry(backgroundDisplay, "SM background", "lf");
  legend->AddEntry(backgroundBand, "MC stat. unc.", "f");
  legend->Draw();

  TLatex title;
  title.SetNDC();
  title.SetTextFont(42);
  title.SetTextSize(0.042);
  title.DrawLatex(0.14, 0.89, "ATLAS Open Data");
  title.SetTextSize(0.032);
  title.DrawLatex(0.14, 0.83, "for education; high-mass candidate-bin inspection");
  title.DrawLatex(0.14, 0.77,
                  channel == "ee" ? "Z' #rightarrow e^{+}e^{-}"
                                    : "Z' #rightarrow #mu^{+}#mu^{-}");
  title.SetTextSize(0.026);
  title.DrawLatex(0.14, 0.71, "Numbers above points are observed event counts");

  const std::string outputPath = outputDirectory +
                                 "/ZPrime_candidate_bins_" + channel + ".png";
  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << std::endl;

  delete legend;
  delete canvas;
  delete backgroundBand;
  delete backgroundDisplay;
}

} // namespace

void ZPrimeCandidateBins(
    const char *inputDirectory =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);

  const std::string csvPath =
      std::string(outputDirectory) + "/ZPrime_candidate_bins.csv";
  std::ofstream csv(csvPath);
  if (!csv) {
    std::cerr << "ERROR: cannot create " << csvPath << std::endl;
    return;
  }
  csv << "channel,bin_low_GeV,bin_high_GeV,bin_center_GeV,data,SM,SM_stat,"
         "local_p_data_vs_SM\n";

  const std::string channels[2] = {"ee", "mumu"};
  const std::string histogramNames[2] = {"hist_ee_mLL", "hist_mumu_mLL"};
  for (int i = 0; i < 2; ++i) {
    TH1F *data = LoadHistogram(inputDirectory, "data", histogramNames[i]);
    TH1F *background = BuildBackground(inputDirectory, histogramNames[i]);
    if (!data || !background) {
      std::cerr << "ERROR: cannot analyse " << channels[i] << std::endl;
      delete data;
      delete background;
      continue;
    }
    WriteOccupiedBins(channels[i], data, background, csv);
    MakeChannelPlot(channels[i], data, background, outputDirectory);
    delete data;
    delete background;
  }
  csv.close();

  std::cout << "Saved: " << csvPath << std::endl;
  std::cout << "Local p-values use nominal MC only and are not corrected for "
               "the look-elsewhere effect.\n";
}

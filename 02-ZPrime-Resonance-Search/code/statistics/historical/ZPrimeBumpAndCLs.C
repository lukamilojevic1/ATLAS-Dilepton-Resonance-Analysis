#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kLumiPb = 10064.0;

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

struct SignalPair {
  int massGeV;
  const char *electronName;
  double electronCrossSectionPb;
  double electronSumWeights;
  const char *muonName;
  double muonCrossSectionPb;
  double muonSumWeights;
};

const SignalPair kSignals[] = {
    {2000, "ZPrime2000_ee", 0.0088422, 19800.0,
     "ZPrime2000_mumu", 0.0088408, 983000.0},
    {3000, "ZPrime3000_ee", 0.00080617, 19600.0,
     "ZPrime3000_mumu", 0.0008045, 988000.0},
    {4000, "ZPrime4000_ee", 0.00010351, 19800.0,
     "ZPrime4000_mumu", 0.0001039, 986000.0},
    // The official 2020 metadata table has no sumWeights for DSID 301223.
    {5000, "ZPrime5000_ee", 0.0000183, 18000.0,
     "ZPrime5000_mumu", 0.0000184, 0.0},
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

  const std::string cloneName = sample + "_" + histogramName + "_bump_" +
                                std::to_string(gCloneCounter++);
  TH1F *histogram = dynamic_cast<TH1F *>(source->Clone(cloneName.c_str()));
  histogram->SetDirectory(nullptr);
  file->Close();
  delete file;
  return histogram;
}

void AddAndDelete(TH1F *&target, TH1F *source, const std::string &name) {
  if (!source)
    return;
  if (!target) {
    target = dynamic_cast<TH1F *>(source->Clone(name.c_str()));
    target->SetDirectory(nullptr);
  } else {
    target->Add(source);
  }
  delete source;
}

TH1F *BuildCombinedData(const std::string &directory) {
  TH1F *combined = nullptr;
  AddAndDelete(combined, LoadHistogram(directory, "data", "hist_ee_mLL"),
               "combined_data");
  AddAndDelete(combined, LoadHistogram(directory, "data", "hist_mumu_mLL"),
               "combined_data");
  return combined;
}

TH1F *BuildCombinedBackground(const std::string &directory) {
  TH1F *combined = nullptr;
  for (const BackgroundSample &sample : kBackgrounds) {
    for (const char *histogramName : {"hist_ee_mLL", "hist_mumu_mLL"}) {
      TH1F *histogram = LoadHistogram(directory, sample.name, histogramName);
      if (!histogram)
        continue;
      histogram->Scale(kLumiPb * sample.crossSectionPb / sample.sumWeights);
      AddAndDelete(combined, histogram, "combined_SM");
    }
  }
  return combined;
}

TH1F *BuildCombinedSignal(const std::string &directory,
                          const SignalPair &signal) {
  if (signal.electronSumWeights <= 0.0 || signal.muonSumWeights <= 0.0)
    return nullptr;

  TH1F *combined = nullptr;
  TH1F *electron =
      LoadHistogram(directory, signal.electronName, "hist_ee_mLL");
  if (electron) {
    electron->Scale(kLumiPb * signal.electronCrossSectionPb /
                    signal.electronSumWeights);
    AddAndDelete(combined, electron,
                 "combined_signal_" + std::to_string(signal.massGeV));
  }

  TH1F *muon = LoadHistogram(directory, signal.muonName, "hist_mumu_mLL");
  if (muon) {
    muon->Scale(kLumiPb * signal.muonCrossSectionPb / signal.muonSumWeights);
    AddAndDelete(combined, muon,
                 "combined_signal_" + std::to_string(signal.massGeV));
  }
  return combined;
}

double MaximumInRange(TH1F *histogram, double low, double high) {
  if (!histogram)
    return 0.0;
  const int first = histogram->GetXaxis()->FindFixBin(low);
  const int last = histogram->GetXaxis()->FindFixBin(high);
  double maximum = 0.0;
  for (int bin = first; bin <= last; ++bin)
    maximum = std::max(maximum, histogram->GetBinContent(bin));
  return maximum;
}

void MakeCombinedMassPlot(const std::string &inputDirectory,
                          const std::string &outputDirectory) {
  TH1F *data = BuildCombinedData(inputDirectory);
  TH1F *background = BuildCombinedBackground(inputDirectory);
  if (!data || !background) {
    std::cerr << "ERROR: cannot build combined mass plot" << std::endl;
    delete data;
    delete background;
    return;
  }

  std::vector<TH1F *> signals;
  for (int i = 0; i < 3; ++i) {
    TH1F *signal = BuildCombinedSignal(inputDirectory, kSignals[i]);
    if (signal)
      signals.push_back(signal);
  }

  const int colors[3] = {kRed + 1, kOrange + 7, kMagenta + 2};
  const int styles[3] = {1, 2, 7};
  for (std::size_t i = 0; i < signals.size(); ++i) {
    signals[i]->SetLineColor(colors[i]);
    signals[i]->SetLineStyle(styles[i]);
    signals[i]->SetLineWidth(3);
    signals[i]->SetFillStyle(0);
  }

  TH1F *backgroundDisplay =
      dynamic_cast<TH1F *>(background->Clone("combined_SM_display"));
  backgroundDisplay->SetDirectory(nullptr);
  for (int bin = 1; bin <= backgroundDisplay->GetNbinsX(); ++bin) {
    if (backgroundDisplay->GetBinContent(bin) < 0.0)
      backgroundDisplay->SetBinContent(bin, 0.0);
  }
  TH1F *backgroundBand =
      dynamic_cast<TH1F *>(backgroundDisplay->Clone("combined_SM_band"));
  backgroundBand->SetDirectory(nullptr);

  constexpr double xLow = 1000.0;
  constexpr double xHigh = 5500.0;
  double maximum = std::max(MaximumInRange(data, xLow, xHigh),
                            MaximumInRange(backgroundDisplay, xLow, xHigh));
  for (TH1F *signal : signals)
    maximum = std::max(maximum, MaximumInRange(signal, xLow, xHigh));

  TCanvas *canvas = new TCanvas("c_combined_mass", "", 950, 700);
  canvas->SetLeftMargin(0.12);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.12);
  canvas->SetLogy();

  data->SetTitle("");
  data->SetMarkerStyle(20);
  data->SetMarkerSize(1.0);
  data->SetLineColor(kBlack);
  data->SetMinimum(0.03);
  data->SetMaximum(std::max(30.0, 20.0 * maximum));
  data->GetXaxis()->SetRangeUser(xLow, xHigh);
  data->GetXaxis()->SetTitle("m_{ll} [GeV]");
  data->GetYaxis()->SetTitle("Events / 50 GeV");
  data->GetYaxis()->SetTitleOffset(1.25);
  data->Draw("E1");

  backgroundDisplay->SetLineColor(kAzure + 2);
  backgroundDisplay->SetLineWidth(2);
  backgroundDisplay->SetFillColorAlpha(kAzure - 9, 0.45);
  backgroundDisplay->Draw("HIST SAME");
  backgroundBand->SetLineColor(kGray + 2);
  backgroundBand->SetFillStyle(3354);
  backgroundBand->SetFillColor(kGray + 2);
  backgroundBand->Draw("E2 SAME");
  for (TH1F *signal : signals)
    signal->Draw("HIST SAME");
  data->Draw("E1 SAME");

  TLegend *legend = new TLegend(0.67, 0.59, 0.94, 0.90);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(data, "Data: ee + #mu#mu", "lep");
  legend->AddEntry(backgroundDisplay, "SM background", "lf");
  for (std::size_t i = 0; i < signals.size(); ++i)
    legend->AddEntry(signals[i],
                     Form("Z' %d GeV", kSignals[i].massGeV), "l");
  legend->Draw();

  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.040);
  label.DrawLatex(0.16, 0.88, "ATLAS Open Data");
  label.SetTextSize(0.032);
  label.DrawLatex(0.16, 0.83, "for education; #sqrt{s}=13 TeV, 10 fb^{-1}");
  label.DrawLatex(0.16, 0.78, "High-mass dilepton bump search");
  label.SetTextSize(0.026);
  label.DrawLatex(0.16, 0.72, "Negative finite-MC bins are drawn at zero");

  const std::string outputPath =
      outputDirectory + "/ZPrime_combined_mass_spectrum.png";
  canvas->SaveAs(outputPath.c_str());
  std::cout << "Saved: " << outputPath << std::endl;

  delete legend;
  delete canvas;
  delete backgroundBand;
  delete backgroundDisplay;
  for (TH1F *signal : signals)
    delete signal;
  delete background;
  delete data;
}

std::vector<std::string> SplitCSV(const std::string &line) {
  std::vector<std::string> fields;
  std::stringstream stream(line);
  std::string field;
  while (std::getline(stream, field, ','))
    fields.push_back(field);
  return fields;
}

struct CombinedCount {
  int massGeV = 0;
  int observed = 0;
  double background = 0.0;
  double backgroundStat2 = 0.0;
  double signal = 0.0;
  bool completeSignal = true;
  int channelsSeen = 0;
};

std::array<CombinedCount, 4> ReadCombinedCounts(const std::string &csvPath) {
  std::array<CombinedCount, 4> counts{};
  for (int i = 0; i < 4; ++i)
    counts[i].massGeV = 2000 + 1000 * i;

  std::ifstream input(csvPath);
  if (!input) {
    std::cerr << "ERROR: cannot open " << csvPath << std::endl;
    return counts;
  }

  std::string line;
  std::getline(input, line);
  while (std::getline(input, line)) {
    const std::vector<std::string> fields = SplitCSV(line);
    if (fields.size() < 12)
      continue;
    const int mass = std::stoi(fields[1]);
    const int index = (mass - 2000) / 1000;
    if (index < 0 || index >= 4)
      continue;

    CombinedCount &count = counts[index];
    count.observed += std::stoi(fields[4]);
    count.background += std::stod(fields[5]);
    const double backgroundStat = std::stod(fields[6]);
    count.backgroundStat2 += backgroundStat * backgroundStat;
    if (fields[8] == "NA")
      count.completeSignal = false;
    else
      count.signal += std::stod(fields[8]);
    ++count.channelsSeen;
  }
  return counts;
}

double PoissonCDF(int observed, double mean) {
  if (observed < 0 || mean < 0.0)
    return std::numeric_limits<double>::quiet_NaN();
  double term = std::exp(-mean);
  double sum = term;
  for (int n = 1; n <= observed; ++n) {
    term *= mean / n;
    sum += term;
  }
  return std::clamp(sum, 0.0, 1.0);
}

double CountingCLs(double mu, const CombinedCount &count) {
  const double denominator = PoissonCDF(count.observed, count.background);
  if (!(denominator > 0.0))
    return std::numeric_limits<double>::quiet_NaN();
  return PoissonCDF(count.observed,
                    count.background + mu * count.signal) /
         denominator;
}

double FindObservedMu95(const CombinedCount &count) {
  if (!count.completeSignal || count.channelsSeen != 2 || count.signal <= 0.0 ||
      count.background < 0.0)
    return std::numeric_limits<double>::quiet_NaN();

  double low = 0.0;
  double high = 1.0;
  while (CountingCLs(high, count) > 0.05 && high < 1.0e6)
    high *= 2.0;
  for (int iteration = 0; iteration < 120; ++iteration) {
    const double middle = 0.5 * (low + high);
    if (CountingCLs(middle, count) > 0.05)
      low = middle;
    else
      high = middle;
  }
  return high;
}

void MakeCLsPlot(const std::string &statisticsCSV,
                 const std::string &outputDirectory) {
  const auto counts = ReadCombinedCounts(statisticsCSV);
  const std::string outputCSV = outputDirectory + "/ZPrime_CLs95_limits.csv";
  std::ofstream csv(outputCSV);
  csv << "mass_GeV,data_combined,SM_combined,SM_stat_combined,"
         "signal_combined,observed_mu95_simple_CLs,model_excluded_at_95CL\n";

  TGraph *observedLimit = new TGraph();
  int graphPoint = 0;
  std::cout << "\n=== Combined ee + mumu simple counting CLs ===\n";
  std::cout << "mass  data  SM        signal    mu95      excluded(mu95<1)\n";
  for (const CombinedCount &count : counts) {
    const double mu95 = FindObservedMu95(count);
    const bool valid = std::isfinite(mu95);
    std::cout << std::setw(5) << count.massGeV << "  " << std::setw(4)
              << count.observed << "  " << std::setw(8) << std::fixed
              << std::setprecision(4) << count.background << "  ";
    if (count.completeSignal)
      std::cout << std::setw(8) << count.signal << "  ";
    else
      std::cout << std::setw(8) << "NA" << "  ";
    if (valid)
      std::cout << std::setw(8) << mu95 << "  " << (mu95 < 1.0 ? "YES" : "NO")
                << '\n';
    else
      std::cout << std::setw(8) << "NA" << "  NA\n";

    csv << count.massGeV << ',' << count.observed << ',' << count.background
        << ',' << std::sqrt(count.backgroundStat2) << ',';
    if (count.completeSignal)
      csv << count.signal << ',';
    else
      csv << "NA,";
    if (valid)
      csv << mu95 << ',' << (mu95 < 1.0 ? "YES" : "NO") << '\n';
    else
      csv << "NA,NA\n";

    if (valid)
      observedLimit->SetPoint(graphPoint++, count.massGeV, mu95);
  }
  csv.close();

  TCanvas *canvas = new TCanvas("c_cls", "", 900, 700);
  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.05);
  canvas->SetBottomMargin(0.12);
  canvas->SetLogy();

  TH1F *frame = canvas->DrawFrame(1700.0, 0.02, 5300.0, 20.0);
  frame->SetTitle("");
  frame->GetXaxis()->SetTitle("Z' mass [GeV]");
  frame->GetYaxis()->SetTitle("Observed 95% CL upper limit on signal strength #mu");
  frame->GetYaxis()->SetTitleOffset(1.35);

  TLine *modelLine = new TLine(1700.0, 1.0, 5300.0, 1.0);
  modelLine->SetLineColor(kRed + 1);
  modelLine->SetLineStyle(2);
  modelLine->SetLineWidth(3);
  modelLine->Draw();

  observedLimit->SetLineColor(kBlack);
  observedLimit->SetLineWidth(3);
  observedLimit->SetMarkerColor(kBlack);
  observedLimit->SetMarkerStyle(20);
  observedLimit->SetMarkerSize(1.4);
  observedLimit->Draw("LP SAME");

  TLegend *legend = new TLegend(0.54, 0.72, 0.92, 0.88);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->AddEntry(observedLimit, "Observed simple counting CL_{s}", "lp");
  legend->AddEntry(modelLine, "Z' benchmark (#mu = 1)", "l");
  legend->Draw();

  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.040);
  label.DrawLatex(0.17, 0.88, "ATLAS Open Data");
  label.SetTextSize(0.030);
  label.DrawLatex(0.17, 0.83, "for education; ee + #mu#mu FWHM counting");
  label.DrawLatex(0.17, 0.78, "Below #mu=1: benchmark excluded at 95% CL");
  label.SetTextSize(0.026);
  label.DrawLatex(0.17, 0.72, "Nominal MC only; no systematics or look-elsewhere correction");
  label.DrawLatex(0.62, 0.64, "5 TeV: NA (missing #Sigmaw)");

  const std::string outputPNG = outputDirectory + "/ZPrime_CLs95_limit.png";
  canvas->SaveAs(outputPNG.c_str());
  std::cout << "Saved: " << outputPNG << std::endl;
  std::cout << "Saved: " << outputCSV << std::endl;

  delete legend;
  delete modelLine;
  delete observedLimit;
  delete canvas;
}

} // namespace

void ZPrimeBumpAndCLs(
    const char *inputDirectory =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);
  const std::string statisticsCSV =
      std::string(outputDirectory) + "/ZPrime_window_statistics.csv";
  MakeCombinedMassPlot(inputDirectory, outputDirectory);
  MakeCLsPlot(statisticsCSV, outputDirectory);
  std::cout << "\nEducational result only: not an official ATLAS limit.\n";
}

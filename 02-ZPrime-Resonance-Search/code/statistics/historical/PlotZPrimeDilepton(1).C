#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH1F.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr double kLumiPb = 10064.0;

enum BackgroundGroup { kWJets = 0, kSingleTop, kTTbar, kDiboson, kZJets, kNBackgroundGroups };

struct Sample {
  const char *name;
  double crossSectionPb;
  double sumWeights;
  BackgroundGroup group;
};

const Sample kBackgrounds[] = {
    {"Zee", 1950.5295, 150277594200.0, kZJets},
    {"Zmumu", 1950.6321, 147334691090.0, kZJets},
    {"Ztautau", 1950.6321, 56171652547.3, kZJets},
    {"Wplusenu", 11500.4632, 473389396815.0, kWJets},
    {"Wplusmunu", 11500.4632, 446507925520.0, kWJets},
    {"Wplustaunu", 11500.4632, 670928468875.0, kWJets},
    {"Wminusenu", 8579.63498, 247538642447.0, kWJets},
    {"Wminusmunu", 8579.63498, 264338188182.0, kWJets},
    {"Wminustaunu", 8579.63498, 165195850954.0, kWJets},
    {"ZqqZll", 2.20355112, 3439266.11559, kDiboson},
    {"WqqZll", 3.4328, 241438.72705, kDiboson},
    {"WpqqWmlv", 24.708, 998250.783475, kDiboson},
    {"WplvWmqq", 24.724, 1069526.41899, kDiboson},
    {"WlvZqq", 11.42, 1111991.15979, kDiboson},
    {"llll", 1.2578, 7538705.8077, kDiboson},
    {"lllv", 4.6049, 5441475.00407, kDiboson},
    {"llvv", 12.466, 5039259.9696, kDiboson},
    {"lvvv", 3.2286, 1727991.07441, kDiboson},
    {"ttbar_lep", 452.693559, 49386600.0, kTTbar},
    {"single_top_tchan", 44.152, 4986200.0, kSingleTop},
    {"single_antitop_tchan", 26.276, 4989800.0, kSingleTop},
    {"single_top_schan", 2.06121, 997800.0, kSingleTop},
    {"single_antitop_schan", 1.288662, 995400.0, kSingleTop},
    {"single_top_wtchan", 35.845486, 4865800.0, kSingleTop},
    {"single_antitop_wtchan", 35.824406, 4945600.0, kSingleTop},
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

// The official 2020 metadata table does not publish sumWeights for DSID 301223.
// Therefore the 5 TeV dimuon sample is shown only in the unit-area shape plot.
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
    std::cerr << "Cannot open " << path << std::endl;
    delete file;
    return nullptr;
  }

  TH1F *source = dynamic_cast<TH1F *>(file->Get(histogramName.c_str()));
  if (!source) {
    std::cerr << "Missing histogram " << histogramName << " in " << path << std::endl;
    file->Close();
    delete file;
    return nullptr;
  }

  const std::string cloneName = sample + "_" + histogramName + "_clone_" +
                                std::to_string(gCloneCounter++);
  TH1F *histogram = dynamic_cast<TH1F *>(source->Clone(cloneName.c_str()));
  histogram->SetDirectory(nullptr);
  file->Close();
  delete file;
  return histogram;
}

void AddHistogram(TH1F *&target, TH1F *source, const std::string &name) {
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

std::array<TH1F *, kNBackgroundGroups>
BuildBackgrounds(const std::string &inputDirectory, const std::string &histogramName) {
  std::array<TH1F *, kNBackgroundGroups> groups{};
  for (const Sample &sample : kBackgrounds) {
    TH1F *histogram = LoadHistogram(inputDirectory, sample.name, histogramName);
    if (!histogram)
      continue;
    histogram->Scale(kLumiPb * sample.crossSectionPb / sample.sumWeights);
    AddHistogram(groups[sample.group], histogram,
                 std::string("group_") + std::to_string(sample.group) + "_" + histogramName);
  }
  return groups;
}

void StyleBackgrounds(std::array<TH1F *, kNBackgroundGroups> &groups) {
  const int colors[kNBackgroundGroups] = {kGreen + 1, kAzure + 8, kOrange - 3,
                                          kBlue - 6, kPink + 9};
  for (int i = 0; i < kNBackgroundGroups; ++i) {
    if (!groups[i])
      continue;
    groups[i]->SetFillColor(colors[i]);
    groups[i]->SetLineColor(colors[i]);
    groups[i]->SetLineWidth(1);
  }
}

std::vector<TH1F *> BuildPhysicalSignals(const std::string &inputDirectory,
                                         const std::string &histogramName,
                                         bool electronChannel) {
  std::vector<TH1F *> signals;
  const SignalSample *samples = electronChannel ? kElectronSignals : kMuonSignals;
  const int colors[4] = {kRed + 1, kOrange + 7, kMagenta + 2, kBlue + 2};
  const int styles[4] = {1, 2, 7, 9};
  for (int i = 0; i < 4; ++i) {
    if (samples[i].sumWeights <= 0.0)
      continue;
    TH1F *histogram = LoadHistogram(inputDirectory, samples[i].name, histogramName);
    if (!histogram)
      continue;
    histogram->Scale(kLumiPb * samples[i].crossSectionPb / samples[i].sumWeights);
    histogram->SetLineColor(colors[i]);
    histogram->SetLineStyle(styles[i]);
    histogram->SetLineWidth(3);
    histogram->SetFillStyle(0);
    histogram->SetTitle(Form("Z' %d GeV", samples[i].massGeV));
    signals.push_back(histogram);
  }
  return signals;
}

void MakeSearchPlot(const std::string &inputDirectory, const std::string &outputDirectory,
                    const std::string &histogramName, bool electronChannel) {
  TH1F *data = LoadHistogram(inputDirectory, "data", histogramName);
  if (!data)
    return;

  auto groups = BuildBackgrounds(inputDirectory, histogramName);
  StyleBackgrounds(groups);

  TH1F *total = nullptr;
  for (int i = 0; i < kNBackgroundGroups; ++i) {
    if (groups[i])
      AddHistogram(total, dynamic_cast<TH1F *>(groups[i]->Clone()),
                   "total_background_" + histogramName);
  }
  if (!total) {
    std::cerr << "No backgrounds were loaded for " << histogramName << std::endl;
    delete data;
    return;
  }

  auto signals = BuildPhysicalSignals(inputDirectory, histogramName, electronChannel);

  TCanvas *canvas = new TCanvas(("canvas_" + histogramName).c_str(), "", 850, 850);
  TPad *upper = new TPad("upper", "", 0.0, 0.30, 1.0, 1.0);
  TPad *lower = new TPad("lower", "", 0.0, 0.0, 1.0, 0.30);
  upper->SetBottomMargin(0.02);
  upper->SetLeftMargin(0.13);
  upper->SetRightMargin(0.04);
  upper->SetLogy();
  lower->SetTopMargin(0.03);
  lower->SetBottomMargin(0.35);
  lower->SetLeftMargin(0.13);
  lower->SetRightMargin(0.04);
  upper->Draw();
  lower->Draw();

  upper->cd();
  THStack *stack = new THStack(("stack_" + histogramName).c_str(), "");
  for (int i = 0; i < kNBackgroundGroups; ++i)
    if (groups[i])
      stack->Add(groups[i]);

  double maximum = std::max(data->GetMaximum(), total->GetMaximum());
  for (TH1F *signal : signals)
    maximum = std::max(maximum, signal->GetMaximum());

  data->SetTitle("");
  data->SetMarkerStyle(20);
  data->SetMarkerSize(0.9);
  data->SetLineColor(kBlack);
  data->SetMinimum(0.03);
  data->SetMaximum(std::max(100.0, 100.0 * maximum));
  data->GetYaxis()->SetTitle("Events / 50 GeV");
  data->GetYaxis()->SetTitleOffset(1.25);
  data->GetXaxis()->SetLabelSize(0.0);
  data->Draw("E1");
  stack->Draw("HIST SAME");

  total->SetFillStyle(3354);
  total->SetFillColor(kGray + 2);
  total->SetLineColor(kGray + 2);
  total->Draw("E2 SAME");
  for (TH1F *signal : signals)
    signal->Draw("HIST SAME");
  data->Draw("E1 SAME");

  TLegend *legend = new TLegend(0.60, 0.50, 0.95, 0.92);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.028);
  legend->AddEntry(data, "Data", "lep");
  legend->AddEntry(groups[kZJets], "Z/#gamma* #rightarrow l^{+}l^{-}", "f");
  legend->AddEntry(groups[kDiboson], "Diboson", "f");
  legend->AddEntry(groups[kTTbar], "t#bar{t}", "f");
  legend->AddEntry(groups[kSingleTop], "Single top", "f");
  legend->AddEntry(groups[kWJets], "W+jets", "f");
  legend->AddEntry(total, "MC stat. unc.", "f");
  for (TH1F *signal : signals)
    legend->AddEntry(signal, signal->GetTitle(), "l");
  legend->Draw();

  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.042);
  label.DrawLatex(0.17, 0.88, "ATLAS Open Data");
  label.SetTextSize(0.033);
  label.DrawLatex(0.17, 0.83, "#it{for education}");
  label.DrawLatex(0.17, 0.78, "#sqrt{s}=13 TeV, 10 fb^{-1}");
  label.DrawLatex(0.17, 0.73,
                  electronChannel ? "Z' #rightarrow e^{+}e^{-}" : "Z' #rightarrow #mu^{+}#mu^{-}");
  if (!electronChannel) {
    label.SetTextSize(0.026);
    label.DrawLatex(0.17, 0.68, "5 TeV signal: shape plot only (missing official #Sigmaw)");
  }

  lower->cd();
  TH1F *ratio = dynamic_cast<TH1F *>(data->Clone(("ratio_" + histogramName).c_str()));
  ratio->Divide(total);
  ratio->SetTitle("");
  ratio->SetMinimum(0.0);
  ratio->SetMaximum(2.0);
  ratio->GetYaxis()->SetTitle("Data / SM");
  ratio->GetYaxis()->SetNdivisions(505);
  ratio->GetYaxis()->SetTitleSize(0.10);
  ratio->GetYaxis()->SetLabelSize(0.085);
  ratio->GetYaxis()->SetTitleOffset(0.55);
  ratio->GetXaxis()->SetTitle(electronChannel ? "m_{ee} [GeV]" : "m_{#mu#mu} [GeV]");
  ratio->GetXaxis()->SetTitleSize(0.12);
  ratio->GetXaxis()->SetLabelSize(0.10);
  ratio->GetXaxis()->SetTitleOffset(1.15);
  ratio->Draw("E1");

  TH1F *ratioBand = dynamic_cast<TH1F *>(total->Clone(("ratio_band_" + histogramName).c_str()));
  for (int bin = 1; bin <= ratioBand->GetNbinsX(); ++bin) {
    const double content = total->GetBinContent(bin);
    const double error = total->GetBinError(bin);
    ratioBand->SetBinContent(bin, content > 0.0 ? 1.0 : 0.0);
    ratioBand->SetBinError(bin, content > 0.0 ? error / content : 0.0);
  }
  ratioBand->SetFillStyle(3354);
  ratioBand->SetFillColor(kGray + 2);
  ratioBand->SetLineColor(kGray + 2);
  ratioBand->Draw("E2 SAME");
  TLine *one = new TLine(ratio->GetXaxis()->GetXmin(), 1.0,
                         ratio->GetXaxis()->GetXmax(), 1.0);
  one->SetLineColor(kGray + 3);
  one->SetLineStyle(2);
  one->Draw("SAME");
  ratio->Draw("E1 SAME");

  const std::string channel = electronChannel ? "ee" : "mumu";
  canvas->SaveAs((outputDirectory + "/ZPrime_search_" + channel + ".png").c_str());
}

void MakeShapePlot(const std::string &inputDirectory, const std::string &outputDirectory,
                   bool electronChannel) {
  const SignalSample *samples = electronChannel ? kElectronSignals : kMuonSignals;
  const std::string histogramName = electronChannel ? "hist_ee_mLL" : "hist_mumu_mLL";
  std::vector<TH1F *> shapes;
  const int colors[4] = {kRed + 1, kOrange + 7, kMagenta + 2, kBlue + 2};
  const int styles[4] = {1, 2, 7, 9};
  double maximum = 0.0;

  for (int i = 0; i < 4; ++i) {
    TH1F *shape = LoadHistogram(inputDirectory, samples[i].name, histogramName);
    if (!shape)
      continue;
    const double integral = shape->Integral();
    if (integral != 0.0)
      shape->Scale(1.0 / integral);
    shape->SetLineColor(colors[i]);
    shape->SetLineStyle(styles[i]);
    shape->SetLineWidth(3);
    shape->SetFillStyle(0);
    shape->SetTitle(Form("Z' %d GeV", samples[i].massGeV));
    maximum = std::max(maximum, shape->GetMaximum());
    shapes.push_back(shape);
  }
  if (shapes.empty())
    return;

  TCanvas *canvas = new TCanvas(electronChannel ? "shape_ee" : "shape_mumu", "", 850, 650);
  canvas->SetLeftMargin(0.13);
  canvas->SetRightMargin(0.04);
  canvas->SetBottomMargin(0.13);
  shapes.front()->SetTitle("");
  shapes.front()->SetMinimum(0.0);
  shapes.front()->SetMaximum(1.25 * maximum);
  shapes.front()->GetXaxis()->SetTitle(electronChannel ? "m_{ee} [GeV]" : "m_{#mu#mu} [GeV]");
  shapes.front()->GetYaxis()->SetTitle("Unit-area signal shape");
  shapes.front()->GetYaxis()->SetTitleOffset(1.25);
  shapes.front()->Draw("HIST");
  for (std::size_t i = 1; i < shapes.size(); ++i)
    shapes[i]->Draw("HIST SAME");

  TLegend *legend = new TLegend(0.67, 0.68, 0.94, 0.91);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  for (TH1F *shape : shapes)
    legend->AddEntry(shape, shape->GetTitle(), "l");
  legend->Draw();

  TLatex label;
  label.SetNDC();
  label.SetTextFont(42);
  label.SetTextSize(0.042);
  label.DrawLatex(0.17, 0.88, "ATLAS Open Data MC");
  label.SetTextSize(0.033);
  label.DrawLatex(0.17, 0.83, "#it{for education}; shapes normalised to unit area");

  const std::string channel = electronChannel ? "ee" : "mumu";
  canvas->SaveAs((outputDirectory + "/ZPrime_shapes_" + channel + ".png").c_str());
}

} // namespace

void PlotZPrimeDilepton(
    const char *inputDirectory =
        "/home/luka/CERN_ZPrimeDileptonAnalysis/Output_ZPrimeDileptonAnalysis",
    const char *outputDirectory = "/home/luka/CERN_ZPrimePlotting/histograms") {
  gStyle->SetOptStat(0);
  gSystem->mkdir(outputDirectory, true);

  MakeSearchPlot(inputDirectory, outputDirectory, "hist_ee_mLL", true);
  MakeSearchPlot(inputDirectory, outputDirectory, "hist_mumu_mLL", false);
  MakeShapePlot(inputDirectory, outputDirectory, true);
  MakeShapePlot(inputDirectory, outputDirectory, false);

  std::cout << "Created ZPrime search and shape plots in " << outputDirectory << std::endl;
}

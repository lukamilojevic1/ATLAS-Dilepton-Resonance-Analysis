#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

namespace {
TH1F *g_signal_template = nullptr;
TH1F *g_background_template = nullptr;

constexpr double kLuminosityPb = 10064.0;
constexpr double kNominalMZGeV = 91.1876;
constexpr double kFitMinGeV = 75.0;
constexpr double kFitMaxGeV = 107.0;

const std::string kConfigPath =
    "../config/Files_base.txt";
const std::string kOutputDirectory =
    "../reproduced/";

struct ChannelResult {
    bool valid = false;
    int fit_status = -1;
    double delta_m = 0.0;
    double delta_m_error = 0.0;
    double measured_mZ = 0.0;
    double signal_norm = 0.0;
    double signal_norm_error = 0.0;
    double background_norm = 0.0;
    double background_norm_error = 0.0;
    double chi2 = 0.0;
    int ndf = 0;
    double chi2_ndf = 0.0;
};

Double_t channel_template_model(Double_t *x, Double_t *p)
{
    // p[0]: pomeraj signalnog template-a u GeV
    // p[1]: normalizacija signala
    // p[2]: normalizacija ukupne pozadine
    const double signal = g_signal_template->Interpolate(x[0] - p[0]);
    const double background = g_background_template->Interpolate(x[0]);
    return p[1] * signal + p[2] * background;
}

ChannelResult run_channel(const std::string &histogram_name,
                          const std::string &signal_sample,
                          const std::string &tag,
                          const std::string &channel_title,
                          const std::string &mass_subscript,
                          const std::string &x_axis_title)
{
    ChannelResult summary;
    std::ifstream config(kConfigPath);
    if (!config) {
        std::cerr << "GRESKA: ne mogu da otvorim " << kConfigPath << std::endl;
        return summary;
    }

    TH1F *data_histogram = nullptr;
    g_signal_template = nullptr;
    g_background_template = nullptr;

    std::string line;
    while (std::getline(config, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }

        std::stringstream parser(line);
        std::string name;
        std::string cross_section_text;
        std::string sum_weights_text;
        std::string efficiency_text;

        std::getline(parser, name, '|');
        std::getline(parser, cross_section_text, '|');
        std::getline(parser, sum_weights_text, '|');
        std::getline(parser, efficiency_text);

        if (name.empty()) {
            continue;
        }

        const std::string file_name = name + ".root";
        TFile input_file(file_name.c_str(), "READ");
        if (input_file.IsZombie()) {
            std::cerr << "GRESKA: ne mogu da otvorim " << file_name << std::endl;
            return summary;
        }

        auto *source = dynamic_cast<TH1F *>(
            input_file.Get(histogram_name.c_str()));
        if (!source) {
            std::cerr << "GRESKA: " << histogram_name << " ne postoji u "
                      << file_name << std::endl;
            return summary;
        }

        const std::string clone_name =
            "scaled_" + tag + "_" + name + "_" + histogram_name;
        auto *histogram = dynamic_cast<TH1F *>(source->Clone(clone_name.c_str()));
        histogram->SetDirectory(nullptr);

        if (name == "data") {
            data_histogram = histogram;
            continue;
        }

        const double cross_section_pb = std::stod(cross_section_text);
        const double sum_weights = std::stod(sum_weights_text);
        const double efficiency = std::stod(efficiency_text);
        const double scale = kLuminosityPb * cross_section_pb /
                             (sum_weights * efficiency);
        histogram->Scale(scale);

        // Za merenje mase samo direktni Zee ili Zmumu uzorak je signal.
        // Svi ostali MC procesi, ukljucujuci Ztautau, ulaze u pozadinu.
        if (name == signal_sample) {
            g_signal_template = dynamic_cast<TH1F *>(
                histogram->Clone(("signal_template_" + tag).c_str()));
            g_signal_template->SetDirectory(nullptr);
        } else if (!g_background_template) {
            g_background_template = dynamic_cast<TH1F *>(
                histogram->Clone(("background_template_" + tag).c_str()));
            g_background_template->SetDirectory(nullptr);
        } else {
            g_background_template->Add(histogram);
        }
    }

    if (!data_histogram || !g_signal_template || !g_background_template) {
        std::cerr << "GRESKA: nedostaje Data, " << signal_sample
                  << " signal ili background za kanal " << tag << std::endl;
        return summary;
    }

    TF1 model(("channel_template_model_" + tag).c_str(),
              channel_template_model, kFitMinGeV, kFitMaxGeV, 3);
    model.SetParNames("Delta_m", "Signal_norm", "Background_norm");
    model.SetParameters(0.0, 1.0, 1.0);
    model.SetParLimits(0, -2.0, 2.0);
    model.SetParLimits(1, 0.75, 1.25);
    model.SetParLimits(2, 0.0, 5.0);
    model.SetNpx(1000);

    std::cout << "\n===== FIT KANALA " << tag << " =====" << std::endl;
    TFitResultPtr fit_result = data_histogram->Fit(&model, "RS0");
    summary.fit_status = static_cast<int>(fit_result);
    if (!fit_result.Get()) {
        std::cerr << "GRESKA: ROOT nije vratio rezultat fita za "
                  << tag << std::endl;
        return summary;
    }

    summary.valid = true;
    summary.delta_m = fit_result->Parameter(0);
    summary.delta_m_error = fit_result->ParError(0);
    summary.measured_mZ = kNominalMZGeV + summary.delta_m;
    summary.signal_norm = fit_result->Parameter(1);
    summary.signal_norm_error = fit_result->ParError(1);
    summary.background_norm = fit_result->Parameter(2);
    summary.background_norm_error = fit_result->ParError(2);
    summary.chi2 = fit_result->Chi2();
    summary.ndf = fit_result->Ndf();
    summary.chi2_ndf =
        summary.ndf > 0 ? summary.chi2 / summary.ndf : 0.0;

    auto *fit_prediction = dynamic_cast<TH1F *>(
        data_histogram->Clone(("fit_prediction_" + tag).c_str()));
    fit_prediction->Reset("ICES");

    for (int bin = 1; bin <= fit_prediction->GetNbinsX(); ++bin) {
        const double x = fit_prediction->GetBinCenter(bin);
        const double shifted_x = x - summary.delta_m;
        const int signal_bin = g_signal_template->FindBin(shifted_x);
        const int background_bin = g_background_template->FindBin(x);
        const double signal_error =
            summary.signal_norm * g_signal_template->GetBinError(signal_bin);
        const double background_error = summary.background_norm *
                                        g_background_template->GetBinError(
                                            background_bin);

        fit_prediction->SetBinContent(bin, model.Eval(x));
        fit_prediction->SetBinError(
            bin, std::hypot(signal_error, background_error));
    }

    auto *ratio = dynamic_cast<TH1F *>(
        data_histogram->Clone(("data_over_fit_" + tag).c_str()));
    ratio->Divide(fit_prediction);

    gStyle->SetOptStat(0);
    TCanvas canvas(("canvas_" + tag).c_str(),
                   ("ATLAS Open Data " + tag + " template fit").c_str(),
                   900, 850);
    TPad upper_pad(("upper_pad_" + tag).c_str(), "upper", 0.0, 0.30, 1.0, 1.0);
    TPad lower_pad(("lower_pad_" + tag).c_str(), "lower", 0.0, 0.0, 1.0, 0.30);
    upper_pad.SetBottomMargin(0.03);
    lower_pad.SetTopMargin(0.03);
    lower_pad.SetBottomMargin(0.32);
    upper_pad.Draw();
    lower_pad.Draw();

    upper_pad.cd();
    const std::string plot_title = "ATLAS Open Data: " + channel_title +
        " MC-template fit;" + x_axis_title + ";Events / bin";
    data_histogram->SetTitle(plot_title.c_str());
    data_histogram->SetMarkerStyle(20);
    data_histogram->SetMarkerSize(0.85);
    data_histogram->SetLineColor(kBlack);
    data_histogram->GetXaxis()->SetRangeUser(kFitMinGeV, kFitMaxGeV);
    data_histogram->SetMinimum(0.0);
    data_histogram->SetMaximum(
        1.28 * std::max(data_histogram->GetMaximum(),
                        fit_prediction->GetMaximum()));
    data_histogram->Draw("E1");

    fit_prediction->SetLineColor(kRed + 1);
    fit_prediction->SetLineWidth(3);
    fit_prediction->SetFillStyle(0);
    fit_prediction->Draw("HIST SAME");
    data_histogram->Draw("E1 SAME");

    TLegend legend(0.57, 0.70, 0.88, 0.87);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(data_histogram, "ATLAS Open Data", "lep");
    legend.AddEntry(fit_prediction, "Fitted MC template", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.035);
    label.DrawLatex(0.15, 0.86, "#sqrt{s} = 13 TeV, 10 fb^{-1}");
    label.DrawLatex(0.15, 0.80, channel_title.c_str());
    label.DrawLatex(
        0.15, 0.74,
        Form("m_{Z,%s}^{template} = %.3f #pm %.3f GeV",
             mass_subscript.c_str(), summary.measured_mZ,
             summary.delta_m_error));

    lower_pad.cd();
    ratio->SetTitle("");
    ratio->SetMarkerStyle(20);
    ratio->SetMarkerSize(0.75);
    ratio->GetXaxis()->SetRangeUser(kFitMinGeV, kFitMaxGeV);
    ratio->GetYaxis()->SetRangeUser(0.80, 1.20);
    ratio->GetYaxis()->SetTitle("Data / Fit");
    ratio->GetXaxis()->SetTitle(x_axis_title.c_str());
    ratio->GetYaxis()->SetNdivisions(505);
    ratio->GetYaxis()->SetTitleSize(0.10);
    ratio->GetYaxis()->SetTitleOffset(0.48);
    ratio->GetYaxis()->SetLabelSize(0.085);
    ratio->GetXaxis()->SetTitleSize(0.12);
    ratio->GetXaxis()->SetTitleOffset(1.05);
    ratio->GetXaxis()->SetLabelSize(0.10);
    ratio->Draw("E1");

    TLine unity(kFitMinGeV, 1.0, kFitMaxGeV, 1.0);
    unity.SetLineStyle(2);
    unity.Draw("SAME");

    canvas.SaveAs((kOutputDirectory + "fit_Z_" + tag + ".png").c_str());

    TFile output_root(
        (kOutputDirectory + "fit_Z_" + tag + ".root").c_str(),
        "RECREATE");
    data_histogram->Write(("data_" + histogram_name).c_str());
    g_signal_template->Write(("scaled_" + signal_sample + "_signal").c_str());
    g_background_template->Write("scaled_total_background");
    fit_prediction->Write("fitted_total_prediction");
    ratio->Write("data_over_fit");
    model.Write("channel_template_fit_function");
    output_root.Close();

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "FIT_STATUS [" << tag << "] = " << summary.fit_status << '\n';
    std::cout << "Delta_m [" << tag << "] = " << summary.delta_m
              << " +/- " << summary.delta_m_error << " GeV\n";
    std::cout << "TEMPLATE mZ [" << tag << "] = " << summary.measured_mZ
              << " +/- " << summary.delta_m_error
              << " GeV (statistical fit error only)\n";
    std::cout << "Signal_norm [" << tag << "] = " << summary.signal_norm
              << " +/- " << summary.signal_norm_error << '\n';
    std::cout << "Background_norm [" << tag << "] = "
              << summary.background_norm << " +/- "
              << summary.background_norm_error << '\n';
    std::cout << "chi2/ndf [" << tag << "] = " << summary.chi2 << "/"
              << summary.ndf << " = " << summary.chi2_ndf << std::endl;

    return summary;
}
} // namespace

void fit_Z_channels()
{
    const ChannelResult electron = run_channel(
        "hist_ee_mLL", "Zee", "ee", "Z #rightarrow e^{+}e^{-}",
        "ee", "m_{ee} [GeV]");
    const ChannelResult muon = run_channel(
        "hist_mumu_mLL", "Zmumu", "mumu", "Z #rightarrow #mu^{+}#mu^{-}",
        "#mu#mu", "m_{#mu#mu} [GeV]");

    if (!electron.valid || !muon.valid) {
        std::cerr << "GRESKA: poredjenje nije napravljeno jer jedan kanal "
                     "nema validan rezultat."
                  << std::endl;
        return;
    }

    const double mass_difference =
        electron.measured_mZ - muon.measured_mZ;
    const double mass_difference_error =
        std::hypot(electron.delta_m_error, muon.delta_m_error);

    const double smallest_mass = std::min(
        {electron.measured_mZ, muon.measured_mZ, kNominalMZGeV});
    const double largest_mass = std::max(
        {electron.measured_mZ, muon.measured_mZ, kNominalMZGeV});
    const double margin = std::max(0.04, 0.35 * (largest_mass - smallest_mass));

    gStyle->SetOptStat(0);
    TCanvas comparison("channel_comparison", "Z mass channel comparison",
                       900, 650);
    comparison.SetLeftMargin(0.18);
    comparison.SetRightMargin(0.06);
    comparison.SetBottomMargin(0.15);

    TH2F frame("channel_comparison_frame",
               "Electron and muon template fits;m_{Z} [GeV];Channel",
               100, smallest_mass - margin, largest_mass + margin,
               2, 0.5, 2.5);
    frame.GetYaxis()->SetBinLabel(1, "e^{+}e^{-}");
    frame.GetYaxis()->SetBinLabel(2, "#mu^{+}#mu^{-}");
    frame.GetYaxis()->SetLabelSize(0.055);
    frame.GetXaxis()->SetTitleSize(0.05);
    frame.GetXaxis()->SetLabelSize(0.045);
    frame.Draw();

    TLine reference(kNominalMZGeV, 0.5, kNominalMZGeV, 2.5);
    reference.SetLineColor(kBlue + 1);
    reference.SetLineStyle(2);
    reference.SetLineWidth(3);
    reference.Draw("SAME");

    TGraphErrors points(2);
    points.SetPoint(0, electron.measured_mZ, 1.0);
    points.SetPointError(0, electron.delta_m_error, 0.0);
    points.SetPoint(1, muon.measured_mZ, 2.0);
    points.SetPointError(1, muon.delta_m_error, 0.0);
    points.SetMarkerStyle(20);
    points.SetMarkerSize(1.4);
    points.SetLineWidth(2);
    points.SetLineColor(kBlack);
    points.Draw("P SAME");

    TLegend legend(0.55, 0.74, 0.92, 0.89);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(&points, "Template fits (stat. only)", "pe");
    legend.AddEntry(&reference, "Reference 91.1876 GeV", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.038);
    label.DrawLatex(
        0.20, 0.83,
        Form("m_{Z,ee} = %.4f #pm %.4f GeV",
             electron.measured_mZ, electron.delta_m_error));
    label.DrawLatex(
        0.20, 0.77,
        Form("m_{Z,#mu#mu} = %.4f #pm %.4f GeV",
             muon.measured_mZ, muon.delta_m_error));
    label.DrawLatex(
        0.20, 0.71,
        Form("m_{Z,ee} - m_{Z,#mu#mu} = %.4f #pm %.4f GeV",
             mass_difference, mass_difference_error));

    comparison.SaveAs(
        (kOutputDirectory + "fit_Z_kanali_poredjenje.png").c_str());

    std::ofstream report(kOutputDirectory +
                         "fit_Z_kanali_rezultat.txt");
    report << "CUSTOM EDUCATIONAL ANALYSIS - not an official ATLAS measurement\n";
    report << "Official ATLAS Open Data histograms and MC normalisation are used.\n";
    report << "All quoted fit uncertainties are statistical only.\n\n";
    report << std::fixed << std::setprecision(6);
    report << "EE FIT_STATUS = " << electron.fit_status << '\n';
    report << "EE Delta_m = " << electron.delta_m << " +/- "
           << electron.delta_m_error << " GeV\n";
    report << "EE TEMPLATE mZ = " << electron.measured_mZ << " +/- "
           << electron.delta_m_error << " GeV\n";
    report << "EE Signal_norm = " << electron.signal_norm << " +/- "
           << electron.signal_norm_error << '\n';
    report << "EE Background_norm = " << electron.background_norm << " +/- "
           << electron.background_norm_error << '\n';
    report << "EE chi2/ndf = " << electron.chi2 << "/" << electron.ndf
           << " = " << electron.chi2_ndf << "\n\n";
    report << "MUMU FIT_STATUS = " << muon.fit_status << '\n';
    report << "MUMU Delta_m = " << muon.delta_m << " +/- "
           << muon.delta_m_error << " GeV\n";
    report << "MUMU TEMPLATE mZ = " << muon.measured_mZ << " +/- "
           << muon.delta_m_error << " GeV\n";
    report << "MUMU Signal_norm = " << muon.signal_norm << " +/- "
           << muon.signal_norm_error << '\n';
    report << "MUMU Background_norm = " << muon.background_norm << " +/- "
           << muon.background_norm_error << '\n';
    report << "MUMU chi2/ndf = " << muon.chi2 << "/" << muon.ndf
           << " = " << muon.chi2_ndf << "\n\n";
    report << "mZ(ee) - mZ(mumu) = " << mass_difference << " +/- "
           << mass_difference_error << " GeV (statistical only)\n";
    report << "Reference mZ used by the template method = "
           << kNominalMZGeV << " GeV\n";
    report.close();

    std::cout << "\n===== POREDJENJE KANALA =====\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "mZ(ee) - mZ(mumu) = " << mass_difference << " +/- "
              << mass_difference_error
              << " GeV (statistical fit error only)\n";
    std::cout << "Rezultati su sacuvani u ../reproduced."
              << std::endl;
}

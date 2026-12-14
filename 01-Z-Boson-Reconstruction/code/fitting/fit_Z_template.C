#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TH1F.h>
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

Double_t template_model(Double_t *x, Double_t *p)
{
    // p[0]: shift of the signal template in GeV
    // p[1]: signal normalisation
    // p[2]: background normalisation
    const double signal = g_signal_template->Interpolate(x[0] - p[0]);
    const double background = g_background_template->Interpolate(x[0]);
    return p[1] * signal + p[2] * background;
}

bool is_signal_sample(const std::string &name)
{
    return name == "Zee" || name == "Zmumu" || name == "Ztautau";
}
} // namespace

void fit_Z_template()
{
    const double luminosity_pb = 10064.0;
    const double nominal_mZ_GeV = 91.1876;
    const double fit_min_GeV = 75.0;
    const double fit_max_GeV = 107.0;

    const std::string config_path =
        "../config/Files_base.txt";
    const std::string output_directory =
        "../reproduced/";

    std::ifstream config(config_path);
    if (!config) {
        std::cerr << "GRESKA: ne mogu da otvorim " << config_path << std::endl;
        return;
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
            return;
        }

        auto *source = dynamic_cast<TH1F *>(input_file.Get("hist_mLL"));
        if (!source) {
            std::cerr << "GRESKA: hist_mLL ne postoji u " << file_name
                      << std::endl;
            return;
        }

        auto *histogram = dynamic_cast<TH1F *>(
            source->Clone(("scaled_" + name).c_str()));
        histogram->SetDirectory(nullptr);

        if (name == "data") {
            data_histogram = histogram;
            continue;
        }

        const double cross_section_pb = std::stod(cross_section_text);
        const double sum_weights = std::stod(sum_weights_text);
        const double efficiency = std::stod(efficiency_text);
        const double scale = luminosity_pb * cross_section_pb /
                             (sum_weights * efficiency);
        histogram->Scale(scale);

        if (is_signal_sample(name)) {
            if (!g_signal_template) {
                g_signal_template = dynamic_cast<TH1F *>(
                    histogram->Clone("signal_template"));
                g_signal_template->SetDirectory(nullptr);
            } else {
                g_signal_template->Add(histogram);
            }
        } else {
            if (!g_background_template) {
                g_background_template = dynamic_cast<TH1F *>(
                    histogram->Clone("background_template"));
                g_background_template->SetDirectory(nullptr);
            } else {
                g_background_template->Add(histogram);
            }
        }
    }

    if (!data_histogram || !g_signal_template || !g_background_template) {
        std::cerr << "GRESKA: Data, signal ili background template nedostaje."
                  << std::endl;
        return;
    }

    TF1 model("template_model", template_model,
              fit_min_GeV, fit_max_GeV, 3);
    model.SetParNames("Delta_m", "Signal_norm", "Background_norm");
    model.SetParameters(0.0, 1.0, 1.0);
    model.SetParLimits(0, -2.0, 2.0);
    model.SetParLimits(1, 0.80, 1.20);
    model.SetParLimits(2, 0.50, 1.50);

    TFitResultPtr result = data_histogram->Fit(&model, "RS0");
    const int fit_status = static_cast<int>(result);
    if (!result.Get()) {
        std::cerr << "GRESKA: ROOT nije vratio rezultat fita." << std::endl;
        return;
    }

    const double delta_m = result->Parameter(0);
    const double delta_m_error = result->ParError(0);
    const double measured_mZ = nominal_mZ_GeV + delta_m;
    const double signal_norm = result->Parameter(1);
    const double signal_norm_error = result->ParError(1);
    const double background_norm = result->Parameter(2);
    const double background_norm_error = result->ParError(2);
    const double chi2 = result->Chi2();
    const int ndf = result->Ndf();
    const double chi2_ndf = ndf > 0 ? chi2 / ndf : 0.0;

    auto *fit_prediction = dynamic_cast<TH1F *>(
        data_histogram->Clone("fit_prediction"));
    fit_prediction->Reset("ICES");

    for (int bin = 1; bin <= fit_prediction->GetNbinsX(); ++bin) {
        const double x = fit_prediction->GetBinCenter(bin);
        const double shifted_x = x - delta_m;
        const double fitted_value = model.Eval(x);

        const int signal_bin = g_signal_template->FindBin(shifted_x);
        const int background_bin = g_background_template->FindBin(x);
        const double signal_error =
            signal_norm * g_signal_template->GetBinError(signal_bin);
        const double background_error =
            background_norm * g_background_template->GetBinError(background_bin);

        fit_prediction->SetBinContent(bin, fitted_value);
        fit_prediction->SetBinError(
            bin, std::hypot(signal_error, background_error));
    }

    auto *ratio = dynamic_cast<TH1F *>(
        data_histogram->Clone("data_over_template_fit"));
    ratio->Divide(fit_prediction);

    gStyle->SetOptStat(0);
    TCanvas canvas("canvas", "ATLAS Open Data template fit", 900, 850);
    TPad upper_pad("upper_pad", "upper_pad", 0.0, 0.30, 1.0, 1.0);
    TPad lower_pad("lower_pad", "lower_pad", 0.0, 0.0, 1.0, 0.30);
    upper_pad.SetBottomMargin(0.03);
    lower_pad.SetTopMargin(0.03);
    lower_pad.SetBottomMargin(0.32);
    upper_pad.Draw();
    lower_pad.Draw();

    upper_pad.cd();
    data_histogram->SetTitle(
        "ATLAS Open Data: MC-template fit;m_{ll} [GeV];Events / bin");
    data_histogram->SetMarkerStyle(20);
    data_histogram->SetMarkerSize(0.85);
    data_histogram->SetLineColor(kBlack);
    data_histogram->GetXaxis()->SetRangeUser(fit_min_GeV, fit_max_GeV);
    data_histogram->SetMinimum(0.0);
    data_histogram->SetMaximum(
        1.25 * std::max(data_histogram->GetMaximum(),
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
    label.SetTextSize(0.037);
    label.DrawLatex(0.15, 0.86, "#sqrt{s} = 13 TeV, 10 fb^{-1}");
    label.DrawLatex(
        0.15, 0.80,
        Form("#Delta m = %.3f #pm %.3f GeV", delta_m, delta_m_error));
    label.DrawLatex(
        0.15, 0.74,
        Form("m_{Z}^{template} = %.3f #pm %.3f GeV",
             measured_mZ, delta_m_error));

    lower_pad.cd();
    ratio->SetTitle("");
    ratio->SetMarkerStyle(20);
    ratio->SetMarkerSize(0.75);
    ratio->GetXaxis()->SetRangeUser(fit_min_GeV, fit_max_GeV);
    ratio->GetYaxis()->SetRangeUser(0.80, 1.20);
    ratio->GetYaxis()->SetTitle("Data / Fit");
    ratio->GetXaxis()->SetTitle("m_{ll} [GeV]");
    ratio->GetYaxis()->SetNdivisions(505);
    ratio->GetYaxis()->SetTitleSize(0.10);
    ratio->GetYaxis()->SetTitleOffset(0.48);
    ratio->GetYaxis()->SetLabelSize(0.085);
    ratio->GetXaxis()->SetTitleSize(0.12);
    ratio->GetXaxis()->SetTitleOffset(1.05);
    ratio->GetXaxis()->SetLabelSize(0.10);
    ratio->Draw("E1");

    TLine unity(fit_min_GeV, 1.0, fit_max_GeV, 1.0);
    unity.SetLineStyle(2);
    unity.Draw("SAME");

    canvas.SaveAs((output_directory + "fit_Z_template.png").c_str());

    TFile output_root(
        (output_directory + "fit_Z_template.root").c_str(), "RECREATE");
    data_histogram->Write("data_hist_mLL");
    g_signal_template->Write("scaled_Z_signal_template");
    g_background_template->Write("scaled_background_template");
    fit_prediction->Write("fitted_total_prediction");
    ratio->Write("data_over_fit");
    model.Write("template_fit_function");
    output_root.Close();

    std::ofstream report(output_directory + "fit_Z_template_rezultat.txt");
    report << std::fixed << std::setprecision(6);
    report << "FIT_STATUS = " << fit_status << '\n';
    report << "Delta_m = " << delta_m << " +/- " << delta_m_error
           << " GeV\n";
    report << "TEMPLATE mZ = " << measured_mZ << " +/- "
           << delta_m_error << " GeV (statistical fit error only)\n";
    report << "Signal_norm = " << signal_norm << " +/- "
           << signal_norm_error << '\n';
    report << "Background_norm = " << background_norm << " +/- "
           << background_norm_error << '\n';
    report << "chi2/ndf = " << chi2 << "/" << ndf << " = "
           << chi2_ndf << '\n';
    report.close();

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "FIT_STATUS = " << fit_status << std::endl;
    std::cout << "Delta_m = " << delta_m << " +/- " << delta_m_error
              << " GeV" << std::endl;
    std::cout << "TEMPLATE mZ = " << measured_mZ << " +/- "
              << delta_m_error
              << " GeV (statistical fit error only)" << std::endl;
    std::cout << "Signal_norm = " << signal_norm << " +/- "
              << signal_norm_error << std::endl;
    std::cout << "Background_norm = " << background_norm << " +/- "
              << background_norm_error << std::endl;
    std::cout << "chi2/ndf = " << chi2 << "/" << ndf << " = "
              << chi2_ndf << std::endl;
}

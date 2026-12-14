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
#include <vector>

namespace {
TH1F *g_signal_template = nullptr;
TH1F *g_background_template = nullptr;
double g_fixed_background_scale = 1.0;

constexpr double kLuminosityPb = 10064.0;
constexpr double kReferenceMZGeV = 91.1876;

const std::string kConfigPath =
    "../config/Files_base.txt";
const std::string kOutputDirectory =
    "../reproduced/";

struct Templates {
    TH1F *data = nullptr;
    TH1F *signal = nullptr;
    TH1F *background = nullptr;
};

struct Variation {
    std::string key;
    std::string label;
    double fit_min = 75.0;
    double fit_max = 107.0;
    double background_scale = 1.0;
    int rebin = 1;
};

struct FitPoint {
    bool valid = false;
    int status = -1;
    double mass = 0.0;
    double stat_error = 0.0;
    double delta_m = 0.0;
    double signal_norm = 0.0;
    double signal_norm_error = 0.0;
    double chi2 = 0.0;
    int ndf = 0;
    double chi2_ndf = 0.0;
};

struct ChannelScan {
    std::string tag;
    std::string title;
    std::string mass_subscript;
    std::string x_axis_title;
    std::vector<FitPoint> points;
    double stability_envelope = 0.0;
};

Double_t fixed_background_model(Double_t *x, Double_t *p)
{
    // p[0]: signal-template mass shift in GeV
    // p[1]: signal normalisation
    const double signal = g_signal_template->Interpolate(x[0] - p[0]);
    const double background = g_background_template->Interpolate(x[0]);
    return p[1] * signal + g_fixed_background_scale * background;
}

Templates load_templates(const std::string &histogram_name,
                         const std::string &signal_sample,
                         const std::string &tag)
{
    Templates result;
    std::ifstream config(kConfigPath);
    if (!config) {
        std::cerr << "GRESKA: ne mogu da otvorim " << kConfigPath << std::endl;
        return result;
    }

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
            return Templates{};
        }

        auto *source = dynamic_cast<TH1F *>(
            input_file.Get(histogram_name.c_str()));
        if (!source) {
            std::cerr << "GRESKA: " << histogram_name << " ne postoji u "
                      << file_name << std::endl;
            return Templates{};
        }

        auto *histogram = dynamic_cast<TH1F *>(source->Clone(
            ("stability_" + tag + "_" + name).c_str()));
        histogram->SetDirectory(nullptr);

        if (name == "data") {
            result.data = histogram;
            continue;
        }

        const double cross_section_pb = std::stod(cross_section_text);
        const double sum_weights = std::stod(sum_weights_text);
        const double efficiency = std::stod(efficiency_text);
        histogram->Scale(kLuminosityPb * cross_section_pb /
                         (sum_weights * efficiency));

        if (name == signal_sample) {
            result.signal = dynamic_cast<TH1F *>(histogram->Clone(
                ("stability_signal_" + tag).c_str()));
            result.signal->SetDirectory(nullptr);
        } else if (!result.background) {
            result.background = dynamic_cast<TH1F *>(histogram->Clone(
                ("stability_background_" + tag).c_str()));
            result.background->SetDirectory(nullptr);
        } else {
            result.background->Add(histogram);
        }
    }

    if (!result.data || !result.signal || !result.background) {
        std::cerr << "GRESKA: nedostaje Data, signal ili background za "
                  << tag << std::endl;
        return Templates{};
    }
    return result;
}

void save_nominal_plot(const std::string &tag,
                       const std::string &channel_title,
                       const std::string &mass_subscript,
                       const std::string &x_axis_title,
                       TH1F *data_histogram,
                       TF1 &model,
                       const FitPoint &fit,
                       double fit_min,
                       double fit_max)
{
    auto *prediction = dynamic_cast<TH1F *>(data_histogram->Clone(
        ("fixedBG_prediction_" + tag).c_str()));
    prediction->Reset("ICES");

    for (int bin = 1; bin <= prediction->GetNbinsX(); ++bin) {
        const double x = prediction->GetBinCenter(bin);
        const int signal_bin = g_signal_template->FindBin(x - fit.delta_m);
        const int background_bin = g_background_template->FindBin(x);
        const double signal_error = fit.signal_norm *
            g_signal_template->GetBinError(signal_bin);
        const double background_error = g_fixed_background_scale *
            g_background_template->GetBinError(background_bin);

        prediction->SetBinContent(bin, model.Eval(x));
        prediction->SetBinError(
            bin, std::hypot(signal_error, background_error));
    }

    auto *ratio = dynamic_cast<TH1F *>(data_histogram->Clone(
        ("fixedBG_ratio_" + tag).c_str()));
    ratio->Divide(prediction);

    gStyle->SetOptStat(0);
    TCanvas canvas(("fixedBG_canvas_" + tag).c_str(),
                   ("Fixed-background fit " + tag).c_str(), 900, 850);
    TPad upper(("fixedBG_upper_" + tag).c_str(), "upper",
               0.0, 0.30, 1.0, 1.0);
    TPad lower(("fixedBG_lower_" + tag).c_str(), "lower",
               0.0, 0.0, 1.0, 0.30);
    upper.SetBottomMargin(0.03);
    lower.SetTopMargin(0.03);
    lower.SetBottomMargin(0.32);
    upper.Draw();
    lower.Draw();

    upper.cd();
    const std::string title = "ATLAS Open Data: " + channel_title +
        " fixed-background fit;" + x_axis_title + ";Events / bin";
    data_histogram->SetTitle(title.c_str());
    data_histogram->SetMarkerStyle(20);
    data_histogram->SetMarkerSize(0.85);
    data_histogram->SetLineColor(kBlack);
    data_histogram->GetXaxis()->SetRangeUser(fit_min, fit_max);
    data_histogram->SetMinimum(0.0);
    data_histogram->SetMaximum(
        1.30 * std::max(data_histogram->GetMaximum(),
                        prediction->GetMaximum()));
    data_histogram->Draw("E1");

    prediction->SetLineColor(kRed + 1);
    prediction->SetLineWidth(3);
    prediction->SetFillStyle(0);
    prediction->Draw("HIST SAME");
    data_histogram->Draw("E1 SAME");

    TLegend legend(0.55, 0.69, 0.88, 0.87);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(data_histogram, "ATLAS Open Data", "lep");
    legend.AddEntry(prediction, "MC fit; background fixed", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.034);
    label.DrawLatex(0.15, 0.86, "#sqrt{s} = 13 TeV, 10 fb^{-1}");
    label.DrawLatex(0.15, 0.80, channel_title.c_str());
    label.DrawLatex(
        0.15, 0.74,
        Form("m_{Z,%s} = %.3f #pm %.3f GeV (stat.)",
             mass_subscript.c_str(), fit.mass, fit.stat_error));
    label.DrawLatex(
        0.15, 0.68,
        Form("#chi^{2}/ndf = %.1f/%d = %.2f",
             fit.chi2, fit.ndf, fit.chi2_ndf));

    lower.cd();
    ratio->SetTitle("");
    ratio->SetMarkerStyle(20);
    ratio->SetMarkerSize(0.75);
    ratio->GetXaxis()->SetRangeUser(fit_min, fit_max);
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

    TLine unity(fit_min, 1.0, fit_max, 1.0);
    unity.SetLineStyle(2);
    unity.Draw("SAME");

    canvas.SaveAs((kOutputDirectory + "fit_Z_" + tag +
                   "_fixedBG.png").c_str());

    TFile output_root((kOutputDirectory + "fit_Z_" + tag +
                       "_fixedBG.root").c_str(), "RECREATE");
    data_histogram->Write("data_histogram");
    g_signal_template->Write("scaled_signal_template");
    g_background_template->Write("scaled_background_fixed_to_nominal");
    prediction->Write("fitted_prediction");
    ratio->Write("data_over_fit");
    model.Write("fixed_background_fit_function");
    output_root.Close();
}

FitPoint run_variation(const Templates &source,
                       const Variation &variation,
                       const std::string &tag,
                       const std::string &channel_title,
                       const std::string &mass_subscript,
                       const std::string &x_axis_title)
{
    FitPoint result;
    const std::string suffix = tag + "_" + variation.key;

    auto *data = dynamic_cast<TH1F *>(source.data->Clone(
        ("scan_data_" + suffix).c_str()));
    auto *signal = dynamic_cast<TH1F *>(source.signal->Clone(
        ("scan_signal_" + suffix).c_str()));
    auto *background = dynamic_cast<TH1F *>(source.background->Clone(
        ("scan_background_" + suffix).c_str()));
    data->SetDirectory(nullptr);
    signal->SetDirectory(nullptr);
    background->SetDirectory(nullptr);

    if (variation.rebin > 1) {
        data->Rebin(variation.rebin);
        signal->Rebin(variation.rebin);
        background->Rebin(variation.rebin);
    }

    g_signal_template = signal;
    g_background_template = background;
    g_fixed_background_scale = variation.background_scale;

    TF1 model(("fixed_background_model_" + suffix).c_str(),
              fixed_background_model,
              variation.fit_min, variation.fit_max, 2);
    model.SetParNames("Delta_m", "Signal_norm");
    model.SetParameters(0.0, 1.0);
    model.SetParLimits(0, -2.0, 2.0);
    model.SetParLimits(1, 0.70, 1.30);
    model.SetNpx(1000);

    TFitResultPtr fit_result = data->Fit(&model, "RQS0");
    result.status = static_cast<int>(fit_result);
    if (!fit_result.Get()) {
        std::cerr << "GRESKA: nema fit rezultata za " << suffix << std::endl;
        return result;
    }

    result.valid = true;
    result.delta_m = fit_result->Parameter(0);
    result.stat_error = fit_result->ParError(0);
    result.mass = kReferenceMZGeV + result.delta_m;
    result.signal_norm = fit_result->Parameter(1);
    result.signal_norm_error = fit_result->ParError(1);
    result.chi2 = fit_result->Chi2();
    result.ndf = fit_result->Ndf();
    result.chi2_ndf = result.ndf > 0 ? result.chi2 / result.ndf : 0.0;

    if (variation.key == "nominal") {
        save_nominal_plot(tag, channel_title, mass_subscript, x_axis_title,
                          data, model, result,
                          variation.fit_min, variation.fit_max);
    }
    return result;
}

void save_stability_plot(const ChannelScan &scan,
                         const std::vector<Variation> &variations)
{
    double smallest = kReferenceMZGeV;
    double largest = kReferenceMZGeV;
    for (const FitPoint &point : scan.points) {
        if (!point.valid) {
            continue;
        }
        smallest = std::min(smallest, point.mass - point.stat_error);
        largest = std::max(largest, point.mass + point.stat_error);
    }
    const double margin = std::max(0.010, 0.25 * (largest - smallest));

    gStyle->SetOptStat(0);
    TCanvas canvas(("stability_canvas_" + scan.tag).c_str(),
                   ("Fit stability " + scan.tag).c_str(), 1000, 720);
    canvas.SetLeftMargin(0.25);
    canvas.SetRightMargin(0.05);
    canvas.SetBottomMargin(0.14);

    TH2F frame(("stability_frame_" + scan.tag).c_str(),
               ("Z-mass fit stability: " + scan.title +
                ";m_{Z} [GeV];Fit variation").c_str(),
               100, smallest - margin, largest + margin,
               variations.size(), 0.5, variations.size() + 0.5);
    for (std::size_t index = 0; index < variations.size(); ++index) {
        frame.GetYaxis()->SetBinLabel(index + 1,
                                      variations[index].label.c_str());
    }
    frame.GetYaxis()->SetLabelSize(0.040);
    frame.GetXaxis()->SetLabelSize(0.042);
    frame.GetXaxis()->SetTitleSize(0.050);
    frame.GetXaxis()->SetTitleOffset(1.05);
    frame.Draw();

    TLine reference(kReferenceMZGeV, 0.5,
                    kReferenceMZGeV, variations.size() + 0.5);
    reference.SetLineColor(kBlue + 1);
    reference.SetLineStyle(3);
    reference.SetLineWidth(3);
    reference.Draw("SAME");

    const double nominal_mass = scan.points.front().mass;
    TLine nominal(nominal_mass, 0.5,
                  nominal_mass, variations.size() + 0.5);
    nominal.SetLineColor(kRed + 1);
    nominal.SetLineStyle(2);
    nominal.SetLineWidth(3);
    nominal.Draw("SAME");

    TGraphErrors graph;
    int graph_index = 0;
    for (std::size_t index = 0; index < scan.points.size(); ++index) {
        if (!scan.points[index].valid) {
            continue;
        }
        graph.SetPoint(graph_index, scan.points[index].mass, index + 1.0);
        graph.SetPointError(graph_index, scan.points[index].stat_error, 0.0);
        ++graph_index;
    }
    graph.SetMarkerStyle(20);
    graph.SetMarkerSize(1.25);
    graph.SetLineWidth(2);
    graph.Draw("P SAME");

    TLegend legend(0.58, 0.76, 0.94, 0.91);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(&graph, "Fit result (stat. error)", "pe");
    legend.AddEntry(&nominal, "Nominal fixed-BG fit", "l");
    legend.AddEntry(&reference, "Reference 91.1876 GeV", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.035);
    label.DrawLatex(
        0.28, 0.84,
        Form("Nominal: %.4f #pm %.4f GeV (stat.)",
             nominal_mass, scan.points.front().stat_error));
    label.DrawLatex(
        0.28, 0.79,
        Form("Stability envelope: #pm %.4f GeV",
             scan.stability_envelope));

    canvas.SaveAs((kOutputDirectory + "fit_Z_stabilnost_" +
                   scan.tag + ".png").c_str());
}

ChannelScan scan_channel(const std::string &histogram_name,
                         const std::string &signal_sample,
                         const std::string &tag,
                         const std::string &channel_title,
                         const std::string &mass_subscript,
                         const std::string &x_axis_title,
                         const std::vector<Variation> &variations)
{
    ChannelScan scan;
    scan.tag = tag;
    scan.title = channel_title;
    scan.mass_subscript = mass_subscript;
    scan.x_axis_title = x_axis_title;

    const Templates templates = load_templates(
        histogram_name, signal_sample, tag);
    if (!templates.data || !templates.signal || !templates.background) {
        return scan;
    }

    for (const Variation &variation : variations) {
        const FitPoint point = run_variation(
            templates, variation, tag, channel_title,
            mass_subscript, x_axis_title);
        scan.points.push_back(point);

        std::cout << std::fixed << std::setprecision(6);
        std::cout << tag << " | " << variation.label
                  << " | status=" << point.status
                  << " | mZ=" << point.mass << " +/- " << point.stat_error
                  << " | signal=" << point.signal_norm
                  << " | chi2/ndf=" << point.chi2_ndf << std::endl;
    }

    if (scan.points.empty() || !scan.points.front().valid) {
        std::cerr << "GRESKA: nominalni fit nije uspeo za " << tag << std::endl;
        return scan;
    }

    const double nominal_mass = scan.points.front().mass;
    for (std::size_t index = 1; index < scan.points.size(); ++index) {
        if (scan.points[index].valid) {
            scan.stability_envelope = std::max(
                scan.stability_envelope,
                std::abs(scan.points[index].mass - nominal_mass));
        }
    }
    save_stability_plot(scan, variations);
    return scan;
}
} // namespace

void fit_Z_stability()
{
    const std::vector<Variation> variations = {
        {"nominal", "Nominal: 75-107, BG x1.0", 75.0, 107.0, 1.0, 1},
        {"range_80_102", "Range: 80-102 GeV", 80.0, 102.0, 1.0, 1},
        {"range_82_100", "Range: 82-100 GeV", 82.0, 100.0, 1.0, 1},
        {"background_down", "Background x0.7", 75.0, 107.0, 0.7, 1},
        {"background_up", "Background x1.3", 75.0, 107.0, 1.3, 1},
        {"rebin_2", "Rebin x2", 75.0, 107.0, 1.0, 2}
    };

    const ChannelScan electron = scan_channel(
        "hist_ee_mLL", "Zee", "ee", "Z #rightarrow e^{+}e^{-}",
        "ee", "m_{ee} [GeV]", variations);
    const ChannelScan muon = scan_channel(
        "hist_mumu_mLL", "Zmumu", "mumu", "Z #rightarrow #mu^{+}#mu^{-}",
        "#mu#mu", "m_{#mu#mu} [GeV]", variations);

    if (electron.points.empty() || muon.points.empty() ||
        !electron.points.front().valid || !muon.points.front().valid) {
        std::cerr << "GRESKA: stability izvestaj nije zavrsen." << std::endl;
        return;
    }

    const FitPoint &ee_nominal = electron.points.front();
    const FitPoint &mumu_nominal = muon.points.front();
    const double nominal_difference = ee_nominal.mass - mumu_nominal.mass;
    const double nominal_difference_stat =
        std::hypot(ee_nominal.stat_error, mumu_nominal.stat_error);

    double difference_envelope = 0.0;
    const std::size_t paired_count =
        std::min(electron.points.size(), muon.points.size());
    for (std::size_t index = 1; index < paired_count; ++index) {
        if (!electron.points[index].valid || !muon.points[index].valid) {
            continue;
        }
        const double varied_difference =
            electron.points[index].mass - muon.points[index].mass;
        difference_envelope = std::max(
            difference_envelope,
            std::abs(varied_difference - nominal_difference));
    }

    std::ofstream report(kOutputDirectory +
                         "fit_Z_stabilnost_rezultat.txt");
    report << "CUSTOM EDUCATIONAL STABILITY STUDY - not an official ATLAS measurement\n";
    report << "Official ATLAS Open Data histograms and MC normalisation are used.\n";
    report << "Background is fixed to its scaled MC prediction in the nominal fit.\n";
    report << "The +/-30% background variations are illustrative, not official ATLAS uncertainties.\n";
    report << "The stability envelope is not a complete systematic uncertainty.\n\n";
    report << std::fixed << std::setprecision(6);

    const auto write_scan = [&](const ChannelScan &scan) {
        report << "===== " << scan.tag << " =====\n";
        for (std::size_t index = 0; index < variations.size(); ++index) {
            const FitPoint &point = scan.points[index];
            report << variations[index].label
                   << " | status=" << point.status
                   << " | mZ=" << point.mass << " +/- "
                   << point.stat_error << " GeV (stat.)"
                   << " | signal_norm=" << point.signal_norm << " +/- "
                   << point.signal_norm_error
                   << " | chi2/ndf=" << point.chi2 << "/"
                   << point.ndf << "=" << point.chi2_ndf << '\n';
        }
        report << "Nominal mZ = " << scan.points.front().mass << " +/- "
               << scan.points.front().stat_error << " GeV (stat.)\n";
        report << "Stability envelope = +/- " << scan.stability_envelope
               << " GeV (not a complete systematic uncertainty)\n\n";
    };

    write_scan(electron);
    write_scan(muon);
    report << "===== NOMINAL CHANNEL DIFFERENCE =====\n";
    report << "mZ(ee)-mZ(mumu) = " << nominal_difference << " +/- "
           << nominal_difference_stat << " GeV (stat.)\n";
    report << "Difference stability envelope = +/- "
           << difference_envelope
           << " GeV (not a complete systematic uncertainty)\n";
    report << "Reference mZ = " << kReferenceMZGeV << " GeV\n";
    report.close();

    std::cout << "\n===== ZAVRSNI STABILITY SAZETAK =====\n";
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "EE nominal mZ = " << ee_nominal.mass << " +/- "
              << ee_nominal.stat_error << " GeV (stat.), stability envelope +/- "
              << electron.stability_envelope << " GeV\n";
    std::cout << "MUMU nominal mZ = " << mumu_nominal.mass << " +/- "
              << mumu_nominal.stat_error << " GeV (stat.), stability envelope +/- "
              << muon.stability_envelope << " GeV\n";
    std::cout << "mZ(ee)-mZ(mumu) = " << nominal_difference << " +/- "
              << nominal_difference_stat
              << " GeV (stat.), difference stability envelope +/- "
              << difference_envelope << " GeV\n";
    std::cout << "Detaljan izvestaj: ../reproduced/"
                 "fit_Z_stabilnost_rezultat.txt"
              << std::endl;
}

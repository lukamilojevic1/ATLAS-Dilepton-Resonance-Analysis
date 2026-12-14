#ifndef Z_ANALYTIC_FIT_V2_H
#define Z_ANALYTIC_FIT_V2_H
#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TMath.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TGraph.h>
#include <TLine.h>
#include <TLegend.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TMatrixDSym.h>
#include <utility>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Reconstructed analytical fits, not the lost exploratory macros.
// Expected counts per bin evaluated at bin centres; uniform binning required.
namespace zfit_v2 {
constexpr double gammaZ = 2.4952;
constexpr double pivot = 91.1876;
inline double gaussian(double *x, double *p) {
    return p[0]*TMath::Gaus(x[0],p[1],p[2],true);
}
inline double voigt(double *x, double *p) {
    return p[0]*TMath::Voigt(x[0]-p[1],p[2],gammaZ)
         + p[3]*std::exp(p[4]*(x[0]-pivot));
}
inline void run(bool useVoigt, const char *input, const char *output) {
    const std::string tag=useVoigt?"voigt":"gaussian";
    TFile file(input,"READ");
    if(file.IsZombie()) throw std::runtime_error("Cannot open input ROOT file");
    auto *source=dynamic_cast<TH1*>(file.Get("hist_mLL"));
    if(!source || source->GetDimension()!=1) throw std::runtime_error("Missing 1D hist_mLL");
    std::unique_ptr<TH1> data(dynamic_cast<TH1*>(source->Clone(("data_"+tag).c_str())));
    data->SetDirectory(nullptr);
    file.Close();
    const double bw=data->GetBinWidth(1);
    if(data->GetNbinsX()!=30 || std::abs(data->GetXaxis()->GetXmin()-68)>1e-6 ||
       std::abs(data->GetXaxis()->GetXmax()-114)>1e-6)
        throw std::runtime_error("Unexpected Z histogram binning");
    for(int i=1;i<=data->GetNbinsX();++i) {
        if(std::abs(data->GetBinWidth(i)-bw)>1e-9 || !std::isfinite(data->GetBinContent(i)) ||
           !std::isfinite(data->GetBinError(i)) || data->GetBinContent(i)<0)
            throw std::runtime_error("Invalid histogram");
    }
    if(data->Integral()<=0) throw std::runtime_error("Empty histogram");
    // These ranges are new analysis choices, not recovered historical settings.
    const std::vector<std::pair<double,double>> ranges=useVoigt?
        std::vector<std::pair<double,double>>{{80,102},{78,104},{82,100}}:
        std::vector<std::pair<double,double>>{{85,97},{83,99},{86,96}};
    if(gSystem->mkdir(output,true)!=0 && gSystem->AccessPathName(output))
        throw std::runtime_error("Cannot create output directory");
    const std::string stem=std::string(output)+"/fit_Z_"+tag+"_v2";
    std::ofstream csv(stem+"_stability.csv"), report(stem+".txt");
    if(!csv||!report) throw std::runtime_error("Cannot open output logs");
    csv<<std::setprecision(12)<<"lo_GeV,hi_GeV,status,valid,cov_status,boundary,mass_GeV,mass_fit_error_GeV,sigma_GeV,sigma_fit_error_GeV,chi2,ndf,p_value\n";
    report<<std::setprecision(12)<<"Reconstructed v2; statistical fit errors only\nInput: "<<input<<"\nHistogram: hist_mLL\nObjective: chi-square using stored bin errors, bin-centre model\n";
    report<<"Fixed GammaZ (GeV): "<<(useVoigt?gammaZ:0)<<" (0 denotes not applicable)\n";
    const double peak=data->GetMaximum(), norm=std::max(1.0,data->Integral()*bw);
    const int np=useVoigt?5:3;
    const std::vector<double> low=useVoigt?std::vector<double>{0,88,0.1,0,-0.5}:std::vector<double>{0,88,0.1};
    const std::vector<double> high=useVoigt?std::vector<double>{10*norm,94,8,2*peak,0.5}:std::vector<double>{10*norm,94,8};
    for(size_t j=0;j<ranges.size();++j) {
        const auto [lo,hi]=ranges[j];
        int used=0;
        for(int i=1;i<=data->GetNbinsX();++i)
            if(data->GetBinCenter(i)>=lo && data->GetBinCenter(i)<=hi && data->GetBinError(i)>0) ++used;
        if(used<=np) throw std::runtime_error("Too few nonzero-error bins");
        TF1 model(("model_"+tag+"_"+std::to_string(j)).c_str(),useVoigt?voigt:gaussian,lo,hi,np);
        model.SetParName(0,"Norm"); model.SetParName(1,"mZ"); model.SetParName(2,"Sigma");
        model.SetParameters(norm,pivot,useVoigt?2.0:3.0);
        if(useVoigt){model.SetParName(3,"BackgroundAtPivot");model.SetParName(4,"Slope");model.SetParameter(3,0.03*peak);model.SetParameter(4,-0.05);}
        for(int k=0;k<np;++k) model.SetParLimits(k,low[k],high[k]);
        TFitResultPtr fit=data->Fit(&model,"RSQN0");
        if(!fit.Get()) throw std::runtime_error("No fit result");
        const int status=static_cast<int>(fit), cov=fit->CovMatrixStatus(), ndf=fit->Ndf();
        const double chi=fit->Chi2(), prob=ndf>0?TMath::Prob(chi,ndf):NAN;
        bool boundary=false;
        for(int k=0;k<np;++k) {
            double p=fit->Parameter(k),tol=1e-5*(high[k]-low[k]);
            boundary|=p-low[k]<=tol || high[k]-p<=tol;
        }
        csv<<lo<<','<<hi<<','<<status<<','<<fit->IsValid()<<','<<cov<<','<<boundary<<','
           <<fit->Parameter(1)<<','<<fit->ParError(1)<<','<<fit->Parameter(2)<<','<<fit->ParError(2)<<','<<chi<<','<<ndf<<','<<prob<<'\n';
        if(j!=0) continue;
        report<<"Range (GeV): "<<lo<<" "<<hi<<"\nStatus: "<<status<<"\nValid: "<<fit->IsValid()<<"\nCovariance status: "<<cov<<"\nNear parameter boundary: "<<boundary<<"\nChi2: "<<chi<<"\nNDF: "<<ndf<<"\nP-value: "<<prob<<"\n";
        for(int k=0;k<np;++k) report<<model.GetParName(k)<<" = "<<fit->Parameter(k)<<" +/- "<<fit->ParError(k)<<'\n';
        report<<"Historical mass (GeV): "<<(useVoigt?91.007940:90.564356)<<"\nDifference v2 minus historical (GeV): "<<fit->Parameter(1)-(useVoigt?91.007940:90.564356)<<"\n";
        report<<"Covariance matrix (parameter order above):\n";
        auto matrix=fit->GetCovarianceMatrix();
        for(int k=0;k<np;++k){for(int l=0;l<np;++l) report<<matrix(k,l)<<" ";report<<'\n';}
        if(status!=0||!fit->IsValid()||cov!=3||boundary) report<<"WARNING: Inspect numerical diagnostics before interpretation.\n";
        if(ndf<=0||prob<0.01) report<<"WARNING: Model goodness of fit is poor or undefined.\n";
        TGraph pulls; pulls.SetName("standardized_residuals");
        for(int i=1;i<=data->GetNbinsX();++i){
            double x=data->GetBinCenter(i),err=data->GetBinError(i);
            if(x>=lo&&x<=hi&&err>0) pulls.SetPoint(pulls.GetN(),x,(data->GetBinContent(i)-model.Eval(x))/err);
        }
        gStyle->SetOptStat(0);
        TCanvas canvas(("canvas_"+tag).c_str(),"Z analytical fit v2",900,850);
        TPad top("top","top",0,0.30,1,1),bottom("bottom","bottom",0,0,1,0.30);
        top.SetBottomMargin(0.03);bottom.SetBottomMargin(0.30);top.Draw();bottom.Draw();
        top.cd();data->SetTitle(("ATLAS Open Data: "+tag+" fit v2;m_{ll} [GeV];Events / bin").c_str());
        data->GetXaxis()->SetRangeUser(lo,hi);data->SetMarkerStyle(20);data->SetMinimum(0);
        data->SetMaximum(1.25*std::max(peak,model.GetMaximum(lo,hi)));
        data->Draw("E1");model.SetLineColor(kRed+1);model.SetLineWidth(2);model.Draw("SAME");
        TLegend legend(0.57,0.75,0.88,0.89);legend.AddEntry(data.get(),"ATLAS Open Data","lep");legend.AddEntry(&model,"Analytical model v2","l");legend.Draw();
        bottom.cd();pulls.SetTitle(";m_{ll} [GeV];(Data-Fit)/#sigma_{data}");pulls.SetMarkerStyle(20);pulls.Draw("AP");
        pulls.GetXaxis()->SetLimits(lo,hi);pulls.GetXaxis()->SetTitleSize(0.10);pulls.GetXaxis()->SetLabelSize(0.09);
        pulls.GetYaxis()->SetTitleSize(0.08);pulls.GetYaxis()->SetLabelSize(0.08);pulls.GetYaxis()->SetTitleOffset(0.65);
        TLine zero(lo,0,hi,0);zero.SetLineStyle(2);zero.Draw("SAME");
        canvas.SaveAs((stem+".png").c_str());
        TFile out((stem+".root").c_str(),"RECREATE");
        if(out.IsZombie()) throw std::runtime_error("Cannot create ROOT output");
        data->Write("data_hist_mLL");pulls.Write();fit->Write("fit_result");matrix.Write("covariance");
        // Store sampled model rather than relying on serialization of C++ callbacks.
        TGraph curve;curve.SetName("fit_curve");
        for(int i=0;i<=400;++i){double x=lo+(hi-lo)*i/400.;curve.SetPoint(i,x,model.Eval(x));}
        curve.Write();out.Close();
        data->GetXaxis()->SetRange(0,0);
        std::cout<<tag<<" v2: mZ="<<fit->Parameter(1)<<" +/- "<<fit->ParError(1)
                 <<" GeV, status="<<status<<", chi2/ndf="<<chi<<"/"<<ndf<<"\n";
    }
    if(!csv||!report) throw std::runtime_error("Output write failed");
}
}
#endif

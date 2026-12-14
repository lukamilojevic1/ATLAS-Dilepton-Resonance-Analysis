#include "ZAnalyticFitV2.h"
#include "voigt-models/Models.h"
// Historical numerical reconstruction, based on model B, bin-average, zero initial slope.
// This is not the lost original macro.
void fit_Z_voigt_reconstructed(const char *input="data.root",
                               const char *output="../reproduced/voigt-reconstructed"){
 TFile f(input,"READ");
 if(f.IsZombie()) throw std::runtime_error("Cannot open input");
 auto *h=dynamic_cast<TH1*>(f.Get("hist_mLL"));
 if(!h||h->GetDimension()!=1||h->GetNbinsX()!=30||
    std::abs(h->GetXaxis()->GetXmin()-68)>1e-6||
    std::abs(h->GetXaxis()->GetXmax()-114)>1e-6)
    throw std::runtime_error("Unexpected histogram");
 const double lo=80,hi=102,bw=h->GetBinWidth(1);
 for(int i=1;i<=h->GetNbinsX();++i)
   if(std::abs(h->GetBinWidth(i)-bw)>1e-9||
      !std::isfinite(h->GetBinContent(i))||!std::isfinite(h->GetBinError(i))||
      h->GetBinContent(i)<0) throw std::runtime_error("Invalid bin");
 const double norm=h->Integral()*bw,peak=h->GetMaximum();
 if(norm<=0||peak<=0) throw std::runtime_error("Empty histogram");
 TF1 m("historical_reconstruction",voigt_audit::tilted,lo,hi,5);
 m.SetParNames("Norm","mZ","Sigma","Background","Slope");
 m.SetParameters(norm,91.1876,2,0.03*peak,0);
 m.SetParLimits(0,0,10*norm);m.SetParLimits(1,88,94);
 m.SetParLimits(2,0.1,8);m.SetParLimits(3,0,2*peak);m.SetParLimits(4,-0.5,0.5);
 auto r=h->Fit(&m,"RSQNI0");
 if(!r.Get()) throw std::runtime_error("No fit result");
 if(gSystem->mkdir(output,true)!=0&&gSystem->AccessPathName(output))
   throw std::runtime_error("Cannot create output directory");
 std::string stem=std::string(output)+"/fit_Z_voigt_reconstructed";
 std::ofstream report(stem+".txt"), bins(stem+"_bins.csv");
 if(!report||!bins) throw std::runtime_error("Cannot write report");
 report<<std::setprecision(12)<<"Historical reconstruction; bin-average chi-square; statistical errors only\n"
 <<"Status: "<<int(r)<<"\nValid: "<<r->IsValid()<<"\nCovariance status: "<<r->CovMatrixStatus()
 <<"\nChi2: "<<r->Chi2()<<"\nNDF: "<<r->Ndf()<<"\nP-value: "<<TMath::Prob(r->Chi2(),r->Ndf())<<"\n";
 for(int k=0;k<5;++k) report<<m.GetParName(k)<<" = "<<r->Parameter(k)<<" +/- "<<r->ParError(k)<<"\n";
 report<<"Mass difference vs historical (GeV): "<<r->Parameter(1)-91.007940<<"\n";
 auto cov=r->GetCovarianceMatrix();
 report<<"Covariance matrix:\n";
 for(int i=0;i<5;++i){for(int j=0;j<5;++j)report<<cov(i,j)<<" ";report<<"\n";}
 report<<"WARNING: historical numerical agreement does not establish physical adequacy.\n";
 std::unique_ptr<TH1> prediction(dynamic_cast<TH1*>(h->Clone("bin_average_prediction")));
 prediction->SetDirectory(nullptr);prediction->Reset("ICES");
 TGraph pulls;pulls.SetName("standardized_residuals");
 bins<<std::setprecision(12)<<"bin_low,bin_high,data,error,prediction,pull\n";
 for(int i=1;i<=h->GetNbinsX();++i){
   double x=h->GetBinCenter(i),err=h->GetBinError(i);
   if(x<lo||x>hi||err<=0)continue;
   double l=h->GetXaxis()->GetBinLowEdge(i),u=h->GetXaxis()->GetBinUpEdge(i);
   double y=m.Integral(l,u)/(u-l),p=(h->GetBinContent(i)-y)/err;
   prediction->SetBinContent(i,y);pulls.SetPoint(pulls.GetN(),x,p);
   bins<<l<<','<<u<<','<<h->GetBinContent(i)<<','<<err<<','<<y<<','<<p<<'\n';
 }
 gStyle->SetOptStat(0);
 TCanvas c("reconstructed_canvas","Voigt historical reconstruction",900,850);
 TPad top("top","top",0,.30,1,1),bottom("bottom","bottom",0,0,1,.30);
 top.SetBottomMargin(.03);bottom.SetBottomMargin(.30);top.Draw();bottom.Draw();
 top.cd();h->SetTitle("ATLAS Open Data: reconstructed Voigt;m_{ll} [GeV];Events / bin");
 h->GetXaxis()->SetRangeUser(lo,hi);h->SetMarkerStyle(20);h->SetMinimum(0);h->Draw("E1");
 prediction->SetLineColor(kRed+1);prediction->SetLineWidth(2);prediction->Draw("HIST SAME");
 TLegend legend(.57,.75,.88,.89);legend.AddEntry(h,"ATLAS Open Data","lep");legend.AddEntry(prediction.get(),"Bin-average fit","l");legend.Draw();
 bottom.cd();pulls.SetTitle(";m_{ll} [GeV];(Data-Fit)/#sigma_{data}");pulls.SetMarkerStyle(20);pulls.Draw("AP");
 pulls.GetXaxis()->SetLimits(lo,hi);pulls.GetXaxis()->SetTitleSize(.10);pulls.GetXaxis()->SetLabelSize(.09);
 pulls.GetYaxis()->SetTitleSize(.08);pulls.GetYaxis()->SetLabelSize(.08);pulls.GetYaxis()->SetTitleOffset(.65);
 TLine zero(lo,0,hi,0);zero.SetLineStyle(2);zero.Draw("SAME");
 c.SaveAs((stem+".png").c_str());
 TFile out((stem+".root").c_str(),"RECREATE");
 if(out.IsZombie())throw std::runtime_error("Cannot write ROOT output");
 h->Write("data_hist_mLL");prediction->Write();pulls.Write();r->Write("fit_result");cov.Write("covariance");out.Close();
 std::cout<<std::setprecision(12)<<"mZ="<<r->Parameter(1)<<" +/- "<<r->ParError(1)
 <<" GeV; chi2/ndf="<<r->Chi2()<<"/"<<r->Ndf()<<"; status="<<int(r)<<"\n";
}

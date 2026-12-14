#include "ZAnalyticFitV2.h"
// Diagnostic hypotheses, not recovered historical code.
namespace voigt_audit {
double additive(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)+p[3]*std::exp(p[4]*(x[0]-91.1876));}
double tilted(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)*std::exp(p[4]*(x[0]-91.1876))+p[3];}
double linear(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)+p[3]*(1+p[4]*(x[0]-91.1876));}
}
void fit_Z_voigt_audit(){
 TFile f("data.root","READ"); auto *h=dynamic_cast<TH1*>(f.Get("hist_mLL"));
 if(f.IsZombie()||!h||h->GetNbinsX()!=30||std::abs(h->GetXaxis()->GetXmin()-68)>1e-6||std::abs(h->GetXaxis()->GetXmax()-114)>1e-6) throw std::runtime_error("Unexpected input");
 gSystem->mkdir("../reproduced/voigt-audit",true);
 std::ofstream out("../reproduced/voigt-audit/model_comparison.csv");
 if(!out) throw std::runtime_error("Cannot write audit");
 out<<std::setprecision(12)<<"model,bin_average,start_slope,status,valid,cov_status,mass_GeV,mass_error_GeV,sigma_GeV,norm,background,slope,chi2,ndf,min_prediction\n";
 using Fn=double(*)(double*,double*);
 const Fn fn[]={voigt_audit::additive,voigt_audit::tilted,voigt_audit::linear};
 const char* names[]={"additive_exponential","tilted_signal_constant_background","linear_background"};
 double norm=h->Integral()*h->GetBinWidth(1),peak=h->GetMaximum();
 for(int k=0;k<3;++k) for(int integral=0;integral<2;++integral) for(double seed:{-0.1,0.0,0.1}){
   TF1 m("audit_model",fn[k],80,102,5);
   m.SetParameters(norm,91.1876,2,0.03*peak,seed);
   m.SetParLimits(0,0,10*norm);m.SetParLimits(1,88,94);m.SetParLimits(2,0.1,8);m.SetParLimits(3,0,2*peak);
   // Linear background kept nonnegative throughout the nominal window.
   double limit=k==2?0.08:0.5;
   m.SetParLimits(4,-limit,limit);m.SetParameter(4,std::max(-0.9*limit,std::min(0.9*limit,seed)));
   auto r=h->Fit(&m,integral?"RSQNI0":"RSQN0");
   if(!r.Get()){std::cerr<<"Missing result for "<<names[k]<<"\n";continue;}
   double minp=m.GetMinimum(80,102);
   out<<names[k]<<','<<integral<<','<<seed<<','<<int(r)<<','<<r->IsValid()<<','<<r->CovMatrixStatus()<<','<<r->Parameter(1)<<','<<r->ParError(1)<<','<<r->Parameter(2)<<','<<r->Parameter(0)<<','<<r->Parameter(3)<<','<<r->Parameter(4)<<','<<r->Chi2()<<','<<r->Ndf()<<','<<minp<<'\n';
 }
 std::cout<<"Audit CSV written; compare valid positive predictions by chi-square, not proximity to historical mass.\n";
}

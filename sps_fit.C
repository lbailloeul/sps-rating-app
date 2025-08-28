#include "TH1.h" 
#include "TF1.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TMath.h"
#include "TFile.h"
#include "TPaveStats.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TPolyMarker.h"
#include "TSpectrum.h"
#include "TTree.h"
#include "TString.h"
#include "string.h"


#include "sps_fit.h"

#include <fstream>
#include <iostream>
#include <dirent.h>
#include <sstream>
#include <string>


using namespace std;

// n0 vas not initialized
int n0;


TCanvas *params_stats(TH1F *hist2draw, TCanvas *se){
  char stat[100];
  //TCanvas *se = new TCanvas;
  TF1 *gaus0, *gaus1, *gp;

  gaus0 = (TF1*)hist2draw -> FindObject("peak0");
  gaus1 = (TF1*)hist2draw -> FindObject("peak1");
  gp = (TF1*)hist2draw -> FindObject("generpoiss");

  gStyle->SetOptStat();
  //gStyle->SetOptFit(111);
  hist2draw -> Draw("E");
  se->Update();

  TPaveStats *ps = (TPaveStats*)se->GetPrimitive("stats");
  ps->SetName("mystats");
  TList *listOfLines = ps->GetListOfLines();
  ps->DeleteText();
  TText *tconst = ps->GetLineWith("Entries");
  listOfLines->Remove(tconst);
  TText *tconst1 = ps->GetLineWith("Mean");
  listOfLines->Remove(tconst1);
  TText *tconst2 = ps->GetLineWith("Std Dev");
  listOfLines->Remove(tconst2);


  TLatex *params = new TLatex(0,0,"GP parameters:");
  params ->SetTextFont(42);
  params ->SetTextSize(0.0);
  listOfLines->Add(params);


  sprintf(stat, "#chi^{2} / ndf = %4.2f / %4.2d", gp->GetChisquare(), gp->GetNDF());
  TLatex *chisc = new TLatex(0,0,stat);
  chisc ->SetTextFont(42);
  chisc ->SetTextSize(0.0);
  listOfLines->Add(chisc);

  sprintf(stat, "#lambda = %4.2f #pm %3.2f", gp->GetParameter(0), gp->GetParError(0));
  TLatex *lambda = new TLatex(0,0,stat);
  lambda ->SetTextFont(42);
  lambda ->SetTextSize(0.0);
  listOfLines->Add(lambda);

  sprintf(stat, "Gain_{SPE} = %4.2f #pm %3.2f", gp->GetParameter(1), gp->GetParError(1));
  TLatex *gainspe = new TLatex(0,0,stat);
  gainspe ->SetTextFont(42);
  gainspe ->SetTextSize(0.0);
  listOfLines->Add(gainspe);

  sprintf(stat, "Mean_{0} = %5.2f #pm %3.2f", gp->GetParameter(4), gp->GetParError(4));
  TLatex *mean0 = new TLatex(0,0,stat);
  mean0 ->SetTextFont(42);
  mean0 ->SetTextSize(0.0);
  listOfLines->Add(mean0);

  sprintf(stat, "Sigma_{0} = %5.2f #pm %3.2f", gp->GetParameter(5), gp->GetParError(5));
  TLatex *sigma0 = new TLatex(0,0,stat);
  sigma0 ->SetTextFont(42);
  sigma0 ->SetTextSize(0.0);
  listOfLines->Add(sigma0);

  TPolyMarker *pm = (TPolyMarker*)hist2draw->GetListOfFunctions()->FindObject("TPolyMarker");
  hist2draw -> GetListOfFunctions() -> Remove(pm);
  delete pm;

  // the following line is needed to avoid that the automatic redrawing of stats
  hist2draw->SetStats(0);
  se->Modified();
  return se;
}

double generpoiss(double *x, double *p){
  /* Function description is here - https://indico.cern.ch/event/725114/contributions/2983038/attachments/1641357/2621413/he_sipm_dpg2704_v2.pdf#page=6 */
  double xx = x[0];
  double u0 = p[4];
  double s0 = p[5];
  double g = p[1];
  double sG = p[2];
  double u = p[3];
  double lambda = p[0];
  double N = p[6];
  double npeaks = p[7];
  double fitval = 0.;

  for (int k=0; k<npeaks+1; k++) {
    double uk = u + k*lambda;
    double G = u * pow(uk, k-1) * exp(-uk) / TMath::Factorial(k);
    double sk2 = s0*s0 + k*sG*sG;
    double dx = xx - u0 - k*g;
    fitval += N * G * exp(-0.5*dx*dx/sk2) / sqrt(2*TMath::Pi()) / sqrt(sk2);
  }
  return fitval;
}

struct GenPoisParams{
  GenPoisParams():gain(0),u0(0),s0(0),sG(0),lambda(0),navg(0),npeaks(0),gain_spe_01(0),gs0(0),gs1(0),gm0(0),gm1(0),gN0(0),gN1(0),g0Chi2(0), g1Chi2(0), g0NDF(0), g1NDF(0),g0Integral(0),g1Integral(0){}

  /* GP fit */
  double gain, u0, s0, sG, lambda, navg, npeaks;

  /* Gaussian fits */
  double gain_spe_01, gs0, gs1, gm0, gm1;
  double gN0, gN1;
  double g0Chi2, g1Chi2, g0NDF, g1NDF;
  /* Integrals of gaussian fits */
  double g0Integral, g1Integral;

  /* Info from histogram */

} fp;


TF1 *GP(TH1F* hist2proc, int xlow=0, int xhigh=500){
  double npe_peaks, mu_hist, par[6], lastbin_x;
  double binwidth;
  int ntotal;

  hist2proc -> GetXaxis() -> UnZoom();
  binwidth=hist2proc->GetBinWidth(1);
  // uncomment this for day 7
  //xhigh = hist2proc-> GetBinCenter(hist2proc->FindLastBinAbove(0,1)); // in case of only GP in histogram
  hist2proc -> GetXaxis() -> SetRangeUser(xlow, xhigh);
  ntotal=hist2proc->Integral();

  // Find all peaks and write their positions to vector
  TSpectrum s(15);
  int nfound = s.Search(hist2proc, 1.5, "golf", 0.15);
  double *_xpeaks = s.GetPositionX();
  std::vector<float> xpeaks;
  xpeaks.clear();
  if (_xpeaks==nullptr) {
    cout << "_xpeaks is nullptr" << endl;
  } else {
    for (int p = 0; p < nfound; p++) xpeaks.push_back(_xpeaks[p]);
  }

  std::sort(xpeaks.begin(), xpeaks.end());

  // Fit first two peaks with Gauss function. Fit range is 1/3 of distance between two peaks
  TF1 g1("peak0","gaus",xpeaks[0]-(xpeaks[1]-xpeaks[0])/3,xpeaks[0]+(xpeaks[1]-xpeaks[0])/3);
  hist2proc -> Fit(&g1,"RQ");
  TF1 g2("peak1","gaus",xpeaks[1]-(xpeaks[1]-xpeaks[0])/3,xpeaks[1]+(xpeaks[1]-xpeaks[0])/3);
  hist2proc -> Fit(&g2,"RQ+");

  fp.g1Chi2 = g2.GetChisquare();
  fp.g0NDF = g1.GetNDF();
  fp.g1NDF = g2.GetNDF();
  fp.g0Integral = g1.Integral(xpeaks[0]-(xpeaks[1]-xpeaks[0])/3,xpeaks[0]+(xpeaks[1]-xpeaks[0])/3);
  fp.g1Integral = g2.Integral(xpeaks[1]-(xpeaks[1]-xpeaks[0])/3,xpeaks[1]+(xpeaks[1]-xpeaks[0])/3);


  g1.SetLineColor(kGreen+2);
  g2.SetLineColor(kGreen+2);
  g1.GetParameters(&par[0]);
  g2.GetParameters(&par[3]);

  // Get mean and sigma of two Gaussians
  fp.gN0 = g1.GetParameter(0); // g1params[0]
  fp.gm0 = g1.GetParameter(1);
  fp.gs0 = g1.GetParameter(2);
  fp.gN1 = g2.GetParameter(0);
  fp.gm1 = g2.GetParameter(1);
  fp.gs1 = g2.GetParameter(2);
  fp.gain_spe_01 = fp.gm1 - fp.gm0;

  // Set new range for histogram (Mu1-Mu0)/2 around Mu0
  hist2proc->GetXaxis()->SetRangeUser(fp.gm0-(fp.gm1-fp.gm0)/2,fp.gm0+(fp.gm1-fp.gm0)/2);
  n0 = hist2proc -> Integral();
  hist2proc->GetXaxis()->SetRangeUser(xlow, xhigh);
  npe_peaks = TMath::Nint((xhigh-fp.gm0)/(fp.gm1-fp.gm0));

  mu_hist= -TMath::Log(1.*n0/ntotal);

  // Construct GP function in range [Mu0-(Mu1-Mu0)/2, xhigh]
  TF1 *func = new TF1("generpoiss", generpoiss, fp.gm0-(fp.gm1-fp.gm0)/2, xhigh, 8);
  // Set initial parameters for GP and limits for them
  func -> SetParameters( 0.1, fp.gm1-fp.gm0, sqrt(abs(fp.gs1*fp.gs1 - fp.gs0*fp.gs0)), mu_hist, fp.gm0, fp.gs0, binwidth*ntotal, npe_peaks); //initial parameters
  func -> SetParLimits(0, 0., 1.);
  func -> FixParameter(7, npe_peaks);
  func -> SetParNames("lambda", "gain_SPE", "sigma_gain", "mu_avg", "mu0", "sigma0", "NxW", "npe_peaks");
  func -> SetNpx(1000);
  hist2proc -> Fit(func, "R+");

  // put parameters of GP to fp structure
  fp.gain = func->GetParameter(1);
  fp.u0 = func->GetParameter(4);
  fp.s0 = func->GetParameter(5);
  fp.sG = func->GetParameter(2);
  fp.lambda = func->GetParameter(0);
  fp.navg = func->GetParameter(3);
  fp.npeaks = func->GetParameter(7);

 
  // return GP function
  return (func);
}


void fitsps() {

      TFile *f = new TFile("histos.root", "update");
      //TFile *fo = new TFile("analysis.root");

ofstream myfile;
myfile.open("results.tsv");
myfile << "Nun of ev low LED hist\t"<<"PoissNum of fired pixels low LED\t"<<"Number of peaks low LED\t"<<"Gain low LED\t"<<"error of Gain low LED\t"<< "Nun of ev high LED hist\t"<<"PoissNum of fired pixels high LED\t"<<"Number of peaks high LED\t"<<"Gain high LED\t"<<"error of Gain high LED\n";
for (int i =1; i<11; i++){
TString hname_l = Form("low_led;%d", i);
TString hname_h = Form("high_led;%d", i);

      TH1F *h1sps = (TH1F*)f->Get(hname_l);
      TH1F *h2sps = (TH1F*)f->Get(hname_h);
      
      auto xl1 = h1sps->FindFirstBinAbove();
      auto xh1 = h1sps->FindLastBinAbove();
      auto xl2 = h2sps->FindFirstBinAbove();
      auto xh2 = h2sps->FindLastBinAbove();

auto *c1 = new TCanvas("c1","c1",1000,1000);

      auto genp = GP(h1sps, xl1, xh1);
      h1sps->GetFunction("generpoiss")->SetLineColor(4);
      h1sps->GetFunction("generpoiss")->SetLineWidth(2);
      
      h1sps->Draw();
      TString pngname_l = Form("low_led_%d.png", i);
      c1->Print(pngname_l);
      h1sps->Write();

      
      double g_l = genp->GetParameter(1);
      double g_l_err = genp->GetParError(1);
      
      //double lambda_l = genp->GetParameter(0);
      double mu_l = genp->GetParameter(3);
      double npks_l = genp->GetParameter(7);
      double nev_l = h1sps-> Integral();
      
      //h1sps->Draw();
      //c1->Close();
auto *c2 = new TCanvas("c2","c2",1000,1000);      
      auto genp2 = GP(h2sps, xl2, xh2);
      h2sps->GetFunction("generpoiss")->SetLineColor(4);
      h2sps->GetFunction("generpoiss")->SetLineWidth(2);
      h2sps->Draw();
      TString pngname_h = Form("high_led_%d.png", i);
      c2->Print(pngname_h);
      h2sps->Write();
      
      double g_h = genp2->GetParameter(1);
      double g_h_err = genp2->GetParError(1);
      //double lambda_h = genp2->GetParameter(0);
      double mu_h = genp2->GetParameter(3);
      double npks_h = genp2->GetParameter(7);
      double nev_h = h2sps-> Integral();
      
      //cout<< "Low  LED fit gain: " << g_l << "+_" << g_l_err <<"\n"<< endl;
      //cout<< "High LED fit gain: " << g_h << "+_" << g_h_err <<"\n"<< endl;
      
      myfile << nev_l<<"\t"<<mu_l<<"\t"<<npks_l<<"\t"<<g_l<<"\t"<<g_l_err<<"\t"<<nev_h<<"\t"<<mu_h<<"\t"<<npks_h<<"\t"<<g_h<<"\t"<<g_h_err<<"\n";
      
            }
           myfile.close();
      f->Close();
      //fo->Close();
   }










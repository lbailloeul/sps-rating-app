#ifndef __ANALYZE_H
#define __ANALYZE_H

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
#include <fstream>
#include <iostream>
#include <dirent.h>
#include <sstream>


#include <fstream>
#include <iostream>
#include <dirent.h>
#include <sstream>



TF1 *GP(TH1F* hist2proc, int xlow, int xhigh);
double generpoiss(double *x, double *p);
TCanvas *params_stats(TH1F *hist2draw, TCanvas *se);

#endif

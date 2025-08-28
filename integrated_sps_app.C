#include <TApplication.h>
#include <TGClient.h>
#include <TGFrame.h>
#include <TGButton.h>
#include <TGLabel.h>
#include <TGNumberEntry.h>
#include <TGComboBox.h>
#include <TCanvas.h>
#include <TRootEmbeddedCanvas.h>
#include <TH1D.h>
#include <TF1.h>
#include <TRandom3.h>
#include <TMath.h>
#include <TFile.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <string>

// Parameter structure
struct ParameterSet {
    double lambda = 0.08;
    double gain = 8.0;
    double mu_0 = 60.0;
    double sigma_gain;
    double sigma_0;
    double mu_p;
    int num_events = 9000;
    int n_peaks = 7;
};

// Generalized Poisson function from sps_hist.C
double generpoiss(double *x, double *p){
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

class SPSRatingApp : public TGMainFrame {
private:
    TRootEmbeddedCanvas *fECanvas;
    TCanvas *fCanvas;
    TGTextButton *fGenerateButton;
    TGTextButton *fGoodButton;
    TGTextButton *fBadButton;
    TGTextButton *fNextButton;
    TGTextButton *fExportButton;
    TGTextButton *fQuitButton;
    TGLabel *fParameterLabel;
    TGLabel *fProgressLabel;
    TGNumberEntry *fBatchSizeEntry;
    
    TRandom3 *fRandom;
    std::vector<ParameterSet> fParameterSets;
    std::vector<std::string> fRatings;
    std::vector<TH1D*> fHistograms;
    int fCurrentSet;
    int fCurrentHistogram;
    int fTotalRated;
    ParameterSet fCurrentParams;
    
public:
    SPSRatingApp(const TGWindow *p, UInt_t w, UInt_t h);
    virtual ~SPSRatingApp();
    
    void GenerateBatch();
    void GenerateParameterSet();
    TH1D* CreateHistogram(const ParameterSet& params, int histNum);
    void DisplayCurrentHistogram();
    void RateGood();
    void RateBad();
    void NextHistogram();
    void ExportResults();
    void QuitApplication();
    void UpdateDisplay();
    
    ClassDef(SPSRatingApp, 0)
};

SPSRatingApp::SPSRatingApp(const TGWindow *p, UInt_t w, UInt_t h) 
    : TGMainFrame(p, w, h), fCurrentSet(0), fCurrentHistogram(0), fTotalRated(0) {
    
    // Use current time for random seed to ensure different parameters each run
    fRandom = new TRandom3(0);
    
    // Create main vertical frame
    TGVerticalFrame *vframe = new TGVerticalFrame(this, w, h);
    AddFrame(vframe, new TGLayoutHints(kLHintsExpandX | kLHintsExpandY));
    
    // Control panel
    TGHorizontalFrame *controlFrame = new TGHorizontalFrame(vframe, w, 60);
    vframe->AddFrame(controlFrame, new TGLayoutHints(kLHintsExpandX, 5, 5, 5, 5));
    
    // Batch size input
    TGLabel *batchLabel = new TGLabel(controlFrame, "Batch Size:");
    controlFrame->AddFrame(batchLabel, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 5, 5, 5, 5));
    
    fBatchSizeEntry = new TGNumberEntry(controlFrame, 25, 5, -1, TGNumberFormat::kNESInteger);
    fBatchSizeEntry->SetLimits(TGNumberFormat::kNELLimitMin, 1, 1000);
    controlFrame->AddFrame(fBatchSizeEntry, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 5, 15, 5, 5));
    
    // Generate button
    fGenerateButton = new TGTextButton(controlFrame, "Generate New Batch");
    fGenerateButton->Connect("Clicked()", "SPSRatingApp", this, "GenerateBatch()");
    controlFrame->AddFrame(fGenerateButton, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 5, 15, 5, 5));
    
    // Export button
    fExportButton = new TGTextButton(controlFrame, "Export Results");
    fExportButton->Connect("Clicked()", "SPSRatingApp", this, "ExportResults()");
    controlFrame->AddFrame(fExportButton, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 5, 5, 5, 5));
    
    // Quit button
    fQuitButton = new TGTextButton(controlFrame, "Quit");
    fQuitButton->SetBackgroundColor(0xFFCCCC); // Light red
    fQuitButton->Connect("Clicked()", "SPSRatingApp", this, "QuitApplication()");
    controlFrame->AddFrame(fQuitButton, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 5, 5, 5, 5));
    
    // Parameter display with larger font
    fParameterLabel = new TGLabel(vframe, "Parameters: Generate a batch to start");
    fParameterLabel->SetTextFont("-*-helvetica-bold-r-*-*-16-*-*-*-*-*-*-*");
    fParameterLabel->ChangeBackground(0xE6E6FA); // Light lavender background
    vframe->AddFrame(fParameterLabel, new TGLayoutHints(kLHintsExpandX, 5, 5, 10, 5));
    
    // Progress display with larger font
    fProgressLabel = new TGLabel(vframe, "Progress: 0/0");
    fProgressLabel->SetTextFont("-*-helvetica-bold-r-*-*-14-*-*-*-*-*-*-*");
    fProgressLabel->ChangeBackground(0xF0F8FF); // Alice blue background
    vframe->AddFrame(fProgressLabel, new TGLayoutHints(kLHintsExpandX, 5, 5, 10, 10));
    
    // Canvas for histogram display
    fECanvas = new TRootEmbeddedCanvas("ECanvas", vframe, w-20, h-200);
    vframe->AddFrame(fECanvas, new TGLayoutHints(kLHintsExpandX | kLHintsExpandY, 10, 10, 10, 10));
    fCanvas = fECanvas->GetCanvas();
    
    // Rating buttons
    TGHorizontalFrame *ratingFrame = new TGHorizontalFrame(vframe, w, 50);
    vframe->AddFrame(ratingFrame, new TGLayoutHints(kLHintsExpandX, 5, 5, 5, 5));
    
    fGoodButton = new TGTextButton(ratingFrame, "GOOD");
    fGoodButton->SetBackgroundColor(0x90EE90); // Light green
    fGoodButton->Connect("Clicked()", "SPSRatingApp", this, "RateGood()");
    ratingFrame->AddFrame(fGoodButton, new TGLayoutHints(kLHintsLeft | kLHintsExpandX, 5, 5, 5, 5));
    
    fBadButton = new TGTextButton(ratingFrame, "BAD");
    fBadButton->SetBackgroundColor(0xFFB6C1); // Light pink
    fBadButton->Connect("Clicked()", "SPSRatingApp", this, "RateBad()");
    ratingFrame->AddFrame(fBadButton, new TGLayoutHints(kLHintsLeft | kLHintsExpandX, 5, 5, 5, 5));
    
    fNextButton = new TGTextButton(ratingFrame, "Next Histogram");
    fNextButton->Connect("Clicked()", "SPSRatingApp", this, "NextHistogram()");
    ratingFrame->AddFrame(fNextButton, new TGLayoutHints(kLHintsLeft | kLHintsExpandX, 5, 5, 5, 5));
    
    // Initially disable rating buttons
    fGoodButton->SetEnabled(kFALSE);
    fBadButton->SetEnabled(kFALSE);
    fNextButton->SetEnabled(kFALSE);
    
    SetWindowName("SPS Histogram Rating Application");
    MapSubwindows();
    Resize(GetDefaultSize());
    MapWindow();
}

SPSRatingApp::~SPSRatingApp() {
    for (auto hist : fHistograms) {
        delete hist;
    }
    delete fRandom;
    Cleanup();
}

void SPSRatingApp::GenerateBatch() {
    // Clear only histograms, keep rated parameter sets and ratings
    for (auto hist : fHistograms) delete hist;
    fHistograms.clear();
    
    int batchSize = (int)fBatchSizeEntry->GetNumber();
    
    // Generate parameter set
    GenerateParameterSet();
    
    // Create histograms
    for (int i = 0; i < batchSize; i++) {
        TH1D* hist = CreateHistogram(fCurrentParams, i);
        fHistograms.push_back(hist);
    }
    
    fCurrentHistogram = 0;
    
    // Enable rating buttons
    fGoodButton->SetEnabled(kTRUE);
    fBadButton->SetEnabled(kTRUE);
    fNextButton->SetEnabled(kTRUE);
    
    DisplayCurrentHistogram();
    UpdateDisplay();
}

void SPSRatingApp::GenerateParameterSet() {
    fCurrentParams.lambda = 0.08;
    fCurrentParams.gain = 8.0;
    fCurrentParams.mu_0 = 60.0;
    fCurrentParams.num_events = 9000;
    fCurrentParams.n_peaks = 7;
    
    // Variable parameters
    fCurrentParams.sigma_gain = fRandom->Uniform(0.5, 6.0);
    fCurrentParams.sigma_0 = fRandom->Uniform(0.3, 3.0);
    fCurrentParams.mu_p = fRandom->Uniform(0.1, 3.5);
}

TH1D* SPSRatingApp::CreateHistogram(const ParameterSet& params, int histNum) {
    TString histName = TString::Format("hist_set%d_num%d", fCurrentSet, histNum);
    TH1D* hist = new TH1D(histName, "SPS Histogram", 300, 0, 300);
    hist->GetXaxis()->SetTitle("ADC");
    hist->GetYaxis()->SetTitle("Counts");
    
    // Create GP function with the parameter set
    TF1 *func_gp = new TF1(TString::Format("func_gp_%d_%d", fCurrentSet, histNum), generpoiss, 0, 300, 8);
    func_gp->SetParameters(
        params.lambda, params.gain, params.sigma_gain, params.mu_p,
        params.mu_0, params.sigma_0, params.num_events, params.n_peaks
    );
    
    // Fill histogram using the function
    hist->FillRandom(TString::Format("func_gp_%d_%d", fCurrentSet, histNum), params.num_events);
    
    // Style histogram
    hist->SetStats(0);
    hist->SetLineWidth(2);
    hist->SetLineColor(kBlue);
    hist->SetFillColor(0);
    hist->GetXaxis()->SetTitleSize(0.04);
    hist->GetYaxis()->SetTitleSize(0.04);
    hist->GetXaxis()->SetLabelSize(0.03);
    hist->GetYaxis()->SetLabelSize(0.03);
    
    delete func_gp;
    return hist;
}

void SPSRatingApp::DisplayCurrentHistogram() {
    if (fCurrentHistogram < (int)fHistograms.size()) {
        fCanvas->Clear();
        fCanvas->cd();
        
        TH1D* hist = fHistograms[fCurrentHistogram];
        
        // Dynamic axis ranging
        int firstBin = 1, lastBin = hist->GetNbinsX();
        for (int bin = 1; bin <= hist->GetNbinsX(); bin++) {
            if (hist->GetBinContent(bin) > 0) {
                firstBin = bin;
                break;
            }
        }
        for (int bin = hist->GetNbinsX(); bin >= 1; bin--) {
            if (hist->GetBinContent(bin) > 0) {
                lastBin = bin;
                break;
            }
        }
        
        double xmin = hist->GetBinCenter(firstBin) - 10;
        double xmax = hist->GetBinCenter(lastBin) + 10;
        hist->GetXaxis()->SetRangeUser(xmin, xmax);
        
        hist->Draw();
        fCanvas->Update();
    }
}

void SPSRatingApp::RateGood() {
    // Rate the entire parameter set as GOOD
    fRatings.push_back("GOOD");
    fParameterSets.push_back(fCurrentParams);
    fTotalRated++;
    
    std::cout << "Rated parameter set " << fCurrentSet << " as GOOD (σ_gain=" << fCurrentParams.sigma_gain << ")" << std::endl;
    
    fCurrentSet++;
    
    // Generate new parameter set and histograms
    GenerateBatch();
}

void SPSRatingApp::RateBad() {
    // Rate the entire parameter set as BAD
    fRatings.push_back("BAD");
    fParameterSets.push_back(fCurrentParams);
    fTotalRated++;
    
    std::cout << "Rated parameter set " << fCurrentSet << " as BAD (σ_gain=" << fCurrentParams.sigma_gain << ")" << std::endl;
    
    fCurrentSet++;
    
    // Generate new parameter set and histograms
    GenerateBatch();
}

void SPSRatingApp::NextHistogram() {
    // Cycle through histograms in current parameter set
    if (!fHistograms.empty()) {
        fCurrentHistogram = (fCurrentHistogram + 1) % (int)fHistograms.size();
        DisplayCurrentHistogram();
        UpdateDisplay();
    }
}

void SPSRatingApp::ExportResults() {
    std::cout << "Export called: fParameterSets.size()=" << fParameterSets.size() << ", fRatings.size()=" << fRatings.size() << std::endl;
    
    if (fParameterSets.empty()) {
        std::cout << "No data to export! Rate some parameter sets first." << std::endl;
        return;
    }
    
    std::cout << "Exporting " << fParameterSets.size() << " parameter sets..." << std::endl;
    
    std::ifstream testFile("sps_rating_results.csv");
    bool fileExists = testFile.good();
    testFile.close();
    
    std::ofstream outFile("sps_rating_results.csv", std::ios::app);
    
    if (!outFile.is_open()) {
        std::cout << "Error: Could not open file for writing!" << std::endl;
        return;
    }
    
    // Write header only if file doesn't exist
    if (!fileExists) {
        outFile << "Set,Sigma_Gain,Sigma_0,Mu_p,Rating\n";
        std::cout << "Created new CSV file with header" << std::endl;
    }
    
    int exportedCount = 0;
    for (size_t i = 0; i < fParameterSets.size(); i++) {
        if (i < fRatings.size()) {
            outFile << fCurrentSet - fParameterSets.size() + i << "," 
                    << std::fixed << std::setprecision(3) << fParameterSets[i].sigma_gain << "," 
                    << std::fixed << std::setprecision(3) << fParameterSets[i].sigma_0 << "," 
                    << std::fixed << std::setprecision(3) << fParameterSets[i].mu_p << ","
                    << fRatings[i] << "\n";
            exportedCount++;
        }
    }
    
    outFile.close();
    std::cout << "Successfully exported " << exportedCount << " ratings to sps_rating_results.csv" << std::endl;
    
    // Clear the current session data after export
    fParameterSets.clear();
    fRatings.clear();
}

void SPSRatingApp::QuitApplication() {
    int pendingExport = fParameterSets.size();
    
    std::cout << "\n" << std::string(50, '=') << std::endl;
    std::cout << "SESSION SUMMARY" << std::endl;
    std::cout << std::string(50, '=') << std::endl;
    std::cout << "Total parameter sets rated this session: " << fTotalRated << std::endl;
    std::cout << "Pending export: " << pendingExport << " ratings" << std::endl;
    
    if (pendingExport > 0) {
        std::cout << "\nWARNING: You have " << pendingExport << " unexported ratings!" << std::endl;
        std::cout << "Consider clicking 'Export Results' before quitting." << std::endl;
    }
    
    std::cout << std::string(50, '=') << std::endl;
    std::cout << "Thank you for rating SPS histograms!" << std::endl;
    std::cout << std::string(50, '=') << std::endl;
    
    gApplication->Terminate();
}

void SPSRatingApp::UpdateDisplay() {
    // Update parameter display with larger, more visible text
    TString paramText = TString::Format("PARAMETERS: σ_gain=%.3f, σ_0=%.3f, μ_p=%.3f", 
                                       fCurrentParams.sigma_gain, fCurrentParams.sigma_0, fCurrentParams.mu_p);
    fParameterLabel->SetText(paramText);
    
    // Update progress display
    TString progressText = TString::Format("Set %d, Histogram %d/%d → Rate this parameter set: GOOD/BAD", 
                                          fCurrentSet, fCurrentHistogram + 1, (int)fHistograms.size());
    fProgressLabel->SetText(progressText);
    
    Layout();
}

void run_integrated_app() {
    if (!gApplication) {
        TApplication app("app", 0, 0);
        new SPSRatingApp(gClient->GetRoot(), 1200, 800);
        app.Run();
    } else {
        new SPSRatingApp(gClient->GetRoot(), 1200, 800);
    }
}

#ifndef __CINT__
int main() {
    run_integrated_app();
    return 0;
}
#endif
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <cmath>

#include "TROOT.h"
#include "TStyle.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "TString.h"

#include "/users/cpnr/ojk/analysis/src/Format.cc"

struct EventID {
	int    _event_num;
	int    _subrun_id;
	double _dt_muon;
	bool   _saturate;
	double _pedestal;
	double _time;
	double _qsum;
	double _adc;
	double _max;
};

static const int FADC_NCH = 2;

struct FitRange {/*{{{*/
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
	double hadcLow, hadcHigh;
	double hadcLow_ch[FADC_NCH], hadcHigh_ch[FADC_NCH];
};
/*}}}*/
std::map<std::string, FitRange> sourceFitRangeMap;

void loadFitRangeConfig(const char* filename) {/*{{{*/
	std::ifstream infile(filename);
	if (!infile.is_open()) {
		std::cout << "[WARNING] " << filename << " not found. Fitting might fail." << std::endl;
		return;
	}
	std::string line;
	while (std::getline(infile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream iss(line);
		std::string source; FitRange r;
		if (iss >> source >> r.hqLow >> r.hqHigh >> r.hqLow_ch[0] >> r.hqHigh_ch[0] >> r.hqLow_ch[1] >> r.hqHigh_ch[1]
				>> r.hadcLow >> r.hadcHigh >> r.hadcLow_ch[0] >> r.hadcHigh_ch[0] >> r.hadcLow_ch[1] >> r.hadcHigh_ch[1]) {
			sourceFitRangeMap[source] = r;
		}
	}
	infile.close();
}
/*}}}*/
std::string GetSourceFromRun(int run) {
	if (run >= 1731 && run <= 1733) return "Co60";
	if (run == 1740 ) return "Cf252"; 
	if (run >= 2722 && run <= 2760) return "Zn65";
	return "Unknown";
}

// --- Style ---{{{
void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->SetTitleFont(132, "t"); hist->SetTitleSize(0.06, "t");
	hist->GetXaxis()->SetLabelSize(0.05); hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05); hist->GetYaxis()->SetTitleSize(0.05);
	hist->GetXaxis()->SetTitleFont(132);  hist->GetYaxis()->SetTitleFont(132);
	hist->SetLineWidth(2); hist->SetStats(0);
}
/*}}}*/
// --- Robust Gaussian Fit ---
struct GaussFitResult { double amplitude; double mean; double sigma; double error; };/*{{{*/

GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh) {
	GaussFitResult result{0, 0, 0, 0}; 
	if(!hist || hist->GetEntries() < 100) return result;

	hist->GetXaxis()->SetRangeUser(xLow, xHigh);
	int binMax = hist->GetMaximumBin();
	double xAtMax = hist->GetBinCenter(binMax);
	double yMax = hist->GetBinContent(binMax);
	hist->GetXaxis()->UnZoom();

	double sigmaGuess = (xHigh - xLow) / 6.0;

	TF1* f = new TF1("f_tmp", "gaus", xLow, xHigh);
	f->SetParameters(yMax, xAtMax, sigmaGuess);
	hist->Fit(f, "RQN");

	double mean_pre = f->GetParameter(1);
	double sigma_pre = f->GetParameter(2);
	delete f;

	double fitMin = mean_pre - 2.5 * sigma_pre;
	double fitMax = mean_pre + 2.5 * sigma_pre;
	if(fitMin < xLow) fitMin = xLow;
	if(fitMax > xHigh) fitMax = xHigh;

	TF1* f_final = new TF1(Form("fit_%s", hist->GetName()), "gaus", fitMin, fitMax);
	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	hist->Fit(f_final, "RQN+"); // + adds function to list

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.sigma     = f_final->GetParameter(2);
	result.error     = f_final->GetParError(1);
	return result;
}
/*}}}*/
void DrawFitResultOnPad(GaussFitResult res, Color_t color) {/*{{{*/
	TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.045); lat.SetTextColor(color);
	lat.SetTextAlign(33); // Top Right
	lat.DrawLatex(0.88, 0.85, Form("#mu = %.1f #pm %.2f", res.mean, res.error));
	lat.DrawLatex(0.88, 0.80, Form("#sigma = %.1f", res.sigma));
}
/*}}}*/

void DrawStep1Check(int run, int startSubrun = 0, int endSubrun = 99999) {

	gStyle->SetFrameLineWidth(2);
	loadFitRangeConfig("../SourceFitRange.dat");
	char run_str[100]; sprintf(run_str, "%06d", run);
	std::string src = GetSourceFromRun(run);

	TString fileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step1/step1_Run%s_Sub%d_%d.root", run_str, startSubrun, endSubrun);
	TFile *file = TFile::Open(fileName);
	if (!file || file->IsZombie()) { std::cerr << "File Error: " << fileName << std::endl; return; }

	TTree *tree = (TTree*)file->Get("T_Event");
	if (!tree) return;
	EventID ch0, ch1;
	tree->SetBranchAddress("ch0", &ch0);
	tree->SetBranchAddress("ch1", &ch1);

	// --- Histograms Setup ---
	// 1. Main Run Histograms
	TH1D *hMain_Q[2], *hMain_ADC[2];
	for(int i=0; i<2; ++i) {
		hMain_Q[i] = new TH1D(Form("hMain_Q_ch%d", i), Form("Run %d Ch%d Qsum;NPE;Entries", run, i), 5000, 0, 5000);
		hMain_ADC[i] = new TH1D(Form("hMain_ADC_ch%d", i), Form("Run %d Ch%d ADC;ADC;Entries", run, i), 15000, 0, 60000);
		simplestyle(hMain_Q[i]); simplestyle(hMain_ADC[i]);
	}

	// 2. Subrun Histograms Container (Map)
	std::map<int, TH1D*> mSub_Q[2], mSub_ADC[2];

	// --- Event Loop ---
	Long64_t nEntries = tree->GetEntries();
	std::cout << "[INFO] Processing " << nEntries << " events for Run " << run << "..." << std::endl;

	for(Long64_t i=0; i<nEntries; ++i) {
		if(i%100000 == 0) printf("Processing... %.1f%% \r", (double)i/nEntries*100.0);
		tree->GetEntry(i);

		if(ch0._saturate || ch1._saturate) continue; // Skip saturated events

		// Fill Main
		hMain_Q[0]->Fill(ch0._qsum); hMain_ADC[0]->Fill(ch0._adc);
		hMain_Q[1]->Fill(ch1._qsum); hMain_ADC[1]->Fill(ch1._adc);

		// Fill Subrun (Create if new)
		int sID = ch0._subrun_id;
		if(mSub_Q[0].find(sID) == mSub_Q[0].end()) {
			for(int ch=0; ch<2; ++ch) {
				mSub_Q[ch][sID] = new TH1D(Form("hSub_Q_s%d_c%d", sID, ch), Form("Sub %d Ch%d Q;NPE", sID, ch),5000, 0, 5000);
				mSub_ADC[ch][sID] = new TH1D(Form("hSub_A_s%d_c%d", sID, ch), Form("Sub %d Ch%d ADC;ADC", sID, ch), 15000, 0, 60000);
				simplestyle(mSub_Q[ch][sID]); simplestyle(mSub_ADC[ch][sID]);
			}
		}
		mSub_Q[0][sID]->Fill(ch0._qsum); mSub_ADC[0][sID]->Fill(ch0._adc);
		mSub_Q[1][sID]->Fill(ch1._qsum); mSub_ADC[1][sID]->Fill(ch1._adc);
	}
	std::cout << "\n[INFO] Loop Complete. Found " << mSub_Q[0].size() << " subruns." << std::endl;

	// =========================================================
	// [Output 1] Main Run -> PNG
	// =========================================================
	TCanvas *cMain = new TCanvas("cMain", "Main Run Stats", 1200, 1000);
	cMain->Divide(2, 2);

	FitRange r = sourceFitRangeMap[src]; // Config Range

	for(int ch=0; ch<2; ++ch) {
		// Qsum
		cMain->cd(ch+1); gPad->SetLogy();
		hMain_Q[ch]->Draw();
		if(r.hqHigh > 0) { // If config exists
			GaussFitResult res = FinalFit(hMain_Q[ch], r.hqLow_ch[ch], r.hqHigh_ch[ch]);
			DrawFitResultOnPad(res, kRed);
			TF1* f = hMain_Q[ch]->GetFunction(Form("fit_%s", hMain_Q[ch]->GetName()));
			if(f) { f->SetLineColor(kRed); f->SetLineWidth(2); f->Draw("SAME"); }
		}

		// ADC
		cMain->cd(ch+3); gPad->SetLogy();
		hMain_ADC[ch]->Draw();
		if(r.hadcHigh > 0) {
			GaussFitResult res = FinalFit(hMain_ADC[ch], r.hadcLow_ch[ch], r.hadcHigh_ch[ch]);
			DrawFitResultOnPad(res, kBlue);
			TF1* f = hMain_ADC[ch]->GetFunction(Form("fit_%s", hMain_ADC[ch]->GetName()));
			if(f) { f->SetLineColor(kBlue); f->SetLineWidth(2); f->Draw("SAME"); }
		}
	}
	TString pngName = Form("MainRun_Result_%s.png", run_str);
	cMain->SaveAs(pngName);
	std::cout << "[OUTPUT] Main Run PNG saved: " << pngName << std::endl;

	// =========================================================
	// [Output 2] Sub-runs -> PDF
	// =========================================================
	TCanvas *cSub = new TCanvas("cSub", "Subrun Stats", 1200, 800);
	cSub->Divide(2, 2);
	TString pdfName = Form("SubRun_Result_%s.pdf", run_str);
	cSub->Print(pdfName + "["); // Open PDF

	for(auto const& [sID, hQ0] : mSub_Q[0]) {
		// 1. Ch0 Q
		cSub->cd(1); gPad->SetLogy();
		hQ0->Draw();
		if(r.hqHigh > 0) {
			GaussFitResult res = FinalFit(hQ0, r.hqLow_ch[0], r.hqHigh_ch[0]);
			DrawFitResultOnPad(res, kRed);
			TF1* f = hQ0->GetFunction(Form("fit_%s", hQ0->GetName()));
			if(f) { f->SetLineColor(kRed); f->Draw("SAME"); }
		}

		// 2. Ch1 Q
		cSub->cd(2); gPad->SetLogy();
		TH1D* hQ1 = mSub_Q[1][sID];
		hQ1->Draw();
		if(r.hqHigh > 0) {
			GaussFitResult res = FinalFit(hQ1, r.hqLow_ch[1], r.hqHigh_ch[1]);
			DrawFitResultOnPad(res, kRed);
			TF1* f = hQ1->GetFunction(Form("fit_%s", hQ1->GetName()));
			if(f) { f->SetLineColor(kRed); f->Draw("SAME"); }
		}

		// 3. Ch0 ADC
		cSub->cd(3); gPad->SetLogy();
		TH1D* hA0 = mSub_ADC[0][sID];
		hA0->Draw();
		if(r.hadcHigh > 0) {
			GaussFitResult res = FinalFit(hA0, r.hadcLow_ch[0], r.hadcHigh_ch[0]);
			DrawFitResultOnPad(res, kBlue);
			TF1* f = hA0->GetFunction(Form("fit_%s", hA0->GetName()));
			if(f) { f->SetLineColor(kBlue); f->Draw("SAME"); }
		}

		// 4. Ch1 ADC
		cSub->cd(4); gPad->SetLogy();
		TH1D* hA1 = mSub_ADC[1][sID];
		hA1->Draw();
		if(r.hadcHigh > 0) {
			GaussFitResult res = FinalFit(hA1, r.hadcLow_ch[1], r.hadcHigh_ch[1]);
			DrawFitResultOnPad(res, kBlue);
			TF1* f = hA1->GetFunction(Form("fit_%s", hA1->GetName()));
			if(f) { f->SetLineColor(kBlue); f->Draw("SAME"); }
		}

		cSub->cd();
		TLatex title; title.SetNDC(); title.SetTextFont(132); title.SetTextSize(0.04); title.SetTextAlign(23);
		title.DrawLatex(0.5, 0.98, Form("Run %d - Subrun %d (%s)", run, sID, src.c_str()));

		cSub->Update();
		cSub->Print(pdfName); // Add Page
	}
	cSub->Print(pdfName + "]"); // Close PDF
	std::cout << "[OUTPUT] Subrun PDF saved: " << pdfName << std::endl;

	delete cMain; delete cSub;
	file->Close();
}

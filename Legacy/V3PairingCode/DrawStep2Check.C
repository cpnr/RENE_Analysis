#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <cmath>

// ROOT Headers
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
#include "TString.h"

// =============================================================
// [1] Data Structure
// =============================================================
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
enum class FitType { ADC, Qsum };

struct FitRange {
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
	double hadcLow, hadcHigh;
	double hadcLow_ch[FADC_NCH], hadcHigh_ch[FADC_NCH];
};

struct GaussFitResult {
	double amplitude; double mean; double sigma;
	double chi2ndf; double error;
};

// =============================================================
// [2] Configuration & Helpers
// =============================================================
std::map<std::string, FitRange> sourceFitRangeMap;

std::string GetSourceFromRun(int run) {
	if (run >= 1731 && run <= 1733) return "Co60";
	if (run >= 1740 && run < 2722) return "Cf252"; 
	if (run >= 2722 && run <= 2760) return "Zn65";
	return "Unknown";
}

void loadFitRangeConfig(const char* filename) {
	std::ifstream infile(filename);
	if (!infile.is_open()) {
		std::cerr << "[WARNING] Cannot open " << filename << ". Check path." << std::endl;
		return;
	}
	std::string line;
	while (std::getline(infile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream iss(line);
		std::string source;
		FitRange range;
		if (iss >> source
				>> range.hqLow   >> range.hqHigh
				>> range.hqLow_ch[0]   >> range.hqHigh_ch[0]
				>> range.hqLow_ch[1]   >> range.hqHigh_ch[1]
				>> range.hadcLow >> range.hadcHigh
				>> range.hadcLow_ch[0] >> range.hadcHigh_ch[0]
				>> range.hadcLow_ch[1] >> range.hadcHigh_ch[1]) {
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
	std::cout << "[INFO] Fit Ranges Loaded." << std::endl;
}

void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->SetTitleFont(132, "t"); hist->SetTitleSize(0.06, "t");
	hist->GetXaxis()->SetLabelSize(0.05); hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05); hist->GetYaxis()->SetTitleSize(0.05);
	hist->GetXaxis()->SetTitleFont(132);  hist->GetYaxis()->SetTitleFont(132);
	hist->GetXaxis()->SetLabelFont(132);  hist->GetYaxis()->SetLabelFont(132);
	hist->SetLineWidth(2);
	hist->SetStats(0);
}

// =============================================================
// [3] Fitting Logic
// =============================================================
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh) {
	GaussFitResult result{0, 0, 0, 0, 0}; 
	if(!hist || hist->GetEntries() < 10) return result;

	hist->GetXaxis()->SetRangeUser(xLow, xHigh);
	int binMax = hist->GetMaximumBin();
	double yMax = hist->GetBinContent(binMax);
	double xAtMax = hist->GetBinCenter(binMax);
	hist->GetXaxis()->UnZoom();

	double sigmaGuess = (xHigh - xLow) / 6.0;

	TF1* f_pre = new TF1("f_pre", "gaus", xLow, xHigh);
	f_pre->SetParameters(yMax, xAtMax, sigmaGuess);
	hist->Fit(f_pre, "RQN"); 

	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 2.5 * sigma_pre; 
	double fitMax = mean_pre + 2.5 * sigma_pre; 
	if (fitMin < xLow) fitMin = xLow;
	if (fitMax > xHigh) fitMax = xHigh;

	TF1* f_final = new TF1("f_final", "gaus", fitMin, fitMax);
	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	hist->Fit(f_final, "RQNS+"); 

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.chi2ndf   = (f_final->GetNDF() > 0) ? f_final->GetChisquare() / f_final->GetNDF() : 0;

	return result;
}

void DrawFitInfo(GaussFitResult res, Color_t color, double xPos=0.6, double yPos=0.8) {
	TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.045); lat.SetTextColor(color);
	lat.DrawLatex(xPos, yPos, Form("#mu = %.1f #pm %.1f", res.mean, res.error));
	//lat.DrawLatex(xPos, yPos-0.05, Form("#sigma = %.1f", res.sigma));
}

// =============================================================
// [4] Main Driver Function
// =============================================================
void Draw_Step2_Unified(int run, int startSubrun, int endSubrun, double veto_cut_us = 150.0) {

	// --- 1. Setup ---
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	loadFitRangeConfig("SourceFitRange.dat"); 

	char run_str[100]; sprintf(run_str, "%06d", run);
	std::string src = GetSourceFromRun(run);
	std::cout << "========== Unified Drawing (Step 2) : Run " << run << " (" << src << ") ==========\n";

	TString fileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step2/Clean_Run%s_Sub%d_%d_Veto%.0f.root", run_str, startSubrun, endSubrun, veto_cut_us);
	TFile *file = TFile::Open(fileName);
	if (!file || file->IsZombie()) { std::cerr << "[ERROR] Cannot open " << fileName << std::endl; return; }

	TTree *tree = (TTree*)file->Get("Clean Event Data (Veto & Saturation Applied)");
	if (!tree) tree = (TTree*)file->Get("T_Event");
	if (!tree) { std::cerr << "[ERROR] TTree not found!" << std::endl; return; }

	EventID ch0, ch1;
	tree->SetBranchAddress("ch0", &ch0);
	tree->SetBranchAddress("ch1", &ch1);

	// --- 2. Histograms Initialization ---
	// (A) Main Run Histograms (Global)
	TH1D *hPed[2], *hTime[2], *hQ[2], *hADC[2];
	TH1D *hTotQ = new TH1D("hTotQ", "Total Qsum (Clean);Charge [NPE];Entries", 1000 , 0, 5000);

	for(int i=0; i<2; ++i) {
		hPed[i]  = new TH1D(Form("Main_Ped_ch%d", i),  Form("Clean Pedestal Ch%d;ADC;Entries", i), 200, 100, 500);
		hTime[i] = new TH1D(Form("Main_Time_ch%d", i), Form("Clean Time Ch%d;Time (4ns);Entries", i), 240, 0, 240);
		hQ[i]    = new TH1D(Form("Main_Q_ch%d", i),    Form("Clean Qsum Ch%d;NPE;Entries", i), 800, 0, 4000);
		hADC[i]  = new TH1D(Form("Main_ADC_ch%d", i),  Form("Clean ADC Ch%d;ADC Sum;Entries", i), 5000, 0, 60000);
		simplestyle(hPed[i]); simplestyle(hTime[i]);
		simplestyle(hQ[i]);   simplestyle(hADC[i]);
	}
	simplestyle(hTotQ);

	// (B) Subrun Histograms (Using Map)
	std::map<int, TH1D*> sub_Q0, sub_Q1, sub_A0, sub_A1;

	// --- 3. Event Loop (Read Once) ---
	Long64_t nEntries = tree->GetEntries();
	std::cout << "[INFO] Processing " << nEntries << " clean events..." << std::endl;

	for(Long64_t i=0; i<nEntries; ++i) {
		if(i % 100000 == 0) printf("Reading... %.1f%% \r", (double)i/nEntries*100.0);
		tree->GetEntry(i);

		// Fill Main Histos
		hPed[0]->Fill(ch0._pedestal); hPed[1]->Fill(ch1._pedestal);
		hTime[0]->Fill(ch0._time);    hTime[1]->Fill(ch1._time);
		hQ[0]->Fill(ch0._qsum);       hQ[1]->Fill(ch1._qsum);
		hADC[0]->Fill(ch0._adc);      hADC[1]->Fill(ch1._adc);
		if(ch0._qsum > 0 && ch1._qsum > 0) hTotQ->Fill(ch0._qsum + ch1._qsum);

		// Fill Subrun Histos
		int subID = ch0._subrun_id;
		if(sub_Q0.find(subID) == sub_Q0.end()) {
			sub_Q0[subID] = new TH1D(Form("s%d_Q0", subID), Form("S%d Ch0 Qsum", subID), 200, 0, 2000);
			sub_Q1[subID] = new TH1D(Form("s%d_Q1", subID), Form("S%d Ch1 Qsum", subID), 200, 0, 2000);
			sub_A0[subID] = new TH1D(Form("s%d_A0", subID), Form("S%d Ch0 ADC", subID), 200, 0, 30000);
			sub_A1[subID] = new TH1D(Form("s%d_A1", subID), Form("S%d Ch1 ADC", subID), 200, 0, 30000);
			simplestyle(sub_Q0[subID]); simplestyle(sub_Q1[subID]);
			simplestyle(sub_A0[subID]); simplestyle(sub_A1[subID]);
		}
		sub_Q0[subID]->Fill(ch0._qsum); sub_Q1[subID]->Fill(ch1._qsum);
		sub_A0[subID]->Fill(ch0._adc);  sub_A1[subID]->Fill(ch1._adc);
	}
	std::cout << "\n[INFO] Data processing done." << std::endl;

	// =========================================================
	// [Phase 1] Draw Main Run (PNG) - 4x2 Layout
	// =========================================================
	TCanvas *cMain = new TCanvas("cMain", "Main Run Summary", 2400, 1200);
	cMain->Divide(4, 2); 

	// Row 1: Checks & Total
	// 1. Pedestal (Overlapped)
	cMain->cd(1); hPed[0]->SetLineColor(kBlue); hPed[0]->Draw(); hPed[1]->SetLineColor(kRed); hPed[1]->Draw("SAME");
	// 2. Time (Overlapped)
	cMain->cd(2); hTime[0]->SetLineColor(kBlue); hTime[0]->Draw(); hTime[1]->SetLineColor(kRed); hTime[1]->Draw("SAME");
	// 3. Total Qsum
	cMain->cd(3); gPad->SetLogy(); hTotQ->SetLineColor(kBlack); hTotQ->Draw();
	if(sourceFitRangeMap.count(src)) {
		FitRange r = sourceFitRangeMap[src];
		GaussFitResult res = FinalFit(hTotQ, r.hqLow, r.hqHigh);
		DrawFitInfo(res, kBlack, 0.55, 0.8);
		TF1* f = hTotQ->GetFunction("f_final"); if(f) f->SetLineColor(kMagenta);
	}
	// 4. Info Box
	cMain->cd(4);
	TLatex info; info.SetNDC(); info.SetTextFont(132); info.SetTextSize(0.06);
	info.DrawLatex(0.1, 0.8, "Step 2: Clean Data");
	info.DrawLatex(0.1, 0.65, Form("Run: %d (%s)", run, src.c_str()));
	info.DrawLatex(0.1, 0.5, Form("Veto: %.0f #mus", veto_cut_us));
	info.DrawLatex(0.1, 0.35, Form("Events: %lld", nEntries));

	// Row 2: Split Channels (Signal)
	// 5. Ch0 Qsum
	cMain->cd(5); gPad->SetLogy(); hQ[0]->SetLineColor(kBlue); hQ[0]->Draw();
	if(sourceFitRangeMap.count(src)) {
		FitRange r = sourceFitRangeMap[src];
		GaussFitResult res = FinalFit(hQ[0], r.hqLow_ch[0], r.hqHigh_ch[0]);
		DrawFitInfo(res, kBlue);
		TF1* f = hQ[0]->GetFunction("f_final"); if(f) f->SetLineColor(kCyan);
	}
	// 6. Ch1 Qsum
	cMain->cd(6); gPad->SetLogy(); hQ[1]->SetLineColor(kRed); hQ[1]->Draw();
	if(sourceFitRangeMap.count(src)) {
		FitRange r = sourceFitRangeMap[src];
		GaussFitResult res = FinalFit(hQ[1], r.hqLow_ch[1], r.hqHigh_ch[1]);
		DrawFitInfo(res, kRed);
		TF1* f = hQ[1]->GetFunction("f_final"); if(f) f->SetLineColor(kMagenta);
	}
	// 7. Ch0 ADC
	cMain->cd(7); gPad->SetLogy(); hADC[0]->SetLineColor(kBlue); hADC[0]->Draw();
	if(sourceFitRangeMap.count(src)) {
		FitRange r = sourceFitRangeMap[src];
		GaussFitResult res = FinalFit(hADC[0], r.hadcLow_ch[0], r.hadcHigh_ch[0]);
		DrawFitInfo(res, kBlue);
		TF1* f = hADC[0]->GetFunction("f_final"); if(f) f->SetLineColor(kCyan);
	}
	// 8. Ch1 ADC
	cMain->cd(8); gPad->SetLogy(); hADC[1]->SetLineColor(kRed); hADC[1]->Draw();
	if(sourceFitRangeMap.count(src)) {
		FitRange r = sourceFitRangeMap[src];
		GaussFitResult res = FinalFit(hADC[1], r.hadcLow_ch[1], r.hadcHigh_ch[1]);
		DrawFitInfo(res, kRed);
		TF1* f = hADC[1]->GetFunction("f_final"); if(f) f->SetLineColor(kMagenta);
	}

	cMain->SaveAs(Form("Step2_Summary_Run%s_Veto%.0f.png", run_str, veto_cut_us));
	std::cout << "[OUTPUT] Saved PNG: Step2_Summary..." << std::endl;

	// =========================================================
	// [Phase 2] Draw Subruns (PDF) - 2x2 Layout
	// =========================================================
	TString outPdf = Form("Step2_SubrunCheck_Run%s.pdf", run_str);
	TCanvas *cSub = new TCanvas("cSub", "Subrun Check", 1200, 800);
	cSub->Divide(2, 2); 
	cSub->Print(outPdf + "[");

	for(auto const& [subID, hQ0] : sub_Q0) {
		bool doFit = sourceFitRangeMap.count(src);
		FitRange r; if(doFit) r = sourceFitRangeMap[src];

		// 1. Ch0 Qsum
		cSub->cd(1); gPad->SetLogy(); hQ0->SetLineColor(kBlue); hQ0->Draw();
		if(doFit) {
			GaussFitResult res = FinalFit(hQ0, r.hqLow_ch[0], r.hqHigh_ch[0]);
			DrawFitInfo(res, kBlue);
			TF1* f = hQ0->GetFunction("f_final"); if(f) f->SetLineColor(kCyan);
		}

		// 2. Ch1 Qsum
		cSub->cd(2); gPad->SetLogy(); TH1D* hQ1 = sub_Q1[subID]; hQ1->SetLineColor(kRed); hQ1->Draw();
		if(doFit) {
			GaussFitResult res = FinalFit(hQ1, r.hqLow_ch[1], r.hqHigh_ch[1]);
			DrawFitInfo(res, kRed);
			TF1* f = hQ1->GetFunction("f_final"); if(f) f->SetLineColor(kMagenta);
		}

		// 3. Ch0 ADC
		cSub->cd(3); gPad->SetLogy(); TH1D* hA0 = sub_A0[subID]; hA0->SetLineColor(kBlue); hA0->Draw();
		if(doFit) {
			GaussFitResult res = FinalFit(hA0, r.hadcLow_ch[0], r.hadcHigh_ch[0]);
			DrawFitInfo(res, kBlue);
			TF1* f = hA0->GetFunction("f_final"); if(f) f->SetLineColor(kCyan);
		}

		// 4. Ch1 ADC
		cSub->cd(4); gPad->SetLogy(); TH1D* hA1 = sub_A1[subID]; hA1->SetLineColor(kRed); hA1->Draw();
		if(doFit) {
			GaussFitResult res = FinalFit(hA1, r.hadcLow_ch[1], r.hadcHigh_ch[1]);
			DrawFitInfo(res, kRed);
			TF1* f = hA1->GetFunction("f_final"); if(f) f->SetLineColor(kMagenta);
		}

		cSub->cd();
		TLatex title; title.SetNDC(); title.SetTextFont(132); title.SetTextSize(0.04); title.SetTextAlign(23);
		title.DrawLatex(0.5, 0.98, Form("Run %d - Subrun %d (%s)", run, subID, src.c_str()));

		cSub->Update();
		cSub->Print(outPdf);
	}
	cSub->Print(outPdf + "]");
	std::cout << "[OUTPUT] Saved PDF: " << outPdf << std::endl;

	file->Close();
}

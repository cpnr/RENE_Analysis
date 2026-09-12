#include <vector>
#include <numeric>
#include <cmath>
#include <algorithm>
#include <string>
#include <fstream>
#include <iostream>

#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TAxis.h"
#include "TLatex.h"

struct GlobalGraphs {/*{{{*/
	TGraphErrors* gRate;
	TGraphErrors* gMeanGlobal;
	TGraphErrors* gSigCh0;
	TGraphErrors* gPedCh0;
	TGraphErrors* gSigCh1;
	TGraphErrors* gPedCh1;

	TGraphErrors* gRawMeanGlobal;
	TGraphErrors* gRawSigmaGlobal;
	TGraphErrors* gRawMeanCh0;
	TGraphErrors* gRawSigmaCh0;
	TGraphErrors* gRawMeanCh1;
	TGraphErrors* gRawSigmaCh1;

	std::vector<double> runBoundaries;
	std::vector<int> runNumbers;

	GlobalGraphs() {
		gRate = new TGraphErrors();
		gMeanGlobal = new TGraphErrors();
		gSigCh0 = new TGraphErrors();
		gPedCh0 = new TGraphErrors();
		gSigCh1 = new TGraphErrors();
		gPedCh1 = new TGraphErrors();

		gRawMeanGlobal = new TGraphErrors();
		gRawSigmaGlobal = new TGraphErrors();
		gRawMeanCh0 = new TGraphErrors();
		gRawSigmaCh0 = new TGraphErrors();
		gRawMeanCh1 = new TGraphErrors();
		gRawSigmaCh1 = new TGraphErrors();
	}
};
/*}}}*/
double GetSourceValue(std::vector<std::string>* vec_names, std::vector<double>* vec_vals, /*{{{*/
		int idx = -1, std::string sourceName = "") {
	if (!vec_names || !vec_vals) return -999;
	if (vec_names->empty() || vec_vals->empty()) return -999;

	if (sourceName != "") {
		for (size_t i = 0; i < vec_names->size(); ++i) {
			if (vec_names->at(i) == sourceName) {
				if (i < vec_vals->size()) return vec_vals->at(i);
			}
		}
		return -999;
	}

	if (idx >= 0 && idx < (int)vec_vals->size()) {
		return vec_vals->at(idx);
	}

	return -999;
}
/*}}}*/
double GetSourceError(std::vector<std::string>* vec_names, std::vector<double>* vec_errs, /*{{{*/
		int idx = -1, std::string sourceName = "") {
	if (!vec_names || !vec_errs) return 0;
	if (vec_names->empty() || vec_errs->empty()) return 0;

	if (sourceName != "") {
		for (size_t i = 0; i < vec_names->size(); ++i) {
			if (vec_names->at(i) == sourceName) {
				if (i < vec_errs->size()) return vec_errs->at(i);
			}
		}
		return 0;
	}

	if (idx >= 0 && idx < (int)vec_errs->size()) {
		return vec_errs->at(idx);
	}

	return 0;
}
/*}}}*/
// =============================================================
// [Core] Append Trend Data (Rate, Signal, Pedestal)
// =============================================================
double AppendTrendData(TTree* tree, GlobalGraphs& graphs, double timeOffset, 
		int sourceIdx = 0, std::string sourceName = "") {
	tree->ResetBranchAddresses();

	Int_t subrun_id;
	Double_t timestamp, rate, duration; 
	Long64_t n_events;

	Double_t ped_mean_ch0, ped_error_ch0;
	Double_t ped_mean_ch1, ped_error_ch1;

	std::vector<std::string>* vec_sources_global = nullptr;
	std::vector<double>* vec_mean_global = nullptr;
	std::vector<double>* vec_error_global = nullptr;
	std::vector<double>* vec_sys_global = nullptr; 

	std::vector<std::string>* vec_sources_ch0 = nullptr;
	std::vector<double>* vec_mean_ch0 = nullptr;
	std::vector<double>* vec_error_ch0 = nullptr;
	std::vector<double>* vec_sys_ch0 = nullptr; 

	std::vector<std::string>* vec_sources_ch1 = nullptr;
	std::vector<double>* vec_mean_ch1 = nullptr;
	std::vector<double>* vec_error_ch1 = nullptr;
	std::vector<double>* vec_sys_ch1 = nullptr; 

	if (!tree->GetBranch("rate")) return 0.0;

	tree->SetBranchAddress("subrun_id", &subrun_id);
	tree->SetBranchAddress("timestamp", &timestamp);
	tree->SetBranchAddress("rate", &rate);
	tree->SetBranchAddress("duration", &duration);
	tree->SetBranchAddress("n_events", &n_events);

	tree->SetBranchAddress("source_names_global", &vec_sources_global);
	tree->SetBranchAddress("mean_global", &vec_mean_global);
	tree->SetBranchAddress("mean_error_global", &vec_error_global);
	if (tree->GetBranch("mean_sys_err_global")) tree->SetBranchAddress("mean_sys_err_global", &vec_sys_global); // [추가]

	tree->SetBranchAddress("ped_mean_ch0", &ped_mean_ch0);
	tree->SetBranchAddress("ped_mean_error_ch0", &ped_error_ch0);
	tree->SetBranchAddress("ped_mean_ch1", &ped_mean_ch1);
	tree->SetBranchAddress("ped_mean_error_ch1", &ped_error_ch1);

	tree->SetBranchAddress("source_names_ch0", &vec_sources_ch0);
	tree->SetBranchAddress("mean_ch0", &vec_mean_ch0);
	tree->SetBranchAddress("mean_error_ch0", &vec_error_ch0);
	if (tree->GetBranch("mean_sys_err_ch0")) tree->SetBranchAddress("mean_sys_err_ch0", &vec_sys_ch0); // [추가]

	tree->SetBranchAddress("source_names_ch1", &vec_sources_ch1);
	tree->SetBranchAddress("mean_ch1", &vec_mean_ch1);
	tree->SetBranchAddress("mean_error_ch1", &vec_error_ch1);
	if (tree->GetBranch("mean_sys_err_ch1")) tree->SetBranchAddress("mean_sys_err_ch1", &vec_sys_ch1); // [추가]

	Long64_t nEntries = tree->GetEntries();

	int min_subrun_id = 999999;
	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);
		if (subrun_id < min_subrun_id) min_subrun_id = subrun_id;
	}

	double max_time_in_run = 0;

	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);

		double t_local = (double)(subrun_id - min_subrun_id); 
		double t_global = timeOffset + t_local;

		if (t_local > max_time_in_run) max_time_in_run = t_local;

		// ========== Rate ==========
		int nRate = graphs.gRate->GetN();
		graphs.gRate->SetPoint(nRate, t_global, rate);
		graphs.gRate->SetPointError(nRate, 0, 0);

		// ========== Signal Global ==========
		double sig_val_global = GetSourceValue(vec_sources_global, vec_mean_global, sourceIdx, sourceName);
		double stat_err_global = GetSourceError(vec_sources_global, vec_error_global, sourceIdx, sourceName);
		double sys_err_global = GetSourceError(vec_sources_global, vec_sys_global, sourceIdx, sourceName); 
		
		if (sig_val_global > 0) {
			int n = graphs.gMeanGlobal->GetN();
			double tot_err = std::sqrt(stat_err_global*stat_err_global + sys_err_global*sys_err_global); 
			graphs.gMeanGlobal->SetPoint(n, t_global, sig_val_global);
			graphs.gMeanGlobal->SetPointError(n, 0, tot_err); 
		}

		// ========== Signal Ch0 ==========
		double sig_val_ch0 = GetSourceValue(vec_sources_ch0, vec_mean_ch0, sourceIdx, sourceName);
		double stat_err_ch0 = GetSourceError(vec_sources_ch0, vec_error_ch0, sourceIdx, sourceName);
		double sys_err_ch0 = GetSourceError(vec_sources_ch0, vec_sys_ch0, sourceIdx, sourceName); 
		
		if (sig_val_ch0 > 0) {
			int n = graphs.gSigCh0->GetN();
			double tot_err = std::sqrt(stat_err_ch0*stat_err_ch0 + sys_err_ch0*sys_err_ch0); 
			graphs.gSigCh0->SetPoint(n, t_global, sig_val_ch0);
			graphs.gSigCh0->SetPointError(n, 0, tot_err); 
		}

		// ========== Pedestal Ch0 ==========
		if (ped_mean_ch0 > 0) {
			int n = graphs.gPedCh0->GetN();
			graphs.gPedCh0->SetPoint(n, t_global, ped_mean_ch0);
			graphs.gPedCh0->SetPointError(n, 0, ped_error_ch0);
		}

		// ========== Signal Ch1 ==========
		double sig_val_ch1 = GetSourceValue(vec_sources_ch1, vec_mean_ch1, sourceIdx, sourceName);
		double stat_err_ch1 = GetSourceError(vec_sources_ch1, vec_error_ch1, sourceIdx, sourceName);
		double sys_err_ch1 = GetSourceError(vec_sources_ch1, vec_sys_ch1, sourceIdx, sourceName); 
		
		if (sig_val_ch1 > 0) {
			int n = graphs.gSigCh1->GetN();
			double tot_err = std::sqrt(stat_err_ch1*stat_err_ch1 + sys_err_ch1*sys_err_ch1);
			graphs.gSigCh1->SetPoint(n, t_global, sig_val_ch1);
			graphs.gSigCh1->SetPointError(n, 0, tot_err); 
		}

		// ========== Pedestal Ch1 ==========
		if (ped_mean_ch1 > 0) {
			int n = graphs.gPedCh1->GetN();
			graphs.gPedCh1->SetPoint(n, t_global, ped_mean_ch1);
			graphs.gPedCh1->SetPointError(n, 0, ped_error_ch1);
		}
	}

	return max_time_in_run + 1.0;
}
// =============================================================
// [Core] Append Raw Data (Mean & Sigma per Subrun)
// =============================================================
double AppendRawData(TTree* tree, GlobalGraphs& graphs, double timeOffset, /*{{{*/
		int sourceIdx = 0, std::string sourceName = "") {
	tree->ResetBranchAddresses();

	Int_t subrun_id;
	Double_t timestamp;

	std::vector<std::string>* vec_sources_global = nullptr;
	std::vector<double>* vec_mean_global = nullptr;
	std::vector<double>* vec_mean_error_global = nullptr;
	std::vector<double>* vec_sigma_global = nullptr;

	std::vector<std::string>* vec_sources_ch0 = nullptr;
	std::vector<double>* vec_mean_ch0 = nullptr;
	std::vector<double>* vec_mean_error_ch0 = nullptr;
	std::vector<double>* vec_sigma_ch0 = nullptr;

	std::vector<std::string>* vec_sources_ch1 = nullptr;
	std::vector<double>* vec_mean_ch1 = nullptr;
	std::vector<double>* vec_mean_error_ch1 = nullptr;
	std::vector<double>* vec_sigma_ch1 = nullptr;

	if (!tree->GetBranch("timestamp")) return 0.0;

	tree->SetBranchAddress("subrun_id", &subrun_id);
	tree->SetBranchAddress("timestamp", &timestamp);

	tree->SetBranchAddress("source_names_global", &vec_sources_global);
	tree->SetBranchAddress("mean_global", &vec_mean_global);
	tree->SetBranchAddress("mean_error_global", &vec_mean_error_global);
	tree->SetBranchAddress("sigma_global", &vec_sigma_global);

	tree->SetBranchAddress("source_names_ch0", &vec_sources_ch0);
	tree->SetBranchAddress("mean_ch0", &vec_mean_ch0);
	tree->SetBranchAddress("mean_error_ch0", &vec_mean_error_ch0);
	tree->SetBranchAddress("sigma_ch0", &vec_sigma_ch0);

	tree->SetBranchAddress("source_names_ch1", &vec_sources_ch1);
	tree->SetBranchAddress("mean_ch1", &vec_mean_ch1);
	tree->SetBranchAddress("mean_error_ch1", &vec_mean_error_ch1);
	tree->SetBranchAddress("sigma_ch1", &vec_sigma_ch1);

	Long64_t nEntries = tree->GetEntries();

	int min_subrun_id = 999999;
	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);
		if (subrun_id < min_subrun_id) min_subrun_id = subrun_id;
	}

	double max_time = 0;

	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);

		// [수정 핵심] Timestamp 대신 Subrun ID 사용
		double t_local = (double)(subrun_id - min_subrun_id);
		double t_global = timeOffset + t_local;

		if (t_local > max_time) max_time = t_local;

		// ========== Global (Mean & Sigma) ==========
		double mean_g = GetSourceValue(vec_sources_global, vec_mean_global, sourceIdx, sourceName);
		double mean_g_err = GetSourceValue(vec_sources_global, vec_mean_error_global, sourceIdx, sourceName);
		double sigma_g = GetSourceValue(vec_sources_global, vec_sigma_global, sourceIdx, sourceName);

		if (mean_g > 0 && mean_g < 10000) {
			int n = graphs.gRawMeanGlobal->GetN();
			graphs.gRawMeanGlobal->SetPoint(n, t_global, mean_g);
			graphs.gRawMeanGlobal->SetPointError(n, 0, mean_g_err);
		}
		if (sigma_g > 0 && sigma_g < 10000) {
			int n = graphs.gRawSigmaGlobal->GetN();
			graphs.gRawSigmaGlobal->SetPoint(n, t_global, sigma_g);
			graphs.gRawSigmaGlobal->SetPointError(n, 0, 0);
		}

		// ========== Ch0 (Mean & Sigma) ==========
		double mean_0 = GetSourceValue(vec_sources_ch0, vec_mean_ch0, sourceIdx, sourceName);
		double mean_error_0 = GetSourceValue(vec_sources_ch0, vec_mean_error_ch0, sourceIdx, sourceName);
		double sigma_0 = GetSourceValue(vec_sources_ch0, vec_sigma_ch0, sourceIdx, sourceName);

		if (mean_0 > 0 && mean_0 < 10000) {
			int n = graphs.gRawMeanCh0->GetN();
			graphs.gRawMeanCh0->SetPoint(n, t_global, mean_0);
			graphs.gRawMeanCh0->SetPointError(n, 0, mean_error_0);
		}
		if (sigma_0 > 0 && sigma_0 < 10000) {
			int n = graphs.gRawSigmaCh0->GetN();
			graphs.gRawSigmaCh0->SetPoint(n, t_global, sigma_0);
			graphs.gRawSigmaCh0->SetPointError(n, 0, 0);
		}

		// ========== Ch1 (Mean & Sigma) ==========
		double mean_1 = GetSourceValue(vec_sources_ch1, vec_mean_ch1, sourceIdx, sourceName);
		double mean_error_1 = GetSourceValue(vec_sources_ch1, vec_mean_error_ch1, sourceIdx, sourceName);
		double sigma_1 = GetSourceValue(vec_sources_ch1, vec_sigma_ch1, sourceIdx, sourceName);

		if (mean_1 > 0 && mean_1 < 10000) {
			int n = graphs.gRawMeanCh1->GetN();
			graphs.gRawMeanCh1->SetPoint(n, t_global, mean_1);
			graphs.gRawMeanCh1->SetPointError(n, 0, mean_error_1);
		}
		if (sigma_1 > 0 && sigma_1 < 10000) {
			int n = graphs.gRawSigmaCh1->GetN();
			graphs.gRawSigmaCh1->SetPoint(n, t_global, sigma_1);
			graphs.gRawSigmaCh1->SetPointError(n, 0, 0);
		}
	}

	return max_time + 1.0;
}
/*}}}*/
// =============================================================
// [Helper] Draw Run Boundaries
// =============================================================
void DrawRunBoundaries(GlobalGraphs& graphs) {/*{{{*/
	gPad->Update();
	double ymin = gPad->GetUymin();
	double ymax = gPad->GetUymax();

	for (size_t i = 0; i < graphs.runBoundaries.size(); ++i) {
		double x = graphs.runBoundaries[i];
		TLine *l = new TLine(x, ymin, x, ymax);
		l->SetLineColor(kGray+2);
		l->SetLineStyle(7);
		l->SetLineWidth(1);
		l->Draw();
	}
}
/*}}}*/
// =============================================================
// [Helper] Setup Graph Style
// =============================================================
void SetupGraphStyle(TGraphErrors* g, TString yTitle, int color, int markerStyle) {/*{{{*/
	g->SetTitle("");
	g->GetYaxis()->SetTitle(yTitle);
	g->GetYaxis()->SetTitleSize(0.06);
	g->GetYaxis()->SetTitleOffset(1.0);
	g->GetYaxis()->SetLabelSize(0.06);
	g->GetXaxis()->SetLabelSize(0.06);
	g->SetMarkerStyle(markerStyle);
	g->SetMarkerSize(1.2);
	g->SetMarkerColor(color);
	g->SetLineColor(color);
}
/*}}}*/
void DrawStatsBand(TGraphErrors* g, double xMax, int color = kGray) {/*{{{*/
	if (!g || g->GetN() == 0) return;

	// ---------------------------------------------------------
	double y_max_val = -99999999.0;
	double y_min_val = 99999999.0;
	double x_tmp, y_tmp, ey_tmp;

	for(int i=0; i<g->GetN(); ++i){
		g->GetPoint(i, x_tmp, y_tmp);
		ey_tmp = g->GetErrorY(i);

		if (y_tmp + ey_tmp > y_max_val) y_max_val = y_tmp + ey_tmp;
		if (y_tmp - ey_tmp < y_min_val) y_min_val = y_tmp - ey_tmp;
	}

	double range = y_max_val - y_min_val;
	if (range == 0) range = 1.0; 

	g->GetYaxis()->SetRangeUser(y_min_val - range * 0.2, y_max_val + range * 1.0);


	// ---------------------------------------------------------
	TF1 *fConst = new TF1("fConst", "pol0", 0, xMax);
	g->Fit(fConst, "Q N 0"); 

	double mean = fConst->GetParameter(0);
	double chi2 = fConst->GetChisquare();
	int ndf = fConst->GetNDF();
	double sigma = g->GetRMS(2);
	double cv = (mean != 0) ? (sigma / mean) * 100.0 : 0.0;

	TF1 *fLin = new TF1("fLin", "pol1", 0, xMax);
	g->Fit(fLin, "Q N 0"); 
	double slope = fLin->GetParameter(1); 

	TBox *band = new TBox(-1, mean - sigma, xMax, mean + sigma);
	band->SetFillColorAlpha(color, 0.3);
	band->SetLineWidth(0);
	band->Draw();

	TLine *l = new TLine(-1, mean, xMax, mean);
	l->SetLineColor(color + 2);
	l->SetLineStyle(7); 
	l->SetLineWidth(2);
	l->Draw();
	double padTop = gPad->GetTopMargin();
	double padRight = gPad->GetRightMargin();

	double boxWidth = 0.28;
	double boxHeight = 0.26; 

	double x2 = 1.0 - padRight - 0.02; 
	double x1 = x2 - boxWidth;
	double y2 = 1.0 - padTop - 0.03;   
	double y1 = y2 - boxHeight;

	TPaveText *pt = new TPaveText(x1, y1, x2, y2, "NDC");
	pt->SetBorderSize(3);     
	pt->SetFillColor(kWhite); 
	pt->SetFillStyle(1001);   
	pt->SetTextAlign(12);
	pt->SetTextFont(132);
	pt->SetTextSize(0.045);

	pt->AddText(Form("#mu = %.2f", mean));
	pt->AddText(Form("#sigma = %.2f", sigma));
	pt->AddText(Form("#mu / #sigma #times 100 = %.3f %%", cv));

	pt->AddText(Form("Slope = %.2e /min", slope));

	double chi2ndf = (ndf > 0) ? chi2 / ndf : 0.0;
	TText *tChi = pt->AddText(Form("#chi^{2}/ndf = %.1f", chi2ndf));

	if (ndf > 0 && chi2ndf > 3.0) tChi->SetTextColor(kRed);

	pt->Draw();

	g->Draw("P SAME");

	delete fConst;
	delete fLin;
}
/*}}}*/
// =============================================================
// MAIN FUNCTION
// =============================================================
void DataStatusMulti(int sourceIdx = 0, std::string sourceName = "") {

	// =========================================================
	std::vector<int> runList;//
	// =========================================================
	
	//runList.push_back(3953);
	for(int i = 3842; i <= 3872; i++) runList.push_back(i); // Cs137
	//runList.push_back(3923);
	
	if (runList.empty()) {
		std::cout << "[ERROR] Run List is empty!" << std::endl;
		return;
	}

	// Global Style Settings
	gStyle->SetOptStat(0);
	gStyle->SetPalette(53);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetTitleFont(22, "T");
	gStyle->SetLabelFont(132, "XYZ");

	GlobalGraphs graphs;
	double currentTrendOffset = 0.0;   
	double currentRawOffset = 0.0;    

	std::cout << "\n============================================" << std::endl;
	std::cout << " Processing " << runList.size() << " runs..." << std::endl;
	if (sourceName != "") {
		std::cout << " Selected Source: " << sourceName << std::endl;
	} else {
		std::cout << " Selected Source Index: " << sourceIdx << std::endl;
	}
	std::cout << "============================================\n" << std::endl;

	// =========================================================
	// Load Data from Multiple Runs
	// =========================================================
	for (size_t i = 0; i < runList.size(); ++i) {
		int run = runList[i];
		char run_str[100];
		sprintf(run_str, "%06d", run);
		TString fileName = Form("./SampleFiles/Results_Step2/Result_Run%s.root", run_str);

		TFile *fIn = TFile::Open(fileName);
		if (!fIn || fIn->IsZombie()) {
			std::cout << "[ERROR] Cannot open file for Run " << run << ". Skipping." << std::endl;
			continue;
		}
		std::cout << " -> Reading Run " << run
			<< " (Start Time: " << currentTrendOffset << " min)..." << std::endl;

		TTree *tSub = (TTree*)fIn->Get("T_Subrun");
		if (!tSub) {
			std::cout << "[ERROR] T_Subrun not found in Run " << run << std::endl;
			fIn->Close();
			continue;
		}

		double trendDuration = AppendTrendData(tSub, graphs, currentTrendOffset, sourceIdx, sourceName);

		tSub->ResetBranchAddresses();
		double rawDuration = AppendRawData(tSub, graphs, currentRawOffset, sourceIdx, sourceName);

		fIn->Close();

		double gapMinutes = 0.0; 

		double maxDur = std::max(trendDuration, rawDuration);

		currentTrendOffset += maxDur + gapMinutes;
		currentRawOffset   += maxDur + gapMinutes;

		if (i < runList.size() - 1) {
			// graphs.runBoundaries.push_back(currentTrendOffset - 1.0);

			double boundaryPos = currentTrendOffset - (gapMinutes / 2.0);

			if (gapMinutes == 0.0) boundaryPos -= 0.5; 

			graphs.runBoundaries.push_back(boundaryPos);
			graphs.runNumbers.push_back(runList[i + 1]);

			std::cout << "    -> Run boundary at " << boundaryPos
				<< " min (Duration: " << maxDur << " min)" << std::endl;
		}

	}

	std::cout << "\n>>> Total Duration (Axis Limit): " << currentTrendOffset << " minutes" << std::endl;
	std::cout << ">>> Drawing Combined Status Report..." << std::endl;

	double xMargin = (currentTrendOffset * 0.05) + 5.0;
	double axisMax = currentTrendOffset + xMargin;

	// =========================================================
	// PDF Output
	// =========================================================
	TString sourceLabel = (sourceName != "") ? Form("_%s", sourceName.c_str()) : Form("_Idx%d", sourceIdx);
	TString outPdf;

	if (runList.size() == 1) {
		outPdf = Form("./SampleFiles/Calibration/Status_Report_Run%06d%s.pdf", runList[0], sourceLabel.Data());
	} else {
		outPdf = Form("./SampleFiles/Calibration/Combined_Status_Runs_%06d_to_%06d%s.pdf",
				runList[0], runList.back(), sourceLabel.Data());
	}

	TCanvas *c1 = new TCanvas("c1", "Report", 1600, 2000);
	c1->Print(outPdf + "[");

	// ==================== Page 0: Global Trends ====================
	c1->Clear();
	TPad *pad0 = new TPad("p0", "Signal", 0.0, 0.33, 1.0, 0.66);
	//pad0->SetTopMargin(0.00); pad0->SetBottomMargin(0.0); 
	pad0->SetLeftMargin(0.15); pad0->SetRightMargin(0.05);
	pad0->SetGrid(); pad0->Draw(); pad0->cd();
	SetupGraphStyle(graphs.gMeanGlobal, "NPE", kRed, 20);
	graphs.gMeanGlobal->GetXaxis()->SetTitle("Data Taking Time [min]");
	graphs.gMeanGlobal->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gMeanGlobal->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gMeanGlobal, currentTrendOffset+50, kGray);

	c1->Print(outPdf);

	// ==================== Page 1: Ch0 Trends ====================
	c1->Clear();
	TPad *pad1 = new TPad("p1", "Rate", 0.0, 0.66, 1.0, 1.0);
	TPad *pad2 = new TPad("p2", "Signal", 0.0, 0.33, 1.0, 0.66);
	TPad *pad3 = new TPad("p3", "Pedestal", 0.0, 0.0, 1.0, 0.33);

	pad1->SetBottomMargin(0.00); pad1->SetTopMargin(0.15); pad1->SetLeftMargin(0.15); pad1->SetRightMargin(0.05);
	pad1->SetGrid(); pad1->Draw(); pad1->cd();
	SetupGraphStyle(graphs.gRate, "Rate [Hz]", kRed, 20);
	graphs.gRate->GetXaxis()->SetLimits(-1, currentTrendOffset+50); 
	graphs.gRate->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gRate, currentTrendOffset+50, kGray);	

	c1->cd();
	pad2->SetTopMargin(0.00); pad2->SetBottomMargin(0.0); pad2->SetLeftMargin(0.15); pad2->SetRightMargin(0.05);
	pad2->SetGrid(); pad2->Draw(); pad2->cd();
	SetupGraphStyle(graphs.gSigCh0, "NPE", kRed, 21);
	graphs.gSigCh0->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gSigCh0->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gSigCh0, currentTrendOffset+50, kGray);

	c1->cd();
	pad3->SetTopMargin(0.0); pad3->SetBottomMargin(0.20); pad3->SetLeftMargin(0.15); pad3->SetRightMargin(0.05);
	pad3->SetGrid(); pad3->Draw(); pad3->cd();
	SetupGraphStyle(graphs.gPedCh0, "Pedestal [ADC]", kRed, 22);
	graphs.gPedCh0->GetXaxis()->SetTitle("Data Taking Time [min]");
	graphs.gPedCh0->GetXaxis()->SetTitleSize(0.08);
	graphs.gPedCh0->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gPedCh0->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gPedCh0, currentTrendOffset+50, kGray);

	c1->Print(outPdf);

	// ==================== Page 2: Ch1 Trends ====================
	c1->Clear();
	TPad *pad1_2 = new TPad("p1_2", "Rate", 0.0, 0.66, 1.0, 1.0);
	TPad *pad2_2 = new TPad("p2_2", "Signal", 0.0, 0.33, 1.0, 0.66);
	TPad *pad3_2 = new TPad("p3_2", "Pedestal", 0.0, 0.0, 1.0, 0.33);

	pad1_2->SetBottomMargin(0.00); pad1_2->SetTopMargin(0.15); pad1_2->SetLeftMargin(0.15); pad1_2->SetRightMargin(0.05);
	pad1_2->SetGrid(); pad1_2->Draw(); pad1_2->cd();
	SetupGraphStyle(graphs.gRate, "Rate [Hz]", kRed, 20);
	graphs.gRate->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gRate->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gRate, currentTrendOffset+50, kGray);

	c1->cd();
	pad2_2->SetTopMargin(0.00); pad2_2->SetBottomMargin(0.00); pad2_2->SetLeftMargin(0.15); pad2_2->SetRightMargin(0.05);
	pad2_2->SetGrid(); pad2_2->Draw(); pad2_2->cd();
	SetupGraphStyle(graphs.gSigCh1, "NPE", kRed, 21);
	graphs.gSigCh1->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gSigCh1->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gSigCh1, currentTrendOffset+50, kGray);

	c1->cd();
	pad3_2->SetTopMargin(0.00); pad3_2->SetBottomMargin(0.20); pad3_2->SetLeftMargin(0.15); pad3_2->SetRightMargin(0.05);
	pad3_2->SetGrid(); pad3_2->Draw(); pad3_2->cd();
	SetupGraphStyle(graphs.gPedCh1, "Pedestal [ADC]", kRed, 22);
	graphs.gPedCh1->GetXaxis()->SetTitle("Data Taking Time [min]");
	graphs.gPedCh1->GetXaxis()->SetTitleSize(0.06);
	graphs.gPedCh1->GetXaxis()->SetLimits(-1, currentTrendOffset+50);
	graphs.gPedCh1->Draw("AP");
	DrawRunBoundaries(graphs);
	DrawStatsBand(graphs.gPedCh1, currentTrendOffset+50, kGray);

	c1->Print(outPdf);

	// ==================== Page 3: Raw Data (Mean & Sigma) ====================
	c1->Clear();
	c1->Divide(1, 3);

	auto DrawRawPad = [&](int idx, TGraphErrors* g, TString title, TString yTitle) {
		c1->cd(idx);
		gPad->SetGrid();
		gPad->SetTopMargin(0.1);
		gPad->SetBottomMargin(0.12);
		gPad->SetLeftMargin(0.15);
		gPad->SetRightMargin(0.05);

		g->SetTitle(title);
		g->GetXaxis()->SetTitle("Data Taking Time [min]");
		g->GetXaxis()->SetTitleSize(0.05);
		g->GetXaxis()->SetLabelSize(0.045);
		g->GetXaxis()->SetLimits(0, currentTrendOffset+50);
		g->GetYaxis()->SetTitle(yTitle);
		g->GetYaxis()->SetTitleSize(0.05);
		g->GetYaxis()->SetTitleOffset(1.3);
		g->GetYaxis()->SetLabelSize(0.045);

		g->SetMarkerStyle(kFullSquare);
		g->SetMarkerSize(0.7);
		g->SetMarkerColor(kRed);
		g->SetLineColor(kRed);

		g->Draw("AP");
		DrawRunBoundaries(graphs);

		// Draw Mean Line
		if (g->GetN() > 0) {
			double mean = g->GetMean(2);
			double xmin = 0;
			double xmax = currentTrendOffset;
			double sigma = g->GetRMS(2); 
			double yMin = mean - sigma;
			double yMax = mean + sigma;

			TBox *band = new TBox(0, yMin, xmax, yMax);
			band->SetFillColorAlpha(kGray, 0.3); 
			band->SetFillStyle(3001); 
			band->SetLineWidth(0);             
			band->Draw();

			TLine *l = new TLine(xmin, mean, xmax, mean);
			l->SetLineColor(kGreen + 2);
			l->SetLineStyle(1);
			l->SetLineWidth(1);
			l->Draw();
		}
	};

	DrawRawPad(1, graphs.gRawMeanGlobal, "Total", "NPE");
	//	DrawRawPad(2, graphs.gRawSigmaGlobal, "Global - Sigma (Raw)", "NPE");
	DrawRawPad(2, graphs.gRawMeanCh0, "Ch0 ", "NPE");
	//	DrawRawPad(4, graphs.gRawSigmaCh0, "Ch0 - Sigma (Raw)", "NPE");
	DrawRawPad(3, graphs.gRawMeanCh1, "Ch1 ", "NPE");
	//	DrawRawPad(6, graphs.gRawSigmaCh1, "Ch1 - Sigma (Raw)", "NPE");

	c1->Print(outPdf);
	c1->Print(outPdf + "]");

	std::cout << "\n[SUCCESS] Saved: " << outPdf << std::endl;
	std::cout << "============================================\n" << std::endl;
}

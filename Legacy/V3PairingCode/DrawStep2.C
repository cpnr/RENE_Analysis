#include "/users/cpnr/ojk/analysis/src/Format.cc" 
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
#include "TH2D.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TSystem.h"

// =============================================================
// [1] Data Structure & Result Structure
// =============================================================
static const int FADC_NCH = 2;

// [중요] AnalysisStep1과 동일한 구조체여야 함!
struct EventID {
	Int_t    _event_num;
	Int_t    _subrun_id;
	Double_t _dt_muon;
	Bool_t   _saturate;

	Double_t _pedestal;
	Double_t _ped_dev;    // [NEW] Deviation
	Double_t _ped_slope;  // [NEW] Slope
	Double_t _ped_range;  // [NEW] Range (Max-Min)

	Double_t _time;
	Double_t _qsum;
	Double_t _adc;
	Double_t _max;
};

struct FitRange {
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
	double hadcLow, hadcHigh;
	double hadcLow_ch[FADC_NCH], hadcHigh_ch[FADC_NCH];
};

struct GaussFitResult {
	double amplitude; double mean; double sigma;
	double chi2ndf; double error;
	bool success;
};

// 결과 저장을 위한 구조체 (Output Tree용)
struct FitResult {
	Int_t run_number;
	std::string source;

	// Global Channel Merged
	double mean_Qsum_global; double mean_err_Qsum_global; double sigma_Qsum_global;
	double amplitude_Qsum_global; double chi2ndf_Qsum_global;

	// Per Channel
	double mean_Qsum_ch[FADC_NCH]; double mean_err_Qsum_ch[FADC_NCH]; double sigma_Qsum_ch[FADC_NCH];
	double amplitude_Qsum_ch[FADC_NCH]; double chi2ndf_Qsum_ch[FADC_NCH];
};

// =============================================================
// [2] Helpers & Config
// =============================================================
std::map<std::string, FitRange> sourceFitRangeMap;
FitResult globalFitResult; 

std::string GetSourceFromRun(int run) {
	if (run >= 1731 && run <= 1733) return "Co60";
	if (run == 1740) return "Cf252"; 
	if (run >= 2722 && run <= 2760) return "Zn65";
	return "Unknown";
}

void loadFitRangeConfig(const char* filename) {
	std::ifstream infile(filename);
	if (!infile.is_open()) {
		std::cout << "[WARNING] Config file not found: " << filename << std::endl;
		return;
	}
	std::string line;
	while (std::getline(infile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream iss(line);
		std::string source;
		FitRange range;
		if (iss >> source
				>> range.hqLow >> range.hqHigh
				>> range.hqLow_ch[0] >> range.hqHigh_ch[0]
				>> range.hqLow_ch[1] >> range.hqHigh_ch[1]
				>> range.hadcLow >> range.hadcHigh
				>> range.hadcLow_ch[0] >> range.hadcHigh_ch[0]
				>> range.hadcLow_ch[1] >> range.hadcHigh_ch[1])
		{
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
}

void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->SetTitleFont(22, "t"); hist->SetTitleSize(0.06, "t");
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
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh, std::string srcName) {
	GaussFitResult result{0, 0, 0, 0, 0, false}; 
	if(!hist || hist->GetEntries() < 50) return result;

	int binLow = hist->FindBin(xLow);
	int binHigh = hist->FindBin(xHigh);
	double yMaxInRange = 0;

	for (int i = binLow; i <= binHigh; ++i) {
		if (hist->GetBinContent(i) > yMaxInRange) yMaxInRange = hist->GetBinContent(i);
	}

	if (yMaxInRange <= 0) return result;

	TF1* f_pre = new TF1("f_pre", "gaus", xLow, xHigh);
	f_pre->SetParameter(1, (xLow + xHigh) / 2.0); 
	hist->Fit(f_pre, "RQN"); 

	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 2.0 * sigma_pre; 
	double fitMax = mean_pre + 2.0 * sigma_pre; 
	if (fitMin < xLow) fitMin = xLow;
	if (fitMax > xHigh) fitMax = xHigh;

	TF1* f_final = new TF1("f_final", "gaus", fitMin, fitMax);
	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);

	if (srcName == "Th232") {
		f_final->SetParLimits(2, 20.0, 120.0); 
	}

	int status = hist->Fit(f_final, "RQNS+"); 

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.chi2ndf   = (f_final->GetNDF() > 0) ? f_final->GetChisquare() / f_final->GetNDF() : 0;
	result.success   = (status == 0) && (result.amplitude > 0);

	return result;
}

TPad* DrawInsetPad(TVirtualPad* mainPad, TH1* hAll) {
	mainPad->cd();
	TPad* insetPad = new TPad("insetPad", "insetPad", 0.52, 0.45, 0.93, 0.93); 
	insetPad->Draw();
	insetPad->cd();
	gPad->SetBottomMargin(0.15); gPad->SetLeftMargin(0.15);
	gPad->SetLogy(); gPad->SetTickx(); gPad->SetTicky();
	gStyle->SetOptStat(0);
	insetPad->SetFillStyle(4000); insetPad->SetFrameFillStyle(4000); insetPad->SetBorderSize(0);

	TH1* hClone = (TH1*)hAll->DrawClone("HIST");
	hClone->SetTitle(""); hClone->SetLineColor(kBlack);
	hClone->GetXaxis()->SetLabelSize(0.06); hClone->GetYaxis()->SetLabelSize(0.06);
	hClone->GetXaxis()->SetTitleSize(0.06); hClone->GetYaxis()->SetTitleSize(0.06);
	mainPad->cd();
	return insetPad;
}

void DrawFitOnPad(TH1D* h, GaussFitResult res, std::string srcName, Color_t color, int fitIndex = 0, bool isInset = false, bool printRes = false) {
	if(!res.success) return;

	TF1* f = new TF1(Form("fit_%s_%s_%d", h->GetName(), srcName.c_str(), fitIndex), "gaus", res.mean - 5*res.sigma, res.mean + 5*res.sigma);
	f->SetParameters(res.amplitude, res.mean, res.sigma);
	f->SetLineColor(color);
	f->SetLineWidth(isInset ? 2 : 3);
	f->Draw("SAME");

	TLine *line = new TLine(res.mean, 0, res.mean, res.amplitude);
	line->SetLineStyle(2); 
	line->SetLineColor(color);
	line->SetLineWidth(1); 
	line->Draw();

	if(printRes) {
		std::cout << " [FIT RESULT] " << srcName << " on " << h->GetName() 
			<< " | Mean: " << res.mean << " +/- " << res.error 
			<< " | Sigma: " << res.sigma 
			<< " | Chi2/ndf: " << res.chi2ndf << std::endl;
	}

	if (!isInset) {
		double yStart = 0.55 - (fitIndex * 0.15); 
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132); 
		lat.SetTextSize(0.045); lat.SetTextColor(color); lat.SetTextAlign(33); 
		lat.DrawLatex(0.88, yStart, Form("%s: #mu=%.1f#pm%.1f", srcName.c_str(), res.mean, res.error));
		lat.DrawLatex(0.88, yStart - 0.06, Form("#chi^{2}/ndf = %.1f", res.chi2ndf));
	}
}

// =============================================================
// [4] Main Driver Function
// =============================================================
void DrawStep2(int run, double veto_cut_us = 150.0, bool drawRaw = true) {

	bool useK40 = false; bool useTh232 = true; bool usenH = false;

	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.03);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.07, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gErrorIgnoreLevel = kError; gStyle->SetOptStat(0); gStyle->SetFrameLineWidth(2);

	char run_str[100]; sprintf(run_str, "%06d", run);
	std::string mainSrc = GetSourceFromRun(run); 

	// 경로 설정
	TString outputDir = "./SampleFiles/Results_Step2/";
	gSystem->mkdir(outputDir, kTRUE); 

	loadFitRangeConfig("../SourceFitRange.dat"); 
	std::cout << "========== Drawing Step 2 : Run " << run << " (" << mainSrc << ") ==========\n";
	std::cout << "[INFO] Output Directory: " << outputDir << std::endl;

	TString fileRawName = Form("./SampleFiles/Step1/step1_Run%s.root", run_str);
	TString fileCleanName = Form("./SampleFiles/Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);

	TFile *fRaw = TFile::Open(fileRawName);
	TFile *fClean = TFile::Open(fileCleanName);
	if (!fRaw || !fClean) { std::cerr << "[ERROR] Missing files." << std::endl; return; }

	TTree *tRaw = (TTree*)fRaw->Get("T_Event");
	TTree *tClean = (TTree*)fClean->Get("Clean Event Data (Veto & Saturation Applied)");
	if(!tClean) tClean = (TTree*)fClean->Get("T_Event");

	Long64_t nRaw = (tRaw) ? tRaw->GetEntries() : 0;
	Long64_t nClean = (tClean) ? tClean->GetEntries() : 0;
	double efficiency = (nRaw > 0) ? (double)nClean / nRaw * 100.0 : 0.0;

	EventID r0, r1; 
	EventID c0, c1;

	// [중요] 구조체 변수가 추가되었으므로 Branch도 잘 연결되는지 확인
	if(tRaw) {
		tRaw->SetBranchAddress("ch0", &r0);
		tRaw->SetBranchAddress("ch1", &r1);
	}
	if(tClean) {
		tClean->SetBranchAddress("ch0", &c0);
		tClean->SetBranchAddress("ch1", &c1);
	}

	// Histograms
	TH1D *hPed_raw[2], *hPedDev_raw[2], *hPedSlope_raw[2], *hPedRange_raw[2], *hTime_raw[2], *hQ_raw[2];
	TH1D *hPed[2], *hPedDev[2], *hPedSlope[2], *hPedRange[2], *hTime[2], *hQ[2];
	TH2D *hPed_vs_Dev[2];

	TH1D *hTotQ = new TH1D("hTotQ", "Total Qsum (Cut);Charge [NPE];Entries", 200, 0, 4000);
	TH1D *hTotQ_raw = new TH1D("hTotQ_raw", "Total Qsum (Raw);Charge [NPE];Entries", 200, 0, 4000);

	for(int i=0; i<2; ++i) {
		hPed_raw[i]       = new TH1D(Form("Raw_Ped_ch%d", i),  Form("Pedestal Ch%d;ADC;Entries", i), 200, 100, 500);
		hPedDev_raw[i]    = new TH1D(Form("Raw_PedDev_ch%d", i), Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 100, 0, 10);
		hPedSlope_raw[i]  = new TH1D(Form("Raw_PedSlope_ch%d", i), Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 100, -2, 2);
		hPedRange_raw[i]  = new TH1D(Form("Raw_PedRange_ch%d", i), Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 100, 0, 50);
		hTime_raw[i]      = new TH1D(Form("Raw_Time_ch%d", i), Form("Time Ch%d;Time (2ns);Entries", i), 240, 0, 240);
		hQ_raw[i]         = new TH1D(Form("Raw_Q_ch%d", i),    Form("Qsum Ch%d;NPE;Entries", i), 600, 0, 3000);

		hPed_raw[i]->SetLineColor(kGray+1); hPedDev_raw[i]->SetLineColor(kGray+1); 
		hPedSlope_raw[i]->SetLineColor(kGray+1); hPedRange_raw[i]->SetLineColor(kGray+1);
		hTime_raw[i]->SetLineColor(kGray+1); hQ_raw[i]->SetLineColor(kGray+1);

		hPed[i]       = new TH1D(Form("Main_Ped_ch%d", i),  Form("Pedestal Ch%d;ADC;Entries", i), 200, 100, 500);
		hPedDev[i]    = new TH1D(Form("Main_PedDev_ch%d", i), Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 100, 0, 10);
		hPedSlope[i]  = new TH1D(Form("Main_PedSlope_ch%d", i), Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 100, -2, 2);
		hPedRange[i]  = new TH1D(Form("Main_PedRange_ch%d", i), Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 100, 0, 50);
		hTime[i]      = new TH1D(Form("Main_Time_ch%d", i), Form("Time Ch%d;Time (2ns);Entries", i), 240, 0, 240);
		hQ[i]         = new TH1D(Form("Main_Q_ch%d", i),    Form("Qsum Ch%d;NPE;Entries", i), 600, 0, 3000);

		hPed_vs_Dev[i] = new TH2D(Form("Ped_vs_Dev_ch%d", i), "Pedestal vs Deviation;Pedestal [ADC];Deviation [ADC]", 100, 100, 500, 50, 0, 10);

		simplestyle(hPed[i]); simplestyle(hPedDev[i]); simplestyle(hPedSlope[i]); simplestyle(hPedRange[i]); 
		simplestyle(hTime[i]); simplestyle(hQ[i]);
	}
	simplestyle(hTotQ); hTotQ_raw->SetLineColor(kGray+1);

	std::map<int, TH1D*> sub_Q0, sub_Q1, sub_TotQ;
	std::map<int, TH1D*> sub_Q0_raw, sub_Q1_raw, sub_TotQ_raw;

	// --- Fill Raw Data ---
	if (drawRaw && tRaw) {
		for(Long64_t i=0; i<nRaw; ++i) {
			tRaw->GetEntry(i);
			hPed_raw[0]->Fill(r0._pedestal); hPed_raw[1]->Fill(r1._pedestal);
			hPedDev_raw[0]->Fill(r0._ped_dev); hPedDev_raw[1]->Fill(r1._ped_dev); 
			hPedSlope_raw[0]->Fill(r0._ped_slope); hPedSlope_raw[1]->Fill(r1._ped_slope); 
			hPedRange_raw[0]->Fill(r0._ped_range); hPedRange_raw[1]->Fill(r1._ped_range); 

			hTime_raw[0]->Fill(r0._time);    hTime_raw[1]->Fill(r1._time);
			hQ_raw[0]->Fill(r0._qsum);       hQ_raw[1]->Fill(r1._qsum);

			double tot = (r0._qsum > 0 ? r0._qsum : 0) + (r1._qsum > 0 ? r1._qsum : 0);
			if(tot > 0) hTotQ_raw->Fill(tot);

			int subID = r0._subrun_id;
			if(sub_Q0_raw.find(subID) == sub_Q0_raw.end()) {
				sub_Q0_raw[subID] = new TH1D(Form("r_s%d_Q0", subID), "", 600, 0, 3000);
				sub_Q1_raw[subID] = new TH1D(Form("r_s%d_Q1", subID), "", 600, 0, 3000);
				sub_TotQ_raw[subID] = new TH1D(Form("r_s%d_Tot", subID), "", 1000, 0, 5000);
				sub_Q0_raw[subID]->SetLineColor(kGray+1); sub_Q1_raw[subID]->SetLineColor(kGray+1); sub_TotQ_raw[subID]->SetLineColor(kGray+1);
			}
			sub_Q0_raw[subID]->Fill(r0._qsum); sub_Q1_raw[subID]->Fill(r1._qsum);
			if(tot > 0) sub_TotQ_raw[subID]->Fill(tot);
		}
	}

	// --- Fill Clean Data ---
	for(Long64_t i=0; i<nClean; ++i) {
		tClean->GetEntry(i);
		hPed[0]->Fill(c0._pedestal); hPed[1]->Fill(c1._pedestal);
		hPedDev[0]->Fill(c0._ped_dev); hPedDev[1]->Fill(c1._ped_dev); 
		hPedSlope[0]->Fill(c0._ped_slope); hPedSlope[1]->Fill(c1._ped_slope); 
		hPedRange[0]->Fill(c0._ped_range); hPedRange[1]->Fill(c1._ped_range); 

		hPed_vs_Dev[0]->Fill(c0._pedestal, c0._ped_dev);
		hPed_vs_Dev[1]->Fill(c1._pedestal, c1._ped_dev);

		hTime[0]->Fill(c0._time);    hTime[1]->Fill(c1._time);
		hQ[0]->Fill(c0._qsum);       hQ[1]->Fill(c1._qsum);
		double tot = (c0._qsum > 0 ? c0._qsum : 0) + (c1._qsum > 0 ? c1._qsum : 0);
		if(tot > 0) hTotQ->Fill(tot);

		int subID = c0._subrun_id;
		if(sub_Q0.find(subID) == sub_Q0.end()) {
			sub_Q0[subID]   = new TH1D(Form("s%d_Q0", subID), "", 600, 0, 3000);
			sub_Q1[subID]   = new TH1D(Form("s%d_Q1", subID), "", 600, 0, 3000);
			sub_TotQ[subID] = new TH1D(Form("s%d_Tot", subID), "", 1000, 0, 5000);
			simplestyle(sub_Q0[subID]); simplestyle(sub_Q1[subID]); simplestyle(sub_TotQ[subID]);
		}
		sub_Q0[subID]->Fill(c0._qsum); sub_Q1[subID]->Fill(c1._qsum);
		if(tot > 0) sub_TotQ[subID]->Fill(tot);
	}

	// --- Fitting & Saving Helper ---
	auto PerformAndDrawFits = [&](TH1D* hist, int channel /*-1 for total*/, bool isInset, bool doPrint) {
		int fitIdx = 0;
		// Main Source Fit
		if(sourceFitRangeMap.count(mainSrc)) {
			FitRange r = sourceFitRangeMap[mainSrc];
			double low = (channel == -1) ? r.hqLow : r.hqLow_ch[channel];
			double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];

			GaussFitResult res = FinalFit(hist, low, high, mainSrc);
			DrawFitOnPad(hist, res, mainSrc, kRed, fitIdx++, isInset, doPrint);

			if(!isInset && doPrint) { 
				if (channel == -1) { 
					globalFitResult.mean_Qsum_global = res.mean;
					globalFitResult.mean_err_Qsum_global = res.error;
					globalFitResult.sigma_Qsum_global = res.sigma;
					globalFitResult.amplitude_Qsum_global = res.amplitude;
					globalFitResult.chi2ndf_Qsum_global = res.chi2ndf;
				} else if (channel >= 0 && channel < FADC_NCH) { 
					globalFitResult.mean_Qsum_ch[channel] = res.mean;
					globalFitResult.mean_err_Qsum_ch[channel] = res.error;
					globalFitResult.sigma_Qsum_ch[channel] = res.sigma;
					globalFitResult.amplitude_Qsum_ch[channel] = res.amplitude;
					globalFitResult.chi2ndf_Qsum_ch[channel] = res.chi2ndf;
				}
			}
		}
		// Extra Sources (K40, Th232, etc)
		if(useK40 && sourceFitRangeMap.count("K40")) {
			FitRange r = sourceFitRangeMap["K40"];
			double low = (channel == -1) ? r.hqLow : r.hqLow_ch[channel];
			double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];
			DrawFitOnPad(hist, FinalFit(hist, low, high, "K40"), "K40", kMagenta, fitIdx++, isInset, doPrint);
		}
		if(useTh232 && sourceFitRangeMap.count("Th232")) {
			FitRange r = sourceFitRangeMap["Th232"];
			double low = (channel == -1) ? r.hqLow : r.hqLow_ch[channel];
			double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];
			DrawFitOnPad(hist, FinalFit(hist, low, high, "Th232"), "Th232", kGreen+2, fitIdx++, isInset, doPrint);
		}
		if(usenH && sourceFitRangeMap.count("nH")) {
			FitRange r = sourceFitRangeMap["nH"];
			double low = (channel == -1) ? r.hqLow : r.hqLow_ch[channel];
			double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];
			DrawFitOnPad(hist, FinalFit(hist, low, high, "nH"), "nH", kCyan+1, fitIdx++, isInset, doPrint);
		}
	};

	// ================== Drawing Canvas ==================
	TString summaryPdfName = outputDir + Form("Step2_Summary_Run%s.pdf", run_str);

	// 1. Channel Summary (Pedestal, PedVsDev, Time)
	TCanvas *cChan = new TCanvas("cChan", "Channel Summary", 1800, 1200);
	cChan->Divide(3, 2); 
	cChan->Print(summaryPdfName + "["); 

	for(int i=0; i<2; ++i) { 
		int rowOffset = i * 3;
		// Pedestal (ADC)
		cChan->cd(rowOffset + 1); gPad->SetLogy();
		if(drawRaw) hPed_raw[i]->Draw("HIST");
		hPed[i]->SetLineColor(i==0 ? kBlue : kRed); hPed[i]->Draw(drawRaw ? "SAME HIST" : "HIST");

		// 2D Plot: Pedestal vs Deviation
		cChan->cd(rowOffset + 2); 
		hPed_vs_Dev[i]->Draw("COLZ");

		// Time
		cChan->cd(rowOffset + 3);
		if(drawRaw) hTime_raw[i]->Draw("HIST");
		hTime[i]->SetLineColor(i==0 ? kBlue : kRed); hTime[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
	}
	cChan->Print(summaryPdfName); 

	// [NEW] 1-2. Pedestal Diagnostics (Deviation, Slope, Range)
	TCanvas *cPedDiag = new TCanvas("cPedDiag", "Pedestal Diagnostics", 1800, 1200);
	cPedDiag->Divide(3, 2);
	for(int i=0; i<2; ++i) {
		int rowOffset = i * 3;
		// Deviation
		cPedDiag->cd(rowOffset + 1); gPad->SetLogy();
		if(drawRaw) hPedDev_raw[i]->Draw("HIST");
		hPedDev[i]->SetLineColor(i==0 ? kBlue : kRed); hPedDev[i]->Draw(drawRaw ? "SAME HIST" : "HIST");

		// Slope
		cPedDiag->cd(rowOffset + 2); gPad->SetLogy();
		if(drawRaw) hPedSlope_raw[i]->Draw("HIST");
		hPedSlope[i]->SetLineColor(i==0 ? kBlue : kRed); hPedSlope[i]->Draw(drawRaw ? "SAME HIST" : "HIST");

		// Range
		cPedDiag->cd(rowOffset + 3); gPad->SetLogy();
		if(drawRaw) hPedRange_raw[i]->Draw("HIST");
		hPedRange[i]->SetLineColor(i==0 ? kBlue : kRed); hPedRange[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
	}
	cPedDiag->Print(summaryPdfName);

	// 2. Qsum Summary (Fits included)
	TCanvas *cQsum = new TCanvas("cQsum", "Qsum Summary", 1800, 800);
	cQsum->Divide(3, 1);
	// Ch0
	TVirtualPad* pQ0 = cQsum->cd(1);
	if(drawRaw) hQ_raw[0]->Draw("HIST");
	hQ[0]->SetLineColor(kBlue); hQ[0]->Draw(drawRaw ? "SAME HIST" : "HIST");
	DrawInsetPad(pQ0, hQ[0]); PerformAndDrawFits(hQ[0], 0, false, true);
	// Ch1
	TVirtualPad* pQ1 = cQsum->cd(2);
	if(drawRaw) hQ_raw[1]->Draw("HIST");
	hQ[1]->SetLineColor(kRed); hQ[1]->Draw(drawRaw ? "SAME HIST" : "HIST");
	DrawInsetPad(pQ1, hQ[1]); PerformAndDrawFits(hQ[1], 1, false, true);
	// Total
	TVirtualPad* pTot = cQsum->cd(3);
	if(drawRaw) hTotQ_raw->Draw("HIST");
	hTotQ->Draw(drawRaw ? "SAME HIST" : "HIST");

	std::cout << "\n--- Fitting Total Q (Full Run) ---" << std::endl;
	PerformAndDrawFits(hTotQ, -1, false, true); // This saves result to struct
	TPad* inset = DrawInsetPad(pTot, hTotQ); inset->cd(); PerformAndDrawFits(hTotQ, -1, true, false); 
	cQsum->Print(summaryPdfName);
	cQsum->Print(summaryPdfName + "]"); 
	std::cout << "[OUTPUT] Saved Summary PDF: " << summaryPdfName << std::endl;

	// 3. Subrun Check
	TString outSubPdf = outputDir + Form("Step2_SubrunCheck_Run%s.pdf", run_str);
	TCanvas *cSub = new TCanvas("cSub", "Subrun", 1400, 1200);
	cSub->Divide(2, 2);
	cSub->Print(outSubPdf + "["); 

	for(auto const& [subID, hQ0] : sub_Q0) {
		TH1D* hQ1 = sub_Q1[subID];
		TH1D* hTot = sub_TotQ[subID];
		TH1D* rTot = (drawRaw && sub_TotQ_raw.count(subID)) ? sub_TotQ_raw[subID] : nullptr;

		cSub->cd(1); hQ0->SetTitle(Form("Subrun %d - Ch0", subID)); hQ0->Draw("HIST");
		cSub->cd(2); hQ1->SetTitle(Form("Subrun %d - Ch1", subID)); hQ1->Draw("HIST");
		TVirtualPad* s3 = cSub->cd(3);
		if (rTot) { rTot->SetTitle(Form("Subrun %d - Total", subID)); rTot->Draw("HIST"); }
		hTot->Draw(rTot ? "SAME HIST" : "HIST");
		PerformAndDrawFits(hTot, -1, false, false); 

		cSub->cd(4); gPad->Clear();
		TLatex lat; lat.SetNDC(); lat.SetTextFont(22); lat.DrawLatex(0.1, 0.8, Form("Subrun: %d", subID));
		cSub->Update(); cSub->Print(outSubPdf); 
	}
	cSub->Print(outSubPdf + "]"); 

	// ================== Save Results to ROOT File ==================
	TString resultFileName = outputDir + Form("Result_Run%s.root", run_str);
	TFile* resFile = new TFile(resultFileName, "RECREATE");
	TTree* resTree = new TTree("T_FitResult", "Fitting Results");

	globalFitResult.run_number = run;
	globalFitResult.source = mainSrc;

	resTree->Branch("run_number", &globalFitResult.run_number);
	resTree->Branch("source", &globalFitResult.source);
	resTree->Branch("mean_Qsum_global", &globalFitResult.mean_Qsum_global);
	resTree->Branch("sigma_Qsum_global", &globalFitResult.sigma_Qsum_global);
	resTree->Branch("chi2ndf_Qsum_global", &globalFitResult.chi2ndf_Qsum_global);
	for(int i=0; i<FADC_NCH; ++i) {
		resTree->Branch(Form("mean_Qsum_ch%d", i), &globalFitResult.mean_Qsum_ch[i]);
		resTree->Branch(Form("sigma_Qsum_ch%d", i), &globalFitResult.sigma_Qsum_ch[i]);
		resTree->Branch(Form("chi2ndf_Qsum_ch%d", i), &globalFitResult.chi2ndf_Qsum_ch[i]);
	}
	resTree->Fill();
	resTree->Write();
	resFile->Close();
	std::cout << "[OUTPUT] Saved Result ROOT: " << resultFileName << std::endl;
	fRaw->Close(); fClean->Close();
}

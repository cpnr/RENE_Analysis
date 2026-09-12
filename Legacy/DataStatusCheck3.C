#include <iostream>
#include <vector>
#include <numeric>
#include <cmath>
#include <algorithm>
#include <string>
#include <fstream> 

#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLegendEntry.h"
#include "TLine.h"
#include "TRandom3.h"
#include "TF1.h"
#include "TPad.h"
#include "TAxis.h"
#include "../analysis/src/Format.cc"

const double SUBRUN_TIME_MIN = 1.0; 
const int N_TRIALS = 100000;

struct AnalysisResult {
	TGraph* gRaw;       
	TGraph* gBias;      
	TGraph* gRMS;       
	TH2D* hDist;
	double  globalVal;  
	double  rms1min, rms5min, rms10min, rms20min, rms30min, rms60min;   
	double fitA, fitB;
};

AnalysisResult ProcessData(TTree* tree, TString branchName, bool isMean) {
	tree->ResetBranchAddresses();

	AnalysisResult res;
	res.gRMS = new TGraph();
	res.gRaw = new TGraphErrors();
	res.gBias = new TGraph(); 
	res.globalVal = 0;
	res.rms1min = 0; res.rms5min = 0; res.rms10min = 0;
	res.rms20min = 0; res.rms30min = 0; res.rms60min = 0;
	res.fitA = 0; res.fitB = 0;

	std::vector<double> *vec_data = nullptr;
	if(!tree->GetBranch(branchName)) return res;
	tree->SetBranchAddress(branchName, &vec_data);
	tree->GetEntry(0);

	if (!vec_data || vec_data->empty()) return res;

	std::vector<double> valid_data;

	for(size_t i=0; i<vec_data->size(); ++i) {
		double val = vec_data->at(i);
		if (val <= 0.0001 || val < -100) continue; 

		valid_data.push_back(val);
		res.gRaw->SetPoint(res.gRaw->GetN(), (i + 1) * SUBRUN_TIME_MIN, val);
	}

	if (valid_data.empty()) {
		res.hDist = new TH2D(); 
		return res;
	}

	double sum = std::accumulate(valid_data.begin(), valid_data.end(), 0.0);
	res.globalVal = sum / valid_data.size();

	double yRange = isMean ? 1.0 : 5.0; 
	res.hDist = new TH2D(Form("hDist_%s", branchName.Data()), "", 125, 0, 125, 200, -yRange, yRange);

	TRandom3 randGen(0);
	std::vector<int> time_steps;
	for(int i = 1; i <= 120; i++) time_steps.push_back(i);

	int pointIdx = 0;
	int nValid = valid_data.size();

	for (int k : time_steps) {
		if (k > nValid - 1) break; 

		std::vector<double> diff_vec;
		double sum_rel_error = 0; 

		for (int i = 0; i < N_TRIALS; ++i) {
			int max_start_index = (nValid - 1) - k;
			if (max_start_index < 0) max_start_index = 0;
			int start_idx = randGen.Integer(max_start_index + 1); 

			double local_sum = 0;
			for (int j = 0; j < k; ++j) {
				local_sum += valid_data.at(start_idx + j);
			}
			double local_val = local_sum / k;
			double rel_error = (local_val - res.globalVal) / res.globalVal * 100.0;

			res.hDist->Fill(k, rel_error);
			diff_vec.push_back(rel_error);
			sum_rel_error += rel_error;
		}

		double sq_sum = 0;
		for(double v : diff_vec) sq_sum += v*v;
		double rms = std::sqrt(sq_sum / diff_vec.size());
		double mean_bias = sum_rel_error / diff_vec.size();

		res.gRMS->SetPoint(pointIdx, (double)k, rms);
		res.gBias->SetPoint(pointIdx, (double)k, mean_bias); 
		pointIdx++;

		if (k == 1)  res.rms1min = rms;
		if (k == 5)  res.rms5min = rms;
		if (k == 10) res.rms10min = rms; 
		if (k == 20) res.rms20min = rms;
		if (k == 30) res.rms30min = rms; 
		if (k == 60) res.rms60min = rms;
	}
	return res;
}

void DrawTrendPlots(TTree* tree, int chIdx, TString title) {
	tree->ResetBranchAddresses();

	std::vector<double> *v_ts = nullptr;
	std::vector<double> *v_rate = nullptr;
	std::vector<double> *v_sig_mean = nullptr;
	std::vector<double> *v_sig_err  = nullptr;
	std::vector<double> *v_ped_mean = nullptr;
	std::vector<double> *v_ped_err  = nullptr;

	if (!tree->GetBranch("subrun_rate")) {
		std::cerr << "[Warning] 'subrun_rate' branch not found." << std::endl;
		return; 
	}

	tree->SetBranchAddress("subrun_ts", &v_ts);
	tree->SetBranchAddress("subrun_rate", &v_rate);

	std::string s_sig_m = (chIdx == 0) ? "mean_ch0" : "mean_ch1";
	std::string s_sig_e = (chIdx == 0) ? "mean_error_ch0" : "mean_error_ch1";
	std::string s_ped_m = (chIdx == 0) ? "ped_mean_ch0" : "ped_mean_ch1";
	std::string s_ped_e = (chIdx == 0) ? "ped_mean_error_ch0" : "ped_mean_error_ch1";

	if(!tree->GetBranch(s_sig_m.c_str())) return;

	tree->SetBranchAddress(s_sig_m.c_str(), &v_sig_mean);
	tree->SetBranchAddress(s_sig_e.c_str(), &v_sig_err);
	tree->SetBranchAddress(s_ped_m.c_str(), &v_ped_mean);
	tree->SetBranchAddress(s_ped_e.c_str(), &v_ped_err);

	tree->GetEntry(0); 

	if (!v_ts || v_ts->empty()) return;

	TGraph *gRate = new TGraph();
	TGraphErrors *gSig = new TGraphErrors();
	TGraphErrors *gPed = new TGraphErrors();

	double startT = v_ts->at(0);
	size_t nLimit = v_ts->size();
	if(v_rate && v_rate->size() < nLimit) nLimit = v_rate->size();
	if(v_sig_mean && v_sig_mean->size() < nLimit) nLimit = v_sig_mean->size();
	if(v_ped_mean && v_ped_mean->size() < nLimit) nLimit = v_ped_mean->size();

	for(size_t i=0; i<nLimit; ++i) {
		double t_min = (v_ts->at(i) - startT) / 60.0;
		if(v_rate) gRate->SetPoint(i, t_min, v_rate->at(i));

		if (v_sig_mean && v_sig_mean->at(i) > 0) {
			double err = v_sig_err ? v_sig_err->at(i) : 0;
			gSig->SetPoint(gSig->GetN(), t_min, v_sig_mean->at(i));
			gSig->SetPointError(gSig->GetN()-1, 0, err);
		}
		if (v_ped_mean && v_ped_mean->at(i) > 0) {
			double err = v_ped_err ? v_ped_err->at(i) : 0;
			gPed->SetPoint(gPed->GetN(), t_min, v_ped_mean->at(i));
			gPed->SetPointError(gPed->GetN()-1, 0, err);
		}
	}

	TPad *pad1 = new TPad("p1", "Rate", 0.0, 0.66, 1.0, 1.0);
	TPad *pad2 = new TPad("p2", "Signal", 0.0, 0.33, 1.0, 0.66);
	TPad *pad3 = new TPad("p3", "Pedestal", 0.0, 0.0, 1.0, 0.33);

	double mL = 0.15, mR = 0.12, txtSz = 0.08;

	pad1->SetBottomMargin(0); pad1->SetTopMargin(0.15);
	pad1->SetLeftMargin(mL); pad1->SetRightMargin(mR);
	pad1->SetGrid(); pad1->Draw(); pad1->cd();
	gRate->SetTitle(title);
	gRate->GetYaxis()->SetTitle("Rate [Hz]");
	gRate->GetYaxis()->SetTitleSize(txtSz); gRate->GetYaxis()->SetTitleOffset(0.8);
	gRate->GetYaxis()->SetLabelSize(txtSz); gRate->GetXaxis()->SetLabelSize(0);
	gRate->SetMarkerStyle(20); gRate->SetMarkerSize(1.2); gRate->SetLineColor(kBlack);
	gRate->Draw("APL");

	((TCanvas*)gPad->GetCanvas())->cd();
	pad2->SetTopMargin(0); pad2->SetBottomMargin(0);
	pad2->SetLeftMargin(mL); pad2->SetRightMargin(mR);
	pad2->SetGrid(); pad2->Draw(); pad2->cd();
	gSig->SetTitle("");
	gSig->GetYaxis()->SetTitle("NPE");
	gSig->GetYaxis()->SetTitleSize(txtSz); gSig->GetYaxis()->SetTitleOffset(0.8);
	gSig->GetYaxis()->SetLabelSize(txtSz); gSig->GetXaxis()->SetLabelSize(0);
	gSig->SetMarkerStyle(21); gSig->SetMarkerSize(1.2); gSig->SetMarkerColor(kRed); gSig->SetLineColor(kRed);
	gSig->Draw("AP");

	((TCanvas*)gPad->GetCanvas())->cd();
	pad3->SetTopMargin(0); pad3->SetBottomMargin(0.20);
	pad3->SetLeftMargin(mL); pad3->SetRightMargin(mR);
	pad3->SetGrid(); pad3->Draw(); pad3->cd();
	gPed->SetTitle("");
	gPed->GetYaxis()->SetTitle("Pedestal [ADC]");
	gPed->GetXaxis()->SetTitle("Time [min]");
	gPed->GetYaxis()->SetTitleSize(txtSz); gPed->GetYaxis()->SetTitleOffset(0.8);
	gPed->GetYaxis()->SetLabelSize(txtSz);
	gPed->GetXaxis()->SetTitleSize(txtSz); gPed->GetXaxis()->SetLabelSize(txtSz);
	gPed->SetMarkerStyle(22); gPed->SetMarkerSize(1.2); gPed->SetMarkerColor(kBlue); gPed->SetLineColor(kBlue);
	gPed->SetFillColor(kBlue-10); gPed->SetFillStyle(3001);
	gPed->Draw("AP");
}

void DrawRaw(TVirtualPad* pad, TGraph* g, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid(); 
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.02);
	g->SetTitle(title);
	g->GetXaxis()->SetTitle("Data taking Time [min]");
	g->GetYaxis()->SetTitle(isMean ? "NPE (Raw)" : "Sigma (Raw) ");
	g->SetLineColor(kBlack); g->SetLineWidth(1);
	g->SetMarkerStyle(kFullSquare); g->SetMarkerSize(0.8); g->SetMarkerColor(kBlue);
	g->GetXaxis()->SetTitleSize(0.05); g->GetXaxis()->SetLabelSize(0.045);
	g->GetYaxis()->SetTitleSize(0.05); g->GetYaxis()->SetLabelSize(0.045);
	g->Draw("ALP");
	if(g->GetN() > 0) {
		double meanVal = g->GetMean(2); 
		TLine *l = new TLine(g->GetXaxis()->GetXmin(), meanVal, g->GetXaxis()->GetXmax(), meanVal);
		l->SetLineColor(kRed); l->SetLineStyle(1); l->SetLineWidth(1); l->Draw();
	}
}

void DrawBias(TVirtualPad* pad, TGraph* g, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid();
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.25); gPad->SetRightMargin(0.02);
	g->SetTitle(title);
	g->GetYaxis()->SetTitle(isMean ? "Bias of NPE [%]" : "Bias of Sigma [%]");
	g->GetXaxis()->SetTitle("Sampling duration [min]");
	g->SetLineColor(kGreen+2); g->SetLineWidth(2);
	g->SetMarkerStyle(20); g->SetMarkerSize(0.7); g->SetMarkerColor(kGreen+2);
	g->GetXaxis()->SetTitleSize(0.05); g->GetXaxis()->SetLabelSize(0.045);
	g->GetYaxis()->SetTitleSize(0.05); g->GetYaxis()->SetLabelSize(0.045);
	g->Draw("ALP");
	TLine *l = new TLine(g->GetXaxis()->GetXmin(), 0, g->GetXaxis()->GetXmax(), 0);
	l->SetLineColor(kRed); l->SetLineStyle(1); l->Draw();
}

void DrawRMS(TVirtualPad* pad, AnalysisResult &res, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid(); 
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.02);
	if(res.gRMS->GetN() == 0) return;

	TString yTitle = isMean ? "Mean Uncertainty [%]" : "Sigma Uncertainty [%]";
	res.gRMS->SetTitle(title);
	res.gRMS->GetXaxis()->SetTitle("Sampling duration [min]");
	res.gRMS->GetYaxis()->SetTitle(yTitle);
	Color_t color = isMean ? kBlue+1 : kRed+1;
	res.gRMS->SetMarkerStyle(kOpenCircle); res.gRMS->SetMarkerSize(0.9); 
	res.gRMS->SetLineColor(color); res.gRMS->SetMarkerColor(kBlue); res.gRMS->SetLineWidth(2);
	res.gRMS->GetXaxis()->SetTitleSize(0.05); res.gRMS->GetXaxis()->SetLabelSize(0.045);
	res.gRMS->GetYaxis()->SetTitleSize(0.05); res.gRMS->GetYaxis()->SetLabelSize(0.045);
	res.gRMS->Draw("AP");

	TF1 *fPower = new TF1(Form("fPow_%s", title.Data()), "[0]*x^[1]", 1.0, 120.0);
	fPower->SetParameter(0, res.gRMS->GetY()[0]);
	fPower->SetLineColor(kRed); fPower->SetLineWidth(1);
	if(res.gRMS->GetN() > 2) {
		res.gRMS->Fit(fPower, "RQ"); 
		fPower->Draw("SAME");
		res.fitA = fPower->GetParameter(0);
		res.fitB = fPower->GetParameter(1);
	}

	TLegend *leg = new TLegend(0.48, 0.55, 0.93, 0.86); 
	leg->SetBorderSize(1); leg->SetFillColor(kWhite); leg->SetTextFont(132); leg->SetTextSize(0.040);   
	TString symbol = isMean ? "#mu" : "#sigma";
	leg->AddEntry((TObject*)0, Form("Full ref. %s = %.1f", symbol.Data(), res.globalVal), "");
	TString hex = "#003399";
	TLegendEntry* entry;
	entry = leg->AddEntry((TObject*)0, Form("Err @ 1min = %.3f %%", res.rms1min), ""); entry->SetTextColor(TColor::GetColor(hex));
	entry = leg->AddEntry((TObject*)0, Form("Err @ 5min = %.3f %%", res.rms5min), ""); entry->SetTextColor(TColor::GetColor(hex));
	entry = leg->AddEntry((TObject*)0, Form("Err @ 20min = %.3f %%", res.rms20min), ""); entry->SetTextColor(TColor::GetColor(hex));
	leg->Draw();
}

void DrawDist(TVirtualPad* pad, AnalysisResult res, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid(); 
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.12);
	TString yTitle = isMean ? "Mean Relative Error [%]" : "Sigma Relative Error [%]";
	res.hDist->SetTitle(title);
	res.hDist->GetXaxis()->SetTitle("Sampling duration [min]");
	res.hDist->GetYaxis()->SetTitle(yTitle);
	res.hDist->GetXaxis()->SetTitleSize(0.05); res.hDist->GetXaxis()->SetLabelSize(0.045);
	res.hDist->GetYaxis()->SetTitleSize(0.05); res.hDist->GetYaxis()->SetLabelSize(0.045);
	res.hDist->GetZaxis()->SetTitleSize(0.05); res.hDist->GetZaxis()->SetLabelSize(0.045);
	gPad->SetLogz();
	res.hDist->Draw("COLZ");
}

void DrawCombined(TVirtualPad* pad, AnalysisResult res, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid();
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.12); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.02);
	if(res.gBias->GetN() == 0) return;

	TGraphErrors* gComb = new TGraphErrors();
	int nPoints = res.gBias->GetN();
	for(int i=0; i<nPoints; i++) {
		double t, bias, rms;
		res.gBias->GetPoint(i, t, bias);
		res.gRMS->GetPoint(i, t, rms);
		gComb->SetPoint(i, t, bias);       
		gComb->SetPointError(i, 0, rms);   
	}

	gComb->SetTitle(title);
	gComb->GetXaxis()->SetTitle("Sampling duration [min]");
	gComb->GetYaxis()->SetTitle(isMean ? "Bias & Uncertainty [%]" : "Sigma Stability [%]");
	gComb->SetFillColor(kBlue+6); gComb->SetFillStyle(3544);   
	gComb->SetLineColor(kRed); gComb->SetLineWidth(1);      
	gComb->GetXaxis()->SetTitleSize(0.05); gComb->GetXaxis()->SetLabelSize(0.045);
	gComb->GetYaxis()->SetTitleSize(0.05); gComb->GetYaxis()->SetLabelSize(0.045);
	gComb->Draw("A3");
	TLine *l = new TLine(gComb->GetXaxis()->GetXmin(), 0, gComb->GetXaxis()->GetXmax(), 0);
	l->SetLineColor(kRed); l->SetLineStyle(1); l->Draw();
	gComb->SetLineColor(kGreen+2); gComb->SetLineWidth(2);
	gComb->Draw("LX SAME"); 
}

void DataStatusCheck3(int run) {
	gStyle->SetOptStat(0); gStyle->SetPalette(53); gStyle->SetFrameLineWidth(1);
	gStyle->SetTitleFont(132,"XYZ"); gStyle->SetTitleFont(22,"T");

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fileName = Form("./SampleFiles/Results_Step2/Result_Run%s.root", run_str);
	TFile *fIn = TFile::Open(fileName);
	if (!fIn) { std::cout << "File not found" << std::endl; return; }
	TTree *tIn = (TTree*)fIn->Get("T_FitResult");

	std::cout << ">>> Processing Data for Run " << run << "..." << std::endl;
	AnalysisResult rM_Tot = ProcessData(tIn, "mean_global", true);
	AnalysisResult rS_Tot = ProcessData(tIn, "sigma_global", false);
	AnalysisResult rM_Ch0 = ProcessData(tIn, "mean_ch0", true);
	AnalysisResult rS_Ch0 = ProcessData(tIn, "sigma_ch0", false);
	AnalysisResult rM_Ch1 = ProcessData(tIn, "mean_ch1", true);
	AnalysisResult rS_Ch1 = ProcessData(tIn, "sigma_ch1", false);

	TString outPdf = Form("./SampleFiles/Calibration/Calibration_Report_Run%s.pdf", run_str);
	TCanvas *c1 = new TCanvas("c1", "Report", 1600, 2000);

	c1->Print(outPdf + "[");

	std::cout << ">>> Drawing Pages..." << std::endl;

	c1->Clear(); 
	DrawTrendPlots(tIn, 0, Form("Run %d - Channel 0 Trends (Rate, Sig, Ped)", run));
	c1->Print(outPdf);

	c1->Clear();
	DrawTrendPlots(tIn, 1, Form("Run %d - Channel 1 Trends (Rate, Sig, Ped)", run));
	c1->Print(outPdf);

	c1->Clear(); c1->Divide(2, 3);
	DrawRaw(c1->cd(1), rM_Tot.gRaw, "Total - Mean (Raw)", true);
	c1->cd(1); rM_Tot.gRaw->GetYaxis()->SetRangeUser(500,1000);
	DrawRaw(c1->cd(2), rS_Tot.gRaw, "Total - Sigma (Raw)", false);
	DrawRaw(c1->cd(3), rM_Ch0.gRaw, "Ch0 - Mean (Raw)", true);
	DrawRaw(c1->cd(4), rS_Ch0.gRaw, "Ch0 - Sigma (Raw)", false);
	DrawRaw(c1->cd(5), rM_Ch1.gRaw, "Ch1 - Mean (Raw)", true);
	DrawRaw(c1->cd(6), rS_Ch1.gRaw, "Ch1 - Sigma (Raw)", false);
	c1->Print(outPdf);

	c1->Clear(); c1->Divide(2, 3);
	DrawBias(c1->cd(1), rM_Tot.gBias, "Total - Mean Bias", true);
	DrawBias(c1->cd(2), rS_Tot.gBias, "Total - Sigma Bias", false);
	DrawBias(c1->cd(3), rM_Ch0.gBias, "Ch0 - Mean Bias", true);
	DrawBias(c1->cd(4), rS_Ch0.gBias, "Ch0 - Sigma Bias", false);
	DrawBias(c1->cd(5), rM_Ch1.gBias, "Ch1 - Mean Bias", true);
	DrawBias(c1->cd(6), rS_Ch1.gBias, "Ch1 - Sigma Bias", false);
	c1->Print(outPdf);

	c1->Clear(); c1->Divide(2, 3); 
	DrawRMS(c1->cd(1), rM_Tot, "Total - Mean (RMS)", true);
	DrawRMS(c1->cd(2), rS_Tot, "Total - Sigma (RMS)", false);
	DrawRMS(c1->cd(3), rM_Ch0, "Ch0 - Mean (RMS)", true);
	DrawRMS(c1->cd(4), rS_Ch0, "Ch0 - Sigma (RMS)", false);
	DrawRMS(c1->cd(5), rM_Ch1, "Ch1 - Mean (RMS)", true);
	DrawRMS(c1->cd(6), rS_Ch1, "Ch1 - Sigma (RMS)", false);
	c1->Print(outPdf);

	c1->Clear(); c1->Divide(2, 3);
	DrawDist(c1->cd(1), rM_Tot, "Total - Mean (Dist)", true);
	DrawDist(c1->cd(2), rS_Tot, "Total - Sigma (Dist)", false);
	DrawDist(c1->cd(3), rM_Ch0, "Ch0 - Mean (Dist)", true);
	DrawDist(c1->cd(4), rS_Ch0, "Ch0 - Sigma (Dist)", false);
	DrawDist(c1->cd(5), rM_Ch1, "Ch1 - Mean (Dist)", true);
	DrawDist(c1->cd(6), rS_Ch1, "Ch1 - Sigma (Dist)", false);
	c1->Print(outPdf);

	c1->Clear(); c1->Divide(2, 3);
	DrawCombined(c1->cd(1), rM_Tot, "Total - Mean Stability", true);
	DrawCombined(c1->cd(2), rS_Tot, "Total - Sigma Stability", false);
	DrawCombined(c1->cd(3), rM_Ch0, "Ch0 - Mean Stability", true);
	DrawCombined(c1->cd(4), rS_Ch0, "Ch0 - Sigma Stability", false);
	DrawCombined(c1->cd(5), rM_Ch1, "Ch1 - Mean Stability", true);
	DrawCombined(c1->cd(6), rS_Ch1, "Ch1 - Sigma Stability", false);
	c1->Print(outPdf);

	c1->Print(outPdf + "]");
	std::cout << "Saved: " << outPdf << std::endl;
}

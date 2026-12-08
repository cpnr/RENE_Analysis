#include "../Essential/PathCondition.h"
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
#include "TLatex.h"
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

// =============================================================
std::vector<double> ExtractSourceData(
		TTree* tree, 
		std::string channelMode,  // "global", "ch0", "ch1"
		std::string sourceName,   // "weld1", "weld2", etc.
		std::string dataType      // "mean", "sigma"
		) {
	tree->ResetBranchAddresses();

	std::vector<double> result;

	std::string source_branch = "source_names_" + channelMode;
	std::string data_branch = dataType + "_" + channelMode;

	std::vector<std::string>* vec_sources = nullptr;
	std::vector<double>* vec_data = nullptr;

	if (!tree->GetBranch(source_branch.c_str())) return result;
	if (!tree->GetBranch(data_branch.c_str())) return result;

	tree->SetBranchAddress(source_branch.c_str(), &vec_sources);
	tree->SetBranchAddress(data_branch.c_str(), &vec_data);

	Long64_t nEntries = tree->GetEntries();

	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);

		if (!vec_sources || !vec_data) continue;

		// Source 찾기
		int idx = -1;
		for (size_t j = 0; j < vec_sources->size(); ++j) {
			if (vec_sources->at(j) == sourceName) {
				idx = j;
				break;
			}
		}

		if (idx >= 0 && idx < (int)vec_data->size()) {
			double val = vec_data->at(idx);
			if (val > 0.0001 && val > -100) {
				result.push_back(val);
			}
		}
	}

	return result;
}

// =============================================================
AnalysisResult ProcessSourceData(
		std::vector<double>& valid_data,
		std::string label,
		bool isMean
		) {
	AnalysisResult res;
	res.gRMS = new TGraph();
	res.gRaw = new TGraphErrors();
	res.gBias = new TGraph(); 
	res.globalVal = 0;
	res.rms1min = 0; res.rms5min = 0; res.rms10min = 0;
	res.rms20min = 0; res.rms30min = 0; res.rms60min = 0;
	res.fitA = 0; res.fitB = 0;

	if (valid_data.empty()) {
		res.hDist = new TH2D(); 
		return res;
	}

	for(size_t i = 0; i < valid_data.size(); ++i) {
		res.gRaw->SetPoint(i, (i + 1) * SUBRUN_TIME_MIN, valid_data[i]);
	}

	double sum = std::accumulate(valid_data.begin(), valid_data.end(), 0.0);
	res.globalVal = sum / valid_data.size();

	double yRange = isMean ? 1.0 : 5.0; 
	res.hDist = new TH2D(Form("hDist_%s", label.c_str()), "", 125, 0, 125, 200, -yRange, yRange);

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

// =============================================================
void DrawTrendPlots(TTree* tree, int chIdx, std::string sourceName, TString title) {
	tree->ResetBranchAddresses();

	Int_t subrun_id;
	Double_t timestamp, rate, duration;
	Long64_t n_events;

	Double_t ped_mean, ped_mean_error;

	std::vector<std::string>* vec_sources = nullptr;
	std::vector<double>* vec_mean = nullptr;
	std::vector<double>* vec_error = nullptr;

	std::string ch_mode = (chIdx == -1) ? "global" : Form("ch%d", chIdx);
	std::string source_branch = "source_names_" + ch_mode;
	std::string mean_branch = "mean_" + ch_mode;
	std::string error_branch = "mean_error_" + ch_mode;
	std::string ped_mean_branch = Form("ped_mean_ch%d", (chIdx == -1) ? 0 : chIdx);
	std::string ped_error_branch = Form("ped_mean_error_ch%d", (chIdx == -1) ? 0 : chIdx);

	if (!tree->GetBranch("rate")) {
		std::cerr << "[Warning] 'rate' branch not found." << std::endl;
		return; 
	}

	tree->SetBranchAddress("subrun_id", &subrun_id);
	tree->SetBranchAddress("timestamp", &timestamp);
	tree->SetBranchAddress("rate", &rate);
	tree->SetBranchAddress("duration", &duration);
	tree->SetBranchAddress("n_events", &n_events);

	tree->SetBranchAddress(ped_mean_branch.c_str(), &ped_mean);
	tree->SetBranchAddress(ped_error_branch.c_str(), &ped_mean_error);

	tree->SetBranchAddress(source_branch.c_str(), &vec_sources);
	tree->SetBranchAddress(mean_branch.c_str(), &vec_mean);
	tree->SetBranchAddress(error_branch.c_str(), &vec_error);

	TGraph *gRate = new TGraph();
	TGraphErrors *gSig = new TGraphErrors();
	TGraphErrors *gPed = new TGraphErrors();

	tree->GetEntry(0);
	double startT = timestamp;

	Long64_t nEntries = tree->GetEntries();

	for (Long64_t i = 0; i < nEntries; ++i) {
		tree->GetEntry(i);

		//double t_min = (timestamp - startT) / 60.0;
		double t_min = (timestamp - startT) * 1.0e-9 / 60.0; // nsec to minute

		gRate->SetPoint(i, t_min, rate);

		if (vec_sources && vec_mean) {
			int idx = -1;
			for (size_t j = 0; j < vec_sources->size(); ++j) {
				if (vec_sources->at(j) == sourceName) {
					idx = j;
					break;
				}
			}
			if (idx >= 0 && idx < (int)vec_mean->size()) {
				double val = vec_mean->at(idx);
				double err = vec_error ? vec_error->at(idx) : 0;
				if (val > 0) {
					gSig->SetPoint(gSig->GetN(), t_min, val);
					gSig->SetPointError(gSig->GetN() - 1, 0, err);
				}
			}
		}

		// Pedestal
		if (ped_mean > 0) {
			gPed->SetPoint(gPed->GetN(), t_min, ped_mean);
			gPed->SetPointError(gPed->GetN() - 1, 0, ped_mean_error);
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
	gPad->SetTickx(); gPad->SetTicky();
	gRate->GetYaxis()->SetTitle("Rate [Hz]");
	gRate->GetYaxis()->SetTitleSize(txtSz); gRate->GetYaxis()->SetTitleOffset(0.8);
	gRate->GetYaxis()->SetLabelSize(txtSz); gRate->GetXaxis()->SetLabelSize(0);
	gRate->SetMarkerStyle(20); gRate->SetMarkerSize(1.2); gRate->SetLineColor(kBlack);
	gRate->Draw("AP");

	((TCanvas*)gPad->GetCanvas())->cd();
	pad2->SetTopMargin(0); pad2->SetBottomMargin(0);
	pad2->SetLeftMargin(mL); pad2->SetRightMargin(mR);
	pad2->SetGrid(); pad2->Draw(); pad2->cd();
	gSig->SetTitle("");
	gPad->SetTickx(); gPad->SetTicky();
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
	gPad->SetTickx(); gPad->SetTicky();
	gPed->GetYaxis()->SetTitle("Pedestal [ADC]");
	gPed->GetXaxis()->SetTitle("Time [min]");
	gPed->GetYaxis()->SetTitleSize(txtSz); gPed->GetYaxis()->SetTitleOffset(0.8);
	gPed->GetYaxis()->SetLabelSize(txtSz);
	gPed->GetXaxis()->SetTitleSize(txtSz); gPed->GetXaxis()->SetLabelSize(txtSz);
	gPed->SetMarkerStyle(22); gPed->SetMarkerSize(1.2); gPed->SetMarkerColor(kBlue); gPed->SetLineColor(kBlue);
	gPed->SetFillColor(kBlue-10); gPed->SetFillStyle(3001);
	gPed->Draw("AP");
}

// =============================================================
void DrawRaw(TVirtualPad* pad, TGraph* g, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid(); 
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.2); gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.02);
	g->SetTitle(title);
	g->GetXaxis()->SetTitle("Data taking Time [min]");
	g->GetYaxis()->SetTitle(isMean ? "NPE (Raw)" : "Sigma (Raw) ");
	g->SetLineColor(kBlack); g->SetLineWidth(1);
	g->SetMarkerStyle(kFullSquare); g->SetMarkerSize(0.8); g->SetMarkerColor(kBlue);
	g->GetXaxis()->SetTitleSize(0.07); g->GetXaxis()->SetLabelSize(0.06);
	g->GetYaxis()->SetTitleSize(0.07); g->GetYaxis()->SetLabelSize(0.06);
	g->Draw("AP");
	if(g->GetN() > 0) {
		double meanVal = g->GetMean(2); 
		TLine *l = new TLine(g->GetXaxis()->GetXmin(), meanVal, g->GetXaxis()->GetXmax(), meanVal);
		l->SetLineColor(kRed); l->SetLineStyle(1); l->SetLineWidth(1); l->Draw();
	}
}

void DrawBias(TVirtualPad* pad, TGraph* g, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid();
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.2); gPad->SetLeftMargin(0.25); gPad->SetRightMargin(0.02);
	g->SetTitle(title);
	g->GetYaxis()->SetTitle(isMean ? "Bias of NPE [%]" : "Bias of Sigma [%]");
	g->GetXaxis()->SetTitle("Sampling duration [min]");
	g->SetLineColor(kGreen+2); g->SetLineWidth(2);
	g->SetMarkerStyle(20); g->SetMarkerSize(0.7); g->SetMarkerColor(kGreen);
	g->GetXaxis()->SetTitleSize(0.07); g->GetXaxis()->SetLabelSize(0.06);
	g->GetYaxis()->SetTitleSize(0.07); g->GetYaxis()->SetLabelSize(0.06);
	g->Draw("AP");
	TLine *l = new TLine(g->GetXaxis()->GetXmin(), 0, g->GetXaxis()->GetXmax(), 0);
	l->SetLineColor(kRed); l->SetLineStyle(1); l->Draw();
}

void DrawRMS(TVirtualPad* pad, AnalysisResult &res, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid(); 
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.2); gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.02);
	if(res.gRMS->GetN() == 0) return;

	TString yTitle = isMean ? "Mean Uncertainty [%]" : "Sigma Uncertainty [%]";
	res.gRMS->SetTitle(title);
	res.gRMS->GetXaxis()->SetTitle("Sampling duration [min]");
	res.gRMS->GetYaxis()->SetTitle(yTitle);
	Color_t color = isMean ? kBlue+1 : kRed+1;
	res.gRMS->SetMarkerStyle(kOpenCircle); res.gRMS->SetMarkerSize(0.9); 
	res.gRMS->SetLineColor(color); res.gRMS->SetMarkerColor(kBlue); res.gRMS->SetLineWidth(2);
	res.gRMS->GetXaxis()->SetTitleSize(0.07);	res.gRMS->GetXaxis()->SetLabelSize(0.06);
	res.gRMS->GetYaxis()->SetTitleSize(0.07);  res.gRMS->GetYaxis()->SetLabelSize(0.06);	res.gRMS->Draw("AP");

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
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.2); gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.2);
	TString yTitle = isMean ? "Mean Relative Error [%]" : "Sigma Relative Error [%]";
	res.hDist->SetTitle(title);
	res.hDist->GetXaxis()->SetTitle("Sampling duration [min]");
	res.hDist->GetYaxis()->SetTitle(yTitle);
	res.hDist->GetXaxis()->SetTitleSize(0.07); res.hDist->GetXaxis()->SetLabelSize(0.06);
	res.hDist->GetYaxis()->SetTitleSize(0.07); res.hDist->GetYaxis()->SetLabelSize(0.06);
	res.hDist->GetZaxis()->SetTitleSize(0.07); res.hDist->GetZaxis()->SetLabelSize(0.06);
	gPad->SetLogz();
	res.hDist->Draw("COLZ");
}

void DrawCombined(TVirtualPad* pad, AnalysisResult res, TString title, bool isMean) {
	pad->cd(); gPad->SetGrid();
	gPad->SetTopMargin(0.10); gPad->SetBottomMargin(0.2); gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.02);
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
	gComb->GetXaxis()->SetTitleSize(0.07); gComb->GetXaxis()->SetLabelSize(0.06);
	gComb->GetYaxis()->SetTitleSize(0.07); gComb->GetYaxis()->SetLabelSize(0.06);
	gComb->Draw("A3");
	TLine *l = new TLine(gComb->GetXaxis()->GetXmin(), 0, gComb->GetXaxis()->GetXmax(), 0);
	l->SetLineColor(kRed); l->SetLineStyle(1); l->Draw();
	gComb->SetLineColor(kGreen+2); gComb->SetLineWidth(2);
	gComb->Draw("LX SAME"); 
}

// =============================================================
// [Main Function]
// =============================================================
void DataStatusCheck4(int run, std::string sourceName = "weld1") {
	gStyle->SetOptStat(0); gStyle->SetPalette(53); gStyle->SetFrameLineWidth(1);
	gStyle->SetTitleFont(132,"XYZ"); gStyle->SetTitleFont(22,"T");

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fileName = Form("./SampleFiles/Results_Step2/Result_Run%s.root", run_str);
	TFile *fIn = TFile::Open(fileName);
	if (!fIn) { std::cout << "File not found: " << fileName << std::endl; return; }

	TTree *tSub = (TTree*)fIn->Get("T_Subrun");
	if (!tSub) { std::cout << "T_Subrun tree not found!" << std::endl; return; }

	std::cout << "\n============================================" << std::endl;
	std::cout << " Processing Run " << run << " - Source: " << sourceName << std::endl;
	std::cout << "============================================\n" << std::endl;

	std::vector<double> mean_global = ExtractSourceData(tSub, "global", sourceName, "mean");
	std::vector<double> sigma_global = ExtractSourceData(tSub, "global", sourceName, "sigma");
	std::vector<double> mean_ch0 = ExtractSourceData(tSub, "ch0", sourceName, "mean");
	std::vector<double> sigma_ch0 = ExtractSourceData(tSub, "ch0", sourceName, "sigma");
	std::vector<double> mean_ch1 = ExtractSourceData(tSub, "ch1", sourceName, "mean");
	std::vector<double> sigma_ch1 = ExtractSourceData(tSub, "ch1", sourceName, "sigma");

	std::cout << "[INFO] Data Extraction Summary:" << std::endl;
	std::cout << "  Global Mean: " << mean_global.size() << " points" << std::endl;
	std::cout << "  Global Sigma: " << sigma_global.size() << " points" << std::endl;
	std::cout << "  Ch0 Mean: " << mean_ch0.size() << " points" << std::endl;
	std::cout << "  Ch0 Sigma: " << sigma_ch0.size() << " points" << std::endl;
	std::cout << "  Ch1 Mean: " << mean_ch1.size() << " points" << std::endl;
	std::cout << "  Ch1 Sigma: " << sigma_ch1.size() << " points\n" << std::endl;

	std::cout << ">>> Running Bootstrap Analysis..." << std::endl;
	AnalysisResult rM_Tot = ProcessSourceData(mean_global, "mean_global", true);
	AnalysisResult rS_Tot = ProcessSourceData(sigma_global, "sigma_global", false);
	AnalysisResult rM_Ch0 = ProcessSourceData(mean_ch0, "mean_ch0", true);
	AnalysisResult rS_Ch0 = ProcessSourceData(sigma_ch0, "sigma_ch0", false);
	AnalysisResult rM_Ch1 = ProcessSourceData(mean_ch1, "mean_ch1", true);
	AnalysisResult rS_Ch1 = ProcessSourceData(sigma_ch1, "sigma_ch1", false);

	TString outPdf = Form(SAMPLE_DIR "Calibration/Calibration_Report_Run%s_%s.pdf", run_str, sourceName.c_str());
	TCanvas *c1 = new TCanvas("c1", "Report", 1600, 2000);

	c1->Print(outPdf + "[");

	std::cout << ">>> Drawing Pages..." << std::endl;

	// Trend Plots
	c1->Clear(); 
	DrawTrendPlots(tSub, -1, sourceName, Form("Run %d - Global(%s)", run, sourceName.c_str()));
	c1->Print(outPdf);

	c1->Clear();
	DrawTrendPlots(tSub, 0, sourceName, Form("Run %d - Ch0(%s)", run, sourceName.c_str()));
	c1->Print(outPdf);

	c1->Clear();
	DrawTrendPlots(tSub, 1, sourceName, Form("Run %d - Ch1(%s)", run, sourceName.c_str()));
	c1->Print(outPdf);

	// Raw Data
	c1->Clear(); c1->Divide(2, 3);
	DrawRaw(c1->cd(1), rM_Tot.gRaw, Form("%s - Total Mean (Raw)", sourceName.c_str()), true);
	c1->cd(1); //rM_Tot.gRaw->GetYaxis()->SetRangeUser(650,670);
	DrawRaw(c1->cd(2), rS_Tot.gRaw, Form("%s - Total Sigma (Raw)", sourceName.c_str()), false);
	DrawRaw(c1->cd(3), rM_Ch0.gRaw, Form("%s - Ch0 Mean (Raw)", sourceName.c_str()), true);
	DrawRaw(c1->cd(4), rS_Ch0.gRaw, Form("%s - Ch0 Sigma (Raw)", sourceName.c_str()), false);
	DrawRaw(c1->cd(5), rM_Ch1.gRaw, Form("%s - Ch1 Mean (Raw)", sourceName.c_str()), true);
	DrawRaw(c1->cd(6), rS_Ch1.gRaw, Form("%s - Ch1 Sigma (Raw)", sourceName.c_str()), false);
	c1->Print(outPdf);

	// Bias
	c1->Clear(); c1->Divide(2, 3);
	DrawBias(c1->cd(1), rM_Tot.gBias, Form("%s - Total Mean Bias", sourceName.c_str()), true);
	DrawBias(c1->cd(2), rS_Tot.gBias, Form("%s - Total Sigma Bias", sourceName.c_str()), false);
	DrawBias(c1->cd(3), rM_Ch0.gBias, Form("%s - Ch0 Mean Bias", sourceName.c_str()), true);
	DrawBias(c1->cd(4), rS_Ch0.gBias, Form("%s - Ch0 Sigma Bias", sourceName.c_str()), false);
	DrawBias(c1->cd(5), rM_Ch1.gBias, Form("%s - Ch1 Mean Bias", sourceName.c_str()), true);
	DrawBias(c1->cd(6), rS_Ch1.gBias, Form("%s - Ch1 Sigma Bias", sourceName.c_str()), false);
	c1->Print(outPdf);

	// RMS
	c1->Clear(); c1->Divide(2, 3); 
	DrawRMS(c1->cd(1), rM_Tot, Form("%s - Total Mean (RMS)", sourceName.c_str()), true);
	DrawRMS(c1->cd(2), rS_Tot, Form("%s - Total Sigma (RMS)", sourceName.c_str()), false);
	DrawRMS(c1->cd(3), rM_Ch0, Form("%s - Ch0 Mean (RMS)", sourceName.c_str()), true);
	DrawRMS(c1->cd(4), rS_Ch0, Form("%s - Ch0 Sigma (RMS)", sourceName.c_str()), false);
	DrawRMS(c1->cd(5), rM_Ch1, Form("%s - Ch1 Mean (RMS)", sourceName.c_str()), true);
	DrawRMS(c1->cd(6), rS_Ch1, Form("%s - Ch1 Sigma (RMS)", sourceName.c_str()), false);
	c1->Print(outPdf);

	// Distribution
	c1->Clear(); c1->Divide(2, 3);
	DrawDist(c1->cd(1), rM_Tot, Form("%s - Total Mean (Dist)", sourceName.c_str()), true);
	DrawDist(c1->cd(2), rS_Tot, Form("%s - Total Sigma (Dist)", sourceName.c_str()), false);
	DrawDist(c1->cd(3), rM_Ch0, Form("%s - Ch0 Mean (Dist)", sourceName.c_str()), true);
	DrawDist(c1->cd(4), rS_Ch0, Form("%s - Ch0 Sigma (Dist)", sourceName.c_str()), false);
	DrawDist(c1->cd(5), rM_Ch1, Form("%s - Ch1 Mean (Dist)", sourceName.c_str()), true);
	DrawDist(c1->cd(6), rS_Ch1, Form("%s - Ch1 Sigma (Dist)", sourceName.c_str()), false);
	c1->Print(outPdf);

	// Combined
	c1->Clear(); c1->Divide(2, 3);
	DrawCombined(c1->cd(1), rM_Tot, Form("%s - Total Mean Stability", sourceName.c_str()), true);
	DrawCombined(c1->cd(2), rS_Tot, Form("%s - Total Sigma Stability", sourceName.c_str()), false);
	DrawCombined(c1->cd(3), rM_Ch0, Form("%s - Ch0 Mean Stability", sourceName.c_str()), true);
	DrawCombined(c1->cd(4), rS_Ch0, Form("%s - Ch0 Sigma Stability", sourceName.c_str()), false);
	DrawCombined(c1->cd(5), rM_Ch1, Form("%s - Ch1 Mean Stability", sourceName.c_str()), true);
	DrawCombined(c1->cd(6), rS_Ch1, Form("%s - Ch1 Sigma Stability", sourceName.c_str()), false);
	c1->Print(outPdf);

	c1->Print(outPdf + "]");
	std::cout << "\n[SUCCESS] Saved: " << outPdf << std::endl;

	fIn->Close();
}

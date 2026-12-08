#include "src/Format.cc" 
#include <cmath> 
#include <iostream>
#include "TArrow.h"
#include "TLatex.h"
#include "TLine.h"
#include "TCut.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TROOT.h"
#include "TFile.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TPaveText.h"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>

// --- Configuration ---
static const int FADC_NCH = 2;
double veto_cut_time = 150.0; // [us]

// Drawing Flags 
bool drawRaw   = true;   
bool drawVeto  = false;   
bool drawSat   = false;   
bool drawClean = true;   

// --- Colors ---
const Color_t c_Raw   = kBlack;
const Color_t c_Veto  = kBlue;
const Color_t c_Sat   = kGreen+2;
const Color_t c_Clean = kRed;

TH1D* CreateHist(TTree* tree, TString var, TCut cut, TString name, int nbins, double min, double max, Color_t col) {
	if (!tree) return nullptr;
	TH1D* h = new TH1D(name, "", nbins, min, max);
	h->Sumw2(); 
	// Draw command: "Variable >> HistogramName"
	tree->Draw(var + ">>" + name, cut, "goff"); 
	h->SetLineColor(col);
	h->SetLineWidth(2);
	return h;
}

void simplestyle(TH1 *hist){
	if(!hist) return;
	gPad->SetLeftMargin(0.15);
	gPad->SetBottomMargin(0.15);
	hist->GetXaxis()->SetLabelSize(0.05);
	hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05);
	hist->GetYaxis()->SetTitleSize(0.05);
	hist->SetLineWidth(2);
	hist->SetStats(0);
}

enum class FitType { ADC, Qsum };

//------------------------------------------------------------------
struct FitRange {
	double hqLow,   hqHigh;
	double hadcLow, hadcHigh;
	double hqLow_ch[FADC_NCH],    hqHigh_ch[FADC_NCH];
	double hadcLow_ch[FADC_NCH],  hadcHigh_ch[FADC_NCH];
};
//------------------------------------------------------------------
static std::map<std::string, FitRange> sourceFitRangeMap;
void loadFitRangeConfig(const char* filename)
{
	std::ifstream infile(filename);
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
				>> range.hadcLow_ch[1] >> range.hadcHigh_ch[1])
		{
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
}
//------------------------------------------------------------------
struct FitResult
{
	std::string source;
	// Global
	double mean_ADC_global; double mean_err_ADC_global; double sigma_ADC_global;
	double amplitude_ADC_global; double chi2ndf_ADC_global;
	double mean_Qsum_global; double mean_err_Qsum_global; double sigma_Qsum_global;
	double amplitude_Qsum_global; double chi2ndf_Qsum_global;
	// Channel
	double mean_ADC_ch[FADC_NCH]; double mean_err_ADC_ch[FADC_NCH]; double sigma_ADC_ch[FADC_NCH];
	double amplitude_ADC_ch[FADC_NCH]; double chi2ndf_ADC_ch[FADC_NCH];
	double mean_Qsum_ch[FADC_NCH]; double mean_err_Qsum_ch[FADC_NCH]; double sigma_Qsum_ch[FADC_NCH];
	double amplitude_Qsum_ch[FADC_NCH]; double chi2ndf_Qsum_ch[FADC_NCH];
};

//------------------------------------------------------------------
struct GaussFitResult {
	double amplitude; double mean; double sigma;
	double chi2ndf; double error;
};
//------------------------------------------------------------------
void DrawFitResult(const GaussFitResult& res, Color_t color, TPad* pad = nullptr) {
	if(pad) pad->cd();
	TPaveText *pt = new TPaveText(0.6, 0.5, 0.9, 0.65, "NDC");
	pt->SetBorderSize(0);
	pt->SetFillColor(0);
	pt->SetTextAlign(12);
	pt->SetTextFont(132);
	pt->SetTextColor(color);

	pt->AddText(Form("#mu = %.2f #pm %.2f", res.mean, res.error));
	pt->AddText(Form("#sigma = %.2f", res.sigma));
	pt->AddText(Form("#chi^{2}/ndf = %.2f", res.chi2ndf));
	pt->Draw();
}
//------------------------------------------------------------------
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh)
{
	GaussFitResult result{0, 0, 0, 0, 0}; 
	if (!hist) return result;

	int binLow = hist->FindBin(xLow);
	int binHigh = hist->FindBin(xHigh);
	double yMaxInRange = 0;
	int binMaxInRange = -1;

	for (int i = binLow; i <= binHigh; ++i) {
		double currentBinContent = hist->GetBinContent(i);
		if (currentBinContent > yMaxInRange) {
			yMaxInRange = currentBinContent;
			binMaxInRange = i;
		}
	}
	double xAtMax = (binMaxInRange > 0) ? hist->GetXaxis()->GetBinCenter(binMaxInRange) : (xLow + xHigh) / 2.0;
	double sigmaGuess = (xHigh - xLow) / 6.0;

	TF1* f2 = new TF1("f2", "gaus(0)", xLow, xHigh);
	f2->SetParameter(0, yMaxInRange);
	f2->SetParLimits(0, yMaxInRange * 0.1, yMaxInRange * 2.0);
	f2->SetParameter(1, xAtMax);
	f2->SetParLimits(1, xLow, xHigh);
	f2->SetParameter(2, sigmaGuess);
	f2->SetParLimits(2, sigmaGuess * 0.1, (xHigh - xLow));
	f2->SetLineColor(kBlack);
	f2->SetLineWidth(3);

	hist->Fit(f2, "NRQ+");

	result.amplitude = f2->GetParameter(0);
	result.mean = f2->GetParameter(1);
	result.error = f2->GetParError(1);
	result.sigma = f2->GetParameter(2);

	if (f2->GetNDF() > 0) {
		result.chi2ndf = f2->GetChisquare() / f2->GetNDF();
	} else {
		result.chi2ndf = 0;
	}

	f2->Draw("same"); 
	return result;
}

//------------------------------------------------------------------
std::string GetSourceFromRun(int run) {
	if(run>=1731&&run<=1733) return"Co60";
	if(run>=1740) return"Cf252";
	if(run>=2722 &&  run<=2760) return "Zn65";
	return"Unknown";
}

//------------------------------------------------------------------
TPad* DrawInsetPad(TVirtualPad* mainPad, TH1* hAll, TH1* hSelected, bool drawAll, bool drawSelected) {
	if (!drawAll && !drawSelected) {
		return nullptr;
	}
	mainPad->cd();

	TPad* insetPad = new TPad("insetPad", "insetPad", 0.45, 0.15, 0.88, 0.7);
	insetPad->Draw();
	insetPad->cd();
	gPad->SetBottomMargin(0.15);
	gPad->SetLeftMargin(0.2);
	gPad->SetLogy();
	gPad->SetGrid();
	gPad->SetTickx();

	TH1* firstClone = nullptr;
	if (drawAll && hAll) {
		firstClone = static_cast<TH1*>(hAll->DrawClone("HIST"));
	}
	if (drawSelected && hSelected) {
		TH1* selectedClone = static_cast<TH1*>(hSelected->DrawClone(drawAll ? "HIST same" : "HIST"));
		if (!firstClone) {
			firstClone = selectedClone;
		}
	}
	if (firstClone) {
		firstClone->SetTitle("");
		firstClone->GetYaxis()->SetLabelSize(0.06);
		firstClone->GetYaxis()->SetTitleSize(0.06);
		firstClone->GetXaxis()->SetLabelSize(0.06);
		firstClone->GetXaxis()->SetTitleSize(0.06);
	}
	mainPad->cd();
	return insetPad;
}


// ==================================================================
// MAIN FUNCTION
// ==================================================================
void Draw_NormalRun_v5(int run)
{
	// [Settings]
	gStyle->SetFrameLineWidth(2);
	gStyle->SetStatFont(132); 
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetLabelFont(132, "XYZ");
	gErrorIgnoreLevel = kError;

	char run_str[100]; sprintf(run_str, "%06d", run);
	std::string src = GetSourceFromRun(run);
	std::cout << "[INFO] Run: " << run << ", Source: " << src << std::endl;

	loadFitRangeConfig("SourceFitRange.dat");

	// 3. Open File (경로 확인 필요)
	TFile *file = TFile::Open(Form("./Data/Qsum_run_%s_v4.root", run_str));
	if (!file || file->IsZombie()) {
		std::cerr << "Error: Cannot open file! Check path." << std::endl;
		return;
	}

	TTree *tree = (TTree*)file->Get("T_RunInfo");
	if(!tree) { std::cout << "Warning: TTree T_RunInfo not found!" << std::endl; return; }

	// ==================================================================
	// [FIX] Analysis Summary (Calculate from Tree directly)
	// ==================================================================
	int TotalEntry;
	double LiveTime;
	double TotQsum, TotADC;
	tree->SetBranchAddress("TotalEntry", &TotalEntry); 
	tree->SetBranchAddress("LiveTime", &LiveTime); 
	tree->SetBranchAddress("TotQsum", &TotQsum);
	tree->SetBranchAddress("TotADC", &TotADC);
	tree->GetEntry(0); 

	// Cut Definitions
	TCut cRaw   = "";
	TCut cVeto  = Form("dt_muon > 0 && dt_muon < %.1f", veto_cut_time);
	TCut cSat   = "isSaturated == 1";
	TCut cClean = Form("(dt_muon > %.1f || dt_muon < 0) && isSaturated == 0", veto_cut_time);

	struct CutInfo { TCut cut; Color_t col; const char* name; bool flag; };
	std::vector<CutInfo> cuts = {
		{cRaw,   c_Raw,   "Raw",   drawRaw},
		{cVeto,  c_Veto,  "Veto",  drawVeto},
		{cSat,   c_Sat,   "Sat",   drawSat},
		{cClean, c_Clean, "Clean", drawClean}
	};

	double cnt_Raw = tree->GetEntries();
	double cnt_Veto = tree->GetEntries(cVeto);
	double cnt_Sat = tree->GetEntries(cSat);
	double cnt_Clean = tree->GetEntries(cClean);

	double Rate_Raw = (LiveTime > 0) ? cnt_Raw / LiveTime : 0;
	double Rate_Clean = (LiveTime > 0) ? cnt_Clean / LiveTime : 0;
	double err_Rate = (LiveTime > 0) ? std::sqrt(cnt_Raw) / LiveTime : 0;
	double err_Clean = (LiveTime > 0) ? std::sqrt(cnt_Clean) / LiveTime : 0;

	std::cout << "---------------------- ANALYSIS SUMMARY ------------------------" << std::endl;
	std::cout << Form(" Live time             : %.2f [s]", LiveTime) << std::endl; 
	std::cout << Form(" Total Events          : %.0f", cnt_Raw) << std::endl;
	std::cout << Form(" [-] VETO Cut          : %.0f events (%.2f %%)", cnt_Veto, cnt_Veto/cnt_Raw*100.0) << std::endl;
	std::cout << Form(" [-] Saturation Cut    : %.0f events (%.2f %%)", cnt_Sat, cnt_Sat/cnt_Raw*100.0) << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;
	std::cout << Form(" Final Clean Events    : %.0f events (%.2f %% of Total)", cnt_Clean, cnt_Clean/cnt_Raw*100.0) << std::endl; 
	std::cout << Form(" Initial Rate          : %.2f +/- %.2f [Hz]", Rate_Raw, err_Rate) << std::endl; 
	std::cout << Form(" Final Clean Rate      : %.2f +/- %.2f [Hz]", Rate_Clean, err_Clean) << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;

	// ==================================================================
	// Output Tree Setup
	// ==================================================================
	static FitResult fitResult;
	TFile* resultFile = new TFile(Form("./Result/Result_run_%s_v4.root", run_str), "RECREATE");
	TTree* resultTree = new TTree("FitResults", "Fit results per run");

	fitResult.source = src;
	resultTree->Branch("source", &fitResult.source);
	resultTree->Branch("mean_ADC_global", &fitResult.mean_ADC_global);
	resultTree->Branch("amplitude_ADC_global", &fitResult.amplitude_ADC_global);
	resultTree->Branch("chi2ndf_ADC_global", &fitResult.chi2ndf_ADC_global);

	// ==================================================================
	// CANVAS 0: PEDESTAL INFORMATION 
	// ==================================================================
	TCanvas *c0 = new TCanvas("FADC_Canvas0", "Pedestal Info", 1600, 800);
	c0->Divide(FADC_NCH, 1); 

	for (int ich = 0; ich < FADC_NCH; ++ich) {
		c0->cd(ich + 1);
		gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetLogy();

		TLegend *leg = new TLegend(0.6, 0.65, 0.9, 0.9);
		double maxVal = 0;

		for(auto& c : cuts) {
			if(!c.flag) continue;
			TString hName = Form("hPed_%s_ch%d", c.name, ich);
			// CreateHist 함수 사용
			TH1D* h = CreateHist(tree, Form("ped_ch%d", ich), c.cut, hName, 500, 0, 2000, c.col);

			if(h && h->GetEntries() > 0) {
				if(h->GetMaximum() > maxVal) maxVal = h->GetMaximum();
				h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
				leg->AddEntry(h, c.name, "l");
			}
		}
		TH1* hBase = (TH1*)gPad->GetPrimitive(Form("hPed_Raw_ch%d", ich)); 
		if(hBase) hBase->GetYaxis()->SetRangeUser(0.5, maxVal * 5.0);
		leg->Draw();
	}
	c0->SaveAs(Form("Result_FADC0_Ped%s.png", run_str));

	// ==================================================================
	// CANVAS 1: CHANNEL STATS 
	// ==================================================================
	TCanvas *c1 = new TCanvas("FADC_Canvas1", "Channel Stats", 2000, 1200);
	c1->Divide(4, FADC_NCH); 

	for (int ich = 0; ich < FADC_NCH; ++ich) {
		int base = 4 * ich + 1;

		// 1. Max ADC 
		c1->cd(base); gPad->SetLogy(); gPad->SetLeftMargin(0.15);
		for(auto& c : cuts) {
			if(!c.flag) continue;
			TH1D* h = CreateHist(tree, Form("max_ch%d", ich), c.cut, Form("hMax_%s_ch%d", c.name, ich), 4096, 0, 4096, c.col);
			if(h) h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
		}

		// 2. Time 
		c1->cd(base+1); gPad->SetLeftMargin(0.15);
		for(auto& c : cuts) {
			if(!c.flag) continue;
			TH1D* h = CreateHist(tree, Form("time_ch%d", ich), c.cut, Form("hTime_%s_ch%d", c.name, ich), 200, 0, 1000, c.col);
			if(h) h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
		}

		// 3. ADC Integral 
		c1->cd(base+2); gPad->SetLogy(); gPad->SetLeftMargin(0.15);
		for(auto& c : cuts) {
			if(!c.flag) continue;
			TH1D* h = CreateHist(tree, Form("adc_ch%d", ich), c.cut, Form("hADC_%s_ch%d", c.name, ich), 500, 0, 50000, c.col);
			if(h) {
				h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
				if (c.col == c_Clean) {
					GaussFitResult res = FinalFit(h, 5000, 45000);
					fitResult.mean_ADC_ch[ich] = res.mean;
				}
			}
		}

		// 4. Qsum Charge (기존 5번째)
		c1->cd(base+3); gPad->SetLogy(); gPad->SetLeftMargin(0.15);
		for(auto& c : cuts) {
			if(!c.flag) continue;
			TH1D* h = CreateHist(tree, Form("qsum_ch%d", ich), c.cut, Form("hQsum_%s_ch%d", c.name, ich), 500, 0, 2000, c.col);
			if(h) {
				h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
				if (c.col == c_Clean) {
					GaussFitResult res = FinalFit(h, 100, 1800);
					fitResult.mean_Qsum_ch[ich] = res.mean;
				}
			}
		}
	}
	c1->SaveAs(Form("Result_FADC1_Qsum%s.png", run_str));

	// ==================================================================
	// CANVAS 2: TOTAL ANALYSIS (ADC & Qsum)
	// ==================================================================
	TCanvas *c2 = new TCanvas("FADC_Canvas2", "Total View", 1600, 800);
	c2->Divide(2, 1);

	// [Pad 1] Total ADC
	c2->cd(1); gPad->SetLogy(); gPad->SetLeftMargin(0.15);
	TLegend *legA = new TLegend(0.6, 0.7, 0.9, 0.9);

	for(auto& c : cuts) {
		if(!c.flag) continue;
		TH1D* h = CreateHist(tree, "TotADC", c.cut, Form("hTotADC_%s", c.name), 500, 0, 100000, c.col);
		if(h && h->GetEntries() > 0) {
			h->SetTitle("Total ADC;ADC;Counts");
			simplestyle(h);
			h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
			legA->AddEntry(h, c.name, "l");

			if (c.col == c_Clean) {
				GaussFitResult res = FinalFit(h, 5000, 80000); 
				fitResult.mean_ADC_global = res.mean;
				DrawFitResult(res, kRed);
			}
		}
	}
	legA->Draw();

	// [Pad 2] Total Qsum
	TVirtualPad* padQ = c2->cd(2); 
	padQ->SetLogy(); padQ->SetLeftMargin(0.15);
	TLegend *legQ = new TLegend(0.6, 0.7, 0.9, 0.9);
	TH1D *hQsum_Clean = nullptr;
	TH1D *hQsum_Raw = nullptr;

	for(auto& c : cuts) {
		if(!c.flag) continue;
		TH1D* h = CreateHist(tree, "TotQsum", c.cut, Form("hTotQsum_%s", c.name), 500, 0, 3000, c.col);
		if(h && h->GetEntries() > 0) {
			h->SetTitle("Total Charge;NPE;Counts");
			simplestyle(h);
			h->Draw(c.col == c_Raw ? "HIST" : "HIST SAME");
			legQ->AddEntry(h, c.name, "l");

			if(c.col == c_Raw) hQsum_Raw = h;
			if (c.col == c_Clean) {
				hQsum_Clean = h;
				GaussFitResult res = FinalFit(h, 100, 2000); 
				fitResult.mean_Qsum_global = res.mean;
				DrawFitResult(res, kRed);
			}
		}
	}
	legQ->Draw();

	if (hQsum_Raw && hQsum_Clean) {
		DrawInsetPad(padQ, hQsum_Raw, hQsum_Clean, true, true);
	}

	c2->SaveAs(Form("Result_FADC2_TotQsum%s.png", run_str));

	resultTree->Fill();
	resultFile->cd();
	resultTree->Write();
//	resultFile->Close();
//	file->Close();

	std::cout << "[INFO] Analysis Complete." << std::endl;
}

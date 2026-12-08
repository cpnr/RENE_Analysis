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
#include "TPad.h"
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
/*{{{*/
static const int FADC_NCH = 2;
struct FitRange {
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
};
/*}}}*/
struct GaussFitResult {/*{{{*/
	double amplitude; double mean; double sigma;
	double chi2ndf; double error;
	bool success;
};
/*}}}*/
// =============================================================
// [2] Helpers & Config
// =============================================================
std::map<std::string, FitRange> sourceFitRangeMap;

std::string GetSourceFromRun(int run) {
	if (run >= 1731 && run <= 1733) return "Co60";
	if (run >= 1740 && run < 2722) return "Cf252"; 
	if (run >= 2722 && run <= 2760) return "Zn65";
	return "Unknown";
}
/*{{{*/
void loadFitRangeConfig(const char* filename, std::string src) {
	std::ifstream infile(filename);
	bool loaded = false;
	if (infile.is_open()) {
		std::string line;
		while (std::getline(infile, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream iss(line);
			std::string source;
			FitRange range;
			// Format: Source Q_G_L Q_G_H Q_c0_L Q_c0_H Q_c1_L Q_c1_H ...
			double dum1, dum2, dum3, dum4; // ADC 부분 skip
			if (iss >> source >> range.hqLow >> range.hqHigh >> range.hqLow_ch[0] >> range.hqHigh_ch[0] >> range.hqLow_ch[1] >> range.hqHigh_ch[1]) {
				sourceFitRangeMap[source] = range;
				loaded = true;
			}
		}
		infile.close();
	}
}
/*}}}*/

void simplestyle(TH1 *hist) {/*{{{*/
	if(!hist) return;
	hist->SetTitleFont(132, "t"); hist->SetTitleSize(0.06, "t");
	hist->GetXaxis()->SetLabelSize(0.05); hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05); hist->GetYaxis()->SetTitleSize(0.05);
	hist->GetXaxis()->SetTitleFont(132);  hist->GetYaxis()->SetTitleFont(132);
	hist->GetXaxis()->SetLabelFont(132);  hist->GetYaxis()->SetLabelFont(132);
	hist->SetLineWidth(2);
	//hist->SetLineColor(kBlack);
	hist->SetStats(0);
}
/*}}}*/
// =============================================================
// [3] Fitting Logic
// =============================================================
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh) {
	GaussFitResult result{0, 0, 0, 0, 0, false}; 
	if(!hist || hist->GetEntries() < 50) return result;

	hist->GetXaxis()->SetRangeUser(xLow, xHigh);
	int binMax = hist->GetMaximumBin();
	double yMax = hist->GetBinContent(binMax);
	double xAtMax = hist->GetBinCenter(binMax);
	hist->GetXaxis()->UnZoom(); 

	// Pre-Fit
	double sigmaGuess = (xHigh - xLow) / 6.0;
	TF1* f_pre = new TF1("f_pre", "gaus", xLow, xHigh);
	f_pre->SetParameters(yMax, xAtMax, sigmaGuess);
	hist->Fit(f_pre, "RQN"); 

	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 2.0 * sigma_pre; 
	double fitMax = mean_pre + 2.0 * sigma_pre; 

	// Safety check
	if (fitMin < xLow) fitMin = xLow;
	if (fitMax > xHigh) fitMax = xHigh;

	TF1* f_final = new TF1("f_final", "gaus", fitMin, fitMax);
	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	int status = hist->Fit(f_final, "RQNS+"); // + adds function to list

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.chi2ndf   = (f_final->GetNDF() > 0) ? f_final->GetChisquare() / f_final->GetNDF() : 0;
	result.success   = (status == 0) && (result.amplitude > 0);

	return result;
}

// Inset Pad (Log Scale)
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

// Draw Fit Line & Info Text
void DrawFitOnPad(TH1D* h, GaussFitResult res, std::string srcName, bool isInset = false) {
	if(!res.success) return;

	// 1. Fit Line (Red)
	TF1* f = new TF1(Form("fit_%s_%s_%d", h->GetName(), srcName.c_str(), isInset), "gaus", res.mean - 5*res.sigma, res.mean + 5*res.sigma);
	f->SetParameters(res.amplitude, res.mean, res.sigma);
	f->SetLineColor(kRed);
	f->SetLineWidth(3); // 굵게
	f->Draw("SAME");

	if (!isInset) {
		// 2. Legend
		TLegend *leg = new TLegend(0.60, 0.65, 0.88, 0.75);
		leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->SetTextFont(132); leg->SetTextSize(0.045);
		leg->AddEntry(h, "Data", "l");
		leg->AddEntry(f, srcName.c_str(), "l");
		leg->Draw();

		// 3. Stats
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132); 
		lat.SetTextSize(0.045); lat.SetTextColor(kRed); lat.SetTextAlign(33);
		lat.DrawLatex(0.88, 0.60, Form("#mu = %.1f #pm %.1f", res.mean, res.error));
		lat.DrawLatex(0.88, 0.55, Form("#chi^{2}/ndf = %.1f", res.chi2ndf));
	}
}

// =============================================================
// [4] Main Driver Function
// =============================================================
void DrawStep2(int run, int startSubrun, int endSubrun, double veto_cut_us = 150.0) {

	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	char run_str[100]; sprintf(run_str, "%06d", run);
	std::string src = GetSourceFromRun(run);

	loadFitRangeConfig("SourceFitRange.dat", src); 

	std::cout << "========== Drawing Step 2 : Run " << run << " (" << src << ") ==========\n";

	TString fileRawName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step1/step1_Run%s_Sub%d_%d.root", run_str, startSubrun, endSubrun);
	TString fileCleanName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step2/step2_Run%s_Sub%d_%d_Veto%.0f.root", run_str, startSubrun, endSubrun, veto_cut_us);

	TFile *fRaw = TFile::Open(fileRawName);
	TFile *fClean = TFile::Open(fileCleanName);

	if (!fRaw || !fClean) { std::cerr << "[ERROR] Missing files. check paths." << std::endl; return; }

	TTree *tRaw = (TTree*)fRaw->Get("T_Event");
	TTree *tClean = (TTree*)fClean->Get("Clean Event Data (Veto & Saturation Applied)");
	if(!tClean) tClean = (TTree*)fClean->Get("T_Event");

	// Event Selection Stats
	Long64_t nRaw = (tRaw) ? tRaw->GetEntries() : 0;
	Long64_t nClean = (tClean) ? tClean->GetEntries() : 0;
	double efficiency = (nRaw > 0) ? (double)nClean / nRaw * 100.0 : 0.0;

	EventID ch0, ch1;
	tClean->SetBranchAddress("ch0", &ch0);
	tClean->SetBranchAddress("ch1", &ch1);

	// --- 2. Histogram Init ---
	// (A) Main Run
	TH1D *hPed[2], *hTime[2], *hQ[2];
	TH1D *hTotQ = new TH1D("hTotQ", "Total Qsum (Clean);Charge [NPE];Entries", 200, 0, 4000);

	for(int i=0; i<2; ++i) {
		hPed[i]  = new TH1D(Form("Main_Ped_ch%d", i),  Form("Clean Pedestal Ch%d;ADC;Entries", i), 200, 100, 500);
		hTime[i] = new TH1D(Form("Main_Time_ch%d", i), Form("Clean Time Ch%d;Time (2ns / sample);Entries", i), 240, 0, 240);
		hQ[i]    = new TH1D(Form("Main_Q_ch%d", i),    Form("Clean Qsum Ch%d;NPE;Entries", i), 600, 0, 3000);
		simplestyle(hPed[i]); simplestyle(hTime[i]); simplestyle(hQ[i]);
	}
	simplestyle(hTotQ);

	// (B) Subrun Maps
	std::map<int, TH1D*> sub_Q0, sub_Q1, sub_TotQ;

	std::cout << "[INFO] Processing " << nClean << " clean events..." << std::endl;
	for(Long64_t i=0; i<nClean; ++i) {
		if(i % 100000 == 0) printf("Reading... %.1f%% \r", (double)i/nClean*100.0);
		std::cout.flush();

		tClean->GetEntry(i);

		hPed[0]->Fill(ch0._pedestal); hPed[1]->Fill(ch1._pedestal);
		hTime[0]->Fill(ch0._time);    hTime[1]->Fill(ch1._time);
		hQ[0]->Fill(ch0._qsum);       hQ[1]->Fill(ch1._qsum);

		double tot = 0;

		if(ch0._qsum > 0) tot += ch0._qsum;
		if(ch1._qsum > 0) tot += ch1._qsum;
		if(tot > 0) hTotQ->Fill(tot);

		int subID = ch0._subrun_id;

		if(sub_Q0.find(subID) == sub_Q0.end()) {

			sub_Q0[subID]   = new TH1D(Form("s%d_Q0", subID), "", 600, 0, 3000);
			sub_Q1[subID]   = new TH1D(Form("s%d_Q1", subID), "", 600, 0, 3000);
			sub_TotQ[subID] = new TH1D(Form("s%d_Tot", subID), "", 1000, 0, 5000);
			hist_label_format(sub_Q0[subID]); hist_label_format(sub_Q1[subID]); hist_label_format(sub_TotQ[subID]);
			simplestyle(sub_Q0[subID]); simplestyle(sub_Q1[subID]); simplestyle(sub_TotQ[subID]);
		}
		sub_Q0[subID]->Fill(ch0._qsum); 
		sub_Q1[subID]->Fill(ch1._qsum);
		if(tot > 0) sub_TotQ[subID]->Fill(tot);
	}
	std::cout << "\n[INFO] Data processing done." << std::endl;

	// =========================================================
	// [Phase 1] Main Summary (PNG) - 4x2 Layout
	// =========================================================
	TCanvas *cMain = new TCanvas("cMain", "Main Run Summary", 1600, 800);
	cMain->Divide(4, 2); 

	// Row 1: Pedestal & Time
	cMain->cd(1); hPed[0]->SetLineColor(kBlue); hPed[0]->Draw("HIST"); hPed[1]->SetLineColor(kRed); hPed[1]->Draw("SAME");
	cMain->cd(2); hTime[0]->SetLineColor(kBlue); hTime[0]->Draw("HIST"); hTime[1]->SetLineColor(kRed); hTime[1]->Draw("SAME");

	// Total Qsum (Fit & Inset)
	FitRange r = sourceFitRangeMap[src];
	TVirtualPad* p3 = cMain->cd(3); gPad->SetLogy(); hTotQ->Draw("HIST");
	DrawInsetPad(p3, hTotQ); // Inset
	p3->cd(); DrawFitOnPad(hTotQ, FinalFit(hTotQ, r.hqLow, r.hqHigh), src);

	// Event Selection Info
	cMain->cd(4);
	TLatex info; info.SetNDC(); info.SetTextFont(132); info.SetTextSize(0.05);
	info.DrawLatex(0.1, 0.85, "Event Selection");
	info.DrawLatex(0.1, 0.70, Form("Raw Events: %lld", nRaw));
	info.DrawLatex(0.1, 0.55, Form("Clean Events: %lld", nClean));
	info.DrawLatex(0.1, 0.40, Form("Efficiency: %.1f %%", efficiency));
	info.DrawLatex(0.1, 0.25, Form("Veto: %.0f #mus", veto_cut_us));

	// Row 2: Ch0, Ch1 Qsum
	TVirtualPad* p5 = cMain->cd(5); gPad->SetLogy(); hQ[0]->Draw("HIST");
	DrawInsetPad(p5, hQ[0]);
	p5->cd(); DrawFitOnPad(hQ[0], FinalFit(hQ[0], r.hqLow_ch[0], r.hqHigh_ch[0]), src);

	TVirtualPad* p6 = cMain->cd(6); gPad->SetLogy(); hQ[1]->Draw("HIST");
	DrawInsetPad(p6, hQ[1]);
	p6->cd(); DrawFitOnPad(hQ[1], FinalFit(hQ[1], r.hqLow_ch[1], r.hqHigh_ch[1]), src);

	// Empty pads or Extra Info
	cMain->cd(7); // Empty or Future usage
	cMain->cd(8); // Empty or Future usage

	cMain->SaveAs(Form("Step2_Summary_Run%s.png", run_str));
	std::cout << "[OUTPUT] Saved PNG." << std::endl;

	// =========================================================
	// [Phase 2] Subrun Check (PDF)
	// =========================================================
	TString outPdf = Form("Step2_SubrunCheck_Run%s.pdf", run_str);
	TCanvas *cSub = new TCanvas("cSub", "Subrun", 1200, 800);
	cSub->Divide(2, 2); 
	cSub->Print(outPdf + "[");

	for(auto const& [subID, hQ0] : sub_Q0) {
		TH1D* hQ1 = sub_Q1[subID];
		TH1D* hTot = sub_TotQ[subID];

		// 1. Ch0 Q
		TVirtualPad* s1 = cSub->cd(1); gPad->SetLogy(); 
		hQ0->SetTitle(Form("Subrun %d - Ch0 Qsum", subID)); hQ0->Draw("HIST");
		DrawInsetPad(s1, hQ0);
		s1->cd(); DrawFitOnPad(hQ0, FinalFit(hQ0, r.hqLow_ch[0], r.hqHigh_ch[0]), src);

		// 2. Ch1 Q
		TVirtualPad* s2 = cSub->cd(2); gPad->SetLogy(); 
		hQ1->SetTitle(Form("Subrun %d - Ch1 Qsum", subID)); hQ1->Draw("HIST");
		DrawInsetPad(s2, hQ1);
		s2->cd(); DrawFitOnPad(hQ1, FinalFit(hQ1, r.hqLow_ch[1], r.hqHigh_ch[1]), src);

		// 3. Total Q
		TVirtualPad* s3 = cSub->cd(3); gPad->SetLogy(); 
		hTot->SetTitle(Form("Subrun %d - Total Qsum", subID)); hTot->Draw("HIST");
		DrawInsetPad(s3, hTot);
		s3->cd(); DrawFitOnPad(hTot, FinalFit(hTot, r.hqLow, r.hqHigh), src);

		// 4. Info (Clear Pad before drawing)
		cSub->cd(4); gPad->Clear(); 
		info.DrawLatex(0.1, 0.8, Form("Subrun: %d", subID));
		info.DrawLatex(0.1, 0.6, Form("Events: %.0f", hTot->GetEntries()));
		info.DrawLatex(0.1, 0.4, Form("Run: %d (%s)", run, src.c_str()));

		cSub->Update();
		cSub->Print(outPdf);
	}
	cSub->Print(outPdf + "]");
	std::cout << "[OUTPUT] Saved PDF." << std::endl;

	fRaw->Close();
	fClean->Close();
}

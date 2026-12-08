#include "../Essential/PathCondition.h"
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLine.h>
#include <TLatex.h>
#include <iostream>
#include <cmath>

// Standard EventID structure from your pipeline
struct EventID_Correlation {
	Int_t    _event_num;
	Int_t    _subrun_id;
	Double_t _dt;         // Time since last muon (in microseconds)
	Bool_t   _saturate;
	Double_t _pedestal;
	Double_t _ped_dev;
	Double_t _ped_slope;
	Double_t _ped_range;
	Double_t _timestamp; 
	Double_t _time;
	Double_t _qsum;
	Double_t _adc;
	Double_t _max;
};

void TimeVsRatio(int run) {
	// Particle physics publication style settings
	gStyle->SetOptStat(0);
	gStyle->SetLabelFont(132, "XYZ");
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetTextFont(132);
	gStyle->SetPadRightMargin(0.15); // Allocate space for COLZ color palette

	char run_str[100]; 
	sprintf(run_str, "%06d", run);

	TString inputFileName = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
	TFile *fIn = TFile::Open(inputFileName, "READ");
	if (!fIn || fIn->IsZombie()) {
		std::cerr << "[ERROR] Cannot open input file: " << inputFileName << std::endl;
		return;
	}
	std::cout << "[INFO] Opened step1 file for Correlation Study: " << inputFileName << std::endl;

	TTree *tEvent = (TTree*)fIn->Get("T_Event");
	if (!tEvent) {
		std::cerr << "[ERROR] T_Event tree not found." << std::endl;
		fIn->Close();
		return;
	}

	EventID_Correlation ch0, ch1;
	tEvent->SetBranchAddress("ch0", &ch0);
	tEvent->SetBranchAddress("ch1", &ch1);

	// -------------------------------------------------------------------------
	// 📊 [2D HISTOGRAM CONFIGURATION]
	// X-axis: Ratio (Ch1 / Ch0) -> Range: 0.0 to 3.0 (200 Bins)
	// Y-axis: Time Difference (Ch0_time - Ch1_time) -> Range: -500 to +500 samples (500 Bins)
	// -------------------------------------------------------------------------
	TH2D *h2D_Corr = new TH2D("h2D_Corr", 
			"Correlation between Timing and Ratio;Ratio (NPE_{B}/NPE_{A});PMT_{A} - PMT_{B} Sample (2ns/sample)", 
			200, 0.0, 3.0, 
			500, -500, 500);

	Long64_t nEntries = tEvent->GetEntries();
	std::cout << "[INFO] Total entries to process: " << nEntries << std::endl;

	long long filled_events = 0;

	// Pure event loop with no artificial filters (No Threshold, No Veto cuts)
	for (Long64_t i = 0; i < nEntries; ++i) {
		tEvent->GetEntry(i);

		if (i % 1000 == 0) {
			std::cout << Form(">> Processing: %.1f %% \r", (double)i / nEntries * 100.0);
			std::cout.flush();
		}

		// Filter out corrupted hardware dummy time flags (fabs >= 900)
		if (std::fabs(ch0._time) >= 900.0 || std::fabs(ch1._time) >= 900.0) continue;

		// Require positive Qsum for 분모 to avoid NaN/Inf division errors
		if (ch0._qsum <= 0.0 || ch1._qsum <= 0.0) continue;

		// Calculate variables exactly matching your analysis definitions
		double ratio = ch1._qsum / ch0._qsum;
		double diff_sample = ch0._time - ch1._time; // T_A - T_B

		h2D_Corr->Fill(ratio, diff_sample);
		filled_events++;
	}
	std::cout << std::endl << "[INFO] Event loop completed. Plotting..." << std::endl;

	// Drawing configuration
	TCanvas *c2D = new TCanvas("c2D", "Correlation Study Canvas", 1100, 900);
	gPad->SetLogz(); // Z-axis log scale is critical for high-statistics scatter plots
	gPad->SetLeftMargin(0.15);
	gPad->SetBottomMargin(0.15);
	gPad->SetGridx();
	gPad->SetGridy();

	h2D_Corr->Draw("COLZ");

	// ─────────────── 물리적 가이드라인 추가 ───────────────
	// 1. 정상 이벤트의 타임 동기화 중심선 (Y = 0)
	TLine *line_zero = new TLine(0.0, 0.0, 3.0, 0.0);
	line_zero->SetLineColor(kRed);
	line_zero->SetLineWidth(2);
	line_zero->SetLineStyle(2); // Dashed line
	line_zero->Draw("SAME");

	// 2. 가짜 프리-트리거가 발생하는 대략적인 예상 경계구역 표시선 (예: Y = +100 및 Y = -100)
	TLine *line_top = new TLine(0.0, 100.0, 3.0, 100.0);
	line_top->SetLineColor(kMagenta);
	line_top->SetLineWidth(1);
	line_top->SetLineStyle(3);
	line_top->Draw("SAME");

	TLine *line_bot = new TLine(0.0, -100.0, 3.0, -100.0);
	line_bot->SetLineColor(kMagenta);
	line_bot->SetLineWidth(1);
	line_bot->SetLineStyle(3);
	line_bot->Draw("SAME");

	// Metadata labels
	TLatex lat;
	lat.SetNDC();
	lat.SetTextFont(132);
	lat.SetTextSize(0.035);
	lat.SetTextColor(kWhite); // White text looks clearer on a dark COLZ background
	lat.DrawLatex(0.18, 0.85, Form("Run Number: %s", run_str));
	lat.DrawLatex(0.18, 0.81, Form("Plotted Events: %lld", filled_events));

	TString outputPdfName = Form(SAMPLE_DIR "Results_Step2/TimeDiff_Vs_Ratio_Run%s.pdf", run_str);
	c2D->SaveAs(outputPdfName);
	std::cout << "[OUTPUT] 2D Correlation plot successfully saved to: " << outputPdfName << std::endl;

	delete h2D_Corr;
	delete line_zero;
	delete line_top;
	delete line_bot;
	delete c2D;
	fIn->Close();
}

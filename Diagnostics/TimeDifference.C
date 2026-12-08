#include "../Essential/PathCondition.h"
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <iostream>
#include <cmath>

struct EventID_MuonStudy {
	Int_t    _event_num;
	Int_t    _subrun_id;
	Double_t _dt;        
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

void TimeDifference(int run, double muon_window_us = 150.0) {
	gStyle->SetOptStat(0);
	gStyle->SetLabelFont(132, "XYZ");
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetTextFont(132);

	char run_str[100]; 
	sprintf(run_str, "%06d", run);

	TString inputFileName = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
	TFile *fIn = TFile::Open(inputFileName, "READ");
	if (!fIn || fIn->IsZombie()) {
		std::cerr << "[ERROR] Cannot open input file: " << inputFileName << std::endl;
		return;
	}
	std::cout << "[INFO] Opened step1 file for Clean signal study: " << inputFileName << std::endl;

	TTree *tEvent = (TTree*)fIn->Get("T_Event");
	if (!tEvent) {
		std::cerr << "[ERROR] T_Event tree not found." << std::endl;
		fIn->Close();
		return;
	}

	EventID_MuonStudy ch0, ch1;
	tEvent->SetBranchAddress("ch0", &ch0);
	tEvent->SetBranchAddress("ch1", &ch1);

	TH1D *hTimeGap_All = new TH1D("hTimeGap_All", "Time difference PMT_{A} - PMT_{B};Sample (2ns/sample);Entries", 500, -500, 500);
	hTimeGap_All->SetLineColor(kBlack);
	hTimeGap_All->SetLineWidth(2);

	TH1D *hTimeGap_Clean = new TH1D("hTimeGap_Clean", "Clean Events (Veto Applied)", 500, -500, 500);
	hTimeGap_Clean->SetLineColor(kRed);
	hTimeGap_Clean->SetLineWidth(2);
	hTimeGap_Clean->SetFillColorAlpha(kRed, 0.25); // Light red fill for clean visual comparison

	Long64_t nEntries = tEvent->GetEntries();

	for (Long64_t i = 0; i < nEntries; ++i) {
		tEvent->GetEntry(i);

		if (i % 1000 == 0) {
			std::cout << Form(">> Analyzing Data: %.1f %% \r", (double)i / nEntries * 100.0);
			std::cout.flush();
		}

		if (std::fabs(ch0._time) >= 900.0 || std::fabs(ch1._time) >= 900.0) continue;

		double diff_sample = ch0._time - ch1._time;

		hTimeGap_All->Fill(diff_sample);

		if (ch0._dt > muon_window_us) {
			hTimeGap_Clean->Fill(diff_sample);
		}
	}
	std::cout << std::endl << "[INFO] Event loop completed. Starting Fit..." << std::endl;

	TCanvas *cOverlay = new TCanvas("cOverlay", "Clean Signal Study", 1000, 800);
	gPad->SetLogy(); 
	gPad->SetLeftMargin(0.15);
	gPad->SetBottomMargin(0.15);

	hTimeGap_All->Draw("HIST");
//	hTimeGap_Clean->Draw("SAME HIST");

	double fitMin = -50.0;
	double fitMax =  50.0;

	TF1 *f_all = new TF1("f_all", "gaus(0) + pol0(3)", fitMin, fitMax);
	//f_all->SetLineColor(kGray+3);
	f_all->SetLineWidth(2);
	f_all->SetLineStyle(2); 

	double max_all = hTimeGap_All->GetMaximum();
	f_all->SetParameters(max_all, 0.0, 5.0, max_all * 0.01);
	f_all->SetParLimits(2, 0.5, 30.0);
	hTimeGap_All->Fit(f_all, "RQN"); 
	f_all->Draw("SAME");

	TF1 *f_clean = new TF1("f_clean", "gaus(0) + pol0(3)", fitMin, fitMax);
	f_clean->SetLineColor(kRed+2);
	f_clean->SetLineWidth(2);

	double max_clean = hTimeGap_Clean->GetMaximum();
	f_clean->SetParameters(max_clean, 0.0, 5.0, max_clean * 0.01);
	f_clean->SetParLimits(2, 0.5, 30.0);
	hTimeGap_Clean->Fit(f_clean, "RQN");
//	f_clean->Draw("SAME");

	TLegend *leg = new TLegend(0.60, 0.72, 0.88, 0.88);
	leg->SetBorderSize(0);
	leg->SetFillStyle(0);
	leg->SetTextFont(132);
	leg->SetTextSize(0.03);
	leg->AddEntry(hTimeGap_All, "Raw Data", "l");
	leg->AddEntry(f_all, "Raw Data Fit", "l");
//	leg->AddEntry(hTimeGap_Clean, Form("Cut Data (%.0f #mus Veto)", muon_window_us), "f");
//	leg->AddEntry(f_clean, "Cut Data Fit", "l");
	leg->Draw();

	TLatex lat;
	lat.SetNDC();
	lat.SetTextFont(132);
	lat.SetTextSize(0.03);

	lat.SetTextColor(kBlack);
	lat.DrawLatex(0.18, 0.45, Form("Run Number: %s", run_str));
	lat.DrawLatex(0.18, 0.40, Form("Total Entries: %.0f", hTimeGap_All->GetEntries()));
//	lat.DrawLatex(0.18, 0.35, Form("Cut Entries: %.0f", hTimeGap_Clean->GetEntries()));

	lat.SetTextColor(kGray+3);
	lat.DrawLatex(0.65, 0.65, Form("Raw #mu: %.2f sample", f_all->GetParameter(1)));
	lat.DrawLatex(0.65, 0.61, Form("Raw #sigma: %.2f sample", f_all->GetParameter(2)));

	lat.SetTextColor(kRed+1);
//	lat.DrawLatex(0.65, 0.54, Form("Cut #mu: %.2f sample", f_clean->GetParameter(1)));
//	lat.DrawLatex(0.65, 0.50, Form("Cut #sigma: %.2f sample)", f_clean->GetParameter(2)));

	TString outputPdfName = Form("./SampleFiles/Results_Step2/TimeDiff_Run%s.pdf", run_str);
	cOverlay->SaveAs(outputPdfName);

	delete hTimeGap_All;
	delete hTimeGap_Clean;
	delete f_all;
	delete f_clean;
	delete leg;
	delete cOverlay;
	fIn->Close();
}

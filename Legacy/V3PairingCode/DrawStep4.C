#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include <iostream>

struct PairedEvent {
	int    _event_num;
	int    _subrun_id;
	double _time_diff;
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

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

void DrawStep4(int run) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetPalette(kBird);

	char run_str[100]; sprintf(run_str, "%06d", run);

	// [경로 수정] AnalysisStep4 출력 경로와 일치시킴
	// AnalysisStep4는 결과를 Step3 폴더 안에 step4_Run...으로 저장했습니다.
	TString fname = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step3/step4_Run%s.root", run_str);

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { 
		std::cout << "[ERROR] File not found: " << fname << std::endl; 
		std::cout << "Please run AnalysisStep4.C first." << std::endl;
		return; 
	}

	TTree *t = (TTree*)f->Get("T_IBD"); // Tree 이름 확인 (AnalysisStep4에서 T_IBD로 저장함)
	if (!t) t = (TTree*)f->Get("T_Paired"); // 혹시 모를 호환성

	PairedEvent p;
	t->SetBranchAddress("pair", &p);

	// Histograms
	TH1D *hDt = new TH1D("hDt", "Time Interval (Final);Time [#mus];Entries", 30, 0, 30);
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Energy (Final);Charge [NPE];Entries", 50, 0, 6000);
	TH1D *hDelay = new TH1D("hDelay", "Delayed Energy (Final);Charge [NPE];Entries", 50, 0, 8000);
	TH2D *h2D = new TH2D("h2D", "Delayed vs Prompt (Final);Prompt [NPE];Delayed [NPE]", 80, 0, 6000, 80, 0, 8000);

	simplestyle(hDt); simplestyle(hPrompt); simplestyle(hDelay);
	h2D->SetStats(0);

	Long64_t N = t->GetEntries();
	std::cout << "[INFO] Drawing " << N << " Final IBD candidates..." << std::endl;

	for(Long64_t i=0; i<N; i++){
		t->GetEntry(i);
		hDt->Fill(p._time_diff);
		hPrompt->Fill(p._prompt_qsum);
		hDelay->Fill(p._delayed_qsum);
		h2D->Fill(p._prompt_qsum, p._delayed_qsum);
	}

	TCanvas *c1 = new TCanvas("cFinal", "Final IBD Selection", 1200, 800);
	c1->Divide(2, 2);

	// 1. Time
	c1->cd(1); hDt->SetLineColor(kBlack); hDt->Draw("HIST");

	// 2. 2D
	c1->cd(2); gPad->SetRightMargin(0.12); h2D->Draw("COLZ");
	TBox *box = new TBox(560, 2240, 5600, 5600); box->SetFillStyle(0); box->SetLineColor(kRed); box->SetLineWidth(2); box->Draw();

	// 3. Delayed
	c1->cd(3); hDelay->SetLineColor(kRed); hDelay->Draw("HIST");
	TLatex lat; lat.SetNDC(); lat.SetTextColor(kRed); lat.SetTextSize(0.05);
	lat.DrawLatex(0.5, 0.8, "Delayed (n-Gd)");

	// 4. Prompt
	c1->cd(4); hPrompt->SetLineColor(kBlue); hPrompt->Draw("HIST");
	lat.SetTextColor(kBlue); lat.DrawLatex(0.5, 0.8, "Prompt (Clean)");

	c1->SaveAs(Form("Step4_Final_Run%s.png", run_str));
	std::cout << "[OUTPUT] Saved PNG." << std::endl;
}

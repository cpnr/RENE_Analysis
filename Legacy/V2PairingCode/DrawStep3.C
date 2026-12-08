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

// 구조체 정의
struct PairedEvent {
	int    _event_num;
	int    _subrun_id;
	double _time_diff;
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

// 스타일 함수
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

void DrawStep3(int run, int startSubrun, int endSubrun) {
	// --- 설정 ---
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetPalette(kBird);

	char run_str[100]; sprintf(run_str, "%06d", run);

	// Fast 버전 파일 읽기
	TString fname = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step3/Paired_Run%s_Sub%d_%d.root", run_str, startSubrun, endSubrun);

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { 
		std::cout << "[ERROR] File not found: " << fname << std::endl; 
		std::cout << "Make sure you ran AnalysisStep3_Fast.cc first!" << std::endl;
		return; 
	}

	TTree *t = (TTree*)f->Get("T_Paired");
	PairedEvent p;
	t->SetBranchAddress("pair", &p);

	// --- 히스토그램 생성 ---
	// 1. Time Interval (1 ~ 30 us)
	TH1D *hDt = new TH1D("hDt", "Time Interval;Time [#mus];Entries", 70, 0, 35);

	// 2. Prompt Energy (1 ~ 10 MeV -> 560 ~ 5600 NPE)
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Energy;Charge [NPE];Entries", 100, 0, 7000);

	// 3. Delayed Energy (4 ~ 10 MeV -> 2240 ~ 5600 NPE)
	TH1D *hDelay = new TH1D("hDelay", "Delayed Energy;Charge [NPE];Entries", 100, 0, 7000);

	// 4. 2D Correlation
	TH2D *h2D = new TH2D("h2D", "Delayed vs Prompt;Prompt [NPE];Delayed [NPE]", 100, 0, 7000, 100, 0, 7000);

	simplestyle(hDt); simplestyle(hPrompt); simplestyle(hDelay);
	h2D->SetStats(0); 
	h2D->GetXaxis()->SetLabelSize(0.05); h2D->GetYaxis()->SetLabelSize(0.05);

	// --- 채우기 ---
	Long64_t N = t->GetEntries();
	std::cout << "[INFO] Drawing " << N << " paired candidates..." << std::endl;

	for(Long64_t i=0; i<N; i++){
		t->GetEntry(i);
		hDt->Fill(p._time_diff);
		hPrompt->Fill(p._prompt_qsum);
		hDelay->Fill(p._delayed_qsum);
		h2D->Fill(p._prompt_qsum, p._delayed_qsum);
	}

	// --- 그리기 ---
	TCanvas *c1 = new TCanvas("cFast", "Fast Pairing Result", 1200, 800);
	c1->Divide(2, 2);

	// Pad 1: Time
	c1->cd(1); 
	hDt->SetLineColor(kBlack); hDt->Draw("HIST");
	// 컷 라인 표시
	TLine *lT1 = new TLine(1, 0, 1, hDt->GetMaximum()); lT1->SetLineStyle(2); lT1->SetLineColor(kRed); lT1->Draw();
	TLine *lT2 = new TLine(30, 0, 30, hDt->GetMaximum()); lT2->SetLineStyle(2); lT2->SetLineColor(kRed); lT2->Draw();

	// Pad 2: 2D
	c1->cd(2); gPad->SetRightMargin(0.12);
	h2D->Draw("COLZ");
	// Selection Box (560=1MeV, 2240=4MeV, 5600=10MeV)
	TBox *box = new TBox(560, 2240, 5600, 5600);
	box->SetFillStyle(0); box->SetLineColor(kRed); box->SetLineWidth(3); box->Draw();
	TLatex lat; lat.SetNDC(); lat.SetTextColor(kRed); lat.SetTextSize(0.05);
	lat.DrawLatex(0.2, 0.85, "Selection Region");

	// Pad 3: Delayed
	c1->cd(3); 
	hDelay->SetLineColor(kRed); hDelay->Draw("HIST");
	// n-Gd Peak Line (approx 8MeV ~ 4480 NPE)
	TLine *lGd = new TLine(4480, 0, 4480, hDelay->GetMaximum()); 
	lGd->SetLineStyle(2); lGd->SetLineColor(kBlue); lGd->Draw();
	lat.SetTextColor(kRed); lat.DrawLatex(0.5, 0.85, "Delayed (n-Gd)");

	// Pad 4: Prompt
	c1->cd(4); 
	hPrompt->SetLineColor(kBlue); hPrompt->Draw("HIST");
	lat.SetTextColor(kBlue); lat.DrawLatex(0.5, 0.85, "Prompt Candidate");

	c1->SaveAs(Form("Step3_Result_Run%s_Fast.png", run_str));
	std::cout << "[OUTPUT] Saved " << Form("Step3_Result_Run%s_Fast.png", run_str) << std::endl;
}

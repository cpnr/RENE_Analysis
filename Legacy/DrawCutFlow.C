// DrawCutFlow.C
// Fig 6.5 스타일: 누적 컷 단계별 Prompt 에너지 스펙트럼 (log-y 오버레이)
//   No cut (Raw)  : Step1 모든 이벤트            (T_Event, ch0+ch1 qsum)
//   Muon Veto     : muon veto 통과 이벤트         (윈도우 밖 & muon 아님)
//   IBD pairing   : 페어링된 prompt(S1)           (Step3 T_Paired)
//   Trig. Veto    : 멀티플리시티/고립도 통과 prompt (Step4 T_IBD)
//
// 사용법: root -l 'DrawCutFlow.C(4221)'
//         root -l 'DrawCutFlow.C(4221, 150.0)'   // veto window 지정

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "./src/AnalysisCondition.h"
#include <iostream>

static void styleH(TH1 *h, Color_t col) {
	h->SetStats(0); h->SetLineWidth(2); h->SetLineColor(col);
	h->GetXaxis()->SetTitleFont(132); h->GetYaxis()->SetTitleFont(132);
	h->GetXaxis()->SetLabelFont(132); h->GetYaxis()->SetLabelFont(132);
	h->GetXaxis()->SetTitleSize(0.045); h->GetYaxis()->SetTitleSize(0.045);
	h->GetXaxis()->SetLabelSize(0.04);  h->GetYaxis()->SetLabelSize(0.04);
}

void DrawCutFlow(int run, double veto_cut_us = 150.0) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dir = "/scratch/junkyo/SampleFiles/";

	TFile *f1 = TFile::Open(Form("%sStep1/step1_Run%s.root", dir.Data(), run_str));
	TFile *f3 = TFile::Open(Form("%sStep3/step3_Run%s.root", dir.Data(), run_str));
	TFile *f4 = TFile::Open(Form("%sStep3/step4_Run%s.root", dir.Data(), run_str));
	if (!f1 || f1->IsZombie()) { std::cout << "[ERROR] step1 missing." << std::endl; return; }
	if (!f3 || f3->IsZombie()) { std::cout << "[ERROR] step3 missing." << std::endl; return; }
	if (!f4 || f4->IsZombie()) { std::cout << "[ERROR] step4 missing." << std::endl; return; }

	// ------------------------------------------------------------------
	// 히스토그램 (prompt energy, log-y)
	// ------------------------------------------------------------------
	const double eMax = 12.0; const int eN = 120;   // 0.1 MeV/bin
	TH1D *hNo   = new TH1D("hNo",   ";Prompt Energy [MeV];Entries", eN, 0, eMax);
	TH1D *hMu   = new TH1D("hMu",   ";Prompt Energy [MeV];Entries", eN, 0, eMax);
	TH1D *hPair = new TH1D("hPair", ";Prompt Energy [MeV];Entries", eN, 0, eMax);
	TH1D *hTrig = new TH1D("hTrig", ";Prompt Energy [MeV];Entries", eN, 0, eMax);

	// ------------------------------------------------------------------
	// (1)(2) Step1: No-cut + Muon-Veto
	// ------------------------------------------------------------------
	TTree *t1 = (TTree*)f1->Get("T_Event");
	EventID ch0, ch1;
	t1->SetBranchAddress("ch0", &ch0);
	t1->SetBranchAddress("ch1", &ch1);
	Long64_t n1 = t1->GetEntries();
	for (Long64_t i = 0; i < n1; i++) {
		t1->GetEntry(i);
		double q0 = (ch0._qsum > 0) ? ch0._qsum : 0;
		double q1 = (ch1._qsum > 0) ? ch1._qsum : 0;
		double promptMeV = (q0 + q1) / _NPE_MEV;

		hNo->Fill(promptMeV);   // No cut
		// Muon veto 통과: muon 자신 아님 & veto 윈도우 밖
		bool inVeto = ch0._is_muon || (ch0._dt >= 0 && ch0._dt < veto_cut_us);
		if (!inVeto) hMu->Fill(promptMeV);
	}

	// ------------------------------------------------------------------
	// (3) Step3: IBD pairing prompt
	// ------------------------------------------------------------------
	TTree *t3 = (TTree*)f3->Get("T_Paired");
	IBD_Pair p;
	t3->SetBranchAddress("pair", &p);
	Long64_t n3 = t3->GetEntries();
	for (Long64_t i = 0; i < n3; i++) { t3->GetEntry(i); hPair->Fill(p._s1_energy / _NPE_MEV); }

	// ------------------------------------------------------------------
	// (4) Step4: + Trigger/Multiplicity veto prompt
	// ------------------------------------------------------------------
	TTree *t4 = (TTree*)f4->Get("T_IBD");
	t4->SetBranchAddress("pair", &p);
	Long64_t n4 = t4->GetEntries();
	for (Long64_t i = 0; i < n4; i++) { t4->GetEntry(i); hTrig->Fill(p._s1_energy / _NPE_MEV); }

	// ------------------------------------------------------------------
	// 스타일 & 그리기
	// ------------------------------------------------------------------
	styleH(hNo,   kBlack);
	styleH(hMu,   kRed+1);
	styleH(hPair, kBlue+1);
	styleH(hTrig, kMagenta+1);

	TCanvas *c = new TCanvas("cCutFlow", Form("Run %s | Prompt Cut Flow", run_str), 900, 750);
	c->cd(); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);

	hNo->SetTitle(Form("Run %s  |  Prompt Energy (cut flow)", run_str));
	hNo->SetMinimum(1);
	hNo->SetMaximum(hNo->GetMaximum() * 5);
	hNo->Draw("HIST");
	hMu->Draw("HIST SAME");
	hPair->Draw("HIST SAME");
	hTrig->Draw("HIST SAME");

	// Ambient gamma 영역 (0.5 ~ 3.5 MeV) 표시
	double ambLo = 0.5, ambHi = 3.5;
	for (double x : {ambLo, ambHi}) {
		TLine *l = new TLine(x, 1, x, hNo->GetMaximum());
		l->SetLineColor(kCyan+1); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
	}
	{
		TLatex t; t.SetTextFont(132); t.SetTextColor(kCyan+2); t.SetTextSize(0.035);
		t.DrawLatex((ambLo + ambHi) / 2.0 - 0.9, 2, "Ambient #gamma s");
	}

	TLegend *leg = new TLegend(0.58, 0.70, 0.88, 0.88);
	leg->SetTextFont(132); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.04);
	leg->AddEntry(hNo,   "No cut",      "l");
	leg->AddEntry(hMu,   "Muon Veto",   "l");
	leg->AddEntry(hPair, "IBD pairing", "l");
	leg->AddEntry(hTrig, "Trig. Veto",  "l");
	leg->Draw();

	TString png = Form("CutFlow_Prompt_Run%s.png", run_str);
	c->SaveAs(png);

	// ------------------------------------------------------------------
	// 콘솔 요약
	// ------------------------------------------------------------------
	std::cout << "\n=================================================" << std::endl;
	std::cout << "  Prompt Cut Flow  |  Run " << run_str << std::endl;
	std::cout << "-------------------------------------------------" << std::endl;
	std::cout << Form("  No cut       : %10.0f", hNo->Integral())   << std::endl;
	std::cout << Form("  Muon Veto    : %10.0f", hMu->Integral())   << std::endl;
	std::cout << Form("  IBD pairing  : %10.0f", hPair->Integral()) << std::endl;
	std::cout << Form("  Trig. Veto   : %10.0f", hTrig->Integral()) << std::endl;
	std::cout << "-------------------------------------------------" << std::endl;
	std::cout << "  Saved: " << png << std::endl;
	std::cout << "=================================================\n" << std::endl;
}

// ShowPairs.C
// 페어링된 쌍(prompt-delayed)을 표로 출력하고,
// Prompt(S1) / Delayed(S2) 신호를 각각의 컷 조건과 함께 그린다.
//
// 사용법:
//   root -l 'ShowPairs.C(4221)'              // step4(T_IBD, 멀티플리시티 적용) 기본
//   root -l 'ShowPairs.C(4221, 50, false)'   // step3(T_Paired, 페어링만) 사용, 50개 출력
//
//   useStep4=true  -> Step3/step4_RunXXXXXX.root 의 T_IBD
//   useStep4=false -> Step3/step3_RunXXXXXX.root 의 T_Paired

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
	h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
	h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045);
}

// 컷 윈도우 양 끝에 점선을 긋고 라벨을 단다
static void drawWindow(double lo, double hi, double ymax, Color_t col, const char* label) {
	for (double x : {lo, hi}) {
		TLine *l = new TLine(x, 0, x, ymax * 0.92);
		l->SetLineColor(col); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
	}
	TLatex t; t.SetTextFont(132); t.SetTextColor(col); t.SetTextSize(0.04);
	t.DrawLatex((lo + hi) / 2.0 * 0.85, ymax * 0.96, label);
}

void ShowPairs(int run, int nPrint = 40, bool useStep4 = true) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);

	char run_str[100]; sprintf(run_str, "%06d", run);

	TString fname = useStep4
		? Form("/scratch/junkyo/SampleFiles/Step3/step4_Run%s.root", run_str)
		: Form("/scratch/junkyo/SampleFiles/Step3/step3_Run%s.root", run_str);
	TString treeName = useStep4 ? "T_IBD" : "T_Paired";

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { std::cout << "[ERROR] file not found: " << fname << std::endl; return; }

	TTree *t = (TTree*)f->Get(treeName);
	if (!t) { std::cout << "[ERROR] tree " << treeName << " missing." << std::endl; return; }

	IBD_Pair p;
	t->SetBranchAddress("pair", &p);
	Long64_t N = t->GetEntries();

	// -------------------------------------------------------------------------
	// 1. 적용 중인 컷 조건 출력
	// -------------------------------------------------------------------------
	std::cout << "\n=====================================================================" << std::endl;
	std::cout << "  ShowPairs : Run " << run_str << "  |  tree = " << treeName
	          << "  (" << (useStep4 ? "Step4: Multiplicity applied" : "Step3: Pairing only") << ")" << std::endl;
	std::cout << "---------------------------------------------------------------------" << std::endl;
	std::cout << Form("  Prompt  (S1) cut : %.1f ~ %.1f MeV   (%.0f ~ %.0f NPE)",
	                  S1_E_MIN_MEV, S1_E_MAX_MEV, S1_MIN_NPE, S1_MAX_NPE) << std::endl;
	std::cout << Form("  Delayed (S2) cut : %.1f ~ %.1f MeV  (%.0f ~ %.0f NPE)  [n-Gd]",
	                  S2_E_MIN_MEV, S2_E_MAX_MEV, S2_MIN_NPE, S2_MAX_NPE) << std::endl;
	std::cout << Form("  Coincidence dt   : %.1f ~ %.1f us", DT_MIN_US, DT_MAX_US) << std::endl;
	std::cout << "=====================================================================" << std::endl;

	// -------------------------------------------------------------------------
	// 2. 매칭된 쌍 표 출력
	// -------------------------------------------------------------------------
	std::cout << "\n  Matched pairs (showing first " << (N < nPrint ? N : nPrint)
	          << " of " << N << "):" << std::endl;
	std::cout << "  ------------------------------------------------------------------" << std::endl;
	std::cout << "    #   S1_evt  subrun     dt[us]   Prompt[MeV]  Delayed[MeV]   Tot[MeV]" << std::endl;
	std::cout << "  ------------------------------------------------------------------" << std::endl;

	for (Long64_t i = 0; i < N && i < nPrint; i++) {
		t->GetEntry(i);
		double s1MeV  = p._s1_energy / _NPE_MEV;
		double s2MeV  = p._s2_energy / _NPE_MEV;
		double totMeV = p._total_energy / _NPE_MEV;
		printf("  %4lld  %7d  %6d  %10.3f   %10.3f   %11.3f  %9.3f\n",
		       i, p._s1_evt_num, p._s1_subrun, p._dt_coinc, s1MeV, s2MeV, totMeV);
	}
	std::cout << "  ------------------------------------------------------------------" << std::endl;
	std::cout << "  Total matched pairs : " << N << std::endl;

	// -------------------------------------------------------------------------
	// 3. Prompt / Delayed 히스토그램 채우기
	// -------------------------------------------------------------------------
	double eMax = 13.0; int eN = 260;   // 0.05 MeV/bin
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Signal (S1);Energy [MeV];Entries", eN, 0, eMax);
	TH1D *hDelay  = new TH1D("hDelay",  "Delayed Signal (S2);Energy [MeV];Entries", eN, 0, eMax);

	for (Long64_t i = 0; i < N; i++) {
		t->GetEntry(i);
		hPrompt->Fill(p._s1_energy / _NPE_MEV);
		hDelay ->Fill(p._s2_energy / _NPE_MEV);
	}
	styleH(hPrompt, kBlue+1);
	styleH(hDelay,  kRed+1);

	// -------------------------------------------------------------------------
	// 4. 그리기 (좌: Prompt, 우: Delayed, 컷 윈도우 점선 표시)
	// -------------------------------------------------------------------------
	TCanvas *c = new TCanvas("cPairs", Form("Run %s | Prompt & Delayed", run_str), 1400, 600);
	c->Divide(2, 1);

	c->cd(1); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hPrompt->SetMaximum(hPrompt->GetMaximum() * 1.25);
	hPrompt->Draw("HIST");
	drawWindow(S1_E_MIN_MEV, S1_E_MAX_MEV, hPrompt->GetMaximum(), kGreen+2,
	           Form("S1 cut %.0f-%.0f MeV", S1_E_MIN_MEV, S1_E_MAX_MEV));
	{
		TLatex l; l.SetNDC(); l.SetTextFont(132); l.SetTextColor(kBlue+1); l.SetTextSize(0.045);
		l.DrawLatex(0.55, 0.80, Form("Prompt (N=%lld)", N));
	}

	c->cd(2); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hDelay->SetMaximum(hDelay->GetMaximum() * 1.25);
	hDelay->Draw("HIST");
	drawWindow(S2_E_MIN_MEV, S2_E_MAX_MEV, hDelay->GetMaximum(), kGreen+2,
	           Form("S2 cut %.0f-%.0f MeV", S2_E_MIN_MEV, S2_E_MAX_MEV));
	{
		TLatex l; l.SetNDC(); l.SetTextFont(132); l.SetTextColor(kRed+1); l.SetTextSize(0.045);
		l.DrawLatex(0.55, 0.80, "Delayed (n-Gd)");
	}

	TString png = Form("ShowPairs_Run%s_%s.png", run_str, treeName.Data());
	c->SaveAs(png);
	std::cout << "\n  [OUTPUT] " << png << "\n" << std::endl;
}

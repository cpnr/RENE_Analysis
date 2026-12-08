// DiagPrompt.C
// Decide whether structure (dips) in the paired Prompt spectrum is REAL
// (ambient singles / natural radioactivity) or a PAIRING ARTIFACT.
//
//   Compares, area-normalized and overlaid:
//     (1) raw singles      : every Step2 clean event in the S1 window
//                            -> NO pairing logic at all (ground truth)
//     (2) paired prompt    : S1 energy of clean coincidence pairs
//     (3) accidental prompt: S1 energy of off-window pairs (same pairing logic)
//
//   Reading:
//     dip present in (1) raw singles too      -> REAL (physics), not artifact
//     dip only in (2)/(3), absent in singles  -> PAIRING ARTIFACT
//
// Usage:  root -l -b -q 'DiagPrompt.C(4237, CH_NH)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void DiagPrompt(int run, int channel = CH_NH, double veto_cut_us = 150.0) {
	gStyle->SetOptStat(0);
	char run_str[100]; sprintf(run_str, "%06d", run);
	SetChannel((Channel)channel);
	TString chTag = ChannelTag((Channel)channel);

	TChain *t = OpenStep2Clean(run_str, veto_cut_us);
	if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
	double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
	std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
	delete t;
	std::sort(ev.begin(), ev.end());

	const int nb = 60; const double eLo = 0, eHi = 12;   // 0.2 MeV/bin
	TH1D *hSing = new TH1D("hSing", Form("Prompt diagnostic  Run %s %s;Prompt Energy [MeV];norm.", run_str, chTag.Data()), nb, eLo, eHi);
	TH1D *hProm = new TH1D("hProm", "", nb, eLo, eHi);
	TH1D *hAcci = new TH1D("hAcci", "", nb, eLo, eHi);

	// (1) raw singles in the S1 window  (NO pairing)
	for (const auto& e : ev)
		if (e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE)
			hSing->Fill(e._pe_sum / _NPE_MEV);

	// (2)+(3) pairing (same logic as RunBothChannels)
	for (size_t i = 1; i + 2 < ev.size(); ) {
		const auto& s1 = ev[i];
		const auto& s2 = ev[i+1];
		bool is_clean = false, is_acci = false;
		if (s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE &&
		    s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE) {
			double dt = s2._t_us - s1._t_us;
			if      (dt >= DT_MIN_US  && dt <= DT_MAX_US)              is_clean = true;
			else if (dt >= DT_ACCI_US && dt <= DT_ACCI_US + DT_MAX_US) is_acci  = true;
		}
		if (is_clean || is_acci) {
			if (is_clean) hProm->Fill(s1._pe_sum / _NPE_MEV);
			if (is_acci)  hAcci->Fill(s1._pe_sum / _NPE_MEV);
			i += 3;
		} else i += 1;
	}

	// area-normalize all three to unit integral for shape comparison
	auto norm = [](TH1D* h){ double a = h->Integral(); if (a > 0) h->Scale(1.0 / a); };
	norm(hSing); norm(hProm); norm(hAcci);

	hSing->SetLineColor(kBlack);  hSing->SetLineWidth(2);
	hProm->SetLineColor(kRed+1);  hProm->SetLineWidth(2);
	hAcci->SetLineColor(kOrange+7); hAcci->SetLineWidth(2); hAcci->SetLineStyle(2);

	TCanvas *c = new TCanvas("cDiag", "Prompt diagnostic", 900, 650);
	double ymax = std::max({hSing->GetMaximum(), hProm->GetMaximum(), hAcci->GetMaximum()}) * 1.25;
	hSing->SetMaximum(ymax); hSing->SetMinimum(0);
	hSing->Draw("HIST");
	hProm->Draw("HIST SAME");
	hAcci->Draw("HIST SAME");

	TLegend *leg = new TLegend(0.55, 0.70, 0.88, 0.88);
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->AddEntry(hSing, "Raw singles (no pairing)", "l");
	leg->AddEntry(hProm, "Paired prompt (clean)", "l");
	leg->AddEntry(hAcci, "Paired prompt (accidental)", "l");
	leg->Draw();

	c->SaveAs(Form(RESULT_DIR "DiagPrompt_Run%s%s.pdf", run_str, chTag.Data()));
	std::cout << "\n[OUTPUT] DiagPrompt_Run" << run_str << chTag.Data() << ".pdf\n";
	std::cout << "  Read: if a dip appears in 'Raw singles' too -> physics (natural radioactivity).\n";
	std::cout << "        if only in paired prompt, not in singles -> pairing artifact.\n" << std::endl;
}

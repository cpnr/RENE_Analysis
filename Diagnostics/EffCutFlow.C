// EffCutFlow.C
// Measure SIGNAL EFFICIENCY of each delayed-side cut using AmBe neutron captures.
//
//   Stages (delayed energy spectrum), loading Step2 once:
//     (0) coincidence  : prompt in S1, dt in [DT_MIN,DT_MAX], delayed ANY energy
//                        -> the full capture peak (denominator)
//     (1) + E window   : delayed in [S2_MIN,S2_MAX]            -> eps_E
//     (2) + multiplicity: ISO_PRE / ISO_POST isolation          -> eps_mult
//
//   eps_T (dt-window) is read from the capture-time tau separately.
//   Prints an efficiency table and overlays the three stages + marks the window.
//
// Usage:  root -l -b -q 'EffCutFlow.C(4221, CH_NGD)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void EffCutFlow(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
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
	TH1D *hCoinc = new TH1D("hCoinc", Form("Delayed eff cut-flow  Run %s %s;Delayed Energy [MeV];Events", run_str, chTag.Data()), nb, eLo, eHi);
	TH1D *hWin   = new TH1D("hWin",   "", nb, eLo, eHi);
	TH1D *hMult  = new TH1D("hMult",  "", nb, eLo, eHi);

	Long64_t nCoinc = 0, nWin = 0, nMult = 0;

	// Nearest-neighbor pairing: for each S1 (prompt-window) event, its partner is
	// simply the very next event in the fully time-sorted stream (delayed side has
	// NO energy filter at stage 0, so "next event in time" already IS the nearest
	// neighbor -- no separate idxS2 list needed here, unlike RunBothChannels.C).
	// NOTE: previously this loop jumped i+=3 after a match, which skipped valid S1
	// candidates sitting in between -- fixed by always advancing i by 1.
	for (size_t i = 1; i + 2 < ev.size(); ++i) {
		const auto& prev = ev[i-1];
		const auto& s1   = ev[i];
		const auto& s2   = ev[i+1];
		const auto& next = ev[i+2];

		// stage 0: prompt in S1 window, dt in coincidence window, delayed ANY energy
		bool promptOK = (s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE);
		double dt = s2._t_us - s1._t_us;
		bool dtOK = (dt >= DT_MIN_US && dt <= DT_MAX_US);

		if (promptOK && dtOK) {
			double eD = s2._pe_sum / _NPE_MEV;
			hCoinc->Fill(eD); nCoinc++;

			// stage 1: + delayed energy window
			bool winOK = (s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE);
			if (winOK) {
				hWin->Fill(eD); nWin++;

				// stage 2: + multiplicity (isolation)
				bool pass = true;
				if (prev._pe_sum >= LOWER_LIMIT && s1._t_us - prev._t_us < ISO_PRE_US)  pass = false;
				if (next._pe_sum >= LOWER_LIMIT && next._t_us - s2._t_us < ISO_POST_US) pass = false;
				if (pass) { hMult->Fill(eD); nMult++; }
			}
		}
	}

	// eps_T from capture time (analytic): tau is channel-known
	double tau = (channel == CH_NH) ? 171.0 : 25.0;
	double epsT = exp(-DT_MIN_US/tau) - exp(-DT_MAX_US/tau);

	// eps_E : fraction of the capture peak inside the energy window.
	// Use counts directly (window / all coincidence within the peak region).
	double epsE   = nCoinc > 0 ? (double)nWin  / nCoinc : 0;
	double epsMul = nWin   > 0 ? (double)nMult / nWin   : 0;
	double epsTot = epsE * epsT * epsMul;

	printf("\n=====================================================\n");
	printf("  Signal efficiency (AmBe)  Run %s  channel %s\n", run_str, chTag.Data());
	printf("-----------------------------------------------------\n");
	printf("  S1 [%.2f,%.2f]  S2 [%.2f,%.2f]  DT [%.0f,%.0f]  ISO %.0f/%.0f\n",
	       S1_E_MIN_MEV, S1_E_MAX_MEV, S2_E_MIN_MEV, S2_E_MAX_MEV,
	       DT_MIN_US, DT_MAX_US, ISO_PRE_US, ISO_POST_US);
	printf("-----------------------------------------------------\n");
	printf("  (0) coincidence (any E) : %lld\n", nCoinc);
	printf("  (1) + E window          : %lld   eps_E    = %.3f\n", nWin,  epsE);
	printf("  (2) + multiplicity      : %lld   eps_mult = %.3f\n", nMult, epsMul);
	printf("      eps_T (tau=%.0f us)   :         eps_T    = %.3f\n", tau, epsT);
	printf("-----------------------------------------------------\n");
	printf("  eps_total = eps_E x eps_T x eps_mult = %.3f\n", epsTot);
	printf("=====================================================\n\n");

	// ---- draw overlay ----
	hCoinc->SetLineColor(kBlack);   hCoinc->SetLineWidth(2);
	hWin->SetLineColor(kBlue+1);    hWin->SetLineWidth(2);
	hMult->SetLineColor(kRed+1);    hMult->SetLineWidth(2);

	TCanvas *c = new TCanvas("cEff", "Eff cut-flow", 900, 650);
	double xMax = (channel == CH_NH) ? 5.0 : 12.0;
	hCoinc->GetXaxis()->SetRangeUser(channel == CH_NH ? 1.0 : 4.0, xMax);
	hCoinc->Draw("HIST");
	hWin->Draw("HIST SAME");
	hMult->Draw("HIST SAME");

	double ym = hCoinc->GetMaximum();
	for (double x : {S2_E_MIN_MEV, S2_E_MAX_MEV}) {
		TLine *l = new TLine(x, 0, x, ym); l->SetLineColor(kGreen+2);
		l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
	}

	TLegend *leg = new TLegend(0.55, 0.68, 0.88, 0.88);
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->AddEntry(hCoinc, "(0) coincidence (any E)", "l");
	leg->AddEntry(hWin,   Form("(1) + E window  (#varepsilon_{E}=%.2f)", epsE), "l");
	leg->AddEntry(hMult,  Form("(2) + multiplicity (#varepsilon_{mult}=%.2f)", epsMul), "l");
	leg->Draw();

	c->SaveAs(Form(RESULT_DIR "EffCutFlow_Run%s%s.pdf", run_str, chTag.Data()));
	std::cout << "[OUTPUT] EffCutFlow_Run" << run_str << chTag.Data() << ".pdf\n";
}

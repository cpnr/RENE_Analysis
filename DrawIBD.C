// DrawIBD.C
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TGaxis.h"
#include "TF1.h"
#include "TLegend.h"
#include "TLine.h"
#include "TGraph.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "./essential/AnalysisCondition.h"
#include "./essential/Step1Reader.h"
#include <iostream>
#include <vector>
#include <algorithm>

static void printProgress(const char* label, Long64_t i, Long64_t n) {/*{{{*/
	if (n <= 0) return;
	Long64_t step = n / 10; if (step == 0) step = 1;
	if (i % step != 0 && i != n - 1) return;
	int pct = (int)(100.0 * i / n);
	int filled = pct / 5;
	TString bar = ""; for (int k=0;k<20;k++) bar += (k<filled?"#":".");
	printf("\r  %-20s [%s] %3d%%  (%lld/%lld)", label, bar.Data(), pct, i+1, n);
	fflush(stdout);
	if (i == n-1) printf("\n");
}/*}}}*/

static void simplestyle(TH1 *h) {/*{{{*/
	if (!h) return;
	h->SetTitleFont(132, "t"); h->SetTitleSize(0.055, "t");
	h->GetXaxis()->SetLabelSize(0.048); h->GetYaxis()->SetLabelSize(0.048);
	h->GetXaxis()->SetTitleSize(0.050); h->GetYaxis()->SetTitleSize(0.050);
	h->GetXaxis()->SetTitleFont(132);   h->GetYaxis()->SetTitleFont(132);
	h->GetXaxis()->SetLabelFont(132);   h->GetYaxis()->SetLabelFont(132);
	h->SetLineWidth(2); h->SetStats(0);
}/*}}}*/

static void styleH(TH1 *h, Color_t col) {/*{{{*/
	h->SetStats(0); h->SetLineWidth(2); h->SetLineColor(col);
	h->GetXaxis()->SetTitleFont(132); h->GetYaxis()->SetTitleFont(132);
	h->GetXaxis()->SetLabelFont(132); h->GetYaxis()->SetLabelFont(132);
	h->GetXaxis()->SetTitleSize(0.045); h->GetYaxis()->SetTitleSize(0.045);
	h->GetXaxis()->SetLabelSize(0.04);  h->GetYaxis()->SetLabelSize(0.04);
}/*}}}*/

static void drawWindow(double lo, double hi, double ymax, Color_t col, const char* label) {/*{{{*/
	for (double x : {lo, hi}) {
		TLine *l = new TLine(x, 0, x, ymax * 0.92);
		l->SetLineColor(col); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
	}
	TLatex t; t.SetTextFont(132); t.SetTextColor(col); t.SetTextSize(0.04);
	t.DrawLatex((lo + hi) / 2.0 * 0.85, ymax * 0.96, label);
}/*}}}*/

static void DrawOverlay(TString run_str, TString pdf = "", bool SubtractOnly = false, TString tag = "", double veto_cut_us = 150.0) {
	// Switch cut globals so a standalone call (not via DrawIBD) uses correct channel.
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	bool FitAmBe = false;   // AmBe (4.44 MeV + x ~ 5~6 MeV)	
	bool FitNGd  = false;   // n-Gd peak (~8 MeV)
	bool FitNH   = false;   // n-H  peak (~2.223 MeV)
	bool FitNHdt = (tag == "_nH");  // dT fit 

	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);

	// veto=150 -> legacy name; other veto times carry a _veto<v> suffix.
	TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
	TFile *f3 = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));
	TFile *f4 = TFile::Open(Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));

	if (!f3 || f3->IsZombie()) { std::cout << "[ERROR] step3 file missing." << std::endl; return; }
	if (!f4 || f4->IsZombie()) { std::cout << "[ERROR] step4 file missing." << std::endl; return; }

	TTree *tPaired     = (TTree*)f3->Get("T_Paired");
	TTree *tPairedAcci = (TTree*)f3->Get("T_Paired_Acci");
	TTree *tIBD        = (TTree*)f4->Get("T_IBD");
	TTree *tIBDAcci    = (TTree*)f4->Get("T_IBD_Acci");

	if (!tPaired)  { std::cout << "[ERROR] T_Paired missing."   << std::endl; return; }
	if (!tIBD)     { std::cout << "[ERROR] T_IBD missing."      << std::endl; return; }
	if (!tIBDAcci) { std::cout << "[ERROR] T_IBD_Acci missing."  << std::endl; return; }

	const int    dtN   = (int)(DT_MAX_US - DT_MIN_US);
	const double ePMin = 0.0;
	const double ePMax = 12.0;                   
	const double eDMin = 0.0;
	const double eDMax = 12.0;                   
	const int    eNP   = (int)((ePMax - ePMin) / 0.2);  // 0.2 MeV/bin
	const double edBinWidth = (tag == "_nH") ? 0.02 : 0.2;  // nH window is narrow (~0.7 MeV) vs nGd (~4 MeV)
	const int    eND   = (int)((eDMax - eDMin) / edBinWidth);
	TString yE = "Events / 0.2 MeV";
	TString yED = Form("Events / %.2g MeV", edBinWidth);

	// dT
	TH1D *h_dt_all  = new TH1D("h_dt_all",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
	TH1D *h_dt_on   = new TH1D("h_dt_on",   ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
	TH1D *h_dt_acci = new TH1D("h_dt_acci", ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
	TH1D *h_dt_sub  = new TH1D("h_dt_sub",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);

	// Prompt [0, 9] MeV
	TH1D *h_ep_all  = new TH1D("h_ep_all",  ";Energy [MeV];" + yE, eNP, ePMin, ePMax);
	TH1D *h_ep_on   = new TH1D("h_ep_on",   ";Energy [MeV];" + yE, eNP, ePMin, ePMax);
	TH1D *h_ep_acci = new TH1D("h_ep_acci", ";Energy [MeV];" + yE, eNP, ePMin, ePMax);
	TH1D *h_ep_sub  = new TH1D("h_ep_sub",  ";Energy [MeV];" + yE, eNP, ePMin, ePMax);

	// Delayed [1, 12] MeV
	TH1D *h_ed_all  = new TH1D("h_ed_all",  ";Energy [MeV];" + yED, eND, eDMin, eDMax);
	TH1D *h_ed_on   = new TH1D("h_ed_on",   ";Energy [MeV];" + yED, eND, eDMin, eDMax);
	TH1D *h_ed_acci = new TH1D("h_ed_acci", ";Energy [MeV];" + yED, eND, eDMin, eDMax);
	TH1D *h_ed_sub  = new TH1D("h_ed_sub",  ";Energy [MeV];" + yED, eND, eDMin, eDMax);

	// 2D (Ep,Ed), post-multiplicity only -- used for the SubtractOnly page's
	// pad4 (replaces the text summary there; text moves to its own page).
	TH2D *h2_on_ov   = new TH2D("h2_on_ov",   "", 65, 0, 13, 65, 0, 13);
	TH2D *h2_acci_ov = new TH2D("h2_acci_ov", "", 65, 0, 13, 65, 0, 13);
	TH2D *h2_sub_ov  = new TH2D("h2_sub_ov",  "IBD Candidate #minus Acci;Prompt Energy [MeV];Delayed Energy [MeV]", 65, 0, 13, 65, 0, 13);

	// Candidate-only (Step3, before the multiplicity cut). The overlay pages
	// show this as one curve among four; the dedicated page below plots it on
	// its own so the raw candidate shape can be read without the other three
	// components sitting on top of it.
	TH2D *h2_all_ov  = new TH2D("h2_all_ov",  "IBD Candidate;Prompt Energy [MeV];Delayed Energy [MeV]", 65, 0, 13, 65, 0, 13);

	h_dt_on->Sumw2(); h_dt_acci->Sumw2(); h_dt_sub->Sumw2();
	h_ep_on->Sumw2(); h_ep_acci->Sumw2(); h_ep_sub->Sumw2();
	h_ed_on->Sumw2(); h_ed_acci->Sumw2(); h_ed_sub->Sumw2();

	// Event Loop
	//
	// The three samples (all pairs / after multiplicity / accidental) are filled
	// identically apart from the histograms they land in and a time shift on the
	// off-time one, so they share a single filler. Each energy is converted once
	// and reused for both the 1D and the 2D histogram -- it used to be converted
	// twice per event per sample.
	IBD_Pair p;

	auto fillSample = [&](TTree* t, const char* label, double dtShift,
	                      TH1D* hdt, TH1D* hep, TH1D* hed, TH2D* h2) {
		if (!t) return (Long64_t)0;
		t->SetBranchAddress("pair", &p);
		Long64_t n = t->GetEntries();
		for (Long64_t i = 0; i < n; i++) {
			t->GetEntry(i);
			const double ep = NpeToMeV(p._s1_energy);
			const double ed = NpeToMeV(p._s2_energy);
			hdt->Fill(p._dt_coinc - dtShift);
			hep->Fill(ep);
			hed->Fill(ed);
			h2 ->Fill(ep, ed);
			printProgress(label, i, n);
		}
		return n;
	};

	// Step3 => IBD pairing
	Long64_t nAll = fillSample(tPaired, "IBD Candidate", 0.0,
	                           h_dt_all, h_ep_all, h_ed_all, h2_all_ov);

	Long64_t nPairedAcci = tPairedAcci ? tPairedAcci->GetEntries() : 0;

	// Step4: Multiplicity
	Long64_t nOn = fillSample(tIBD, "After Multiplicity", 0.0,
	                          h_dt_on, h_ep_on, h_ed_on, h2_on_ov);

	// Step4: Accidental -- off-time pairs sit at DT_ACCI_US, shifted back onto
	// the on-time axis so the two can be subtracted bin by bin.
	Long64_t nAcci = fillSample(tIBDAcci, "Accidental", DT_ACCI_US - DT_MIN_US,
	                            h_dt_acci, h_ep_acci, h_ed_acci, h2_acci_ov);

	// On-time window width = DT_MAX_US - DT_MIN_US; off-time (accidental)
	// window width = DT_MAX_US (see AnalysisStep3_v2.C / RunBothChannels.C:
	// accLo=DT_ACCI_US, accHi=DT_ACCI_US+DT_MAX_US). The two aren't quite
	// equal (off by DT_MIN_US, ~1%), so scale the off-time histogram by the
	// window-width ratio before subtracting instead of assuming scale=1.
	double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
	h_dt_sub->Add(h_dt_on, h_dt_acci, 1.0, -acciScale);
	h_ep_sub->Add(h_ep_on, h_ep_acci, 1.0, -acciScale);
	h_ed_sub->Add(h_ed_on, h_ed_acci, 1.0, -acciScale);
	h2_sub_ov->Add(h2_on_ov, h2_acci_ov, 1.0, -acciScale);

	Long64_t nMult = nAll - nOn;

	TF1 *fFit = nullptr;
	if (FitNHdt) {
		// n-H only: fit the slow tail past ~3.5*tau_Gd where n-Gd is gone.
		//   A_H*exp(-t/tau_H) + C   over [tFitMin, DT_MAX]
		const double tFitMin = 100.0;
		//fFit = new TF1("fFit", "[0]*exp(-x/[1]) + [2]", tFitMin, DT_MAX_US);
		fFit = new TF1("fFit", "[0]*exp(-x/[1])", tFitMin, DT_MAX_US);
		double amp0  = h_dt_sub->GetBinContent(h_dt_sub->FindBin(tFitMin));
		double flat0 = h_dt_sub->GetBinContent(h_dt_sub->GetNbinsX());
		// 2-parameter form: the flat accidental term was dropped (the histogram
		// is already accidental-subtracted), so flat0 is only kept as a sanity
		// print, not passed as a third parameter.
		(void)flat0;
		fFit->SetParameters(amp0, 200.0);
		fFit->SetParNames("A_H", "tau_H");
		fFit->SetParLimits(0, 0.0, amp0 * 5);
		fFit->SetParLimits(1, 80.0, 350.0);   // n-H capture time
		//fFit->FixParameter(2, 0.0);
		fFit->SetLineColor(kGreen+2); fFit->SetLineWidth(2);
		h_dt_sub->Fit(fFit, "RQ0");
	} else {
		// Capture time A*(exp(-t/tau_c) - exp(-t/tau_th)) + B
		//    leading, thermalize tau_th ~ us + falling Gd capture, tau_c ~30us
		//
		// The flat term B is NOT cosmetic. Accidental subtraction does not
		// remove correlated background that is spread across the whole dT
		// window (muon-induced multi-neutron pairs above all), and that
		// leftover sits at ~7 counts/bin here. Without a pedestal the fit can
		// only absorb it by stretching the exponential, which pushed tau to
		// 47.5 us against the ~30 us expected for Gd-loaded LS; adding B
		// brings it back to 35.5 +/- 5.1 us. Measured proof: the 80-99 us tail
		// is 13.1/bin where a pure tau=30us capture would leave only 7.7/bin.
		fFit = new TF1("fFit", "[0]*(exp(-x/[1]) - exp(-x/[2])) + [3]", DT_MIN_US, DT_MAX_US);
		//   n-Gd (DT_MAX~100) -> tau~28us ; n-H (DT_MAX~400-600) -> tau~200us
		double tauInit = DT_MAX_US * 0.35;
		double tauHi   = DT_MAX_US * 1.5;
		fFit->SetParameters(h_dt_sub->GetMaximum() * 1.6, tauInit, 5.0,
		                    h_dt_sub->GetBinContent(h_dt_sub->GetNbinsX()));
		fFit->SetParNames("Amplitude", "Capture Time (tau)", "Thermalization", "Flat bkg");
		fFit->SetParLimits(1, 5.0, tauHi);   // Capture
		fFit->SetParLimits(2, 0.5, 50.0);    // Thermalize
		fFit->SetLineColor(kGreen+2); fFit->SetLineWidth(2);
		h_dt_sub->Fit(fFit, "RQ0");
	}
	double fit_tau     = fFit->GetParameter(1);
	double fit_tau_err = fFit->GetParError(1);
	// Thermalization is only a parameter of the n-Gd two-exponential form; the
	// n-H fit is a single exponential with no index 2 (querying it warned).
	double fit_tth     = FitNHdt ? 0.0 : fFit->GetParameter(2);
	double fit_chi2    = fFit->GetChisquare();
	int    fit_ndf     = fFit->GetNDF();

	TH1D *hlist[] = {h_dt_all, h_dt_on, h_dt_acci, h_dt_sub,
		h_ep_all, h_ep_on, h_ep_acci, h_ep_sub,
		h_ed_all, h_ed_on, h_ed_acci, h_ed_sub};
	for (auto *h : hlist) simplestyle(h);

	// BLack, All / Blue Multiplicity / OrangE Accidental / Red Subtracted
	auto setColor = [](TH1D *h, Color_t col, Style_t fill = 0) {
		h->SetLineColor(col);
		if (fill) { h->SetFillColor(col); h->SetFillStyle(fill); }
	};
	setColor(h_dt_all,  kBlack,    0);
	setColor(h_dt_on,   kBlue+1,   0);
	setColor(h_dt_acci, kOrange+1, 3004);
	h_dt_sub->SetMarkerStyle(20); h_dt_sub->SetMarkerSize(0.3);
	h_dt_sub->SetMarkerColor(kRed+1); h_dt_sub->SetLineColor(kRed+1);

	setColor(h_ep_all,  kBlack,    0);
	setColor(h_ep_on,   kBlue+1,   0);
	setColor(h_ep_acci, kOrange+1, 3004);
	h_ep_sub->SetMarkerStyle(20); h_ep_sub->SetMarkerSize(0.3);
	h_ep_sub->SetMarkerColor(kRed+1); h_ep_sub->SetLineColor(kRed+1);

	setColor(h_ed_all,  kBlack,    0);
	setColor(h_ed_on,   kBlue+1,   0);
	setColor(h_ed_acci, kOrange+1, 3004);
	h_ed_sub->SetMarkerStyle(20); h_ed_sub->SetMarkerSize(0.3);
	h_ed_sub->SetMarkerColor(kRed+1); h_ed_sub->SetLineColor(kRed+1);

	TCanvas *c = new TCanvas("cAll", Form("Run %s  |  All Components Overlay", run_str.Data()), 1600, 1200);
	c->Divide(2, 2);

	// % nAll (All IBD Pairs) = 100%
	double pct_on   = nAll > 0 ? 100.0 * nOn   / nAll : 0;
	double pct_acci = nAll > 0 ? 100.0 * nAcci  / nAll : 0;
	double pct_sub  = nAll > 0 ? 100.0 * h_dt_sub->Integral() / nAll : 0;

	auto makeLeg = [&](double x1, double y1, double x2, double y2) {
		TLegend *leg = new TLegend(x1, y1, x2, y2);
		leg->SetTextFont(132); leg->SetTextSize(0.042);
		leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(h_dt_all,  "IBD Candidate", "l");
		leg->AddEntry(h_dt_on,   Form("After Multiplicity  (%.1f%%)",  pct_on),  "l");
		leg->AddEntry(h_dt_acci, Form("Accidental  (%.1f%%)",   pct_acci), "lf");
		leg->AddEntry(h_dt_sub,  "IBD Candidate #minus Acci" ,"lp");
		return leg;
	};

	auto drawECutLines = [](double lo, double hi, double ymax, Color_t col) {
		for (double x : {lo, hi}) {
			TLine *ln = new TLine(x, 0, x, ymax * 0.95);
			ln->SetLineColor(col); ln->SetLineStyle(2); ln->SetLineWidth(2);
			ln->Draw();
		}
	};

	c->cd(1);// gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
	if (!SubtractOnly) gPad->SetLogy();
	double dtYmax = std::max({h_dt_all->GetMaximum(), h_dt_on->GetMaximum(),
			h_dt_acci->GetMaximum(), h_dt_sub->GetMaximum()}) * 2.5;
	double dtYmin = 1e10;
	for (int ib = 1; ib <= h_dt_sub->GetNbinsX(); ib++) {
		double v = h_dt_sub->GetBinContent(ib);
		if (v > 0 && v < dtYmin) dtYmin = v;
	}
	dtYmin = (dtYmin < 1e10) ? dtYmin * 0.5 : 1.0;
	h_dt_all->SetMaximum(dtYmax);
	h_dt_all->SetMinimum(dtYmin);
	h_dt_all->SetTitle(Form("Run %s - #Deltat", run_str.Data()));
	h_dt_sub->SetMarkerSize(1.1);
	if (!SubtractOnly) {
		//gPad->SetLogy();
		h_dt_all->Draw("HIST");
		h_dt_on->Draw("HIST SAME");
		h_dt_acci->Draw("HIST SAME");
		h_dt_sub->Draw("E1 P SAME");
	} else {
		h_dt_sub->SetTitle(Form("Run %s - #Deltat (IBD #minus Accidental)", run_str.Data()));
		h_dt_sub->SetMaximum(h_dt_sub->GetMaximum() * 1.3);
		h_dt_sub->SetMinimum(0);
		h_dt_sub->SetLineColor(kBlack);
		h_dt_sub->Draw("HIST");
	}
	fFit->Draw("SAME");
	if (!SubtractOnly) {
		TLegend *legf = makeLeg(0.45, 0.62, 0.86, 0.86);
		const char* tauLbl = FitNHdt ? "Fit: #tau_{H} = %.1f #pm %.1f #mus"
		                             : "Fit: #tau = %.2f #pm %.2f #mus";
		legf->AddEntry(fFit, Form(tauLbl, fit_tau, fit_tau_err), "l");
		legf->Draw();
	} else {
		TLatex tauTxt; tauTxt.SetNDC(); tauTxt.SetTextFont(132); tauTxt.SetTextSize(0.045);
		const char* tauLbl = FitNHdt ? "#tau_{H} = %.1f #pm %.1f #mus"
		                             : "#tau = %.2f #pm %.2f #mus";
		tauTxt.DrawLatex(0.45, 0.80, Form(tauLbl, fit_tau, fit_tau_err));
	}

	// --- pad 2: Prompt Signal Overlay ---
	c->cd(2);
	//gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);

	double epYmax = std::max({h_ep_all->GetMaximum(), h_ep_on->GetMaximum(),
			h_ep_acci->GetMaximum(), h_ep_sub->GetMaximum()}) * 2.0;
	h_ep_all->SetMaximum(epYmax);
	//h_ep_all->SetMinimum(1);
	h_ep_all->SetTitle("Prompt Signal (S1)");
	h_ep_sub->SetMarkerSize(1.1);
	if (!SubtractOnly) {
		h_ep_all->Draw("HIST");
		h_ep_on->Draw("HIST SAME");
		h_ep_acci->Draw("HIST SAME");
		h_ep_sub->Draw("E1 P SAME");
	} else {
		h_ep_sub->SetTitle("Prompt Signal S1 (IBD #minus Accidental)");
		h_ep_sub->SetMaximum(h_ep_sub->GetMaximum() * 1.3);
		h_ep_sub->SetMinimum(0);
		h_ep_sub->SetLineColor(kBlack);
		h_ep_sub->Draw("HIST");
	}

	if (FitAmBe) {
		TF1 *fGaus = new TF1("fGausAmBe", "gaus", 5.0, 6.5);
		fGaus->SetParameters(h_ep_sub->GetMaximum(), 6.0, 0.5);
		h_ep_sub->Fit(fGaus, "RQ0");
		double mu  = fGaus->GetParameter(1);
		double sig = fGaus->GetParameter(2);
		double lo2s = mu - 2.0 * sig;
		double hi2s = mu + 2.0 * sig;
		fGaus->SetLineColor(kMagenta+1); fGaus->SetLineWidth(2);
		fGaus->Draw("SAME");
		for (double xv : {lo2s, hi2s}) {
			TLine *lsig = new TLine(xv, 0, xv, epYmax * 0.88);
			lsig->SetLineColor(kMagenta+1); lsig->SetLineStyle(3); lsig->SetLineWidth(2);
			lsig->Draw();
		}
		printf("\n  [AmBe fit]\n");
		printf("    mu    = %.3f MeV\n", mu);
		printf("    sigma = %.3f MeV\n", sig);
		printf("    2sigma window: [%.3f, %.3f] MeV\n", lo2s, hi2s);
	}

	//drawECutLines(S1_E_MIN_MEV, S1_E_MAX_MEV, epYmax, kGreen+2);
	if (!SubtractOnly) {
		TLegend *leg = new TLegend(0.18, 0.60, 0.49, 0.86);
		leg->SetTextFont(132); leg->SetTextSize(0.035);
		leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(h_ep_all,  "IBD Candidate", "l");
		//leg->AddEntry(h_ep_on,   Form("After Multiplicity  (%.1f%%)",  pct_on),   "l");
		//leg->AddEntry(h_ep_acci, Form("Accidental  (%.1f%%)",   pct_acci),  "lf");
		leg->AddEntry(h_ep_on,   "After Multiplicity",   "l");
		leg->AddEntry(h_ep_acci, "Accidental",  "lf");
		leg->AddEntry(h_ep_sub,  "IBD Candidate #minus Acci" ,"lp");
		//leg->AddEntry((TObject*)nullptr, Form("Cut: %.1f ~ %.1f MeV", S1_E_MIN_MEV, S1_E_MAX_MEV), "");
		leg->Draw();
	}

	if (!SubtractOnly) {
		TPad *insP = new TPad("insP_ov", "", 0.50, 0.50, 0.90, 0.88);
		insP->SetFillStyle(0); insP->SetLogy();
		insP->SetLeftMargin(0.18); insP->SetRightMargin(0.04);
		insP->SetTopMargin(0.06); insP->SetBottomMargin(0.20);
		insP->Draw();
		insP->cd();
		TH1D *h_ep_all_i  = (TH1D*)h_ep_all->Clone("h_ep_all_i");
		TH1D *h_ep_on_i   = (TH1D*)h_ep_on->Clone("h_ep_on_i");
		TH1D *h_ep_acci_i = (TH1D*)h_ep_acci->Clone("h_ep_acci_i");
		TH1D *h_ep_sub_i  = (TH1D*)h_ep_sub->Clone("h_ep_sub_i");
		h_ep_sub_i->SetMarkerSize(0.3);
		h_ep_all_i->SetTitle(";Energy [MeV];");
		h_ep_all_i->SetMinimum(0.5);
		h_ep_all_i->GetXaxis()->SetLabelSize(0.09); h_ep_all_i->GetYaxis()->SetLabelSize(0.09);
		h_ep_all_i->GetXaxis()->SetTitleSize(0.10); h_ep_all_i->GetXaxis()->SetTitleOffset(0.85);
		h_ep_all_i->GetXaxis()->SetNdivisions(505);
		h_ep_all_i->Draw("HIST");
		h_ep_on_i->Draw("HIST SAME");
		h_ep_acci_i->Draw("HIST SAME");
		h_ep_sub_i->Draw("E1 P SAME");
		c->cd(2);
	}

	// --- pad 3: Delayed Signal Overlay ---
	c->cd(3);
	//gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);

	double edYmax = std::max({h_ed_all->GetMaximum(), h_ed_on->GetMaximum(),
			h_ed_acci->GetMaximum(), h_ed_sub->GetMaximum()}) * 2.0;
	h_ed_all->SetMaximum(edYmax);
	//	h_ed_all->SetMinimum(1);
	h_ed_all->SetTitle("Delayed Signal (S2)");
	h_ed_sub->SetMarkerSize(1.1);
	// X-axis display range: follow the ACTUAL S2 cut window (with margin) so this
	// stays correct whether S2 is the normal narrow capture window or widened
	// (e.g. S2wide diagnostic runs covering the full 0.1-12 MeV range).
	// Same conversion as the fills, so the zoom still brackets the S2 window.
	// Display range now matches the actual S2 selection window exactly
	// (was hardcoded to a wider 6-12 MeV for n-Gd, which showed data past
	// the real 10 MeV cut and made the plot inconsistent with the stated
	// selection criteria) -- except where S2_DISP_MIN/MAX_MEV asks for a
	// margin beyond the cut itself (n-H: cut 1.8-3.2, shown 1.2-3.2) so the
	// reader can see what the cut excludes, not just what's left after it.
	double edLo = S2_DISP_MIN_MEV;
	double edHi = S2_DISP_MAX_MEV;
	h_ed_all->GetXaxis()->SetRangeUser(edLo, edHi);
	h_ed_sub->GetXaxis()->SetRangeUser(edLo, edHi);
	if (!SubtractOnly) {
		h_ed_all->Draw("HIST");
		h_ed_on->Draw("HIST SAME");
		h_ed_acci->Draw("HIST SAME");
		h_ed_sub->Draw("E1 P SAME");
	} else {
		h_ed_sub->SetTitle("Delayed Signal S2 (IBD #minus Accidental)");
		h_ed_sub->SetMaximum(h_ed_sub->GetMaximum() * 1.3);
		h_ed_sub->SetMinimum(0);
		h_ed_sub->SetLineColor(kBlack);
		h_ed_sub->Draw("HIST");
	}

	// Draw current S2 energy cut lines
	//drawECutLines(S2_E_MIN_MEV, S2_E_MAX_MEV, edYmax, kGreen+2);

	if (FitNGd) {
		// Fit only the peak core [7, 9.5] to avoid bias from the 6 MeV cut edge
		TF1 *fGaus = new TF1("fGausNGd", "gaus", 8.0, 9.5);
		fGaus->SetParameters(h_ed_sub->GetMaximum(), 8.5, 0.5);
		h_ed_sub->Fit(fGaus, "RQ0");
		double mu  = fGaus->GetParameter(1);
		double sig = fGaus->GetParameter(2);
		double lo2s = mu - 2.0 * sig;
		double hi2s = mu + 2.0 * sig;
		fGaus->SetLineColor(kMagenta+1); fGaus->SetLineWidth(2);
		fGaus->Draw("SAME");
		for (double xv : {lo2s, hi2s}) {
			TLine *lsig = new TLine(xv, 0, xv, edYmax * 0.88);
			lsig->SetLineColor(kMagenta+1); lsig->SetLineStyle(3); lsig->SetLineWidth(2);
			lsig->Draw();
		}
		printf("\n  [n-Gd fit]\n");
		printf("    mu    = %.3f MeV\n", mu);
		printf("    sigma = %.3f MeV\n", sig);
		printf("    2sigma window: [%.3f, %.3f] MeV\n", lo2s, hi2s);
	}

	// Optional: Gaussian fit on n-H peak (2.223 MeV)
	if (FitNH) {
		TF1 *fGausH = new TF1("fGausNH", "gaus", 1.5, 3.0);
		fGausH->SetParameters(h_ed_sub->GetBinContent(h_ed_sub->FindBin(2.223)), 2.223, 0.15);
		h_ed_sub->Fit(fGausH, "RQ0+");
		double mu  = fGausH->GetParameter(1);
		double sig = fGausH->GetParameter(2);
		double lo2s = mu - 2.0 * sig;
		double hi2s = mu + 2.0 * sig;
		fGausH->SetLineColor(kOrange+2); fGausH->SetLineWidth(2);
		fGausH->Draw("SAME");
		for (double xv : {lo2s, hi2s}) {
			TLine *lsig = new TLine(xv, 0, xv, edYmax * 0.88);
			lsig->SetLineColor(kOrange+2); lsig->SetLineStyle(3); lsig->SetLineWidth(2);
			lsig->Draw();
		}
		printf("\n  [n-H fit]\n");
		printf("    mu    = %.3f MeV\n", mu);
		printf("    sigma = %.3f MeV\n", sig);
		printf("    2sigma window: [%.3f, %.3f] MeV\n", lo2s, hi2s);
	}

	if (!SubtractOnly) {
		TLegend *leg = new TLegend(0.18, 0.60, 0.49, 0.86);
		leg->SetTextFont(132); leg->SetTextSize(0.035);
		leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(h_ed_all,  "IBD Candidate", "l");
		//leg->AddEntry(h_ed_on,   Form("After Multiplicity  (%.1f%%)",  pct_on),   "l");
		//leg->AddEntry(h_ed_acci, Form("Accidental  (%.1f%%)",   pct_acci),  "lf");
		leg->AddEntry(h_ed_on,   "After Multiplicity",   "l");
		leg->AddEntry(h_ed_acci, "Accidental",  "lf");
		leg->AddEntry(h_ed_sub,  "IBD Candidate #minus Acci" ,"lp");
		leg->Draw();
	}

	// log-scale inset (top-right), full spectrum shape (no display-range restriction)
	if (!SubtractOnly) {
		TPad *insD = new TPad("insD_ov", "", 0.50, 0.50, 0.90, 0.88);
		insD->SetFillStyle(0); insD->SetLogy();
		insD->SetLeftMargin(0.18); insD->SetRightMargin(0.04);
		insD->SetTopMargin(0.06); insD->SetBottomMargin(0.20);
		insD->Draw();
		insD->cd();
		TH1D *h_ed_all_i  = (TH1D*)h_ed_all->Clone("h_ed_all_i");
		TH1D *h_ed_on_i   = (TH1D*)h_ed_on->Clone("h_ed_on_i");
		TH1D *h_ed_acci_i = (TH1D*)h_ed_acci->Clone("h_ed_acci_i");
		TH1D *h_ed_sub_i  = (TH1D*)h_ed_sub->Clone("h_ed_sub_i");
		h_ed_sub_i->SetMarkerSize(0.3);
		h_ed_all_i->SetTitle(";Energy [MeV];");
		h_ed_all_i->SetMinimum(0.5);
		h_ed_all_i->GetXaxis()->SetRangeUser(edLo, edHi);
		h_ed_sub_i->GetXaxis()->SetRangeUser(edLo, edHi);
		h_ed_all_i->GetXaxis()->SetLabelSize(0.09); h_ed_all_i->GetYaxis()->SetLabelSize(0.09);
		h_ed_all_i->GetXaxis()->SetTitleSize(0.10); h_ed_all_i->GetXaxis()->SetTitleOffset(0.85);
		h_ed_all_i->GetXaxis()->SetNdivisions(505);
		h_ed_all_i->Draw("HIST");
		h_ed_on_i->Draw("HIST SAME");
		h_ed_acci_i->Draw("HIST SAME");
		h_ed_sub_i->Draw("E1 P SAME");
		c->cd(3);
	}

	c->cd(4);
	if (SubtractOnly) {
		gPad->SetLogz(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.15);
		gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
		h2_sub_ov->Draw("COLZ");
	} else {
		gPad->SetLeftMargin(0.05); gPad->SetRightMargin(0.05);
		TLatex l; l.SetNDC(); l.SetTextFont(132);
		double x = 0.08, dy = 0.088;
		double y = 0.93;
		l.SetTextSize(0.065); l.DrawLatex(x, y, Form("Run %s  Summary", run_str.Data())); y -= dy * 1.2;
		l.SetTextSize(0.055);
		l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
		l.DrawLatex(x, y, Form("IBD Candidate        : %lld",  nAll));       y -= dy;
		l.DrawLatex(x, y, Form("Accidental Candidate : %lld",  nPairedAcci)); y -= dy;
		l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
		l.DrawLatex(x, y, Form("Mult. Rejected       : %lld  (%.1f%%)",
					nMult, nAll > 0 ? 100.0*nMult/nAll : 0.0)); y -= dy;
		l.DrawLatex(x, y, Form("After Mult. Cut      : %lld",  nOn));         y -= dy;
		l.DrawLatex(x, y, Form("After accidental     : %lld",  nAcci));       y -= dy;
		l.DrawLatex(x, y, Form("Acci / Pairs         : %.4f",
					nOn > 0 ? (double)nAcci/nOn : 0.0));         y -= dy;
		l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
		l.DrawLatex(x, y, Form("#DeltaT      : %.0f",  h_dt_sub->Integral())); y -= dy;
		l.DrawLatex(x, y, Form("Prompt  : %.0f",  h_ep_sub->Integral())); y -= dy;
		l.DrawLatex(x, y, Form("Delayed : %.0f",  h_ed_sub->Integral())); y -= dy;
		l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
		l.SetTextColor(kMagenta+1);
		l.DrawLatex(x, y, Form("Capture #tau = %.2f #pm %.2f #mus", fit_tau, fit_tau_err)); y -= dy;
		l.DrawLatex(x, y, Form("Fit #chi^{2}/ndf = %.1f / %d", fit_chi2, fit_ndf));
	}

	if (pdf == "") { c->SaveAs(Form(RESULT_DIR "v2_AllOverlay_Run%s%s.pdf", run_str.Data(), tag.Data())); }
	else {
		// SubtractOnly: never close on this canvas -- the Summary text moves
		// to its own page right after, printed with whatever close mode the
		// caller originally asked for.
		TString pdfMain = pdf;
		bool wantClose = SubtractOnly && pdf.EndsWith(")");
		if (wantClose) pdfMain.Remove(pdfMain.Length() - 1);
		c->Print(pdfMain);

		// ---- Candidate-only page: same four quantities, same layout, but
		// with the Step3 candidate sample alone (no After-Mult / Accidental /
		// Signal curves on top). Only for the overlay page -- the
		// SubtractOnly variant is by definition about the subtracted result.
		if (!SubtractOnly) {
			TCanvas *cCand = new TCanvas("cCand",
					Form("Run %s  |  IBD Candidate only", run_str.Data()), 1600, 1200);
			cCand->Divide(2, 2);

			// pad 1: dT
			cCand->cd(1);
			gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
			gPad->SetLogy();
			TH1D *cd_dt = (TH1D*)h_dt_all->Clone("cd_dt");
			cd_dt->SetTitle(Form("Run %s - #Deltat  (IBD Candidate)", run_str.Data()));
			cd_dt->SetMaximum(cd_dt->GetMaximum() * 2.5);
			cd_dt->SetMinimum(0.5);
			cd_dt->Draw("HIST");
			{
				TLegend *lg = new TLegend(0.45, 0.74, 0.86, 0.86);
				lg->SetTextFont(132); lg->SetTextSize(0.042);
				lg->SetBorderSize(0); lg->SetFillStyle(0);
				lg->AddEntry(cd_dt, Form("IBD Candidate (%lld)", nAll), "l");
				lg->Draw();
			}

			// pad 2: Prompt
			cCand->cd(2);
			gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
			TH1D *cd_ep = (TH1D*)h_ep_all->Clone("cd_ep");
			cd_ep->SetTitle("Prompt Signal (S1)  (IBD Candidate)");
			cd_ep->SetMaximum(cd_ep->GetMaximum() * 1.35);
			cd_ep->SetMinimum(0);
			cd_ep->Draw("HIST");
			drawECutLines(S1_E_MIN_MEV, S1_E_MAX_MEV, cd_ep->GetMaximum(), kGray + 2);

			// pad 3: Delayed
			cCand->cd(3);
			gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
			TH1D *cd_ed = (TH1D*)h_ed_all->Clone("cd_ed");
			cd_ed->SetTitle("Delayed Signal (S2)  (IBD Candidate)");
			cd_ed->GetXaxis()->SetRangeUser(S2_DISP_MIN_MEV, S2_DISP_MAX_MEV);
			cd_ed->SetMaximum(cd_ed->GetMaximum() * 1.35);
			cd_ed->SetMinimum(0);
			cd_ed->Draw("HIST");
			drawECutLines(S2_E_MIN_MEV, S2_E_MAX_MEV, cd_ed->GetMaximum(), kGray + 2);

			// pad 4: 2D (Prompt, Delayed)
			cCand->cd(4);
			gPad->SetLeftMargin(0.15); gPad->SetTopMargin(0.12);
			gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.15);
			h2_all_ov->SetTitle(Form("Run %s - Prompt vs Delayed  (IBD Candidate)", run_str.Data()));
			h2_all_ov->Draw("COLZ");

			cCand->Print(pdfMain);
		}

		if (SubtractOnly) {
			TCanvas *cSum = new TCanvas("cSummary", "Summary", 700, 700);
			TLatex l; l.SetNDC(); l.SetTextFont(132);
			double x = 0.12, dy = 0.055, y = 0.93;
			l.SetTextSize(0.045); l.DrawLatex(x, y, Form("Run %s  Summary", run_str.Data())); y -= dy * 1.2;
			l.SetTextSize(0.038);
			l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
			l.DrawLatex(x, y, Form("IBD Candidate        : %lld",  nAll));       y -= dy;
			l.DrawLatex(x, y, Form("Accidental Candidate : %lld",  nPairedAcci)); y -= dy;
			l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
			l.DrawLatex(x, y, Form("Mult. Rejected       : %lld  (%.1f%%)",
						nMult, nAll > 0 ? 100.0*nMult/nAll : 0.0)); y -= dy;
			l.DrawLatex(x, y, Form("After Mult. Cut      : %lld",  nOn));         y -= dy;
			l.DrawLatex(x, y, Form("After accidental     : %lld",  nAcci));       y -= dy;
			l.DrawLatex(x, y, Form("Acci / Pairs         : %.4f",
						nOn > 0 ? (double)nAcci/nOn : 0.0));         y -= dy;
			l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
			l.DrawLatex(x, y, Form("#DeltaT      : %.0f",  h_dt_sub->Integral())); y -= dy;
			l.DrawLatex(x, y, Form("Prompt  : %.0f",  h_ep_sub->Integral())); y -= dy;
			l.DrawLatex(x, y, Form("Delayed : %.0f",  h_ed_sub->Integral())); y -= dy;
			l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
			l.SetTextColor(kMagenta+1);
			l.DrawLatex(x, y, Form("Capture #tau = %.2f #pm %.2f #mus", fit_tau, fit_tau_err)); y -= dy;
			l.DrawLatex(x, y, Form("Fit #chi^{2}/ndf = %.1f / %d", fit_chi2, fit_ndf));
			cSum->Print(wantClose ? (pdfMain + ")") : pdfMain);
		} else {
			// Multiplicity control sample: (All Candidates) - (After Mult) =
			// what the multiplicity cut actually removed. If it's real
			// multi-neutron / correlated background, this rejected sample's
			// energy shape should NOT look like a flat/random subset -- it
			// should show the same features (e.g. capture peaks) documented
			// in the reference (RENO TDR Fig 6.13 style).
			bool wantClose2 = pdf.EndsWith(")");
			TString pdfMain2 = pdf;
			if (wantClose2) pdfMain2.Remove(pdfMain2.Length() - 1);

			TH1D *h_ep_rej = (TH1D*)h_ep_all->Clone("h_ep_rej");
			h_ep_rej->Add(h_ep_on, -1.0);
			TH1D *h_ed_rej = (TH1D*)h_ed_all->Clone("h_ed_rej");
			h_ed_rej->Add(h_ed_on, -1.0);

			TCanvas *cRej = new TCanvas("cRejected", "Multiplicity Rejected Sample", 1200, 600);
			cRej->Divide(2, 1);
			cRej->cd(1);
			gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
			h_ep_all->SetTitle(Form("Run %s%s  Prompt: Kept vs Rejected by Multiplicity", run_str.Data(), tag.Data()));
			h_ep_all->SetMinimum(0.5);
			h_ep_on->SetLineColor(kBlue+1); h_ep_on->SetLineWidth(2);
			h_ep_rej->SetLineColor(kRed+1); h_ep_rej->SetLineWidth(2);
			h_ep_all->Draw("HIST");
			h_ep_on->Draw("HIST SAME");
			h_ep_rej->Draw("HIST SAME");
			{
				TLegend *legR = new TLegend(0.55, 0.65, 0.89, 0.89);
				legR->SetBorderSize(0); legR->SetFillStyle(0); legR->SetTextFont(132); legR->SetTextSize(0.032);
				legR->AddEntry(h_ep_all, "All Candidates", "l");
				legR->AddEntry(h_ep_on,  "After Multiplicity (kept)", "l");
				legR->AddEntry(h_ep_rej, "Rejected by Multiplicity", "l");
				legR->Draw();
			}

			cRej->cd(2);
			gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
			h_ed_all->SetTitle(Form("Run %s%s  Delayed: Kept vs Rejected by Multiplicity", run_str.Data(), tag.Data()));
			h_ed_all->SetMinimum(0.5);
			h_ed_all->GetXaxis()->SetRangeUser(edLo, edHi);
			h_ed_on->SetLineColor(kBlue+1); h_ed_on->SetLineWidth(2);
			h_ed_rej->SetLineColor(kRed+1); h_ed_rej->SetLineWidth(2);
			h_ed_rej->GetXaxis()->SetRangeUser(edLo, edHi);
			h_ed_on->GetXaxis()->SetRangeUser(edLo, edHi);
			h_ed_all->Draw("HIST");
			h_ed_on->Draw("HIST SAME");
			h_ed_rej->Draw("HIST SAME");
			{
				TLegend *legR2 = new TLegend(0.55, 0.65, 0.89, 0.89);
				legR2->SetBorderSize(0); legR2->SetFillStyle(0); legR2->SetTextFont(132); legR2->SetTextSize(0.032);
				legR2->AddEntry(h_ed_all, "All Candidates", "l");
				legR2->AddEntry(h_ed_on,  "After Multiplicity (kept)", "l");
				legR2->AddEntry(h_ed_rej, "Rejected by Multiplicity", "l");
				legR2->Draw();
			}
			cRej->Print(wantClose2 ? (pdfMain2 + ")") : pdfMain2);
		}
	}

	std::cout << "\n============================================================" << std::endl;
	std::cout << "  DrawStep_All_v2  |  Run " << run_str << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;
	std::cout << "  Step3 All IBD Pairs        : " << nAll         << std::endl;
	std::cout << "  Step3 Accidental Pairs     : " << nPairedAcci  << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;
	std::cout << "  Multiplicity Rejected      : " << nMult
		<< Form("  (%.1f%%)", nAll > 0 ? 100.0*nMult/nAll : 0.0) << std::endl;
	std::cout << "  Step4 On-Time Pairs        : " << nOn          << std::endl;
	std::cout << "  Step4 Accidental Pairs     : " << nAcci        << std::endl;
	std::cout << "  Acci / On-Time Ratio       : "
		<< Form("%.4f", nOn > 0 ? (double)nAcci/nOn : 0.0)  << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;
	std::cout << "  Net dT integral            : " << h_dt_sub->Integral() << std::endl;
	std::cout << "  Net Prompt integral        : " << h_ep_sub->Integral() << std::endl;
	std::cout << "  Net Delayed integral       : " << h_ed_sub->Integral() << std::endl;
	std::cout << "  Capture tau                : " << Form("%.2f +/- %.2f us", fit_tau, fit_tau_err) << std::endl;
	std::cout << "  Fit chi2/NDF               : " << Form("%.1f / %d", fit_chi2, fit_ndf) << std::endl;
	std::cout << "------------------------------------------------------------" << std::endl;
	std::cout << "  Saved: v2_AllOverlay_Run" << run_str << ".pdf" << std::endl;
	std::cout << "============================================================\n" << std::endl;
}

// Prompt-vs-Delayed 2D correlation, same style as DrawStep3.C: log-Z COLZ
// with the S1/S2 energy-cut window drawn as a box. Left pad = all candidates
// (Step3 T_Paired), right pad = after multiplicity (Step4 T_IBD).
static void DrawPromptDelayed2D(TString run_str, TString pdf = "", TString tag = "", double veto_cut_us = 150.0) {
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
	TFile *f3 = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));
	TFile *f4 = TFile::Open(Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));
	if (!f3 || f3->IsZombie()) { std::cout << "[ERROR] step3 file missing." << std::endl; return; }
	if (!f4 || f4->IsZombie()) { std::cout << "[ERROR] step4 file missing." << std::endl; return; }

	TTree *tPaired = (TTree*)f3->Get("T_Paired");
	TTree *tIBD    = (TTree*)f4->Get("T_IBD");
	TTree *tIBDAcci = (TTree*)f4->Get("T_IBD_Acci");
	if (!tPaired || !tIBD) { std::cout << "[ERROR] T_Paired/T_IBD missing." << std::endl; return; }

	TH2D *h2All = new TH2D("h2All", "IBD Candidate;Prompt Energy [MeV];Delayed Energy [MeV]", 65, 0, 13, 65, 0, 13);
	TH2D *h2On  = new TH2D("h2On",  "After Multiplicity;Prompt Energy [MeV];Delayed Energy [MeV]", 65, 0, 13, 65, 0, 13);
	TH2D *h2Acci = new TH2D("h2Acci", "", 65, 0, 13, 65, 0, 13);
	TH2D *h2Sig  = new TH2D("h2Sig", "IBD Candidate - Acci;Prompt Energy [MeV];Delayed Energy [MeV]", 65, 0, 13, 65, 0, 13);
	h2All->SetStats(0); h2On->SetStats(0); h2Sig->SetStats(0);
	for (TH2D* h : {h2All, h2On, h2Sig}) {
		h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045);
		h->GetXaxis()->SetTitleFont(132);   h->GetYaxis()->SetTitleFont(132);
		h->GetXaxis()->SetLabelFont(132);   h->GetYaxis()->SetLabelFont(132);
		h->SetTitleFont(132, "t");
	}

	IBD_Pair p;
	auto fill2D = [&](TTree* t, const char* label, TH2D* h2) {
		if (!t) return (Long64_t)0;
		t->SetBranchAddress("pair", &p);
		Long64_t n = t->GetEntries();
		for (Long64_t i = 0; i < n; i++) {
			t->GetEntry(i);
			h2->Fill(NpeToMeV(p._s1_energy), NpeToMeV(p._s2_energy));
			printProgress(label, i, n);
		}
		return n;
	};
	Long64_t nAll  = fill2D(tPaired,  "2D Candidate",          h2All);
	Long64_t nOn   = fill2D(tIBD,     "2D After Multiplicity", h2On);
	Long64_t nAcci = fill2D(tIBDAcci, "2D Accidental",         h2Acci);
	// Same window-width rescale DrawOverlay uses for the 1D signal subtraction.
	double acciScale2D = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
	h2Sig->Add(h2On, h2Acci, 1.0, -acciScale2D);

	TCanvas *c = new TCanvas("c2D", "Prompt vs Delayed", 1900, 650);
	c->Divide(3, 1);

	auto drawPad = [&](int pad, TH2D* h) {
		c->cd(pad);
		gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.15);
		gPad->SetTopMargin(0.12);  gPad->SetBottomMargin(0.12);
		gPad->SetLogz();
		h->Draw("COLZ");
	};
	drawPad(1, h2All);
	drawPad(2, h2On);
	drawPad(3, h2Sig);

	if (pdf.Length()) c->Print(pdf);
	std::cout << "  [OUTPUT] Prompt-vs-Delayed 2D page added." << std::endl;

	f3->Close(); f4->Close();
}

void ShowPairs(TString run_str, int nPrint = 40, bool useStep4 = true, TString pdf = "", TString tag = "", double veto_cut_us = 150.0) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);

	TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
	TString fname = useStep4
		? Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data())
		: Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data());
	TString treeName = useStep4 ? "T_IBD" : "T_Paired";

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { std::cout << "[ERROR] file not found: " << fname << std::endl; return; }

	TTree *t = (TTree*)f->Get(treeName);
	if (!t) { std::cout << "[ERROR] tree " << treeName << " missing." << std::endl; return; }

	IBD_Pair p;
	t->SetBranchAddress("pair", &p);
	Long64_t N = t->GetEntries();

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

	std::cout << "\n  Matched pairs (showing first " << (N < nPrint ? N : nPrint)
		<< " of " << N << "):" << std::endl;
	std::cout << "  ------------------------------------------------------------------" << std::endl;
	std::cout << "    #   S1_evt  subrun     dt[us]   Prompt[MeV]  Delayed[MeV]   Tot[MeV]" << std::endl;
	std::cout << "  ------------------------------------------------------------------" << std::endl;

	for (Long64_t i = 0; i < N && i < nPrint; i++) {
		t->GetEntry(i);
		double s1MeV  = NpeToMeV(p._s1_energy);
		double s2MeV  = NpeToMeV(p._s2_energy);
		double totMeV = NpeToMeV(p._total_energy);
		std::cout << Form("  %4lld  %7d  %6d  %10.3f   %10.3f   %11.3f  %9.3f\n",
				i, p._s1_evt_num, p._s1_subrun, p._dt_coinc, s1MeV, s2MeV, totMeV);
	}
	std::cout << "  ------------------------------------------------------------------" << std::endl;
	std::cout << "  Total matched pairs : " << N << std::endl;

	double eMax = 12.0; int eN = 60;   // 0.2 MeV/bin
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Signal (S1);Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hDelay  = new TH1D("hDelay",  "Delayed Signal (S2);Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);

	for (Long64_t i = 0; i < N; i++) {
		t->GetEntry(i);
		hPrompt->Fill(NpeToMeV(p._s1_energy));
		hDelay ->Fill(NpeToMeV(p._s2_energy));
	}
	styleH(hPrompt, kBlue+1);
	styleH(hDelay,  kRed+1);

	TCanvas *c = new TCanvas("cPairs", Form("Run %s | Prompt & Delayed", run_str.Data()), 1400, 600);
	c->Divide(2, 1);

	c->cd(1);/// gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
	hPrompt->SetMaximum(hPrompt->GetMaximum() * 1.25);
	hPrompt->Draw("HIST");
	//	drawWindow(S1_E_MIN_MEV, S1_E_MAX_MEV, hPrompt->GetMaximum(), kGreen+2,
	//			Form("S1 cut %.0f-%.0f MeV", S1_E_MIN_MEV, S1_E_MAX_MEV));
	//	{
	//		TLatex l; l.SetNDC(); l.SetTextFont(132); l.SetTextColor(kBlue+1); l.SetTextSize(0.045);
	//		//l.DrawLatex(0.55, 0.80, Form("Prompt (N=%lld)", N));
	//	}

	c->cd(2);// gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hDelay->SetMaximum(hDelay->GetMaximum() * 1.25);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
	hDelay->Draw("HIST");
	//	drawWindow(S2_E_MIN_MEV, S2_E_MAX_MEV, hDelay->GetMaximum(), kGreen+2,
	//			Form("S2 cut %.0f-%.0f MeV", S2_E_MIN_MEV, S2_E_MAX_MEV));
	//	{
	//		TLatex l; l.SetNDC(); l.SetTextFont(132); l.SetTextColor(kRed+1); l.SetTextSize(0.045);
	//l.DrawLatex(0.55, 0.80, "Delayed (n-Gd)");
	//l.SetTextColor(kMagenta+2);
	//l.DrawLatex(0.30, 0.55, "n-H (2.223 MeV)");
	//	}

	if (pdf == "") { TString out = Form(RESULT_DIR "ShowPairs_Run%s_%s.pdf", run_str.Data(), treeName.Data()); c->SaveAs(out); std::cout << "\n  [OUTPUT] " << out << "\n" << std::endl; }
	else           { c->Print(pdf); }
}

void DrawCutFlow(TString run_str, double veto_cut_us = 150.0, TString pdf = "", TString tag = "") {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);

	TString dir = SAMPLE_DIR;

	TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
	TChain *t1 = OpenStep1Events(run_str);   // merged or parts (light merge)
	TFile *f3 = TFile::Open(Form("%sStep3/step3_Run%s%s%s.root", dir.Data(), run_str.Data(), tag.Data(), vtag.Data()));
	TFile *f4 = TFile::Open(Form("%sStep3/step4_Run%s%s%s.root", dir.Data(), run_str.Data(), tag.Data(), vtag.Data()));
	if (!t1 || t1->GetEntries() == 0) { std::cout << "[ERROR] step1 events missing." << std::endl; return; }
	if (!f3 || f3->IsZombie()) { std::cout << "[ERROR] step3 missing." << std::endl; return; }
	if (!f4 || f4->IsZombie()) { std::cout << "[ERROR] step4 missing." << std::endl; return; }

	// ------------------------------------------------------------------
	const double eMax = 12.0; const int eN = 60;    // 0.2 MeV/bin
	TH1D *hNo   = new TH1D("hNo",   ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hVeto = new TH1D("hVeto", ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hPair = new TH1D("hPair", ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hMult = new TH1D("hMult", ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hAcci = new TH1D("hAcci", ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	TH1D *hSub  = new TH1D("hSub",  ";Prompt Energy [MeV];Events / 0.2 MeV", eN, 0, eMax);
	hMult->Sumw2(); hAcci->Sumw2(); hSub->Sumw2();  // error propagation for subtraction

	// ------------------------------------------------------------------
	// (1) No cut   (2) VETO Cut: muon flage + VETO window (150 us)
	// ------------------------------------------------------------------
	EventID ch0, ch1;
	t1->SetBranchAddress("ch0", &ch0);
	t1->SetBranchAddress("ch1", &ch1);
	Long64_t n1 = t1->GetEntries();
	for (Long64_t i = 0; i < n1; i++) {
		t1->GetEntry(i);
		double q0 = (ch0._qsum > 0) ? ch0._qsum : 0;
		double q1 = (ch1._qsum > 0) ? ch1._qsum : 0;
		double promptMeV = NpeToMeV(q0 + q1);

		hNo->Fill(promptMeV);
		if (ch0._is_muon) continue;
		if (ch0._dt >= 0 && ch0._dt < veto_cut_us) continue;
		hVeto->Fill(promptMeV);
		printProgress("CutFlow (Step1)", i, n1);
	}

	// ------------------------------------------------------------------
	// (3) IBD Candidate: Step3 pairing prompt
	// ------------------------------------------------------------------
	TTree *t3 = (TTree*)f3->Get("T_Paired");
	IBD_Pair p;
	t3->SetBranchAddress("pair", &p);
	Long64_t n3 = t3->GetEntries();
	for (Long64_t i = 0; i < n3; i++) { t3->GetEntry(i); hPair->Fill(NpeToMeV(p._s1_energy)); }

	// ------------------------------------------------------------------
	// (4) Multiplicity: Step4 isolation cut
	// ------------------------------------------------------------------
	TTree *t4 = (TTree*)f4->Get("T_IBD");
	t4->SetBranchAddress("pair", &p);
	Long64_t n4 = t4->GetEntries();
	for (Long64_t i = 0; i < n4; i++) { t4->GetEntry(i); hMult->Fill(NpeToMeV(p._s1_energy)); }

	// ------------------------------------------------------------------
	// (5) Accidental   (6) IBD Candidate - Accidental
	// ------------------------------------------------------------------
	TTree *t4a = (TTree*)f4->Get("T_IBD_Acci");
	if (t4a) {
		t4a->SetBranchAddress("pair", &p);
		Long64_t n4a = t4a->GetEntries();
		for (Long64_t i = 0; i < n4a; i++) { t4a->GetEntry(i); hAcci->Fill(NpeToMeV(p._s1_energy)); }
	}
	double acciScale4 = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;   // same window-width correction as DrawOverlay
	hSub->Add(hMult, hAcci, 1.0, -acciScale4);

	styleH(hNo,   kBlack);
	styleH(hVeto, kRed+1);
	styleH(hPair, kBlue+1);
	styleH(hMult, kOrange+1);
	styleH(hAcci, kMagenta+1);
	styleH(hSub,  kGreen+2);
	hSub->SetMarkerStyle(20); hSub->SetMarkerSize(0.4); hSub->SetMarkerColor(kGreen+2);

	TCanvas *c = new TCanvas("cCutFlow", Form("Run %s | Prompt Cut Flow", run_str.Data()), 900, 750);
	c->cd(); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13);

	hNo->SetTitle(Form("Run %s - Prompt signal ", run_str.Data()));
	hNo->SetMinimum(1);
	hNo->SetMaximum(hNo->GetMaximum() * 5);
	hNo->Draw("HIST");       
	hVeto->Draw("HIST SAME");
	hPair->Draw("HIST SAME");
	hMult->Draw("HIST SAME");
	hAcci->Draw("HIST SAME");
	hSub->Draw("E1 P SAME");

	//TLegend *leg = new TLegend(0.22, 0.22, 0.55, 0.42); AmBe
	TLegend *leg = new TLegend(0.46, 0.60, 0.88, 0.86); // BKG
	leg->SetTextFont(132); leg->SetBorderSize(3); leg->SetFillStyle(0); leg->SetTextSize(0.025);
	leg->AddEntry(hNo,   "No cut",                         "l");
	leg->AddEntry(hVeto, "After Muon Cut",                 "l");
	leg->AddEntry(hPair, "IBD Candidate",                  "l");
	leg->AddEntry(hMult, "After Multiplicity",             "l");
	leg->AddEntry(hAcci, "Accidental",                     "l");
	leg->AddEntry(hSub,  "IBD Candidate #minus Acci", "lp");
	leg->Draw();

	TString png = Form(RESULT_DIR "CutFlow_Prompt_Run%s.pdf", run_str.Data());
	if (pdf == "") c->SaveAs(png);
	else           c->Print(pdf);

	double nNo   = hNo->Integral();
	double nVeto = hVeto->Integral();
	double nPair = hPair->Integral();
	double nMult = hMult->Integral();
	double nAcci = hAcci->Integral();
	double nSub  = hSub->Integral();

	std::cout << "\n========================================================================" << std::endl;
	std::cout << "  Prompt Cut Flow  |  Run " << run_str << std::endl;
	std::cout << "------------------------------------------------------------------------" << std::endl;
	std::cout << Form("  %-18s : %10.0f   (removed: %10.0f, %5.1f%%)",
			"No cut",        nNo,   0.0,           0.0) << std::endl;
	std::cout << Form("  %-18s : %10.0f   (removed: %10.0f, %5.1f%%)",
			"Muon Veto",     nVeto, nNo-nVeto,     100.*(nNo-nVeto)/nNo) << std::endl;
	std::cout << Form("  %-18s : %10.0f   (removed: %10.0f, %5.1f%%)",
			"IBD Candidate",  nPair, nVeto-nPair,  100.*(nVeto-nPair)/nVeto) << std::endl;
	std::cout << Form("  %-18s : %10.0f   (removed: %10.0f, %5.1f%%)",
			"Multiplicity",  nMult, nPair-nMult,   100.*(nPair-nMult)/nPair) << std::endl;
	std::cout << Form("  %-18s : %10.0f   (subtracted from Multiplicity)",
			"Accidental",    nAcci) << std::endl;
	std::cout << Form("  %-18s : %10.0f   (= Multiplicity - Accidental)",
			"IBD - Acci",    nSub) << std::endl;
	std::cout << "------------------------------------------------------------------------" << std::endl;
	std::cout << "  Saved: " << png << std::endl;
	std::cout << "========================================================================\n" << std::endl;
}
// ============================================================================
void DrawSingles(int run, double veto_cut_us = 150.0, TString pdf = "", Long64_t maxEvt = 5000000) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	char run_str[100]; sprintf(run_str, "%06d", run);

	TString dir = SAMPLE_DIR;

	TChain *t1 = OpenStep1Events(run_str);   // merged or parts (light merge)
	if (!t1 || t1->GetEntries() == 0) { std::cout << "[ERROR] step1 events missing." << std::endl; return; }

	EventID ch0, ch1;
	t1->SetBranchAddress("ch0", &ch0);
	t1->SetBranchAddress("ch1", &ch1);
	Long64_t n1 = t1->GetEntries();
	if (maxEvt > 0 && n1 > maxEvt) {
		std::cout << Form("[INFO] Sampling %lld / %lld events (stride=%lld)",
				maxEvt, n1, n1/maxEvt) << std::endl;
	}
	Long64_t stride = (maxEvt > 0 && n1 > maxEvt) ? n1 / maxEvt : 1;

	// Pad1: energy spectrum
	TH1D *hEno  = new TH1D("hEno",  ";Energy [MeV];Events / 0.2 MeV", 60, 0, 12.0);
	TH1D *hEmu  = new TH1D("hEmu",  ";Energy [MeV];Events / 0.2 MeV", 60, 0, 12.0);
	// Pad2: low-energy zoom (0~5 MeV, 0.2 MeV/bin)
	TH1D *hEzo  = new TH1D("hEzo",  ";Energy [MeV];Events / 0.2 MeV", 25, 0, 5.0);
	TH1D *hEzmu = new TH1D("hEzmu", ";Energy [MeV];Events / 0.2 MeV", 25, 0, 5.0);
	// Pad3: inter-event dT (10 us/bin, 0~2000 us)
	TH1D *hDT   = new TH1D("hDT",   ";#Deltat_{singles} [#mus];Entries / 10 #mus", 200, 0, 2000.0);
	TH1D *hDTmu = new TH1D("hDTmu", ";#Deltat_{singles} [#mus];Entries / 10 #mus", 200, 0, 2000.0);
	// Pad4: time since last muon (dt_since_muon), 5 us/bin, 0~1000 us
	TH1D *hMuDT = new TH1D("hMuDT", ";t_{since muon} [#mus];Entries / 5 #mus", 200, 0, 1000.0);

	double prevT_no = -1, prevT_mu = -1;
	for (Long64_t i = 0; i < n1; i += stride) {
		t1->GetEntry(i);
		double eMeV = NpeToMeV(ch0._qsum + ch1._qsum);
		double tUs  = ch0._timestamp * DAQ_NS_TO_US;
		bool   isMu = ch0._is_muon;
		bool   inWin= (ch0._dt >= 0 && ch0._dt < veto_cut_us);

		hEno->Fill(eMeV);
		hEzo->Fill(eMeV);
		if (prevT_no > 0) hDT->Fill(tUs - prevT_no);
		prevT_no = tUs;

		if (!isMu && ch0._dt >= 0) hMuDT->Fill(ch0._dt);

		if (isMu || inWin) continue;
		hEmu->Fill(eMeV);
		hEzmu->Fill(eMeV);
		if (prevT_mu > 0) hDTmu->Fill(tUs - prevT_mu);
		prevT_mu = tUs;
	}

	for (TH1 *h : {(TH1*)hEno,(TH1*)hEmu,(TH1*)hEzo,(TH1*)hEzmu,
			(TH1*)hDT,(TH1*)hDTmu,(TH1*)hMuDT}) simplestyle(h);

	auto setS = [](TH1 *h, Color_t c) { h->SetLineColor(c); h->SetLineWidth(2); };
	setS(hEno,kBlack); setS(hEmu,kRed+1);
	setS(hEzo,kBlack); setS(hEzmu,kRed+1);
	setS(hDT, kBlack); setS(hDTmu,kRed+1);
	setS(hMuDT, kBlue+1);

	auto mkLeg = [](double x1,double y1,double x2,double y2) {
		TLegend *l = new TLegend(x1,y1,x2,y2);
		l->SetTextFont(132); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.042);
		return l;
	};

	TCanvas *c = new TCanvas("cSingles", Form("Run %s | Single Events", run_str), 1600, 1200);
	c->Divide(2, 2);

	// Pad1: full energy, log
	c->cd(1); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
	TString sampTag = (stride > 1) ? Form(" [1/%lld sampled]", stride) : "";
	hEno->SetTitle(Form("Run %s  |  Single Energy Spectrum%s", run_str, sampTag.Data()));
	hEno->SetMinimum(1);
	hEno->Draw("HIST"); hEmu->Draw("HIST SAME");
	{ auto *leg = mkLeg(0.45,0.72,0.88,0.88);
		leg->AddEntry(hEno,"No cut","l"); leg->AddEntry(hEmu,"After Muon Cut","l"); leg->Draw(); }

	// Pad2: low-energy zoom, linear
	c->cd(2); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
	hEzo->SetTitle("Low Energy Zoom (0#minus5 MeV)");
	hEzo->Draw("HIST"); hEzmu->Draw("HIST SAME");
	{ auto *leg = mkLeg(0.45,0.72,0.88,0.88);
		leg->AddEntry(hEzo,"No cut","l"); leg->AddEntry(hEzmu,"After Muon Cut","l"); leg->Draw(); }

	// Pad3: inter-event dT, log
	c->cd(3); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
	hDT->SetTitle("Inter-event #Deltat (singles)");
	hDT->SetMinimum(1);
	hDT->Draw("HIST"); hDTmu->Draw("HIST SAME");
	{ auto *leg = mkLeg(0.45,0.72,0.88,0.88);
		leg->AddEntry(hDT,"No cut","l"); leg->AddEntry(hDTmu,"After Muon Cut","l"); leg->Draw(); }

	// Pad4: time since last muon (veto window)
	c->cd(4); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
	hMuDT->SetTitle("Time Since Last Muon");
	hMuDT->SetMinimum(1);
	hMuDT->Draw("HIST");
	double ymax = hMuDT->GetMaximum();
	TLine *lv = new TLine(veto_cut_us, 1, veto_cut_us, ymax);
	lv->SetLineColor(kRed+1); lv->SetLineStyle(2); lv->SetLineWidth(2); lv->Draw();
	TLatex tlv; tlv.SetTextFont(132); tlv.SetTextColor(kRed+1); tlv.SetTextSize(0.04);
	tlv.DrawLatex(veto_cut_us + 10, ymax * 0.5, Form("Veto %.0f #mus", veto_cut_us));
	{ auto *leg = mkLeg(0.45,0.72,0.88,0.88);
		leg->AddEntry(hMuDT,"t_{since muon}","l");
		leg->AddEntry(lv,Form("Veto %.0f #mus",veto_cut_us),"l"); leg->Draw(); }

	TString outpdf = Form(RESULT_DIR "Singles_Run%s.pdf", run_str);
	if (pdf == "") c->SaveAs(outpdf);
	else           c->Print(pdf);

	std::cout << Form("\n  [DrawSingles] Run %s  |  No cut: %.0f  Muon Veto: %.0f",
			run_str, hEno->Integral(), hEmu->Integral()) << std::endl;
	delete t1;
}

// ============================================================================
// DrawEventDisplay: X=sequential event index, Y=dT to next event
//   S1 (Prompt)  → red    (dT to next is short = dt_coinc)
//   S2 (Delayed) → blue   (dT from previous  = dt_coinc, displayed same scale)
//   Singles      → black
// ============================================================================
void DrawEventDisplay(int run, double veto_cut_us = 150.0, TString pdf = "", Long64_t maxEvt = 300000) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	char run_str[100]; sprintf(run_str, "%06d", run);

	TString dir = SAMPLE_DIR;

	// --- 1. Load pair times from Step4 ---
	TFile *f4 = TFile::Open(Form("%sStep3/step4_Run%s.root", dir.Data(), run_str));
	if (!f4 || f4->IsZombie()) { printf("[ERROR] step4 missing\n"); return; }
	TTree *tIBD = (TTree*)f4->Get("T_IBD");
	if (!tIBD) { printf("[ERROR] T_IBD missing\n"); return; }

	IBD_Pair pair;
	tIBD->SetBranchAddress("pair", &pair);
	Long64_t nPairs = tIBD->GetEntries();

	// Use sorted vectors + lower_bound for fast time lookup
	std::vector<double> s1T, s2T;
	s1T.reserve(nPairs); s2T.reserve(nPairs);
	for (Long64_t i = 0; i < nPairs; i++) {
		tIBD->GetEntry(i);
		s1T.push_back(pair._s1_abs_time);
		s2T.push_back(pair._s2_abs_time);
	}
	std::sort(s1T.begin(), s1T.end());
	std::sort(s2T.begin(), s2T.end());
	f4->Close();

	// 0.1 µs tolerance for time matching (DAQ timestamp resolution)
	const double tTol = 0.1;
	auto inVec = [&tTol](const std::vector<double>& v, double t) -> bool {
		auto it = std::lower_bound(v.begin(), v.end(), t - tTol);
		return (it != v.end() && *it <= t + tTol);
	};

	// --- 2. Load Step1 events ---
	TChain *t1 = OpenStep1Events(run_str);   // merged or parts (light merge)
	if (!t1 || t1->GetEntries() == 0) { printf("[ERROR] step1 events missing\n"); return; }

	EventID ch0, ch1;
	t1->SetBranchAddress("ch0", &ch0);
	t1->SetBranchAddress("ch1", &ch1);
	Long64_t n1 = t1->GetEntries();
	Long64_t stride = (maxEvt > 0 && n1 > maxEvt) ? n1 / maxEvt : 1;

	// Temporary storage
	struct EvtPoint { double x; double y; int col; }; // col: 0=black,1=red,2=blue
	std::vector<EvtPoint> pts;
	pts.reserve(std::min(n1, maxEvt) + (Long64_t)nPairs * 2);

	double prevT = -1;
	Long64_t idx = 0; // sequential display index

	printf("  [EventDisplay] Loading %lld events (stride %lld)...\n", n1, stride);
	for (Long64_t i = 0; i < n1; i++) {
		t1->GetEntry(i);
		double tUs = ch0._timestamp * DAQ_NS_TO_US;

		// Always include S1/S2 events; sample everything else
		bool isS1 = inVec(s1T, tUs);
		bool isS2 = inVec(s2T, tUs);
		bool include = isS1 || isS2 || (i % stride == 0);

		if (include && prevT > 0) {
			double dt = tUs - prevT;
			if (dt > 0) {
				int col = isS1 ? 1 : (isS2 ? 2 : 0);
				// For S2: show dT_backward (= dt_coinc) by reusing dt which is ~dt_coinc
				pts.push_back({(double)idx, dt, col});
				idx++;
			}
		}
		if (include) prevT = tUs;
		printProgress("EventDisplay", i, n1);
	}
	delete t1;

	// --- 3. Build TGraphs ---
	std::vector<double> xB, yB, xR, yR, xBl, yBl;
	for (auto& pt : pts) {
		if      (pt.col == 0) { xB.push_back(pt.x);  yB.push_back(pt.y);  }
		else if (pt.col == 1) { xR.push_back(pt.x);  yR.push_back(pt.y);  }
		else                  { xBl.push_back(pt.x); yBl.push_back(pt.y); }
	}

	auto makeG = [](std::vector<double>& x, std::vector<double>& y,
			Color_t col, Style_t mk, Size_t sz) -> TGraph* {
		TGraph *g = new TGraph((int)x.size(), x.data(), y.data());
		g->SetMarkerColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(sz);
		g->SetLineColor(col);
		return g;
	};

	TGraph *gBlack = makeG(xB,  yB,  kBlack,   1, 0.3);  // singles: tiny dot
	TGraph *gRed   = makeG(xR,  yR,  kRed+1,  20, 0.8);  // S1 Prompt
	TGraph *gBlue  = makeG(xBl, yBl, kBlue+1, 21, 0.8);  // S2 Delayed

	TString sampTag = stride > 1 ? Form(" [1/%lld sampled]", stride) : "";
	TString title   = Form("Run %s  Event Display%s;Sequential Event Index;#Deltat to Next [#mus]",
			run_str, sampTag.Data());

	TCanvas *c = new TCanvas("cEvtDisp", Form("Run %s | Event Display", run_str), 1400, 600);
	c->SetLeftMargin(0.12); c->SetBottomMargin(0.14);
	gPad->SetLogy();

	// Draw frame first
	double ymin = 1e-1, ymax = 1e7;
	TH2D *hFrame = new TH2D("hFrame", title, 1, 0, (double)idx, 1, ymin, ymax);
	hFrame->GetXaxis()->SetTitleFont(132); hFrame->GetYaxis()->SetTitleFont(132);
	hFrame->GetXaxis()->SetLabelFont(132); hFrame->GetYaxis()->SetLabelFont(132);
	hFrame->GetXaxis()->SetTitleSize(0.048); hFrame->GetYaxis()->SetTitleSize(0.048);
	hFrame->GetXaxis()->SetLabelSize(0.042); hFrame->GetYaxis()->SetLabelSize(0.042);
	hFrame->SetStats(0);
	hFrame->Draw();

	if (!xB.empty())  gBlack->Draw("P SAME");
	if (!xR.empty())  gRed->Draw("P SAME");
	if (!xBl.empty()) gBlue->Draw("P SAME");

	// Coincidence window lines
	TLine *lo = new TLine(0, DT_MIN_US, idx, DT_MIN_US);
	TLine *hi = new TLine(0, DT_MAX_US, idx, DT_MAX_US);
	for (TLine *l : {lo, hi}) {
		l->SetLineColor(kGreen+2); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
	}
	TLatex tl; tl.SetTextFont(132); tl.SetTextColor(kGreen+2); tl.SetTextSize(0.038);
	tl.DrawLatex(idx * 0.01, DT_MIN_US * 1.5, Form("%.0f #mus", DT_MIN_US));
	tl.DrawLatex(idx * 0.01, DT_MAX_US * 1.5, Form("%.0f #mus", DT_MAX_US));

	TLegend *leg = new TLegend(0.70, 0.72, 0.92, 0.90);
	leg->SetTextFont(132); leg->SetTextSize(0.040);
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->AddEntry(gBlack, "Single",          "p");
	leg->AddEntry(gRed,   Form("Prompt (S1, N=%d)", (int)xR.size()),  "p");
	leg->AddEntry(gBlue,  Form("Delayed (S2, N=%d)", (int)xBl.size()), "p");
	leg->Draw();

	if (pdf == "") c->SaveAs(Form(RESULT_DIR "EventDisplay_Run%s.pdf", run_str));
	else           c->Print(pdf);

	printf("\n  Singles: %d  S1: %d  S2: %d\n",
			(int)xB.size(), (int)xR.size(), (int)xBl.size());
}

// Livetime for one run tag, summed from the monitor summary. Truncated
// last-subruns (see RateMonitor.C's MIN_SUBRUN_DUR_S) are skipped: their
// recorded duration is a fraction of the real one and would inflate every rate.
static double LivetimeOf(TString runTag) {
	double sum = 0;
	TObjArray *a = runTag.Tokenize("+");
	for (int i = 0; i < a->GetEntries(); ++i) {
		TString r = ((TObjString*)a->At(i))->GetString();
		TString mon = Form("%sMonitor/monitor_Run%s.root", SAMPLE_DIR, r.Data());
		if (gSystem->AccessPathName(mon)) { printf("  [WARN] no monitor summary for %s\n", r.Data()); continue; }
		TFile *f = TFile::Open(mon, "READ");
		if (f && !f->IsZombie()) {
			TTree *t = (TTree*)f->Get("T_Monitor");
			if (t) {
				Double_t d; t->SetBranchAddress("duration_sec", &d);
				for (Long64_t k = 0; k < t->GetEntries(); ++k) { t->GetEntry(k); if (d >= 30.0) sum += d; }
			}
			f->Close();
		}
	}
	delete a;
	return sum;
}

// Final page: every stage of the selection expressed as a rate, so the
// candidate sample, what the multiplicity cut removed, the accidental floor
// and the subtracted signal can all be compared in the same units.
static void DrawRateSummary(TString run_str, TString pdf, TString tag, double veto_cut_us) {
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
	TFile *f3 = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));
	TFile *f4 = TFile::Open(Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", run_str.Data(), tag.Data(), vtag.Data()));
	if (!f3 || f3->IsZombie() || !f4 || f4->IsZombie()) { printf("  [WARN] rate summary: step3/4 missing\n"); return; }

	TTree *tP  = (TTree*)f3->Get("T_Paired");
	TTree *tPA = (TTree*)f3->Get("T_Paired_Acci");
	TTree *tI  = (TTree*)f4->Get("T_IBD");
	TTree *tIA = (TTree*)f4->Get("T_IBD_Acci");
	if (!tP || !tI) { printf("  [WARN] rate summary: trees missing\n"); return; }

	Long64_t nCand  = tP->GetEntries();
	Long64_t nCandA = tPA ? tPA->GetEntries() : 0;
	Long64_t nMult  = tI->GetEntries();
	Long64_t nAcci  = tIA ? tIA->GetEntries() : 0;
	Long64_t nRej   = nCand - nMult;

	// Prompt / delayed singles rate: how many distinct S1 and S2 events the
	// candidate sample was built from (one prompt per delayed by construction,
	// so the candidate count IS the delayed count).
	double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
	double nSignal   = nMult - acciScale * nAcci;

	double lt = LivetimeOf(run_str);
	bool haveLt = lt > 0;
	double perDay = haveLt ? 86400.0 / lt : 0.0;

	TCanvas *cR = new TCanvas("cRate", "Rate summary", 800, 800);
	TLatex l; l.SetNDC(); l.SetTextFont(132);
	double x = 0.08, dy = 0.048, y = 0.94;
	l.SetTextSize(0.042);
	l.DrawLatex(x, y, Form("Run %s%s   Rate Summary", run_str.Data(), tag.Data())); y -= dy * 1.15;
	l.SetTextSize(0.031);
	if (haveLt) l.DrawLatex(x, y, Form("livetime = %.3f d  (%.0f s)", lt / 86400.0, lt));
	else        l.DrawLatex(x, y, "livetime = N/A (no monitor summary) -- counts only");
	y -= dy * 1.1;
	l.DrawLatex(x, y, "------------------------------------------------------------"); y -= dy;

	auto row = [&](const char* name, double n, bool isSub = false) {
		if (isSub) l.SetTextColor(kRed + 1);
		if (haveLt) l.DrawLatex(x, y, Form("%-30s %10.0f   %8.2f /day   %9.3e Hz",
					name, n, n * perDay, n / lt));
		else        l.DrawLatex(x, y, Form("%-30s %10.0f", name, n));
		if (isSub) l.SetTextColor(kBlack);
		y -= dy;
	};

	l.DrawLatex(x, y, Form("%-30s %10s   %8s        %9s", "stage", "counts",
				haveLt ? "rate" : "", haveLt ? "" : "")); y -= dy * 0.9;

	row("IBD pair (candidate)",        (double)nCand);
	row("  accidental candidate",      (double)nCandA);
	y -= dy * 0.3;
	row("Mult. rejected (background)", (double)nRej);
	row("After multiplicity cut",      (double)nMult);
	row("Accidental (off-window)",     (double)nAcci);
	row("Accidental scaled",           acciScale * nAcci);
	y -= dy * 0.3;
	l.DrawLatex(x, y, "------------------------------------------------------------"); y -= dy;
	row("FINAL signal (Mult - Acci)",  nSignal, true);
	y -= dy * 0.4;

	l.SetTextSize(0.029);
	l.DrawLatex(x, y, Form("Mult. rejection = %.1f%%   Acci/Mult = %.4f",
				nCand > 0 ? 100.0 * nRej / nCand : 0.0,
				nMult > 0 ? (double)nAcci / nMult : 0.0)); y -= dy;
	l.DrawLatex(x, y, Form("S2 window %.2f - %.2f MeV   dT [%.0f, %.0f] us   acci @ %.0f us",
				S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, DT_ACCI_US)); y -= dy;
	l.DrawLatex(x, y, Form("accidental window-width scale = %.4f", acciScale));

	cR->Print(pdf);
	f3->Close(); f4->Close();
	printf("  [rate] cand=%lld rej=%lld mult=%lld acci=%lld signal=%.1f  livetime=%.3f d\n",
			nCand, nRej, nMult, nAcci, nSignal, lt / 86400.0);
}

static void DrawIBDImpl(TString run_str, TString tag = "", double veto_cut_us = 150.0, bool doCutFlow = false) {
    // tag: "" (default/n-Gd files), "_nGd", or "_nH" -> reads step3/step4_Run<run_str><tag>.root
    if      (tag == "_nH")  SetChannel(CH_NH);
    else if (tag == "_nGd") SetChannel(CH_NGD);

    TString vtagPdf = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
    TString pdf   = Form(RESULT_DIR "IBD_Run%s%s%s.pdf", run_str.Data(), tag.Data(), vtagPdf.Data());
    TString open  = pdf + "(";
    TString close = pdf + ")";

    std::cout << "\n========================================" << std::endl;
    std::cout << Form("  DrawIBD  Run %s%s", run_str.Data(), tag.Data()) << std::endl;
    std::cout << "========================================" << std::endl;

    int nStep = doCutFlow ? 6 : 5;

    std::cout << Form("\n  [1/%d] Overlay (dT, S1, S2) + Candidate-only page ...", nStep) << std::endl;
    DrawOverlay(run_str, open, false, tag, veto_cut_us);

    std::cout << Form(  "  [2/%d] Prompt vs Delayed 2D ...", nStep) << std::endl;
    DrawPromptDelayed2D(run_str, pdf, tag, veto_cut_us);

    std::cout << Form(  "  [3/%d] Pair list ...", nStep) << std::endl;
    ShowPairs(run_str, 40, true, pdf, tag, veto_cut_us);

    std::cout << Form(  "  [4/%d] Final signal only (Prompt, Delayed) ...", nStep) << std::endl;
    DrawOverlay(run_str, pdf, true, tag, veto_cut_us);

    if (doCutFlow) {
        std::cout << Form("  [5/%d] Cut flow ...", nStep) << std::endl;
        DrawCutFlow(run_str, veto_cut_us, pdf, tag);
    }

    std::cout << Form(  "  [%d/%d] Rate summary ...", nStep, nStep) << std::endl;
    DrawRateSummary(run_str, close, tag, veto_cut_us);

    std::cout << "\n  Done ->  " << pdf << "\n" << std::endl;
}

void DrawIBD(int run, TString tag = "", double veto_cut_us = 150.0, bool doCutFlow = false) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    DrawIBDImpl(run_str, tag, veto_cut_us, doCutFlow);
}

// Merged-run overload: pass a raw run tag string with NO "Run" prefix, e.g. "004237+004238"
void DrawIBD(TString runTag, TString tag = "", double veto_cut_us = 150.0, bool doCutFlow = false) {
    DrawIBDImpl(runTag, tag, veto_cut_us, doCutFlow);
}

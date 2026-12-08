// Wide- vs narrow-window comparison for the AmBe (run 4221) capture peaks.
//
// The default n-H / n-Gd selection window in Essential/AnalysisCondition.h is
// mu+-2sigma, taken from an earlier fit that itself used _NPE_MEV = 508.818.
// Fitting a Gaussian inside that window is circular AND biased: the fit range
// (mu-1.2sigma .. mu+2.4sigma) reaches past the cut on the high side, so the
// upper tail is simply missing and sigma comes out too small.
//
// RunBothChannelsWide.C re-ran the pairing with the window opened to ~mu+-5sigma
// (step4wide_*). Here we fit both and quantify the bias.
//
// Usage:  root -l -b -q 'DrawWideVsNarrow.C+'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TMath.h>
#include <fstream>
#include <iostream>
#include "../Essential/PathCondition.h"   // RESULT_DIR

struct FitOut { double mu, muErr, sigma, sigmaErr, R, RErr, RSys, lo, hi; long long n; };

// Systematic on the resolution from the two arbitrary choices in the fit:
// how wide a range we fit over, and how coarsely the peak is binned. Mirrors
// CalcSystematicError() in BkgSubtraction2.C (same scale/rebin variations),
// except the spread is taken on R = sigma/mu rather than on mu alone.
static double ResolutionSys(TH1D* h, double m, double s) {
	std::vector<double> vals;

	// (a) fit-range variation
	const double scales[] = {0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2};
	for (double sc : scales) {
		TF1 f("f_sys_range", "gaus", m - 1.2 * sc * s, m + 2.4 * sc * s);
		f.SetParameters(h->GetMaximum(), m, s);
		if ((int)h->Fit(&f, "RQ0N") == 0 && f.GetParameter(1) != 0)
			vals.push_back(f.GetParameter(2) / f.GetParameter(1) * 100.0);
	}
	// (b) rebin variation, range held fixed
	const int rebins[] = {1, 2, 3, 4};
	for (int rb : rebins) {
		TH1D* hc = (TH1D*)h->Clone(Form("%s_sysrb%d", h->GetName(), rb));
		hc->SetDirectory(nullptr);
		if (rb > 1) hc->Rebin(rb);
		TF1 f("f_sys_rebin", "gaus", m - 1.2 * s, m + 2.4 * s);
		f.SetParameters(hc->GetMaximum(), m, s);
		if ((int)hc->Fit(&f, "RQ0N") == 0 && f.GetParameter(1) != 0)
			vals.push_back(f.GetParameter(2) / f.GetParameter(1) * 100.0);
		delete hc;
	}

	if (vals.size() < 2) return 0.0;
	double mean = 0; for (double v : vals) mean += v; mean /= vals.size();
	double sq = 0;   for (double v : vals) sq += (v - mean) * (v - mean);
	return TMath::Sqrt(sq / vals.size());
}

static FitOut FitPeak(TH1D* h, double preLo, double preHi) {
	FitOut o{};
	TF1 pre("pre", "gaus", preLo, preHi);
	h->Fit(&pre, "RQ0N");
	double m = pre.GetParameter(1), s = pre.GetParameter(2);
	// same range convention as BkgSubtraction2.C's FinalFit()
	TF1 fin("fin", "gaus", m - 1.2 * s, m + 2.4 * s);
	h->Fit(&fin, "RQ0N");
	o.mu = fin.GetParameter(1);  o.muErr = fin.GetParError(1);
	o.sigma = fin.GetParameter(2); o.sigmaErr = fin.GetParError(2);
	o.R = o.sigma / o.mu * 100.0;
	o.RErr = o.R * TMath::Sqrt(TMath::Power(o.sigmaErr / o.sigma, 2) +
	                           TMath::Power(o.muErr / o.mu, 2));
	o.RSys = ResolutionSys(h, m, s);
	o.lo = m - 1.2 * s; o.hi = m + 2.4 * s;
	return o;
}

void DrawWideVsNarrow() {
	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz"); gStyle->SetTitleFont(132, "t");
	gStyle->SetLabelFont(132, "xyz"); gStyle->SetLegendFont(132);
	gStyle->SetOptStat(0); gStyle->SetOptFit(0);
	gStyle->SetFrameLineWidth(2);

	const char* tags[2]  = { "nH", "nGd" };
	const char* names[2] = { "n-H (2.223 MeV)", "n-Gd (~8 MeV)" };
	double hLo[2] = { 700, 3200 }, hHi[2] = { 1950, 5600 };
	double pLo[2] = { 1100, 3900 }, pHi[2] = { 1600, 4900 };

	std::ofstream csv(RESULT_DIR "AmBe4221_WideVsNarrow.csv");
	csv << "channel,window,NPE,NPE_err,sigma,sigma_err,resolution_pct,resolution_stat,resolution_sys,entries\n";

	TCanvas *c = new TCanvas("c", "AmBe wide vs narrow", 1500, 650);
	c->Divide(2, 1);

	for (int i = 0; i < 2; ++i) {
		TFile fN(Form("%sStep3/step4_Run004221_%s.root",     SAMPLE_DIR, tags[i]));
		TFile fW(Form("%sStep3/step4wide_Run004221_%s.root", SAMPLE_DIR, tags[i]));
		TTree *tN = (TTree*)fN.Get("T_IBD");
		TTree *tW = (TTree*)fW.Get("T_IBD");
		if (!tN || !tW) { std::cerr << "[ERROR] missing tree for " << tags[i] << std::endl; continue; }

		TH1D *hN = new TH1D(Form("hN_%s", tags[i]), "", 500, hLo[i], hHi[i]);
		TH1D *hW = new TH1D(Form("hW_%s", tags[i]), "", 500, hLo[i], hHi[i]);
		tN->Draw(Form("pair._s2_energy>>hN_%s", tags[i]), "", "goff");
		tW->Draw(Form("pair._s2_energy>>hW_%s", tags[i]), "", "goff");
		// Detach only AFTER filling: TTree::Draw("...>>hname") resolves the
		// target by name through the current directory, so detaching earlier
		// makes it silently fill a different histogram and leave these empty.
		// Needed because fN/fW close at the end of this iteration and would
		// otherwise take the histograms (and the canvas's pointers) with them.
		hN->SetDirectory(nullptr);
		hW->SetDirectory(nullptr);

		FitOut oN = FitPeak(hN, pLo[i], pHi[i]);
		FitOut oW = FitPeak(hW, pLo[i], pHi[i]);
		oN.n = tN->GetEntries(); oW.n = tW->GetEntries();

		csv << tags[i] << ",narrow(+-2sigma)," << oN.mu << "," << oN.muErr << "," << oN.sigma << ","
		    << oN.sigmaErr << "," << oN.R << "," << oN.RErr << "," << oN.RSys << "," << oN.n << "\n";
		csv << tags[i] << ",wide(+-5sigma)," << oW.mu << "," << oW.muErr << "," << oW.sigma << ","
		    << oW.sigmaErr << "," << oW.R << "," << oW.RErr << "," << oW.RSys << "," << oW.n << "\n";

		printf("\n=== %s ===\n", names[i]);
		printf("  narrow : NPE = %8.2f   R = %.3f +- %.3f(stat) +- %.3f(sys) %%   (N=%lld)\n",
		       oN.mu, oN.R, oN.RErr, oN.RSys, oN.n);
		printf("  wide   : NPE = %8.2f   R = %.3f +- %.3f(stat) +- %.3f(sys) %%   (N=%lld)\n",
		       oW.mu, oW.R, oW.RErr, oW.RSys, oW.n);
		double diff = oW.R - oN.R;
		double diffErr = TMath::Sqrt(oW.RSys * oW.RSys + oN.RSys * oN.RSys);
		printf("  bias   : narrow low by %.3f %% abs (%.1f %% rel), fit-sys on the difference = %.3f\n",
		       diff, diff / oW.R * 100.0, diffErr);
		printf("           -> %s\n", (diff > 2 * diffErr) ? "SIGNIFICANT vs fit systematic"
		                                                  : "NOT significant vs fit systematic");

		c->cd(i + 1);
		gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetLogy();
		hW->SetTitle(Form("%s;Q_{npe};Entries / bin", names[i]));
		hW->SetLineColor(kBlack); hW->SetLineWidth(2);
		hN->SetLineColor(kRed);   hN->SetLineWidth(2);
		hW->Draw("hist"); hN->Draw("hist same");

		TF1 *fw = new TF1(Form("fw%d", i), "gaus", oW.lo, oW.hi);
		fw->SetParameters(hW->GetMaximum(), oW.mu, oW.sigma);
		fw->SetLineColor(kBlue); fw->SetLineWidth(2); fw->Draw("same");

		TLegend *leg = new TLegend(0.15, 0.70, 0.52, 0.87);
		leg->AddEntry(hW, Form("wide: R = %.3f #pm %.3f%%", oW.R, TMath::Sqrt(oW.RErr*oW.RErr+oW.RSys*oW.RSys)), "l");
		leg->AddEntry(hN, Form("narrow: R = %.3f #pm %.3f%%", oN.R, TMath::Sqrt(oN.RErr*oN.RErr+oN.RSys*oN.RSys)), "l");
		leg->AddEntry(fw, "Gaussian fit (wide)", "l");
		leg->SetBorderSize(0); leg->SetFillStyle(0); leg->Draw();

		TLatex *tx = new TLatex();
		tx->SetTextFont(132); tx->SetTextSize(0.033); tx->SetNDC();
		tx->DrawLatex(0.15, 0.65, Form("narrow window truncates the peak #Rightarrow #sigma biased low by %.1f%%",
		                               (oW.R - oN.R) / oW.R * 100.0));
	}

	csv.close();
	c->SaveAs(RESULT_DIR "AmBe4221_WideVsNarrow.png");
	std::cout << "\n[SAVED] " << RESULT_DIR << "AmBe4221_WideVsNarrow.png" << std::endl;
	std::cout << "[SAVED] " << RESULT_DIR << "AmBe4221_WideVsNarrow.csv" << std::endl;
}

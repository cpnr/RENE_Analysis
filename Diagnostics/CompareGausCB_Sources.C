#include "../Essential/PathCondition.h"
// Gaussian vs Crystal-Ball on the background-subtracted Total NPE (hTotQ,
// channel 2) source peaks. No polynomial continuum here -- BkgSubtraction2.C
// already subtracts source-run minus background-run, so unlike the raw AmBe
// pairing spectra there should be no leftover continuum to model.
//
// Usage:  root -l -b -q 'CompareGausCB_Sources.C+'
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TMath.h>
#include <cstdio>

static double CrystalBall(double* x, double* p) {
	double N = p[0], mu = p[1], sg = p[2], a = p[3], n = p[4];
	double t = (x[0] - mu) / sg;
	if (t > -a) return N * TMath::Exp(-0.5 * t * t);
	double A = TMath::Power(n / a, n) * TMath::Exp(-0.5 * a * a);
	double B = n / a - a;
	return N * A * TMath::Power(B - t, -n);
}

static void FitOne(const char* label, int run, int bkg, double lo, double hi) {
	TFile f(Form(SAMPLE_DIR "Results_Step2/Result_Src%06d_Bkg%06d.root", run, bkg));
	TH1D *h = (TH1D*)f.Get("hTotQ_SubFitted");
	if (!h) { printf("%-14s [ERROR] hTotQ_SubFitted not found\n", label); return; }
	h = (TH1D*)h->Clone(Form("h_%s", label)); h->SetDirectory(nullptr);

	TF1 pre("pre", "gaus", lo, hi);
	h->Fit(&pre, "RQ0N");
	double m0 = pre.GetParameter(1), s0 = pre.GetParameter(2), A0 = pre.GetParameter(0);

	// Gaussian, BkgSubtraction2 convention range
	TF1 g("g", "gaus", m0 - 1.2 * s0, m0 + 2.4 * s0);
	h->Fit(&g, "RQ0N");
	double gMu = g.GetParameter(1), gSg = g.GetParameter(2);
	double gChi2ndf = g.GetNDF() > 0 ? g.GetChisquare() / g.GetNDF() : -1;

	// Crystal Ball, wider symmetric range so the tail (if any) is visible
	TF1 cb("cb", CrystalBall, m0 - 4 * s0, m0 + 4 * s0, 5);
	cb.SetParameters(A0, m0, s0, 1.5, 5.0);
	cb.SetParLimits(3, 0.3, 6.0);
	cb.SetParLimits(4, 0.5, 80.0);
	h->Fit(&cb, "RQ0N");
	double cMu = cb.GetParameter(1), cSg = cb.GetParameter(2);
	double cChi2ndf = cb.GetNDF() > 0 ? cb.GetChisquare() / cb.GetNDF() : -1;

	printf("%-14s Gaus: R=%.3f%% chi2/ndf=%6.1f   |   CB: R=%.3f%% chi2/ndf=%6.1f  (alpha=%.2f n=%.1f)  diff=%.2f%%\n",
	       label, gSg / gMu * 100.0, gChi2ndf, cSg / cMu * 100.0, cChi2ndf,
	       cb.GetParameter(3), cb.GetParameter(4),
	       (gSg / gMu - cSg / cMu) / (cSg / cMu) * 100.0);
}

void CompareGausCB_Sources() {
	printf("%-14s %-40s %-40s\n", "source", "Gaussian (current)", "Crystal Ball");
	FitOne("Cs137",   3917, 4084, 300, 500);
	FitOne("Zn65",    3930, 4084, 550, 700);
	FitOne("Co60",    3943, 4084, 1250, 1650);
	FitOne("Na22_127", 3981, 4084, 600, 800);
	FitOne("Na22_Sum", 3981, 4084, 1100, 1400);
	FitOne("nH_Cf252", 3969, 4084, 1200, 1500);
	FitOne("nGd_Cf252",3969, 4084, 4200, 4800);
}

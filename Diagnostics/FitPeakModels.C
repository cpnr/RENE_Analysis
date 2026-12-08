// Is "sigma/mu from a Gaussian fit" even well defined for the AmBe capture peaks?
//
// ScanFitRange.C showed sigma shrinking monotonically as the fit window narrows
// (n-H: R = 8.17% at -1.2/+2.4 sigma down to 5.87% at +-0.5 sigma) while chi2/ndf
// improves all the way. That is the signature of a peak with non-Gaussian tails
// sitting on a continuum: a bare Gaussian has no way to absorb either, so the
// answer just tracks whatever window you picked.
//
// Fix the window instead of tuning it: fit peak + background together over a
// wide range, so the continuum is modelled rather than swallowed by sigma.
//
//   A  gaus                          (reference, current practice)
//   B  gaus + pol1                   (linear continuum)
//   C  gaus + expo                   (falling continuum)
//   D  Crystal Ball + pol1           (Gaussian core + power-law low tail)
//
// Usage:  root -l -b -q 'FitPeakModels.C+'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TMath.h>
#include <cstdio>
#include "../Essential/PathCondition.h"

// Crystal Ball: Gaussian core with a power-law tail on the LOW side.
static double CrystalBallBkg(double* x, double* p) {
	double N = p[0], mu = p[1], sg = p[2], a = p[3], n = p[4];
	double b0 = p[5], b1 = p[6];
	double t = (x[0] - mu) / sg;
	double val;
	if (t > -a) {
		val = N * TMath::Exp(-0.5 * t * t);
	} else {
		double A = TMath::Power(n / a, n) * TMath::Exp(-0.5 * a * a);
		double B = n / a - a;
		val = N * A * TMath::Power(B - t, -n);
	}
	return val + b0 + b1 * x[0];
}

static void FitOne(const char* tag, const char* name, double hLo, double hHi,
                   double pLo, double pHi, double fLo, double fHi, TCanvas* c, int pad) {
	TFile fW(Form("%sStep3/step4wide_Run004221_%s.root", SAMPLE_DIR, tag));
	TTree *tW = (TTree*)fW.Get("T_IBD");
	if (!tW) { printf("[ERROR] no tree %s\n", tag); return; }

	TH1D *h = new TH1D(Form("hm_%s", tag), "", 500, hLo, hHi);
	tW->Draw(Form("pair._s2_energy>>hm_%s", tag), "", "goff");
	h->SetDirectory(nullptr);

	TF1 pre("pre", "gaus", pLo, pHi);
	h->Fit(&pre, "RQ0N");
	double m0 = pre.GetParameter(1), s0 = pre.GetParameter(2), A0 = pre.GetParameter(0);

	printf("\n=== %s ===\n", name);
	printf("  %-22s %9s %9s %9s %11s\n", "model", "mu", "sigma", "R(%)", "chi2/ndf");

	// A: bare Gaussian over the same wide range (reference)
	TF1 *fA = new TF1(Form("fA_%s", tag), "gaus", fLo, fHi);
	fA->SetParameters(A0, m0, s0);
	h->Fit(fA, "RQ0N");
	printf("  %-22s %9.2f %9.2f %9.3f %11.1f\n", "A gaus",
	       fA->GetParameter(1), fA->GetParameter(2),
	       fA->GetParameter(2) / fA->GetParameter(1) * 100.0,
	       fA->GetNDF() > 0 ? fA->GetChisquare() / fA->GetNDF() : -1);

	// B: Gaussian + linear continuum
	TF1 *fB = new TF1(Form("fB_%s", tag), "gaus(0)+pol1(3)", fLo, fHi);
	fB->SetParameters(A0, m0, s0, 0, 0);
	h->Fit(fB, "RQ0N");
	printf("  %-22s %9.2f %9.2f %9.3f %11.1f\n", "B gaus+pol1",
	       fB->GetParameter(1), fB->GetParameter(2),
	       fB->GetParameter(2) / fB->GetParameter(1) * 100.0,
	       fB->GetNDF() > 0 ? fB->GetChisquare() / fB->GetNDF() : -1);

	// C: Gaussian + exponential continuum
	TF1 *fC = new TF1(Form("fC_%s", tag), "gaus(0)+expo(3)", fLo, fHi);
	fC->SetParameters(A0, m0, s0, TMath::Log(TMath::Max(1.0, h->GetBinContent(1))), -1e-3);
	h->Fit(fC, "RQ0N");
	printf("  %-22s %9.2f %9.2f %9.3f %11.1f\n", "C gaus+expo",
	       fC->GetParameter(1), fC->GetParameter(2),
	       fC->GetParameter(2) / fC->GetParameter(1) * 100.0,
	       fC->GetNDF() > 0 ? fC->GetChisquare() / fC->GetNDF() : -1);

	// D: Crystal Ball + linear continuum
	TF1 *fD = new TF1(Form("fD_%s", tag), CrystalBallBkg, fLo, fHi, 7);
	fD->SetParameters(A0, m0, s0, 1.2, 3.0, 0, 0);
	fD->SetParNames("N", "mu", "sigma", "alpha", "n", "b0", "b1");
	fD->SetParLimits(3, 0.2, 5.0);
	fD->SetParLimits(4, 0.5, 50.0);
	h->Fit(fD, "RQ0N");
	printf("  %-22s %9.2f %9.2f %9.3f %11.1f   (alpha=%.2f n=%.1f)\n", "D CrystalBall+pol1",
	       fD->GetParameter(1), fD->GetParameter(2),
	       fD->GetParameter(2) / fD->GetParameter(1) * 100.0,
	       fD->GetNDF() > 0 ? fD->GetChisquare() / fD->GetNDF() : -1,
	       fD->GetParameter(3), fD->GetParameter(4));

	c->cd(pad);
	gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetLogy();
	h->SetTitle(Form("%s;Q_{npe};Entries / bin", name));
	h->SetLineColor(kBlack); h->SetLineWidth(2);
	h->GetXaxis()->SetRangeUser(fLo - 0.15 * (fHi - fLo), fHi + 0.15 * (fHi - fLo));
	h->Draw("hist");
	fA->SetLineColor(kGray + 2); fA->SetLineWidth(2); fA->Draw("same");
	fB->SetLineColor(kBlue);     fB->SetLineWidth(2); fB->Draw("same");
	fC->SetLineColor(kGreen + 2);fC->SetLineWidth(2); fC->Draw("same");
	fD->SetLineColor(kRed);      fD->SetLineWidth(2); fD->Draw("same");

	TLegend *leg = new TLegend(0.14, 0.66, 0.55, 0.88);
	leg->AddEntry(fA, Form("gaus:  R=%.2f%%  #chi^{2}/ndf=%.0f", fA->GetParameter(2)/fA->GetParameter(1)*100,
	                       fA->GetNDF()>0?fA->GetChisquare()/fA->GetNDF():-1), "l");
	leg->AddEntry(fB, Form("gaus+pol1:  R=%.2f%%  #chi^{2}/ndf=%.0f", fB->GetParameter(2)/fB->GetParameter(1)*100,
	                       fB->GetNDF()>0?fB->GetChisquare()/fB->GetNDF():-1), "l");
	leg->AddEntry(fC, Form("gaus+expo:  R=%.2f%%  #chi^{2}/ndf=%.0f", fC->GetParameter(2)/fC->GetParameter(1)*100,
	                       fC->GetNDF()>0?fC->GetChisquare()/fC->GetNDF():-1), "l");
	leg->AddEntry(fD, Form("CB+pol1:  R=%.2f%%  #chi^{2}/ndf=%.0f", fD->GetParameter(2)/fD->GetParameter(1)*100,
	                       fD->GetNDF()>0?fD->GetChisquare()/fD->GetNDF():-1), "l");
	leg->SetBorderSize(0); leg->SetFillStyle(0); leg->Draw();
}

void FitPeakModels() {
	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz"); gStyle->SetTitleFont(132, "t");
	gStyle->SetLabelFont(132, "xyz"); gStyle->SetLegendFont(132);
	gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetFrameLineWidth(2);

	TCanvas *c = new TCanvas("cm", "peak models", 1500, 650);
	c->Divide(2, 1);
	FitOne("nH",  "n-H (2.223 MeV)", 700, 1950, 1100, 1600, 1000, 1750, c, 1);
	FitOne("nGd", "n-Gd (~8 MeV)",  3200, 5600, 3900, 4900, 3700, 5100, c, 2);
	c->SaveAs(RESULT_DIR "AmBe4221_PeakModels.png");
	printf("\n[SAVED] %sAmBe4221_PeakModels.png\n", RESULT_DIR);
}

// Subtract the measured accidental spectrum (T_IBD_Acci) from the clean
// spectrum (T_IBD), instead of fitting an ad-hoc polynomial continuum under
// the peak. This is the same source-minus-background idea BkgSubtraction2.C
// already uses for the point sources, applied here with the pipeline's own
// accidental estimate rather than a second run.
//
// Window widths differ between the two samples (see AnalysisStep3_v2.C):
//   signal     dt in [DT_MIN_US, DT_MAX_US]              width = DT_MAX_US - DT_MIN_US
//   accidental dt in [DT_ACCI_US, DT_ACCI_US + DT_MAX_US] width = DT_MAX_US
// so the accidental histogram must be scaled by (signal width / acci width)
// before subtracting bin-by-bin.
//
// Usage:  root -l -b -q 'FitAcciSubtracted.C+'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TMath.h>
#include <cstdio>
#include "../Essential/PathCondition.h"
#include "../Essential/AnalysisCondition.h"

static void FitOne(const char* tag, const char* name, double hLo, double hHi,
                   double pLo, double pHi, double normFactor, TCanvas* c, int pad) {
	TFile fW(Form("%sStep3/step4wide_Run004221_%s.root", SAMPLE_DIR, tag));
	TTree *tClean = (TTree*)fW.Get("T_IBD");
	TTree *tAcci  = (TTree*)fW.Get("T_IBD_Acci");
	if (!tClean || !tAcci) { printf("[ERROR] missing tree(s) for %s\n", tag); return; }

	TH1D *hC = new TH1D(Form("hC_%s", tag), "", 500, hLo, hHi);
	TH1D *hA = new TH1D(Form("hA_%s", tag), "", 500, hLo, hHi);
	tClean->Draw(Form("pair._s2_energy>>hC_%s", tag), "", "goff");
	tAcci ->Draw(Form("pair._s2_energy>>hA_%s", tag), "", "goff");
	hC->SetDirectory(nullptr); hA->SetDirectory(nullptr);

	printf("\n=== %s ===  (clean=%lld  acci_raw=%lld  norm=%.4f)\n",
	       name, tClean->GetEntries(), tAcci->GetEntries(), normFactor);

	TH1D *hSub = (TH1D*)hC->Clone(Form("hSub_%s", tag));
	hSub->SetDirectory(nullptr);
	hSub->Add(hA, -normFactor);

	TF1 pre("pre", "gaus", pLo, pHi);
	hSub->Fit(&pre, "RQ0N");
	double m0 = pre.GetParameter(1), s0 = pre.GetParameter(2);
	TF1 fin("fin", "gaus", m0 - 1.2 * s0, m0 + 2.4 * s0);
	hSub->Fit(&fin, "RQS0N");
	double mu = fin.GetParameter(1), muErr = fin.GetParError(1);
	double sg = fin.GetParameter(2), sgErr = fin.GetParError(2);
	double R = sg / mu * 100.0;
	double RErr = R * TMath::Sqrt(TMath::Power(sgErr / sg, 2) + TMath::Power(muErr / mu, 2));
	double chi2ndf = fin.GetNDF() > 0 ? fin.GetChisquare() / fin.GetNDF() : -1;

	printf("  NPE = %.2f +- %.3f   sigma = %.2f   R = %.3f +- %.3f %%   chi2/ndf = %.1f\n",
	       mu, muErr, sg, R, RErr, chi2ndf);

	c->cd(pad);
	gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetLogy();
	hC->SetTitle(Form("%s (accidental-subtracted);Q_{npe};Entries / bin", name));
	hC->SetLineColor(kGray + 1); hC->SetLineWidth(2);
	hA->SetLineColor(kOrange + 1); hA->SetLineWidth(2);
	hSub->SetLineColor(kBlack); hSub->SetLineWidth(2);
	hC->Draw("hist");
	hA->Draw("hist same");
	hSub->Draw("hist same");
	fin.SetLineColor(kBlue); fin.SetLineWidth(2); fin.Draw("same");

	TLegend *leg = new TLegend(0.15, 0.68, 0.55, 0.88);
	leg->AddEntry(hC, "clean (T_IBD)", "l");
	leg->AddEntry(hA, "accidental (scaled)", "l");
	leg->AddEntry(hSub, "clean - accidental", "l");
	leg->AddEntry(&fin, Form("gaus: R=%.3f#pm%.3f%%  #chi^{2}/ndf=%.1f", R, RErr, chi2ndf), "l");
	leg->SetBorderSize(0); leg->SetFillStyle(0); leg->Draw();
}

void FitAcciSubtracted() {
	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz"); gStyle->SetTitleFont(132, "t");
	gStyle->SetLabelFont(132, "xyz"); gStyle->SetLegendFont(132);
	gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetFrameLineWidth(2);

	// CH_NH:  DT[2,400], DT_ACCI=2000  -> signal width=398, acci width=400
	// CH_NGD: DT[2,100], DT_ACCI=1000  -> signal width=98,  acci width=100
	double normNH  = (400.0 - 2.0) / 400.0;
	double normNGd = (100.0 - 2.0) / 100.0;

	TCanvas *c = new TCanvas("cAcci", "accidental subtracted", 1500, 650);
	c->Divide(2, 1);
	FitOne("nH",  "n-H (2.223 MeV)", 700, 1950, 1100, 1600, normNH,  c, 1);
	FitOne("nGd", "n-Gd (~8 MeV)",  3200, 5600, 3900, 4900, normNGd, c, 2);
	c->SaveAs(RESULT_DIR "AmBe4221_AcciSubtracted.png");
	printf("\n[SAVED] %sAmBe4221_AcciSubtracted.png\n", RESULT_DIR);
}

// Subtract a REAL no-source background run (4237, same 4200-series campaign,
// same PMT HV) from the AmBe run 4221 n-H/n-Gd spectra, livetime-normalized --
// the same source-minus-background idea BkgSubtraction2.C uses for the point
// sources, applied here to the AmBe pairing output instead of an ad-hoc
// polynomial continuum or the in-run accidental estimate.
//
// Both 4221 and 4237 must have been paired with the WIDE (~mu+-5sigma) energy
// window (RunBothChannelsWide.C) so the window itself isn't a source of
// difference between the two spectra.
//
// Usage:  root -l -b -q 'FitBkgSubtracted_AmBe.C+'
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

static double GetLiveTimeSec(const char* run_str) {
	TFile *f = TFile::Open(Form("%sStep1/step1_Run%s.root", SAMPLE_DIR, run_str));
	if (!f || f->IsZombie()) return -1;
	TTree *t = (TTree*)f->Get("T_LiveTime");
	if (!t) { f->Close(); return -1; }
	Double_t dur; t->SetBranchAddress("duration_sec", &dur);
	double tot = 0;
	for (Long64_t i = 0; i < t->GetEntries(); ++i) { t->GetEntry(i); tot += dur; }
	f->Close();
	return tot;
}

static void FitOne(const char* tag, const char* name, double hLo, double hHi,
                   double pLo, double pHi, double normFactor, TCanvas* c, int pad) {
	TFile fS(Form("%sStep3/step4wide_Run004221_%s.root", SAMPLE_DIR, tag));
	TFile fB(Form("%sStep3/step4wide_Run004237_%s.root", SAMPLE_DIR, tag));
	TTree *tS = (TTree*)fS.Get("T_IBD");
	TTree *tB = (TTree*)fB.Get("T_IBD");
	if (!tS || !tB) { printf("[ERROR] missing tree(s) for %s\n", tag); return; }

	TH1D *hS = new TH1D(Form("hS_%s", tag), "", 500, hLo, hHi);
	TH1D *hB = new TH1D(Form("hB_%s", tag), "", 500, hLo, hHi);
	tS->Draw(Form("pair._s2_energy>>hS_%s", tag), "", "goff");
	tB->Draw(Form("pair._s2_energy>>hB_%s", tag), "", "goff");
	hS->SetDirectory(nullptr); hB->SetDirectory(nullptr);

	printf("\n=== %s ===  (AmBe=%lld  bkg_raw=%lld  livetime_norm=%.4f)\n",
	       name, tS->GetEntries(), tB->GetEntries(), normFactor);

	TH1D *hSub = (TH1D*)hS->Clone(Form("hSub_%s", tag));
	hSub->SetDirectory(nullptr);
	hSub->Add(hB, -normFactor);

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
	hS->SetTitle(Form("%s (real-background-subtracted);Q_{npe};Entries / bin", name));
	hS->SetLineColor(kGray + 1); hS->SetLineWidth(2);
	hB->SetLineColor(kOrange + 1); hB->SetLineWidth(2);
	hSub->SetLineColor(kBlack); hSub->SetLineWidth(2);
	hS->Draw("hist");
	hB->Draw("hist same");
	hSub->Draw("hist same");
	fin.SetLineColor(kBlue); fin.SetLineWidth(2); fin.Draw("same");

	TLegend *leg = new TLegend(0.15, 0.68, 0.55, 0.88);
	leg->AddEntry(hS, "4221 AmBe (raw)", "l");
	leg->AddEntry(hB, "4237 background (livetime-scaled)", "l");
	leg->AddEntry(hSub, "AmBe - background", "l");
	leg->AddEntry(&fin, Form("gaus: R=%.3f#pm%.3f%%  #chi^{2}/ndf=%.1f", R, RErr, chi2ndf), "l");
	leg->SetBorderSize(0); leg->SetFillStyle(0); leg->Draw();
}

void FitBkgSubtracted_AmBe() {
	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz"); gStyle->SetTitleFont(132, "t");
	gStyle->SetLabelFont(132, "xyz"); gStyle->SetLegendFont(132);
	gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetFrameLineWidth(2);

	double tAmBe = GetLiveTimeSec("004221");
	double tBkg  = GetLiveTimeSec("004237");
	if (tAmBe <= 0 || tBkg <= 0) { printf("[ERROR] live time unavailable\n"); return; }
	double norm = tAmBe / tBkg;
	printf("Livetime: AmBe(4221)=%.0fs (%.2fd)  Bkg(4237)=%.0fs (%.2fd)  norm=%.4f\n",
	       tAmBe, tAmBe/86400., tBkg, tBkg/86400., norm);

	TCanvas *c = new TCanvas("cBkg", "AmBe minus real background", 1500, 650);
	c->Divide(2, 1);
	FitOne("nH",  "n-H (2.223 MeV)", 700, 1950, 1100, 1600, norm, c, 1);
	FitOne("nGd", "n-Gd (~8 MeV)",  3200, 5600, 3900, 4900, norm, c, 2);
	c->SaveAs(RESULT_DIR "AmBe4221_RealBkgSubtracted.png");
	printf("\n[SAVED] %sAmBe4221_RealBkgSubtracted.png\n", RESULT_DIR);
}

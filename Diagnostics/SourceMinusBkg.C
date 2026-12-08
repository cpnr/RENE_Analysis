// Usage:  root -l -b -q 'SourceMinusBkg.C+(4221, 4084, CH_NGD)'
//         root -l -b -q 'SourceMinusBkg.C+(4221, 4084, CH_NH)'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>
#include <iostream>
#include <cmath>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"   // also defines IBD_Pair

static TH1D* BuildDelayedSub(int run, TString tag, const char* hname, int nBins, double eLo, double eHi) {
	char run_str[16]; sprintf(run_str, "%06d", run);
	TString fname = Form(SAMPLE_DIR "Step3/step4_Run%s%s.root", run_str, tag.Data());
	TFile *f = TFile::Open(fname, "READ");
	if (!f || f->IsZombie()) {
		std::cerr << "[ERROR] missing " << fname << std::endl;
		return nullptr;
	}
	TTree *tOn   = (TTree*)f->Get("T_IBD");
	TTree *tAcci = (TTree*)f->Get("T_IBD_Acci");
	if (!tOn || !tAcci) { std::cerr << "[ERROR] " << fname << " missing T_IBD/T_IBD_Acci" << std::endl; return nullptr; }

	TH1D *hOn   = new TH1D(Form("%s_on",   hname), "", nBins, eLo, eHi);
	TH1D *hAcci = new TH1D(Form("%s_acci", hname), "", nBins, eLo, eHi);
	hOn->SetDirectory(nullptr); hAcci->SetDirectory(nullptr);
	hOn->Sumw2(); hAcci->Sumw2();

	IBD_Pair p;
	tOn->SetBranchAddress("pair", &p);
	for (Long64_t i = 0; i < tOn->GetEntries(); i++) { tOn->GetEntry(i); hOn->Fill(NpeToMeV(p._s2_energy)); }
	tAcci->SetBranchAddress("pair", &p);
	for (Long64_t i = 0; i < tAcci->GetEntries(); i++) { tAcci->GetEntry(i); hAcci->Fill(NpeToMeV(p._s2_energy)); }
	f->Close();

	double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
	TH1D *hSub = new TH1D(hname, "", nBins, eLo, eHi);
	hSub->SetDirectory(nullptr);
	hSub->Sumw2();
	hSub->Add(hOn, hAcci, 1.0, -acciScale);
	return hSub;
}

static double GetLivetimeDays(int run) {
	char run_str[16]; sprintf(run_str, "%06d", run);
	TFile *f = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str), "READ");
	if (!f || f->IsZombie()) return -1;
	TTree *t = (TTree*)f->Get("T_LiveTime");
	Double_t dur; t->SetBranchAddress("duration_sec", &dur);
	double sum = 0;
	for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); sum += dur; }
	f->Close();
	return sum / 86400.0;
}

// tagOverride: pass "_nGdWide" to read the widened-S2-window pairing from
// RunWideDelayed.C instead of the production _nGd/_nH tag. Only the file tag
// changes -- SetChannel(channel) still selects which DT_MIN/MAX etc. apply to
// the accidental-window math in BuildDelayedSub, which RunWideDelayed.C left
// unchanged (only S2_E_MIN/MAX_MEV were widened there).
void SourceMinusBkg(int sourceRun, int bkgRun, int channel = CH_NGD, TString tagOverride = "") {
	SetChannel((Channel)channel);
	TString tag = tagOverride.Length() ? tagOverride : ChannelTag((Channel)channel);

	double liveSrc = GetLivetimeDays(sourceRun);
	double liveBkg = GetLivetimeDays(bkgRun);
	if (liveSrc <= 0 || liveBkg <= 0) { std::cerr << "[ERROR] bad livetime" << std::endl; return; }
	double normBkgToSrc = liveSrc / liveBkg;
	printf("[INFO] source Run%d livetime=%.3f d, bkg Run%d livetime=%.4f d, scale=%.2fx\n",
	       sourceRun, liveSrc, bkgRun, liveBkg, normBkgToSrc);

	const double eLo = 1.2, eHi = 10.0;
	const int nBins = (int)std::lround((eHi - eLo) / 0.2);   // keep the 0.2 MeV/bin width
	TH1D *hSrc = BuildDelayedSub(sourceRun, tag, "hSrc", nBins, eLo, eHi);
	TH1D *hBkg = BuildDelayedSub(bkgRun,    tag, "hBkg", nBins, eLo, eHi);
	if (!hSrc || !hBkg) return;

	// Normalize BOTH spectra to a rate (events/day/bin) by their own livetime,
	// rather than scaling the background's raw counts up to the source run's
	// exposure. Mathematically the subtracted result is identical either way
	// (dividing hFinal_raw by liveSrc gives exactly this), but rate units make
	// each spectrum independently meaningful and comparable to a DIFFERENT
	// source/background pair with its own livetimes -- a raw-count spectrum
	// tied to "however many days Run4221 happened to run" is not reusable.
	TH1D *hSrcRate = (TH1D*)hSrc->Clone("hSrcRate");
	hSrcRate->Scale(1.0 / liveSrc);
	TH1D *hBkgRate = (TH1D*)hBkg->Clone("hBkgRate");
	hBkgRate->Scale(1.0 / liveBkg);

	TH1D *hFinal = (TH1D*)hSrcRate->Clone("hFinal");
	hFinal->Add(hBkgRate, -1.0);

	// hSrcRate is the one actually drawn first (with "HIST", establishing the
	// frame), so the axis titles have to go on it -- setting them on hFinal
	// (drawn later with "SAME") has no effect on the visible axes.
	hSrcRate->SetTitle(Form("Run%d - Run%d (bkg)%s;Delayed Energy [MeV];Events / day / %.1f MeV",
	                         sourceRun, bkgRun, tag.Data(), (eHi - eLo) / nBins));

	gStyle->SetOptStat(0);
	TCanvas *c = new TCanvas("cSub", "Background-subtracted capture spectrum (rate)", 900, 700);
	c->SetLogy();
	c->SetLeftMargin(0.13); c->SetBottomMargin(0.12);
	hSrcRate->SetLineColor(kBlack);  hSrcRate->SetLineWidth(1);
	hBkgRate->SetLineColor(kBlue);   hBkgRate->SetLineWidth(1);
	hFinal->SetLineColor(kRed + 1);  hFinal->SetLineWidth(2); hFinal->SetMarkerStyle(20); hFinal->SetMarkerSize(0.6);

	hSrcRate->Draw("HIST");
	// Fixed floor rather than deriving from hFinal's minimum: a subtracted bin
	// can land arbitrarily close to zero (or negative, drawn as absent on a log
	// axis) and would otherwise squeeze the y-range down to nearly nothing.
	hSrcRate->GetYaxis()->SetRangeUser(1.0, hSrcRate->GetMaximum() * 5);
	hSrcRate->GetYaxis()->SetTitleOffset(1.4);
	hBkgRate->Draw("HIST SAME");
	hFinal->Draw("PE SAME");

	TLegend *leg = new TLegend(0.60, 0.68, 0.88, 0.88);
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->AddEntry(hSrcRate, Form("Run%d rate (acci-sub)", sourceRun), "l");
	leg->AddEntry(hBkgRate, Form("Run%d bkg rate", bkgRun), "l");
	leg->AddEntry(hFinal, "Source - Bkg rate", "pe");
	leg->Draw();

	TString outName = Form(RESULT_DIR "SourceMinusBkg_Run%d-%d%s.pdf", sourceRun, bkgRun, tag.Data());
	c->SaveAs(outName);
	printf("[SAVED] %s\n", outName.Data());
}

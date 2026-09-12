// Redraw a BkgSubtraction2.C result histogram (fixed-width NPE bins) with its
// x-axis converted to MeV via the non-linear NpeToMeV() calibration.
//
// BkgSubtraction2.C reads pre-built, already-binned NPE histograms straight
// from Result_Run<run>.root -- it never has the underlying per-event energies
// to refill from, so a MeV version has to be built by remapping BIN EDGES
// through NpeToMeV, not by rebinning or refilling. That makes the output a
// variable-width-bin histogram: each original NPE bin becomes one MeV bin
// whose edges are NpeToMeV(loNPE) and NpeToMeV(hiNPE), and its content (count)
// carries over UNCHANGED, so the total entries and each bin's statistics are
// exactly preserved -- only where that count is placed on the x-axis changes.
// (A uniform-width rebin in MeV would need to know per-event energies, which
// this input does not have.)
//
// Usage:  root -l -b -q 'ConvertHistToMeV.C+(4221, 4084, "hTotQ")'
//         root -l -b -q 'ConvertHistToMeV.C+(3917, 4084, "Main_Q_ch0")'
#include <TFile.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TString.h>
#include <vector>
#include <iostream>
#include "./essential/AnalysisCondition.h"
#include "./essential/PathCondition.h"

// Bin-edge remap, content-preserving (see file header). SetDirectory(0) so it
// survives past the source TFile being closed by the caller.
static TH1D* RemapToMeV(const TH1D* hNpe, const char* newName) {
	if (!hNpe) return nullptr;
	int n = hNpe->GetNbinsX();
	std::vector<double> edges(n + 1);
	for (int b = 1; b <= n + 1; ++b) edges[b - 1] = NpeToMeV(hNpe->GetBinLowEdge(b));

	TH1D *hMeV = new TH1D(newName, "", n, edges.data());
	hMeV->SetDirectory(nullptr);
	hMeV->Sumw2();
	for (int b = 1; b <= n; ++b) {
		hMeV->SetBinContent(b, hNpe->GetBinContent(b));
		hMeV->SetBinError(b,   hNpe->GetBinError(b));
	}
	return hMeV;
}

void ConvertHistToMeV(int sourceRun, int bkgRun, TString histName = "hTotQ", double xMax = 12.0) {
	TString inputDir = "/scratch/junkyo/SampleFiles/Results_Step2/";
	TFile *fSrc = TFile::Open(inputDir + Form("Result_Run%06d.root", sourceRun), "READ");
	TFile *fBkg = TFile::Open(inputDir + Form("Result_Run%06d.root", bkgRun), "READ");
	if (!fSrc || fSrc->IsZombie() || !fBkg || fBkg->IsZombie()) {
		std::cerr << "[ERROR] missing Result_Run file(s) for " << sourceRun << " / " << bkgRun << std::endl;
		return;
	}

	TH1D *hSrcNpe = (TH1D*)fSrc->Get(histName);
	TH1D *hBkgNpe = (TH1D*)fBkg->Get(histName);
	if (!hSrcNpe || !hBkgNpe) {
		std::cerr << "[ERROR] histogram '" << histName << "' not found in one of the files" << std::endl;
		fSrc->Close(); fBkg->Close();
		return;
	}

	TH1D *hSrc = RemapToMeV(hSrcNpe, "hSrc_MeV");
	TH1D *hBkg = RemapToMeV(hBkgNpe, "hBkg_MeV");
	fSrc->Close(); fBkg->Close();

	TH1D *hSig = (TH1D*)hSrc->Clone("hSig_MeV");
	hSig->Add(hBkg, -1.0);
	hSig->SetTitle(Form("Run%d - Run%d (%s), converted to MeV;Energy [MeV];Events",
	                     sourceRun, bkgRun, histName.Data()));

	gStyle->SetOptStat(0);
	TCanvas *c = new TCanvas("cMeV", "NPE hist converted to MeV", 900, 700);
	hSrc->SetLineColor(kBlack); hSrc->SetLineWidth(1);
	hBkg->SetLineColor(kOrange + 7); hBkg->SetLineWidth(1);
	hSig->SetLineColor(kBlue); hSig->SetLineWidth(2);

	hSrc->GetXaxis()->SetRangeUser(0, xMax);
	hSrc->Draw("HIST");
	hBkg->Draw("HIST SAME");
	hSig->Draw("HIST SAME");

	TLegend *leg = new TLegend(0.60, 0.70, 0.88, 0.88);
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->AddEntry(hSrc, Form("Run%d (source)", sourceRun), "l");
	leg->AddEntry(hBkg, Form("Run%d (bkg)", bkgRun), "l");
	leg->AddEntry(hSig, "Subtracted", "l");
	leg->Draw();

	TString outName = Form(RESULT_DIR "MeV_%s_Src%d_Bkg%d.pdf", histName.Data(), sourceRun, bkgRun);
	c->SaveAs(outName);
	printf("[SAVED] %s\n", outName.Data());
	printf("[INFO] entries: src=%.0f  bkg=%.0f  (bin edges non-uniform in MeV -- read counts, not visual bar height, near low-NPE end)\n",
	       hSrc->GetEntries(), hBkg->GetEntries());
}

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cstdio>
#include "../Essential/AnalysisCondition.h"

// Saturated events in IBD runs split by which inner PMT saturated and by energy (Step2 T_Saturated).
// Flasher candidate: PMT B saturated alone with E < 6 MeV. Pages: rate per run, time gap, charge asymmetry.
// Output: results/ibd_background/FlasherCandidates.pdf
void FlasherCheck(int r0 = 4237, int r1 = 4363) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TGraph *gBoth = new TGraph, *gHi = new TGraph, *gLow = new TGraph;
    double gb[61]; for (int i = 0; i <= 60; i++) gb[i] = pow(10., -6 + 0.15 * i);   // log-spaced bins, 1 us - 1000 s
    TH1D* gap = new TH1D("gap", "Flasher candidates: time to the previous one;#Deltat [s];events", 60, gb);
    TH1D* asyL = new TH1D("asyL", "Charge asymmetry;(Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});fraction of events", 40, -1, 1);
    TH1D* asyH = (TH1D*)asyL->Clone("asyH");
    long nLow = 0, nLowS = 0;
    for (int r = r0; r <= r1; r++) {
        TString fn = Form(SAMPLE_DIR "Step2/step2_Run%06d.root", r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); TTree* c = (TTree*)f.Get("T_Counts"); if (!c) continue;
        double live = c->GetEntries() * 60.0;   // one subrun = 60 s
        long nb = 0, nh = 0, nl = 0;
        // saturated events sit in T_Saturated, or in T_Muon when the SADC muon tag came first (Step2 order)
        for (const char* tn : {"T_Saturated", "T_Muon"}) {
        TTree* t = (TTree*)f.Get(tn); if (!t) continue; bool mu = tn[2] == 'M';
        EventID c0, c1; Int_t np; t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1); t->SetBranchAddress("sadc_np", &np);
        double tPrev = -1;
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (!(c0._saturate || c1._saturate)) continue;
            double qa = std::max(0.0, c0._qsum), qb = std::max(0.0, c1._qsum), E = NpeToMeV(qa + qb), as = (qb - qa) / (qa + qb);
            if (c0._saturate && c1._saturate) { nb++; asyH->Fill(as); continue; }
            if (!c1._saturate) continue;
            if (E >= 6) { nh++; continue; }
            nl++; nLowS += np > 0; asyL->Fill(as);
            if (!mu) { double tt = c0._timestamp * 1e-9; if (tPrev > 0 && tt > tPrev) gap->Fill(tt - tPrev); tPrev = tt; }
        }
        }
        nLow += nl;
        gBoth->SetPoint(gBoth->GetN(), r, nb / live); gHi->SetPoint(gHi->GetN(), r, nh / live); gLow->SetPoint(gLow->GetN(), r, nl / live);
    }
    TCanvas* cv = new TCanvas("cF", "", 2100, 700); cv->Divide(3, 1, 0.004, 0.004);
    cv->cd(1); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03);
    TH1D* fr = new TH1D("fr", "Saturated-event rate per IBD run;run;rate [Hz]", 10, r0 - 2, r1 + 2); fr->SetMinimum(0); fr->SetMaximum(2.4); fr->GetXaxis()->SetNdivisions(505); fr->Draw();
    gBoth->SetMarkerStyle(20); gBoth->SetMarkerColor(kAzure + 2); gBoth->SetMarkerSize(1.2); gBoth->Draw("P same");
    gLow->SetMarkerStyle(21); gLow->SetMarkerColor(kRed + 1); gLow->SetMarkerSize(1.2); gLow->Draw("P same");
    gHi->SetMarkerStyle(22); gHi->SetMarkerColor(kGray + 2); gHi->SetMarkerSize(1.2); gHi->Draw("P same");
    TLegend* lg = new TLegend(0.16, 0.74, 0.95, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.037);
    lg->AddEntry(gBoth, "PMT A and B saturated (muon)", "p"); lg->AddEntry(gLow, "PMT B only, E < 6 MeV (flasher)", "p"); lg->AddEntry(gHi, "PMT B only, E #geq 6 MeV", "p"); lg->Draw();
    cv->cd(2); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetLogy(); gPad->SetLogx();
    gap->SetLineColor(kRed + 1); gap->SetFillColorAlpha(kRed + 1, 0.25); gap->SetMaximum(gap->GetMaximum() * 8); gap->Draw("hist");
    cv->cd(3); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.03); asyL->GetXaxis()->SetTitleOffset(1.3);
    asyL->Scale(1. / asyL->Integral()); asyH->Scale(1. / asyH->Integral());
    asyL->SetLineColor(kRed + 1); asyL->SetFillColorAlpha(kRed + 1, 0.25); asyH->SetLineColor(kAzure + 2); asyH->SetFillColorAlpha(kAzure + 2, 0.25);
    asyL->SetMaximum(std::max(asyL->GetMaximum(), asyH->GetMaximum()) * 1.4); asyL->Draw("hist"); asyH->Draw("hist same");
    TLegend* la = new TLegend(0.16, 0.76, 0.70, 0.89); la->SetBorderSize(0); la->SetFillStyle(0); la->SetTextSize(0.04);
    la->AddEntry(asyL, "flasher candidates", "f"); la->AddEntry(asyH, "A and B saturated", "f"); la->Draw();
    TString svg = "results/ibd_background/FlasherCandidates.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/FlasherCandidates.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/FlasherCandidates.pdf  (flasher candidates %ld, with VETO hit %.2f%%)\n", nLow, 100. * nLowS / nLow);
}

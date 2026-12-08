#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"

// (a) Total (A+B) energy by event category, IBD runs sampled every step-th subrun, (as CutFlowSpectrum.C) with the flasher candidates (PMT B saturated alone, E < 6 MeV) overlaid.
// Histograms cached in results/misc/flasher_spectrum_hists.root (delete it to refill).
// (b) PMT B saturated alone, all IBD runs (Step2 T_Saturated + T_Muon): with vs without a VETO hit, to show where the flasher bump ends.
static double fsMeV(double npe, double hi) {
    if (npe <= 0) return 0; if (npe >= MeVToNpe(hi)) return hi;
    double lo = 1e-3; for (int it = 0; it < 60; it++) { double m = 0.5 * (lo + hi); if (MeVToNpe(m) < npe) lo = m; else hi = m; }
    return 0.5 * (lo + hi);
}

void FlasherSpectrum(int r0 = 4237, int r1 = 4363, int step = 10, double eCut = 6.0) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double EM = 50;
    auto mk = [&](const char* n) { return new TH1D(n, ";Energy [MeV];Entries / 0.2 MeV", 250, 0, EM); };
    TH1D *hR = mk("hR"), *hSA = mk("hSA"), *hSB = mk("hSB"), *hSX = mk("hSX"), *hM = mk("hM"), *hV = mk("hV"), *hC = mk("hC"), *hF = mk("hF");
    TString cache = "results/misc/flasher_spectrum_hists.root";
    TFile* fc = gSystem->AccessPathName(cache) ? nullptr : TFile::Open(cache);
    TH1D* hN = nullptr; TH1D* hY = nullptr;
    if (fc) { for (TH1D** h : {&hR, &hSA, &hSB, &hSX, &hM, &hV, &hC, &hF}) *h = (TH1D*)fc->Get((*h)->GetName())->Clone();
        hN = (TH1D*)fc->Get("hN")->Clone(); hY = (TH1D*)fc->Get("hY")->Clone(); fc->Close(); }
    else {
    TChain ch("T_Event");
    int nf = 0; for (int r = r0; r <= r1; r++) { if (gSystem->AccessPathName(Form(SAMPLE_DIR "Step2/step2_Run%06d.root", r))) continue;   // IBD runs only
        for (int s = 0; s < 1441; s += step) { TString f = Form(SAMPLE_DIR "Step1/parts/step1_Run%06d_sub%05d.root", r, s); if (gSystem->AccessPathName(f)) continue; ch.Add(f); nf++; } }
    EventID e0, e1; ch.SetBranchAddress("ch0", &e0); ch.SetBranchAddress("ch1", &e1);
    for (Long64_t i = 0; i < ch.GetEntries(); i++) {
        ch.GetEntry(i); if (e0._qsum < 0 || e1._qsum < 0) continue;
        double E = fsMeV(e0._qsum + e1._qsum, EM); hR->Fill(E);
        bool sa = e0._saturate, sb = e1._saturate, mu = e0._is_muon, win = !mu && !sa && !sb && e0._dt >= 0 && e0._dt < MUON_VETO_US;
        if (sa && sb) hSX->Fill(E); else if (sa) hSA->Fill(E); else if (sb) { hSB->Fill(E); if (E < eCut) hF->Fill(E); }
        else if (mu) hM->Fill(E); else if (win) hV->Fill(E); else hC->Fill(E);
    }
    // (b) B saturated alone, all IBD runs, split by VETO hit
    hN = new TH1D("hN", ";Energy [MeV];Events / day / 0.2 MeV", 250, 0, EM); hY = (TH1D*)hN->Clone("hY");
    double live = 0;
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form(SAMPLE_DIR "Step2/step2_Run%06d.root", r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); TTree* c = (TTree*)f.Get("T_Counts"); if (!c) continue;
        live += c->GetEntries() * 60.0;   // one subrun = 60 s
        // saturated events sit in T_Saturated, or in T_Muon when the SADC muon tag came first (Step2 order)
        for (const char* tn : {"T_Saturated", "T_Muon"}) {
            TTree* t = (TTree*)f.Get(tn); if (!t) continue; bool mu = tn[2] == 'M';
            EventID c0, c1; Int_t np; t->SetBranchStatus("*", 0); for (auto b : {"ch0", "ch1", "sadc_np"}) t->SetBranchStatus(b, 1);
            t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1); t->SetBranchAddress("sadc_np", &np);
            for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (c0._saturate || !c1._saturate) continue;
                double E = fsMeV(std::max(0.0, c0._qsum) + std::max(0.0, c1._qsum), EM); (mu || np > 0 ? hY : hN)->Fill(E); }
        }
    }
    hN->Scale(86400. / live); hY->Scale(86400. / live);
    printf("(a) runs %d-%d, %d subruns (every %d-th); (b) live %.1f d\n", r0, r1, nf, step, live / 86400);
    TFile fo(cache, "RECREATE"); for (TH1D* h : {hR, hSA, hSB, hSX, hM, hV, hC, hF, hN, hY}) h->Write(); fo.Close();
    }
    TCanvas* cv = new TCanvas("cFS", "", 2000, 800); cv->Divide(2, 1, 0.004, 0.004);
    auto pad = []() { gPad->SetLogy(); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    auto ax = [](TH1D* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.35); };
    cv->cd(1); pad();
    std::vector<std::pair<TH1D*, int>> L = {{hR, kBlack}, {hSA, kRed + 1}, {hSB, kOrange + 7}, {hSX, kMagenta + 2}, {hM, kBlue + 1}, {hV, kGreen + 2}, {hC, kViolet + 1}};
    for (auto& p : L) { p.first->SetLineColor(p.second); p.first->SetLineWidth(1); }
    hF->SetLineColor(kCyan + 2); hF->SetFillColorAlpha(kCyan + 1, 0.45); hF->SetLineWidth(2);
    ax(hR); hR->SetMinimum(0.5); hR->SetMaximum(hR->GetMaximum() * 300); hR->Draw("HIST");
    hF->Draw("HIST SAME"); for (auto& p : L) p.first->Draw("HIST SAME");
    TLegend* l1 = new TLegend(0.40, 0.56, 0.97, 0.94); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.036);
    const char* nm[7] = {"Data", "Saturation (A only)", "Saturation (B only)", "Saturation (both)", "Muon-tagged", "After muon (150 #mus)", "Remaining after all cuts"};
    for (int k = 0; k < 7; k++) l1->AddEntry(L[k].first, nm[k], "l");
    l1->AddEntry(hF, "Flasher candidates", "f"); l1->Draw(); gPad->RedrawAxis();
    cv->cd(2); pad();
    hN->SetLineColor(kCyan + 2); hN->SetFillColorAlpha(kCyan + 1, 0.35); hY->SetLineColor(kOrange + 7); hY->SetFillColorAlpha(kOrange + 7, 0.25);
    for (TH1D* h : {hN, hY}) h->SetLineWidth(1);
    ax(hN); hN->SetMinimum(std::max(1e-3, 0.5 * std::min(hN->GetMinimum(1e-9), hY->GetMinimum(1e-9)))); hN->SetMaximum(std::max(hN->GetMaximum(), hY->GetMaximum()) * 300); hN->Draw("HIST"); hY->Draw("HIST SAME");
    TLine* lc = new TLine(eCut, hN->GetMinimum(), eCut, std::max(hN->GetMaximum(), hY->GetMaximum()) / 300 * 3); lc->SetLineStyle(2); lc->SetLineWidth(2); lc->Draw();
    TLegend* l2 = new TLegend(0.45, 0.78, 0.97, 0.94); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.038);
    l2->AddEntry(hN, "B only saturated, no VETO hit", "f"); l2->AddEntry(hY, "B only saturated, VETO hit", "f"); l2->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/FlasherSpectrum.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/FlasherSpectrum.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    auto I = [](TH1D* h, double a, double b) { return h->Integral(h->FindBin(a + 1e-6), h->FindBin(b - 1e-6)); };
    printf("flasher %.0f of B-only %.0f\n", hF->GetEntries(), hSB->GetEntries());
    printf("(b) B only /day: no VETO hit  E<5 %.0f  5-6 %.0f  6-7 %.0f  7-8 %.0f  8-25 %.0f  >25 %.0f\n", I(hN, 0, 5), I(hN, 5, 6), I(hN, 6, 7), I(hN, 7, 8), I(hN, 8, 25), I(hN, 25, 50));
    printf("                     with VETO hit E<5 %.0f  5-6 %.0f  6-7 %.0f  7-8 %.0f  8-25 %.0f  >25 %.0f\n", I(hY, 0, 5), I(hY, 5, 6), I(hY, 6, 7), I(hY, 7, 8), I(hY, 8, 25), I(hY, 25, 50));
}

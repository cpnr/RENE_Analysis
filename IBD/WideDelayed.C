#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TLine.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

// nGd pairing as in RunBothChannels (delayed-first, 150 us muon veto, echo removal, isolation 200/400 us, dT 2-100 us)
// but with a wide delayed window (3-14 MeV), to see what the delayed spectrum looks like outside 6-10 MeV.
static const char* WD_DIR = "results/misc/wide_delayed/";

void WideDelayed(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD); gSystem->mkdir(WD_DIR, true);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, LOWER_LIMIT, "Load Step2", MUON_VETO_US); delete tIn;
    std::sort(ev.begin(), ev.end());
    { std::vector<S1S2_Candidate> kept; kept.reserve(ev.size());
      for (const auto& e : ev) { if (!kept.empty()) { double d = e._t_us - kept.back()._t_us;
              if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * kept.back()._pe_sum) continue; }
          kept.push_back(e); }
      ev.swap(kept); }
    const double d2lo = MeVToNpe(3.0), d2hi = MeVToNpe(14.0);
    TH2D* h[2]; TH1D* hdt[2];
    for (int a = 0; a < 2; a++) { h[a] = new TH2D(a ? "acci" : "coinc", ";prompt [MeV];delayed [MeV]", 88, 1.2, 10, 110, 3, 14);
        hdt[a] = new TH1D(a ? "dtA" : "dtC", ";#DeltaT [#mus]", 98, 2, 100); }
    Long64_t n = ev.size();
    auto isolated = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1]._t_us - ev[i1 - 1]._t_us < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1]._t_us - ev[i2]._t_us < ISO_POST_US) return false;
        Long64_t w = i1; while (w + 1 < n && ev[w + 1]._t_us <= ev[i1]._t_us + DT_MAX_US) ++w;
        return (w - i1) - ((i2 <= w) ? 1 : 0) == 0;
    };
    for (int a = 0; a < 2; a++) {
        double lo = a ? DT_ACCI_US : DT_MIN_US, hi = a ? DT_ACCI_US + DT_MAX_US : DT_MAX_US;
        for (Long64_t i2 = 0; i2 < n; i2++) {
            if (ev[i2]._pe_sum < d2lo || ev[i2]._pe_sum > d2hi) continue;
            for (Long64_t i1 = i2 - 1; i1 >= 0; i1--) {
                double dt = ev[i2]._t_us - ev[i1]._t_us; if (dt > hi) break; if (dt < lo) continue;
                if (ev[i1]._pe_sum < S1_MIN_NPE || ev[i1]._pe_sum > S1_MAX_NPE) continue;
                if (isolated(i1, i2)) { h[a]->Fill(NpeToMeV(ev[i1]._pe_sum), NpeToMeV(ev[i2]._pe_sum)); hdt[a]->Fill(a ? dt - DT_ACCI_US : dt); }
                break;
            }
        }
    }
    TFile fo(Form("%swd_%d.root", WD_DIR, run), "RECREATE"); for (int a = 0; a < 2; a++) { h[a]->Write(); hdt[a]->Write(); }
    printf("[WideDelayed] run %d: coinc %.0f acci %.0f\n", run, h[0]->GetEntries(), h[1]->GetEntries());
}

// Sum the per-run files, subtract accidentals (x (DT_MAX-DT_MIN)/DT_MAX), and draw prompt and delayed spectra.
// The delayed spectrum is split by prompt class; AmBe run 4221 (n-Gd captures) gives the detector response shape.
void drawWideDelayed(double days = 102.05) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TH2D *S = nullptr, *A = nullptr; TH2D *Sa = nullptr, *Aa = nullptr; int nr = 0;
    void* dir = gSystem->OpenDirectory(WD_DIR); const char* e;
    while ((e = gSystem->GetDirEntry(dir))) {
        TString nm = e; if (!nm.BeginsWith("wd_") || !nm.EndsWith(".root")) continue;
        TFile f(Form("%s%s", WD_DIR, e)); TH2D* c = (TH2D*)f.Get("coinc"); TH2D* a = (TH2D*)f.Get("acci"); if (!c || !a) continue;
        bool ambe = nm == "wd_4221.root";
        TH2D*& s = ambe ? Sa : S; TH2D*& b = ambe ? Aa : A;
        if (!s) { s = (TH2D*)c->Clone(ambe ? "Sa" : "S"); b = (TH2D*)a->Clone(ambe ? "Aa" : "A"); } else { s->Add(c); b->Add(a); }
        if (!ambe) nr++;
    }
    gSystem->FreeDirectory(dir);
    S->Add(A, -sc); if (Sa) Sa->Add(Aa, -sc);
    printf("[drawWideDelayed] %d physics runs\n", nr);
    auto band = [&](TH2D* h, double lo, double hi, const char* nm) { return h->ProjectionY(nm, h->GetXaxis()->FindBin(lo + 1e-6), h->GetXaxis()->FindBin(hi - 1e-6)); };
    TH1D* pr = S->ProjectionX("pr"); pr->Scale(1. / days);
    TH1D* d22 = band(S, 1.9, 2.6, "d22"); TH1D* dsb = band(S, 1.4, 1.8, "dsb"); dsb->Add(band(S, 2.8, 3.4, "dsb2"));
    TH1D* dhi = band(S, 3.4, 10, "dhi"); TH1D* dall = S->ProjectionY("dall");
    // sideband subtraction under the 2.2 MeV peak, continuum scaled by window width (0.7 / 1.0 MeV)
    TH1D* dpk = (TH1D*)d22->Clone("dpk"); dpk->Add(dsb, -0.7 / 1.0);
    for (TH1D* h : {d22, dsb, dhi, dall, dpk}) h->Scale(1. / days);
    TCanvas* cv = new TCanvas("cWD", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    cv->cd(1); pad();
    pr->SetTitle(";Prompt energy [MeV];(Candidate #minus Acci) / day / 0.1 MeV"); pr->SetLineColor(kBlack); pr->SetLineWidth(1); pr->SetFillColorAlpha(kGray, 0.4);
    pr->SetMinimum(0); pr->SetMaximum(pr->GetMaximum() * 1.35); pr->GetXaxis()->SetTitleSize(0.05); pr->GetYaxis()->SetTitleSize(0.05); pr->GetYaxis()->SetTitleOffset(1.4); pr->Draw("HIST E");
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextSize(0.045); t.DrawLatex(0.36, 0.88, "delayed 3-14 MeV,  #DeltaT 2-100 #mus");
    t.DrawLatex(0.36, 0.82, Form("%d IBD runs, %.1f d", nr, days));
    cv->cd(2); pad();
    TH1D* dA = Sa ? Sa->ProjectionY("dA") : nullptr;
    dall->SetTitle(";Delayed energy [MeV];(Candidate #minus Acci) / day / 0.1 MeV"); dall->SetLineColor(kBlack); dall->SetLineWidth(1); dall->SetFillColorAlpha(kGray, 0.4);
    dall->SetMinimum(0); dall->SetMaximum(dall->GetMaximum() * 1.6); dall->GetXaxis()->SetTitleSize(0.05); dall->GetYaxis()->SetTitleSize(0.05); dall->GetYaxis()->SetTitleOffset(1.4); dall->Draw("HIST E");
    TLegend* l2 = new TLegend(0.17, 0.76, 0.97, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.04); l2->AddEntry(dall, "all prompt 1.2-10 MeV", "f");
    if (dA) { int b1 = dA->FindBin(7.0), b2 = dA->FindBin(9.5); dA->Scale(dall->Integral(b1, b2) / dA->Integral(b1, b2)); dA->SetLineColor(kRed + 1); dA->SetLineWidth(2); dA->Draw("HIST same");
        l2->AddEntry(dA, "AmBe 4221 (n-Gd), scaled to data", "l"); }
    double yl = dall->GetMaximum() / 1.6 * 0.95; TLine* l6 = new TLine(6, 0, 6, yl); l6->SetLineStyle(2); l6->Draw(); TLine* l10 = new TLine(10, 0, 10, yl); l10->SetLineStyle(2); l10->Draw();
    l2->Draw(); gPad->RedrawAxis();
    cv->cd(3); pad();
    for (TH1D* h : {dpk, dhi}) h->Rebin(2);
    dpk->SetTitle(";Delayed energy [MeV];(Candidate #minus Acci) / day / 0.2 MeV"); dpk->SetLineColor(kRed + 1); dpk->SetMarkerColor(kRed + 1); dpk->SetFillColorAlpha(kRed + 1, 0.25);
    dhi->SetLineColor(kBlue + 1); dhi->SetMarkerColor(kBlue + 1); dhi->SetFillColorAlpha(kBlue + 1, 0.2); dhi->Scale(dpk->Integral() / dhi->Integral());
    double m = std::max(dpk->GetMaximum(), dhi->GetMaximum());
    dpk->SetMinimum(std::min(0., dpk->GetMinimum() * 1.2)); dpk->SetMaximum(m * 1.8); dpk->GetXaxis()->SetTitleSize(0.05); dpk->GetYaxis()->SetTitleSize(0.05); dpk->GetYaxis()->SetTitleOffset(1.4);
    dpk->Draw("HIST E"); dhi->Draw("HIST E same");
    TLegend* l3 = new TLegend(0.17, 0.78, 0.97, 0.93); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.04);
    l3->AddEntry(dpk, "2.2 MeV prompt peak", "f"); l3->AddEntry(dhi, "prompt #geq 3.4 MeV (same area)", "f"); l3->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/DelayedWide_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/DelayedWide_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    // counts per day in delayed bands
    auto rate = [&](TH1D* h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-6), h->FindBin(hi - 1e-6)); };
    printf("all prompt: delayed 3-6 %.1f, 6-7 %.1f, 7-10 %.1f, 10-14 %.1f /day\n", rate(dall, 3, 6), rate(dall, 6, 7), rate(dall, 7, 10), rate(dall, 10, 14));
    if (dA) printf("AmBe shape: fraction of 6-10 MeV in 6-7 MeV = %.2f; data = %.2f\n", rate(dA, 6, 7) / rate(dA, 6, 10), rate(dall, 6, 7) / rate(dall, 6, 10));
    printf("2.2 peak pairs: delayed 3-6 %.2f, 6-10 %.2f /day\n", rate(dpk, 3, 6), rate(dpk, 6, 10));
}

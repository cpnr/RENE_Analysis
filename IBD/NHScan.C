// NHScan.C
//   n-H IBD channel: accidental-window offset scan, stitched net dT out to 3.2 ms, and pair-level energy / asymmetry.
//   Same cuts as step4 _nH (SetChannel(CH_NH): delayed 1.87-2.59 MeV, dT [2,400) us, isolation 600/1000 us, 150 us veto,
//   echo removal), with the same pairing rule applied in 400 us windows [off, off+400) us.
//   Pair trees: on-time pairs and pairs in the far window [10000, 10400) us (accidental reference).
//
// Usage:   root -l -b -q 'IBD/NHScan.C+(4237, "outdir")'   one run -> outdir/nh_Run<run>.root
//          root -l -b -q 'IBD/NHScan.C+(0, "outdir")'      sum, fit, draw the offset scan
//          root -l -b -q 'IBD/NHScan.C+(-1, "outdir")'     net spectra and asymmetry
// Output:  results/ibd_background/nH_OffsetScan.pdf, nH_Spectra.pdf

#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const int NW = 12, NNEAR = 8, NB = 20;   // NB: 20 us bins per 400 us window
static const double OFF[NW] = {0, 400, 800, 1200, 1600, 2000, 2400, 2800, 1000, 5000, 10000, 20000};
static const int IFAR[3] = {9, 10, 11};
struct Sg { double t, qa, qb; double q() const { return qa + qb; } };

static void processRun(int run, TString outDir) {
    SetChannel(CH_NH);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* t = OpenStep2Clean(rs, MUON_VETO_US);
    if (!t || t->GetEntries() == 0 || !t->GetBranch("q0")) { printf("[ERROR] no slim Step2 for run %d\n", run); return; }
    double liveSec = 0, deadSec = MuonVetoDeadSec(rs, MUON_VETO_US, &liveSec);
    Double_t tu = 0, dmu = -1; Float_t q0 = 0, q1 = 0; bool hasMu = t->GetBranch("dt_mu");
    t->SetBranchStatus("*", 0); for (const char* b : {"t_us", "q0", "q1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    if (hasMu) { t->SetBranchStatus("dt_mu", 1); t->SetBranchAddress("dt_mu", &dmu); }
    // same single selection as LoadCleanSingles, keeping both charges
    std::vector<Sg> ev; ev.reserve(t->GetEntries());
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (hasMu && dmu >= 0 && dmu < MUON_VETO_US) continue;
        if (q0 < 5.0 && q1 < 5.0) continue;
        Sg s{tu, std::max(0.0, (double)q0), std::max(0.0, (double)q1)};
        if (s.q() > LOWER_LIMIT) ev.push_back(s);
    }
    delete t;
    std::sort(ev.begin(), ev.end(), [](const Sg& a, const Sg& b) { return a.t < b.t; });
    // DAQ re-trigger echoes, as in RunBothChannels
    { std::vector<Sg> k; k.reserve(ev.size());
      for (const auto& e : ev) {
          if (!k.empty()) { double d = e.t - k.back().t; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e.q() < ECHO_FRAC * k.back().q()) continue; }
          k.push_back(e);
      }
      ev.swap(k); }
    const Long64_t n = ev.size();
    auto isS1 = [&](Long64_t i) { return ev[i].q() >= S1_MIN_NPE && ev[i].q() <= S1_MAX_NPE; };
    auto isS2 = [&](Long64_t i) { return ev[i].q() >= S2_MIN_NPE && ev[i].q() <= S2_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1].t <= ev[i1].t + DT_MAX_US) ++w; return w; };
    // multiplicity, same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1].q() >= LOWER_LIMIT && ev[i1].t - ev[i1 - 1].t < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1].q() >= LOWER_LIMIT && ev[i2 + 1].t - ev[i2].t < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    // delayed-first, nearest preceding prompt in [lo, hi); returns its index or -1
    auto prompt = [&](Long64_t i2, double lo, double hi) -> Long64_t {
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2].t - ev[i1].t;
            if (dt > hi) break;
            if (dt >= lo && isS1(i1)) return i1;
        }
        return -1;
    };

    TFile fo(Form("%s/nh_Run%s.root", outDir.Data(), rs), "RECREATE");
    TH1D* h[2][NW];   // [iso on, off][window]: dT - off
    for (int m = 0; m < 2; m++) for (int k = 0; k < NW; k++) h[m][k] = new TH1D(Form("h%d_%d", m, k), "", NB, 0, 400);
    TTree tr("T", "n-H pairs: on-time (win 0) and far window (win 10)");
    Int_t win; Float_t dt, qaP, qbP, qaD, qbD; Int_t rn = run;
    tr.Branch("run", &rn); tr.Branch("win", &win); tr.Branch("dt", &dt);
    tr.Branch("qaP", &qaP); tr.Branch("qbP", &qbP); tr.Branch("qaD", &qaD); tr.Branch("qbD", &qbD);
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (!isS2(i2)) continue;
        for (int k = 0; k < NW; k++) {
            double lo = k == 0 ? DT_MIN_US : OFF[k], hi = OFF[k] + DT_MAX_US;
            Long64_t i1 = prompt(i2, lo, hi); if (i1 < 0) continue;
            double x = ev[i2].t - ev[i1].t - OFF[k];
            h[1][k]->Fill(x); if (!pass(i1, i2)) continue; h[0][k]->Fill(x);
            if (k == 0 || k == 10) { win = k; dt = ev[i2].t - ev[i1].t; qaP = ev[i1].qa; qbP = ev[i1].qb; qaD = ev[i2].qa; qbD = ev[i2].qb; tr.Fill(); }
        }
    }
    fo.cd(); for (int m = 0; m < 2; m++) for (int k = 0; k < NW; k++) h[m][k]->Write();
    tr.Write(); TParameter<double>("live", liveSec - deadSec).Write(); fo.Close();
    printf("[DONE] run %d: on-time %.0f, [1000,1400) %.0f\n", run, h[0][0]->GetEntries(), h[0][8]->GetEntries());
}

static void draw(TString inDir) {
    SetChannel(CH_NH);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    TH1D* h[2][NW]; double live = 0; int nr = 0;
    for (int m = 0; m < 2; m++) for (int k = 0; k < NW; k++) { h[m][k] = new TH1D(Form("H%d_%d", m, k), "", NB, 0, 400); h[m][k]->Sumw2(); }
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form("%s/nh_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); nr++; live += ((TParameter<double>*)f.Get("live"))->GetVal();
        for (int m = 0; m < 2; m++) for (int k = 0; k < NW; k++) h[m][k]->Add((TH1D*)f.Get(Form("h%d_%d", m, k)));
    }
    double day = live / 86400, sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    printf("%d runs, live %.2f d\n", nr, day);
    const char* mn[2] = {"isolation on (step4)", "isolation off"};
    TH1D* net[2]; TF1* fit[2]; TF1* fitF[2];
    for (int m = 0; m < 2; m++) {
        double c = h[m][0]->Integral();
        printf("\n[%s] candidates [2,400) %.1f /day\n  window       acci/day     net/day (x%.3f)\n", mn[m], c / day, sc);
        for (int k : {8, 9, 10, 11}) { double a = h[m][k]->Integral(); printf("  [%5.0f,%5.0f) %9.1f   %8.1f +- %.1f\n", OFF[k], OFF[k] + 400, a / day, (c - sc * a) / day, sqrt(c + sc * sc * a) / day); }
        // reference per 20 us bin: mean of the 5, 10, 20 ms windows
        TH1D* ref = new TH1D(Form("ref%d", m), "", NB, 0, 400); ref->Sumw2(); for (int k : IFAR) ref->Add(h[m][k]); ref->Scale(1. / 3);
        printf("  excess over far reference per window [/day]:");
        net[m] = new TH1D(Form("net%d", m), "", NNEAR * NB, 0, NNEAR * 400.); net[m]->Sumw2();
        for (int k = 0; k < NNEAR; k++) {
            double ex = 0;
            for (int b = 1; b <= NB; b++) { double w = (k == 0 && b == 1) ? 18.0 / 20 : 1.0;
                double v = h[m][k]->GetBinContent(b) - w * ref->GetBinContent(b), e = sqrt(pow(h[m][k]->GetBinError(b), 2) + pow(w * ref->GetBinError(b), 2));
                net[m]->SetBinContent(k * NB + b, v / day); net[m]->SetBinError(k * NB + b, e / day); ex += v; }
            printf(" %.0f-%.0f: %.1f", OFF[k], OFF[k] + 400, ex / day);
        }
        printf("\n");
        // fast (H capture) + slow; free taus, then slow fixed at 183 us
        fit[m] = new TF1(Form("fit%d", m), "[0]*exp(-x/[1])+[2]*exp(-x/[3])", 20, NNEAR * 400.);
        fit[m]->SetParameters(net[m]->GetBinContent(2), 200, net[m]->GetBinContent(2) * 0.1, 800); fit[m]->SetParLimits(1, 20, 600); fit[m]->SetParLimits(3, 300, 20000);
        net[m]->Fit(fit[m], "QRN0");
        fitF[m] = new TF1(Form("fitF%d", m), "[0]*exp(-x/[1])+[2]*exp(-x/183.)", 20, NNEAR * 400.);
        fitF[m]->SetParameters(net[m]->GetBinContent(2), 200, net[m]->GetBinContent(2) * 0.3); fitF[m]->SetParLimits(1, 20, 2000);
        net[m]->Fit(fitF[m], "QRN0");
        auto I = [](double A, double t, double a, double b) { return A * t * (exp(-a / t) - exp(-b / t)) / 20.0; };
        printf("  free fit 20-3200 us: tau1 %.0f +- %.0f us, tau2 %.0f +- %.0f us, chi2/ndf %.1f/%d; in [2,400): comp1 %.1f, comp2 %.1f /day\n",
               fit[m]->GetParameter(1), fit[m]->GetParError(1), fit[m]->GetParameter(3), fit[m]->GetParError(3), fit[m]->GetChisquare(), fit[m]->GetNDF(),
               I(fit[m]->GetParameter(0), fit[m]->GetParameter(1), 2, 400), I(fit[m]->GetParameter(2), fit[m]->GetParameter(3), 2, 400));
        printf("  slow fixed 183 us: tau %.0f +- %.0f us, chi2/ndf %.1f/%d; in [2,400): free %.1f, slow(183) %.1f /day\n",
               fitF[m]->GetParameter(1), fitF[m]->GetParError(1), fitF[m]->GetChisquare(), fitF[m]->GetNDF(),
               I(fitF[m]->GetParameter(0), fitF[m]->GetParameter(1), 2, 400), I(fitF[m]->GetParameter(2), 183, 2, 400));
    }
    TCanvas* cv = new TCanvas("cNH", "", 1800, 750); cv->Divide(2, 1, 0.004, 0.004);
    const int col[2] = {kBlack, kRed + 1};
    cv->cd(1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); gPad->SetLogy();
    for (int m = 0; m < 2; m++) { net[m]->SetLineColor(col[m]); net[m]->SetLineWidth(1); fit[m]->SetLineColor(col[m]); fit[m]->SetLineStyle(2); fit[m]->SetLineWidth(2); }
    net[0]->GetXaxis()->SetTitle("#Deltat (prompt-delayed) [#mus]"); net[0]->GetYaxis()->SetTitle("pairs #minus far-window reference [/day / 20 #mus]"); net[0]->GetYaxis()->SetTitleOffset(1.3);
    net[0]->SetMinimum(0.3); net[0]->SetMaximum(std::max(net[0]->GetMaximum(), net[1]->GetMaximum()) * 30);
    net[0]->Draw("hist e"); net[1]->Draw("hist e same"); fit[0]->Draw("same"); fit[1]->Draw("same");
    TLegend* lg = new TLegend(0.38, 0.78, 0.96, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    for (int m = 0; m < 2; m++) lg->AddEntry(net[m], Form("%s, #tau_{1} = %.0f, #tau_{2} = %.0f #mus", mn[m], fit[m]->GetParameter(1), fit[m]->GetParameter(3)), "le");
    lg->Draw();
    cv->cd(2); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); gPad->SetLogx();
    TGraphErrors* g = new TGraphErrors; double c0 = h[0][0]->Integral();
    for (int k : {8, 9, 10, 11}) { double a = h[0][k]->Integral(); g->SetPoint(g->GetN(), OFF[k], (c0 - sc * a) / day); g->SetPointError(g->GetN() - 1, 0, sqrt(c0 + sc * sc * a) / day); }
    double lo = 1e9, hi = -1e9; for (int i = 0; i < g->GetN(); i++) { lo = std::min(lo, g->GetY()[i] - g->GetEY()[i]); hi = std::max(hi, g->GetY()[i] + g->GetEY()[i]); }
    TH1D* fr = new TH1D("frNH", ";accidental window start [#mus];net n-H rate, isolation on [/day]", 10, 600, 30000);
    fr->SetMinimum(lo - 0.3 * (hi - lo) - 10); fr->SetMaximum(hi + 0.5 * (hi - lo) + 10); fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); fr->GetYaxis()->SetTitleOffset(1.4); fr->Draw();
    g->SetMarkerStyle(20); g->SetMarkerSize(1.5); g->SetLineWidth(2); g->Draw("P same");
    TString svg = "results/ibd_background/nH_OffsetScan.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/nH_OffsetScan.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/nH_OffsetScan.pdf\n");
}

// pair-level spectra and asymmetry: on-time pairs minus far-window pairs (x 398/400)
static void spectra(TString inDir) {
    SetChannel(CH_NH);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    TChain ch("T"); double live = 0;
    for (int r = 4237; r <= 4363; r++) { TString fn = Form("%s/nh_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue; ch.Add(fn); TFile f(fn); live += ((TParameter<double>*)f.Get("live"))->GetVal(); }
    double day = live / 86400, sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    Int_t win; Float_t dt, qaP, qbP, qaD, qbD;
    ch.SetBranchAddress("win", &win); ch.SetBranchAddress("dt", &dt); ch.SetBranchAddress("qaP", &qaP); ch.SetBranchAddress("qbP", &qbP); ch.SetBranchAddress("qaD", &qaD); ch.SetBranchAddress("qbD", &qbD);
    // [0] on-time, [1] far window
    TH1D *hP[2], *hD[2], *hAp[2], *hAd[2], *hDA[2]; TH2D* h2[2]; double nAll[2] = {0}, nG[2] = {0}, nC[2] = {0};
    for (int o = 0; o < 2; o++) {
        hP[o] = new TH1D(Form("hP%d", o), "", 88, 1.2, 10); hD[o] = new TH1D(Form("hD%d", o), "", 36, 1.8, 2.7); hAp[o] = new TH1D(Form("hAp%d", o), "", 40, -1, 1);
        hAd[o] = new TH1D(Form("hAd%d", o), "", 40, -1, 1); hDA[o] = new TH1D(Form("hDA%d", o), "", 40, 0, 1); h2[o] = new TH2D(Form("h2%d", o), "", 88, 1.2, 10, 36, 1.8, 2.7);
        for (TH1* h : {(TH1*)hP[o], (TH1*)hD[o], (TH1*)hAp[o], (TH1*)hAd[o], (TH1*)hDA[o], (TH1*)h2[o]}) h->Sumw2();
    }
    for (Long64_t i = 0; i < ch.GetEntries(); i++) {
        ch.GetEntry(i); int o = win ? 1 : 0;
        double eP = NpeToMeV(qaP + qbP), eD = NpeToMeV(qaD + qbD), aP = (qbP - qaP) / (qaP + qbP), aD = (qbD - qaD) / (qaD + qbD);
        hP[o]->Fill(eP); hD[o]->Fill(eD); hAp[o]->Fill(aP); hAd[o]->Fill(aD); hDA[o]->Fill(std::fabs(aP - aD)); h2[o]->Fill(eP, eD);
        nAll[o]++; if (eP >= S2_E_MIN_MEV && eP <= S2_E_MAX_MEV) nG[o]++; if (std::fabs(aP - aD) < 0.3) nC[o]++;
    }
    auto net = [&](TH1* a, TH1* b) { TH1* x = (TH1*)a->Clone(); x->Add(b, -sc); x->Scale(1. / day); return x; };
    double nN = (nAll[0] - sc * nAll[1]) / day, gN = (nG[0] - sc * nG[1]) / day, cN = (nC[0] - sc * nC[1]) / day;
    printf("pairs: on %.0f, far %.0f; net %.1f /day\n", nAll[0], nAll[1], nN);
    printf("prompt in the 2.2 MeV window (%.2f-%.2f MeV): net %.1f /day = %.1f %% of net; acci %.1f /day\n", S2_E_MIN_MEV, S2_E_MAX_MEV, gN, 100 * gN / nN, sc * nG[1] / day);
    printf("|A_p - A_d| < 0.3: net %.1f /day (%.1f %% kept), acci %.1f -> %.1f /day (%.1f %% kept)\n", cN, 100 * cN / nN, sc * nAll[1] / day, sc * nC[1] / day, 100 * nC[1] / nAll[1]);
    TH1* nD = net(hD[0], hD[1]); TF1 g("g", "gaus", 1.95, 2.55); nD->Fit(&g, "QRN0");
    printf("net delayed peak: mean %.3f +- %.3f MeV, sigma %.3f MeV (%.1f %%)\n", g.GetParameter(1), g.GetParError(1), g.GetParameter(2), 100 * g.GetParameter(2) / g.GetParameter(1));
    TH1* nP = net(hP[0], hP[1]);
    printf("net prompt: mean %.2f MeV; fraction in 1.2-3 / 3-6 / 6-10 MeV: %.2f / %.2f / %.2f\n", nP->GetMean(),
           nP->Integral(1, nP->FindBin(2.999)) / nP->Integral(), nP->Integral(nP->FindBin(3.001), nP->FindBin(5.999)) / nP->Integral(), nP->Integral(nP->FindBin(6.001), 88) / nP->Integral());
    TH1 *nAp = net(hAp[0], hAp[1]), *nAd = net(hAd[0], hAd[1]);
    printf("net A: prompt mean %.3f rms %.3f; delayed mean %.3f rms %.3f\n", nAp->GetMean(), nAp->GetRMS(), nAd->GetMean(), nAd->GetRMS());
    TCanvas* cv = new TCanvas("cNS", "", 1800, 1000); cv->Divide(3, 2, 0.003, 0.003);
    auto pad = [](bool logy = false) { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); if (logy) gPad->SetLogy(); };
    auto two = [&](TH1* n, TH1* a, const char* xt, const char* yt, bool logy) {
        // shapes: both at unit area
        TH1* acc = (TH1*)a->Clone(); acc->Scale(1. / acc->Integral()); n = (TH1*)n->Clone(); n->Scale(1. / n->Integral());
        n->SetLineColor(kRed + 1); n->SetLineWidth(2); acc->SetLineColor(kAzure + 2); acc->SetLineWidth(2); acc->SetFillColorAlpha(kAzure + 2, 0.2);
        acc->GetXaxis()->SetTitle(xt); acc->GetYaxis()->SetTitle(yt); acc->GetYaxis()->SetTitleOffset(1.4);
        double mx = std::max(n->GetMaximum(), acc->GetMaximum()); acc->SetMaximum(logy ? mx * 30 : mx * 1.45); acc->SetMinimum(logy ? 1e-5 : std::min(0.0, n->GetMinimum() * 1.2));
        acc->Draw("hist e"); n->Draw("hist e same");
        TLegend* lg = new TLegend(0.50, 0.80, 0.96, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        lg->AddEntry(n, "net (on #minus far window)", "l"); lg->AddEntry(acc, "accidentals (10 ms window)", "f"); lg->Draw(); };
    printf("net delayed per 0.025 MeV [/day]:"); { TH1* d = net(hD[0], hD[1]); for (int b = 1; b <= d->GetNbinsX(); b++) if (d->GetBinContent(b) != 0) printf(" %.2f:%.0f", d->GetBinCenter(b), d->GetBinContent(b)); printf("\n"); }
    cv->cd(1); pad(true); two(nP, hP[1], "prompt energy [MeV]", "unit area / 0.1 MeV", true);
    cv->cd(2); pad(); two(nD, hD[1], "delayed energy [MeV]", "unit area / 0.025 MeV", false);
    cv->cd(3); pad(); TH2D* n2 = (TH2D*)h2[0]->Clone("n2"); n2->Add(h2[1], -sc); n2->Scale(1. / day); TH1* pX = n2->ProjectionX("pxg", n2->GetYaxis()->FindBin(2.05), n2->GetYaxis()->FindBin(2.39)); pX->Rebin(4);
    TH1* pXo = n2->ProjectionX("pxo", 1, 36); pXo->Rebin(4); pXo->Add(pX, -1);
    pX->Scale(1. / pX->Integral()); pXo->Scale(1. / pXo->Integral()); pX->SetLineColor(kRed + 1); pX->SetLineWidth(2); pXo->SetLineColor(kBlack); pXo->SetLineWidth(2);
    pX->GetXaxis()->SetTitle("prompt energy [MeV]"); pX->GetYaxis()->SetTitle("net, unit area / 0.4 MeV"); pX->SetMaximum(std::max(pX->GetMaximum(), pXo->GetMaximum()) * 1.45); pX->Draw("hist e"); pXo->Draw("hist e same");
    TLegend* l3 = new TLegend(0.40, 0.80, 0.96, 0.93); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.045);
    l3->AddEntry(pX, "delayed 2.05-2.39 MeV (peak)", "l"); l3->AddEntry(pXo, "delayed outside the peak", "l"); l3->Draw();
    cv->cd(4); pad(); two(nAp, hAp[1], "prompt A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})", "unit area / 0.05", false);
    cv->cd(5); pad(); two(nAd, hAd[1], "delayed A", "unit area / 0.05", false);
    cv->cd(6); pad(); two(net(hDA[0], hDA[1]), hDA[1], "|A_{p} #minus A_{d}|", "unit area / 0.025", false);
    TString svg = "results/ibd_background/nH_Spectra.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/nH_Spectra.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/nH_Spectra.pdf\n");
}

void NHScan(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else if (run == 0) draw(dir); else spectra(dir);
}

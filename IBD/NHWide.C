// NHWide.C
//   n-H channel cuts (SetChannel(CH_NH): dT [2,400) us, isolation 600/1000 us, 150 us veto, echo removal) with the delayed
//   window opened to 1.2-6 MeV. Net = on-time pairs minus pairs in [10000,10400) us (x 398/400).
//   (a) net delayed spectrum, (b) net rate per delayed-energy bin, (c) net delayed A per bin, (d) dT tau per bin;
//   all also with the prompt restricted to |A_p| < 0.2.
//
// Usage:   root -l -b -q 'IBD/NHWide.C+(4237, "outdir")'   one run -> outdir/nhw_Run<run>.root
//          root -l -b -q 'IBD/NHWide.C+(0, "outdir")'      draw
// Output:  results/ibd_background/nH_WideDelayed.pdf

#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

struct Sg { double t, qa, qb; double q() const { return qa + qb; } };
static const double FAR = 10000, ED_LO = 1.2, ED_HI = 6.0;
static const int NE = 5;
static const double EB[NE + 1] = {1.2, 1.87, 2.59, 3.5, 4.5, 6.0};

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
    const double dLo = MeVToNpe(ED_LO), dHi = MeVToNpe(ED_HI);
    auto isS1 = [&](Long64_t i) { return ev[i].q() >= S1_MIN_NPE && ev[i].q() <= S1_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1].t <= ev[i1].t + DT_MAX_US) ++w; return w; };
    // multiplicity, same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1].q() >= LOWER_LIMIT && ev[i1].t - ev[i1 - 1].t < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1].q() >= LOWER_LIMIT && ev[i2 + 1].t - ev[i2].t < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    TFile fo(Form("%s/nhw_Run%s.root", outDir.Data(), rs), "RECREATE");
    TTree tr("T", "n-H wide-delayed pairs: win 0 on-time, 1 far");
    Int_t win; Float_t dt, eP, eD, aP, aD;
    tr.Branch("win", &win); tr.Branch("dt", &dt); tr.Branch("eP", &eP); tr.Branch("eD", &eD); tr.Branch("aP", &aP); tr.Branch("aD", &aD);
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (ev[i2].q() < dLo || ev[i2].q() > dHi) continue;
        for (win = 0; win < 2; win++) {
            double lo = win ? FAR : DT_MIN_US, hi = (win ? FAR : 0) + DT_MAX_US;
            for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
                double d = ev[i2].t - ev[i1].t; if (d > hi) break; if (d < lo || !isS1(i1)) continue;
                if (pass(i1, i2)) { dt = d - (win ? FAR : 0); eP = NpeToMeV(ev[i1].q()); eD = NpeToMeV(ev[i2].q());
                    aP = (ev[i1].qb - ev[i1].qa) / ev[i1].q(); aD = (ev[i2].qb - ev[i2].qa) / ev[i2].q(); tr.Fill(); }
                break;
            }
        }
    }
    fo.cd(); tr.Write(); TParameter<double>("live", liveSec - deadSec).Write(); fo.Close();
    printf("[DONE] run %d: %lld pairs\n", run, tr.GetEntries());
}

static void draw(TString inDir) {
    SetChannel(CH_NH);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    TChain ch("T"); double live = 0;
    for (int r = 4237; r <= 4363; r++) { TString fn = Form("%s/nhw_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue; ch.Add(fn); TFile f(fn); live += ((TParameter<double>*)f.Get("live"))->GetVal(); }
    double day = live / 86400, sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    Int_t win; Float_t dt, eP, eD, aP, aD;
    ch.SetBranchAddress("win", &win); ch.SetBranchAddress("dt", &dt); ch.SetBranchAddress("eP", &eP); ch.SetBranchAddress("eD", &eD); ch.SetBranchAddress("aP", &aP); ch.SetBranchAddress("aD", &aD);
    // [selection: 0 all, 1 |A_p| < 0.2][win]
    TH1D *hE[2][2], *hA[2][2][NE], *hT[2][2][NE];
    for (int c = 0; c < 2; c++) for (int w = 0; w < 2; w++) {
        hE[c][w] = new TH1D(Form("hE%d%d", c, w), "", 96, ED_LO, ED_HI); hE[c][w]->Sumw2();
        for (int k = 0; k < NE; k++) { hA[c][w][k] = new TH1D(Form("hA%d%d%d", c, w, k), "", 40, -1, 1); hA[c][w][k]->Sumw2();
            hT[c][w][k] = new TH1D(Form("hT%d%d%d", c, w, k), "", 20, 0, 400); hT[c][w][k]->Sumw2(); }
    }
    for (Long64_t i = 0; i < ch.GetEntries(); i++) {
        ch.GetEntry(i);
        for (int c = 0; c < 2; c++) { if (c && std::fabs(aP) >= 0.2) continue;
            hE[c][win]->Fill(eD);
            for (int k = 0; k < NE; k++) if (eD >= EB[k] && eD < EB[k + 1]) { hA[c][win][k]->Fill(aD); hT[c][win][k]->Fill(dt); } }
    }
    auto net = [&](TH1D* a, TH1D* b) { TH1D* x = (TH1D*)a->Clone(); x->Add(b, -sc); x->Scale(1. / day); return x; };
    const char* cn[2] = {"all prompts", "|A_p| < 0.2"};
    double tau[2][NE], etau[2][NE];
    for (int c = 0; c < 2; c++) {
        printf("\n[%s] live %.2f d\n  delayed [MeV]   net /day     acci /day   net<A_d>  net frac |A_d|>0.5  acci frac |A_d|>0.5   tau [us]\n", cn[c], day);
        for (int k = 0; k < NE; k++) {
            TH1D *nA = net(hA[c][0][k], hA[c][1][k]), *nT = net(hT[c][0][k], hT[c][1][k]); TH1D* aA = hA[c][1][k];
            double ntot = nA->Integral(), fe = (nA->Integral(1, 10) + nA->Integral(31, 40)) / ntot, fa = (aA->Integral(1, 10) + aA->Integral(31, 40)) / aA->Integral();
            TF1 f("f", "[0]*exp(-x/[1])", 20, 400); f.SetParameters(nT->GetBinContent(2), 180); f.SetParLimits(1, 10, 5000); nT->Fit(&f, "QRN0");
            tau[c][k] = f.GetParameter(1); etau[c][k] = f.GetParError(1);
            printf("  %.2f-%.2f   %9.1f   %10.1f   %+.3f      %.3f            %.3f            %.0f +- %.0f (chi2/ndf %.1f/%d)\n", EB[k], EB[k + 1], ntot, sc * aA->Integral() / day,
                   nA->GetMean(), fe, fa, tau[c][k], etau[c][k], f.GetChisquare(), f.GetNDF());
        }
    }
    // figure: net delayed spectrum (all, |A_p|<0.2) with the accidental shape; net delayed A per bin; tau per bin
    TCanvas* cv = new TCanvas("cNW", "", 1800, 1000); cv->Divide(3, 2, 0.003, 0.003);
    auto pad = [](bool logy = false) { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); if (logy) gPad->SetLogy(); };
    TLatex tl; tl.SetTextFont(132); tl.SetNDC(); tl.SetTextSize(0.05);
    for (int c = 0; c < 2; c++) {
        cv->cd(1 + 3 * c); pad();
        TH1D* n = net(hE[c][0], hE[c][1]); TH1D* a = (TH1D*)hE[c][1]->Clone(); a->Scale(n->Integral() / a->Integral());
        n->SetLineColor(kRed + 1); n->SetLineWidth(2); a->SetLineColor(kAzure + 2); a->SetLineWidth(2); a->SetFillColorAlpha(kAzure + 2, 0.2);
        n->GetXaxis()->SetTitle("delayed energy [MeV]"); n->GetYaxis()->SetTitle("pairs / day / 0.05 MeV"); n->GetYaxis()->SetTitleOffset(1.4);
        n->SetMinimum(0); n->SetMaximum(std::max(n->GetMaximum(), a->GetMaximum()) * 1.45); n->Draw("hist e"); a->Draw("hist same"); n->Draw("hist e same");
        TLegend* lg = new TLegend(0.42, 0.78, 0.96, 0.92); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        lg->AddEntry(n, Form("net, %s", cn[c]), "l"); lg->AddEntry(a, "accidentals, scaled to net area", "f"); lg->Draw();
        cv->cd(2 + 3 * c); pad();
        const int col[NE] = {kGray + 2, kRed + 1, kOrange + 7, kAzure + 2, kGreen + 2}; double ym = 0; TH1D* nA[NE];
        for (int k = 0; k < NE; k++) { nA[k] = net(hA[c][0][k], hA[c][1][k]); nA[k]->Rebin(2); nA[k]->Scale(1. / nA[k]->Integral()); ym = std::max(ym, nA[k]->GetMaximum()); }
        TLegend* l2 = new TLegend(0.17, 0.66, 0.60, 0.92); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.042);
        for (int k = 0; k < NE; k++) { nA[k]->SetLineColor(col[k]); nA[k]->SetLineWidth(2);
            if (!k) { nA[k]->GetXaxis()->SetTitle("delayed A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})"); nA[k]->GetYaxis()->SetTitle("net, unit area / 0.1"); nA[k]->SetMinimum(0); nA[k]->SetMaximum(ym * 1.6); nA[k]->Draw("hist e"); }
            else nA[k]->Draw("hist e same");
            l2->AddEntry(nA[k], Form("delayed %.2f-%.2f MeV", EB[k], EB[k + 1]), "l"); }
        l2->Draw();
        cv->cd(3 + 3 * c); pad();
        TH1D* fr = new TH1D(Form("frt%d", c), ";delayed energy [MeV];net #DeltaT slope #tau [#mus]", 10, ED_LO, ED_HI); fr->SetMinimum(0); fr->SetMaximum(400); fr->Draw();
        TGraphErrors* g = new TGraphErrors; for (int k = 0; k < NE; k++) { g->SetPoint(k, 0.5 * (EB[k] + EB[k + 1]), tau[c][k]); g->SetPointError(k, 0.5 * (EB[k + 1] - EB[k]), etau[c][k]); }
        g->SetMarkerStyle(20); g->SetMarkerSize(1.5); g->SetLineWidth(2); g->Draw("P same");
        tl.SetTextAlign(31); tl.DrawLatex(0.95, 0.86, Form("single exponential, 20-400 #mus, %s", cn[c]));
    }
    TString svg = "results/ibd_background/nH_WideDelayed.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/nH_WideDelayed.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/nH_WideDelayed.pdf\n");
}

void NHWide(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

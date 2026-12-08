#include "TFile.h"
#include "TTree.h"
#include "TParameter.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// n-H twin of PSDPairs.C: per-pair PSD variables of the nH candidates and accidentals (step4), matched to Step2 T_Event by time.
// All candidates kept, accidentals prescaled by ACCI_PRESCALE (stored as TParameter "acci_prescale"). PSDPairsNHRun(run) -> results/misc/psd/pairs_nH_<run>.root
const int ACCI_PRESCALE = 4;
void PSDPairsNHRun(int run) {
    SetChannel(CH_NH);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); TFile f4(Form("%sStep3/step4_Run%06d_nH.root", SAMPLE_DIR, run));
    if (f2.IsZombie() || f4.IsZombie()) { printf("missing %d\n", run); return; }
    struct S { double t; float q0, q1, a0, b0, a1, b1; }; std::vector<S> sg;
    TTree* t = (TTree*)f2.Get("T_Event"); Double_t tu; Float_t q0, q1, a0, b0, a1, b1;
    t->SetBranchStatus("*", 0); for (auto b : {"t_us", "q0", "q1", "qtA0", "qtB0", "qtA1", "qtB1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1);
    const double thr = MeVToNpe(1.0);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (q0 > 0 && q1 > 0 && q0 + q1 > thr) sg.push_back({tu, q0, q1, a0, b0, a1, b1}); }
    std::sort(sg.begin(), sg.end(), [](const S& x, const S& y) { return x.t < y.t; });
    auto find = [&](double tt) -> const S* { auto it = std::lower_bound(sg.begin(), sg.end(), tt, [](const S& x, double v) { return x.t < v; });
        return (it != sg.end() && std::fabs(it->t - tt) < 1e-3) ? &*it : nullptr; };
    TFile fo(Form("results/misc/psd/pairs_nH_%d.root", run), "RECREATE"); TTree* to = new TTree("T_Pairs", "nH pairs with PSD variables");
    Int_t orun = run, acci; Double_t dt; Float_t E[2], A[2], f40A[2], f80A[2], f40B[2], f80B[2];
    to->Branch("run", &orun); to->Branch("acci", &acci); to->Branch("dt", &dt);   // acci = 0 candidate, 1 accidental (prescaled); dt = coincidence (acci shifted back)
    to->Branch("E", E, "E[2]/F"); to->Branch("A", A, "A[2]/F"); to->Branch("f40A", f40A, "f40A[2]/F"); to->Branch("f80A", f80A, "f80A[2]/F"); to->Branch("f40B", f40B, "f40B[2]/F"); to->Branch("f80B", f80B, "f80B[2]/F");   // [0] prompt, [1] delayed
    long miss = 0, nacc = 0;
    for (int o = 0; o < 2; o++) {
        TTree* tp = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i++) { if (o && i % ACCI_PRESCALE) continue; tp->GetEntry(i); if (o) nacc++;
            const S* s[2] = {find(p._s1_abs_time), find(p._s2_abs_time)}; if (!s[0] || !s[1]) { miss++; continue; }
            acci = o; dt = o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
            for (int k = 0; k < 2; k++) { E[k] = NpeToMeV(s[k]->q0 + s[k]->q1); A[k] = (s[k]->q1 - s[k]->q0) / (s[k]->q0 + s[k]->q1);
                f40A[k] = s[k]->a0 / s[k]->q0; f80A[k] = s[k]->b0 / s[k]->q0; f40B[k] = s[k]->a1 / s[k]->q1; f80B[k] = s[k]->b1 / s[k]->q1; }
            to->Fill(); }
    }
    to->Write(); TParameter<int>("acci_prescale", ACCI_PRESCALE, 'f').Write();   // 'f': hadd keeps the first value instead of summing
    printf("[PSDPairsNHRun] %d pairs %lld (acci kept %ld of every %d), not found %ld\n", run, to->GetEntries(), nacc, ACCI_PRESCALE, miss);
}

#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
// PSDPairsNHDraw(): late tail fraction f80 of the nH IBD prompts, candidate - acci vs accidental prompts, |A| < 0.2; fraction above the accidental
// 90 % quantile per energy slice, with the delayed n-H 2.2 MeV gammas as a control. Page 1 PMT B, page 2 PMT A. -> results/ibd_background/PSD_IBDpairs_nH.pdf
void PSDPairsNHDraw() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TFile f("results/misc/psd/pairs_nH_all.root"); TTree* t = (TTree*)f.Get("T_Pairs"); Int_t acci; Float_t E[2], A[2], f80B[2], f80A[2];
    t->SetBranchAddress("acci", &acci); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A); t->SetBranchAddress("f80B", f80B); t->SetBranchAddress("f80A", f80A);
    TParameter<int>* pp = (TParameter<int>*)f.Get("acci_prescale"); const int pre = pp ? pp->GetVal() : ACCI_PRESCALE;
    const double sc = 0.995 * pre, days = 102.06;   // (DT_MAX - DT_MIN) / DT_MAX for nH, times the stored-acci prescale
    struct Sl { int s; double lo, hi; const char* name; }; const Sl sl[4] = {{0, 1.2, 2, "prompt 1.2-2 MeV"}, {0, 2, 3, "prompt 2-3 MeV"}, {0, 3, 4, "prompt 3-4 MeV"}, {1, 1.87, 2.59, "delayed 1.87-2.59 MeV (control)"}};
    const char* pmt[2] = {"B", "A"}; const double hlo[2] = {0, 0.25}, xlo[2] = {0.05, 0.30}, xhi[2] = {0.35, 0.60};   // PMT A tail fraction sits near 0.44, PMT B near 0.16
    TH1D *hc[4][2], *ha[4][2]; std::vector<double> xs[4][2], xc[4][2];
    for (int k = 0; k < 4; k++) for (int v = 0; v < 2; v++) { hc[k][v] = new TH1D(Form("hc%d%d", k, v), "", 50, hlo[v], hlo[v] + 0.5); ha[k][v] = new TH1D(Form("ha%d%d", k, v), "", 50, hlo[v], hlo[v] + 0.5); hc[k][v]->Sumw2(); ha[k][v]->Sumw2(); }
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i);   // single pass, all slices
        for (int k = 0; k < 4; k++) { const Sl& q = sl[k]; if (E[q.s] < q.lo || E[q.s] >= q.hi || std::fabs(A[q.s]) > 0.2) continue;
            for (int v = 0; v < 2; v++) { double x = v ? f80A[q.s] : f80B[q.s]; if (acci) { ha[k][v]->Fill(x); xs[k][v].push_back(x); } else { hc[k][v]->Fill(x); xc[k][v].push_back(x); } } } }
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    TString svgs; printf("%-40s %10s %10s %8s %8s %8s %18s\n", "slice", "cand", "net/day", "acci>q90", "net>q90", "excess", "+- err");
    for (int v = 0; v < 2; v++) {
        TCanvas* cv = new TCanvas(Form("cPP%d", v), "", 2100, 1400); cv->Divide(3, 2, 0.004, 0.004); TGraphErrors* g = new TGraphErrors();
        for (int k = 0; k < 4; k++) { const Sl& q = sl[k]; std::vector<double>& s = xs[k][v]; std::vector<double>& c = xc[k][v];
            if (s.size() < 30) continue; std::sort(s.begin(), s.end()); double q90 = s[(size_t)(0.9 * s.size())];
            TH1D* hn = (TH1D*)hc[k][v]->Clone(); TH1D* hA = (TH1D*)ha[k][v]->Clone(); hn->Add(hA, -sc); double nc = c.size(), na = s.size(), net = nc - sc * na;   // unbinned counts
            auto above = [&](std::vector<double>& x) { return (double)std::count_if(x.begin(), x.end(), [&](double y) { return y > q90; }); };   // unbinned
            double aa = above(s), cc = above(c); double fn = (cc - sc * aa) / net, fa = aa / na, en = std::sqrt(cc + sc * sc * aa);
            double ex = fn - fa, eex = en / std::fabs(net); g->SetPoint(k, 0.5 * (q.lo + q.hi), ex); g->SetPointError(k, 0.5 * (q.hi - q.lo), eex);
            printf("PMT %s %-34s %10.0f %10.1f %8.3f %8.3f %+8.3f +- %.3f  (net %.0f = %.0f - %.2f x %.0f)\n", pmt[v], q.name, nc, net / days, fa, fn, ex, eex, net, nc, sc, na);
            cv->cd(k + 1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
            hn->Scale(1. / net); hA->Scale(1. / na); hn->SetLineColor(kAzure + 2); hn->SetMarkerColor(kAzure + 2); hn->SetLineWidth(2); hA->SetLineColor(kGray + 2); hA->SetLineWidth(2); hA->SetFillColorAlpha(kGray + 1, 0.35);
            ax(hn); hn->SetTitle(Form("n-H %s, |A| < 0.2;PMT %s tail fraction (CFD + 80 ns);Normalized / 0.01", q.name, pmt[v])); hn->GetXaxis()->SetRangeUser(xlo[v], xhi[v]); hn->SetMinimum(0); hn->SetMaximum(std::max(hn->GetMaximum(), hA->GetMaximum()) * 1.6);
            hn->Draw("HIST E"); hA->Draw("HIST SAME"); hn->Draw("HIST E SAME");
            TLine* l = new TLine(q90, 0, q90, hn->GetMaximum() * 0.62); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
            TLegend* lg = new TLegend(0.34, 0.66, 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
            lg->AddEntry(hn, Form("candidate #minus acci (%.0f)", net), "l"); lg->AddEntry(hA, Form("accidental (%.0f #times %.2f)", na, sc), "f"); lg->AddEntry(l, Form("acci 90%% line: %.0f%% vs %.0f%% above", 100 * fa, 100 * fn), "l"); lg->Draw(); gPad->RedrawAxis(); }
        // excess vs energy
        cv->cd(5); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        TH1D* fr = new TH1D(Form("fr%d", v), "n-H excess above the acci 90% quantile;Energy [MeV];(candidate #minus acci) #minus accidental fraction", 1, 1, 5); fr->SetMinimum(-0.3); fr->SetMaximum(0.5); ax(fr); fr->Draw();
        TLine* z = new TLine(1, 0, 5, 0); z->SetLineStyle(2); z->Draw();
        g->SetMarkerStyle(20); g->SetMarkerColor(kAzure + 2); g->SetLineColor(kAzure + 2); g->SetMarkerSize(1.3); g->Draw("P SAME");
        TLegend* lg = new TLegend(0.17, 0.74, 0.95, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
        lg->AddEntry(g, Form("PMT %s f80 prompt slices", pmt[v]), "p"); lg->AddEntry((TObject*)nullptr, "2.23 MeV point: delayed gamma control", ""); lg->Draw(); gPad->RedrawAxis();
        TString svg = Form("results/ibd_background/PSD_IBDpairs_nH_p%d.svg", v); cv->Print(svg, "svg"); gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", svg.Data())); svgs += " " + svg;
    }
    gSystem->Exec(Form("rsvg-convert -f pdf -o results/ibd_background/PSD_IBDpairs_nH.pdf%s && rm -f%s", svgs.Data(), svgs.Data()));
}

#include "TFile.h"
#include "TTree.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// Per-pair PSD variables of the nGd candidates and accidentals (step4), matched to Step2 T_Event by time:
// prompt and delayed E, charge asymmetry A, tail fractions f40 / f80 per PMT. PSDPairsRun(run) -> results/misc/psd/pairs_<run>.root (T_Pairs)
void PSDPairsRun(int run) {
    SetChannel(CH_NGD);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); TFile f4(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, run));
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
    TFile fo(Form("results/misc/psd/pairs_%d.root", run), "RECREATE"); TTree* to = new TTree("T_Pairs", "nGd pairs with PSD variables");
    Int_t orun = run, acci; Double_t dt; Float_t E[2], A[2], f40A[2], f80A[2], f40B[2], f80B[2];
    to->Branch("run", &orun); to->Branch("acci", &acci); to->Branch("dt", &dt);   // acci = 0 candidate, 1 accidental; dt = coincidence (acci shifted back)
    to->Branch("E", E, "E[2]/F"); to->Branch("A", A, "A[2]/F"); to->Branch("f40A", f40A, "f40A[2]/F"); to->Branch("f80A", f80A, "f80A[2]/F"); to->Branch("f40B", f40B, "f40B[2]/F"); to->Branch("f80B", f80B, "f80B[2]/F");   // [0] prompt, [1] delayed
    long miss = 0;
    for (int o = 0; o < 2; o++) {
        TTree* tp = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i++) { tp->GetEntry(i);
            const S* s[2] = {find(p._s1_abs_time), find(p._s2_abs_time)}; if (!s[0] || !s[1]) { miss++; continue; }
            acci = o; dt = o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
            for (int k = 0; k < 2; k++) { E[k] = NpeToMeV(s[k]->q0 + s[k]->q1); A[k] = (s[k]->q1 - s[k]->q0) / (s[k]->q0 + s[k]->q1);
                f40A[k] = s[k]->a0 / s[k]->q0; f80A[k] = s[k]->b0 / s[k]->q0; f40B[k] = s[k]->a1 / s[k]->q1; f80B[k] = s[k]->b1 / s[k]->q1; }
            to->Fill(); }
    }
    to->Write(); printf("[PSDPairsRun] %d pairs %lld, not found %ld\n", run, to->GetEntries(), miss);
}

#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
// PSDPairsDraw(): PMT B late tail fraction f80B of the IBD prompts, candidate - acci vs accidental prompts (in-state gamma reference), |A| < 0.2;
// fraction above the accidental 90 % quantile per energy slice, with the delayed n-Gd gammas as a control. -> results/ibd_background/PSD_IBDpairs.pdf
void PSDPairsDraw() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TFile f("results/misc/psd/pairs_all.root"); TTree* t = (TTree*)f.Get("T_Pairs"); Int_t acci; Float_t E[2], A[2], f80B[2], f80A[2];
    t->SetBranchAddress("acci", &acci); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A); t->SetBranchAddress("f80B", f80B); t->SetBranchAddress("f80A", f80A);
    const double sc = 0.98;
    struct Sl { int s; double lo, hi; const char* name; }; const Sl sl[4] = {{0, 1.2, 2, "prompt 1.2-2 MeV"}, {0, 2, 3, "prompt 2-3 MeV"}, {0, 3, 4, "prompt 3-4 MeV"}, {1, 6, 10, "delayed 6-10 MeV (#gamma control)"}};
    TCanvas* cv = new TCanvas("cPP", "", 2100, 1400); cv->Divide(3, 2, 0.004, 0.004);
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    TGraphErrors *gB = new TGraphErrors(), *gA = new TGraphErrors(); double ctrl[2] = {0, 0};
    for (int k = 0; k < 4; k++) { const Sl& q = sl[k];
        for (int v = 0; v < 2; v++) {
            TH1D* hc = new TH1D(Form("hc%d%d", k, v), "", 50, 0, 0.5); TH1D* ha = new TH1D(Form("ha%d%d", k, v), "", 50, 0, 0.5); hc->Sumw2(); ha->Sumw2(); std::vector<double> xs, xc;
            for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (E[q.s] < q.lo || E[q.s] >= q.hi || std::fabs(A[q.s]) > 0.2) continue; double x = v ? f80A[q.s] : f80B[q.s]; if (acci) { ha->Fill(x); xs.push_back(x); } else { hc->Fill(x); xc.push_back(x); } }
            if (xs.size() < 30) continue; std::sort(xs.begin(), xs.end()); double q90 = xs[(size_t)(0.9 * xs.size())];
            TH1D* hn = (TH1D*)hc->Clone(); hn->Add(ha, -sc); double net = hn->Integral(), na = ha->Integral();
            auto above = [&](std::vector<double>& x) { return (double)std::count_if(x.begin(), x.end(), [&](double y) { return y > q90; }); };   // unbinned
            double aa = above(xs), cc = above(xc); double fn = (cc - sc * aa) / net, fa = aa / na, en = std::sqrt(cc + sc * sc * aa);
            double ex = fn - fa, eex = en / net; (v ? gA : gB)->SetPoint(k, 0.5 * (q.lo + q.hi), ex); (v ? gA : gB)->SetPointError(k, 0.5 * (q.hi - q.lo), eex); if (k == 3) ctrl[v] = ex;
            if (v) continue;   // draw PMT B only
            cv->cd(k + 1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
            hn->Scale(1. / net); ha->Scale(1. / na); hn->SetLineColor(kAzure + 2); hn->SetMarkerColor(kAzure + 2); hn->SetLineWidth(2); ha->SetLineColor(kGray + 2); ha->SetLineWidth(2); ha->SetFillColorAlpha(kGray + 1, 0.35);
            ax(hn); hn->SetTitle(Form("%s, |A| < 0.2;PMT B tail fraction (CFD + 80 ns);Normalized / 0.01", q.name)); hn->GetXaxis()->SetRangeUser(0.05, 0.35); hn->SetMinimum(0); hn->SetMaximum(std::max(hn->GetMaximum(), ha->GetMaximum()) * 1.6);
            hn->Draw("HIST E"); ha->Draw("HIST SAME"); hn->Draw("HIST E SAME");
            TLine* l = new TLine(q90, 0, q90, hn->GetMaximum() * 0.62); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
            TLegend* lg = new TLegend(0.36, 0.66, 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
            lg->AddEntry(hn, Form("candidate #minus acci (%.0f)", net), "l"); lg->AddEntry(ha, Form("accidental (%.0f)", na), "f"); lg->AddEntry(l, Form("acci 90%% line: %.0f%% vs %.0f%% above", 100 * fa, 100 * fn), "l"); lg->Draw(); gPad->RedrawAxis(); }
    }
    // excess vs energy
    cv->cd(5); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
    TH1D* fr = new TH1D("fr", "Excess above the accidental 90% quantile;Energy [MeV];(candidate #minus acci) #minus accidental fraction", 1, 1, 10); fr->SetMinimum(-0.05); fr->SetMaximum(0.45); ax(fr); fr->Draw();
    TLine* z = new TLine(1, 0, 10, 0); z->SetLineStyle(2); z->Draw();
    gB->SetMarkerStyle(20); gB->SetMarkerColor(kAzure + 2); gB->SetLineColor(kAzure + 2); gB->SetMarkerSize(1.3); gB->Draw("P SAME");
    gA->SetMarkerStyle(24); gA->SetMarkerColor(kRed + 1); gA->SetLineColor(kRed + 1); gA->SetMarkerSize(1.3); gA->Draw("P SAME");
    TLegend* lg = new TLegend(0.17, 0.72, 0.80, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.038);
    lg->AddEntry(gB, "PMT B f80 (8 MeV point: delayed #gamma control)", "p"); lg->AddEntry(gA, "PMT A f80", "p"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/PSD_IBDpairs.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_IBDpairs.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("gamma control excess: PMT B %+.3f, PMT A %+.3f\n", ctrl[0], ctrl[1]);
}

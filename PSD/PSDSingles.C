#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// PSD (charge comparison) in IBD runs: tail fraction f = Q_tail / Q, tail from CFD(50%) + 40 ns (qtA) or + 80 ns (qtB) to the end of the 480 ns gate.
// PSDSinglesRun(run) -> results/misc/psd/psd_<run>.root: f vs E for singles (per channel and combined), and for the prompt / delayed
// of nGd candidates and accidentals (step4 pairs matched by time). PSDSinglesDraw() -> results/ibd_background/PSD_IBDruns.pdf
static const char* PSD_DIR = "results/misc/psd/";

void PSDSinglesRun(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); TFile f4(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, run));
    if (f2.IsZombie() || f4.IsZombie()) { printf("missing %d\n", run); return; }
    // singles: [def 40/80][ch0, ch1, combined] f vs E; plus f vs A and f vs q per channel at 1.2-4 MeV
    TH2D* hS[2][3]; TH2D* hA[2][2]; TH2D* hQ[2][2];
    const char* dn[2] = {"40", "80"}; const char* cn[3] = {"A", "B", "AB"};
    for (int d = 0; d < 2; d++) { for (int c = 0; c < 3; c++) hS[d][c] = new TH2D(Form("hS%s_%s", dn[d], cn[c]), "", 60, 0, 12, 120, 0, 1.2);
        for (int c = 0; c < 2; c++) { hA[d][c] = new TH2D(Form("hA%s_%s", dn[d], cn[c]), "", 40, -1, 1, 120, 0, 1.2); hQ[d][c] = new TH2D(Form("hQ%s_%s", dn[d], cn[c]), "", 50, 0, 5000, 120, 0, 1.2); } }
    // pairs: [cand, acci][prompt, delayed] combined f (40 ns) vs E, and per channel
    TH2D* hP[2][2][3]; for (int o = 0; o < 2; o++) for (int s = 0; s < 2; s++) for (int c = 0; c < 3; c++) hP[o][s][c] = new TH2D(Form("hP%d%d_%s", o, s, cn[c]), "", 44, 1.2, 10, 120, 0, 1.2);
    struct S { double t; float q0, q1, a0, a1; }; std::vector<S> sg;
    TTree* t = (TTree*)f2.Get("T_Event"); Double_t tu; Float_t q0, q1, a0, b0, a1, b1;
    t->SetBranchStatus("*", 0); for (auto b : {"t_us", "q0", "q1", "qtA0", "qtB0", "qtA1", "qtB1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1);
    long nbad = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i); if (q0 <= 0 || q1 <= 0) continue; if (a0 < 0 || a1 < 0 || b0 < 0 || b1 < 0) { nbad++; continue; }
        double E = NpeToMeV(q0 + q1), A = (q1 - q0) / (q0 + q1); float ta[2] = {a0, b0}, tb[2] = {a1, b1};
        for (int d = 0; d < 2; d++) { double fa = ta[d] / q0, fb = tb[d] / q1, fc = (ta[d] + tb[d]) / (q0 + q1);
            hS[d][0]->Fill(E, fa); hS[d][1]->Fill(E, fb); hS[d][2]->Fill(E, fc);
            if (E >= 1.2 && E < 4) { hA[d][0]->Fill(A, fa); hA[d][1]->Fill(A, fb); hQ[d][0]->Fill(q0, fa); hQ[d][1]->Fill(q1, fb); } }
        if (E > 1.0) sg.push_back({tu, q0, q1, a0, a1});
    }
    std::sort(sg.begin(), sg.end(), [](const S& x, const S& y) { return x.t < y.t; });
    auto find = [&](double tt) -> const S* { auto it = std::lower_bound(sg.begin(), sg.end(), tt, [](const S& x, double v) { return x.t < v; });
        return (it != sg.end() && std::fabs(it->t - tt) < 1e-3) ? &*it : nullptr; };
    long miss = 0;
    for (int o = 0; o < 2; o++) {
        TTree* tp = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i++) { tp->GetEntry(i);
            const S* s[2] = {find(p._s1_abs_time), find(p._s2_abs_time)}; if (!s[0] || !s[1]) { miss++; continue; }
            for (int k = 0; k < 2; k++) { double E = NpeToMeV(s[k]->q0 + s[k]->q1);
                hP[o][k][0]->Fill(E, s[k]->a0 / s[k]->q0); hP[o][k][1]->Fill(E, s[k]->a1 / s[k]->q1); hP[o][k][2]->Fill(E, (s[k]->a0 + s[k]->a1) / (s[k]->q0 + s[k]->q1)); } }
    }
    TFile fo(Form("%spsd_%d.root", PSD_DIR, run), "RECREATE");
    for (int d = 0; d < 2; d++) { for (int c = 0; c < 3; c++) hS[d][c]->Write(); for (int c = 0; c < 2; c++) { hA[d][c]->Write(); hQ[d][c]->Write(); } }
    for (int o = 0; o < 2; o++) for (int s = 0; s < 2; s++) for (int c = 0; c < 3; c++) hP[o][s][c]->Write();
    printf("[PSDSinglesRun] %d singles %zu, tail<0 %ld, pair members not found %ld\n", run, sg.size(), nbad, miss);
}

template <class T> static void psdAdd(T*& h, TFile& f, const char* n) { T* g = (T*)f.Get(n); if (!g) return; if (!h) h = (T*)g->Clone(); else h->Add(g); }

void PSDSinglesDraw() {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    const char* dn[2] = {"40", "80"}; const char* cn[3] = {"A", "B", "AB"};
    TH2D* hS[2][3] = {{nullptr}}; TH2D* hA[2][2] = {{nullptr}}; TH2D* hQ[2][2] = {{nullptr}}; TH2D* hP[2][2][3] = {{{nullptr}}}; int nr = 0;
    for (int r = 4237; r <= 4363; r++) { TFile f(Form("%spsd_%d.root", PSD_DIR, r)); if (f.IsZombie()) continue; nr++;
        for (int d = 0; d < 2; d++) { for (int c = 0; c < 3; c++) psdAdd(hS[d][c], f, Form("hS%s_%s", dn[d], cn[c])); for (int c = 0; c < 2; c++) { psdAdd(hA[d][c], f, Form("hA%s_%s", dn[d], cn[c])); psdAdd(hQ[d][c], f, Form("hQ%s_%s", dn[d], cn[c])); } }
        for (int o = 0; o < 2; o++) for (int s = 0; s < 2; s++) for (int c = 0; c < 3; c++) psdAdd(hP[o][s][c], f, Form("hP%d%d_%s", o, s, cn[c])); }
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    auto pad = [](double r = 0.03) { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(r); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09); };
    std::vector<TString> pages;
    auto save = [&](TCanvas* cv, const char* n) { TString svg = Form("results/ibd_background/PSD_IBDruns_%s.svg", n); cv->Print(svg, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data(), svg.Data())); pages.push_back(svg + ".pdf"); };
    // page 1: singles f vs E, 40 ns, per channel and combined
    TCanvas* c1 = new TCanvas("cP1", "", 2100, 700); c1->Divide(3, 1, 0.004, 0.004);
    const char* ttl[3] = {"PMT A", "PMT B", "A + B"};
    for (int c = 0; c < 3; c++) { c1->cd(c + 1); pad(0.13); gPad->SetLogz(); TH2D* h = hS[0][c]; ax(h); h->SetTitle(Form("Singles, %s;Energy [MeV];Tail fraction (CFD + 40 ns)", ttl[c])); h->GetYaxis()->SetRangeUser(0, 1.0); h->Draw("COLZ"); gPad->RedrawAxis(); }
    save(c1, "p1");
    // page 2: f vs A and f vs q per channel (1.2-4 MeV)
    TCanvas* c2 = new TCanvas("cP2", "", 2100, 1400); c2->Divide(2, 2, 0.004, 0.004);
    for (int c = 0; c < 2; c++) { c2->cd(c + 1); pad(0.13); gPad->SetLogz(); ax(hA[0][c]); hA[0][c]->SetTitle(Form("Singles 1.2-4 MeV, %s;(Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});Tail fraction (CFD + 40 ns)", ttl[c])); hA[0][c]->GetYaxis()->SetRangeUser(0, 1.0); hA[0][c]->Draw("COLZ");
        c2->cd(c + 3); pad(0.13); gPad->SetLogz(); ax(hQ[0][c]); hQ[0][c]->SetTitle(Form("Singles 1.2-4 MeV, %s;Q_{%s} [NPE];Tail fraction (CFD + 40 ns)", ttl[c], c ? "B" : "A")); hQ[0][c]->GetYaxis()->SetRangeUser(0, 1.0); hQ[0][c]->Draw("COLZ"); }
    save(c2, "p2");
    // page 3: prompt f of candidates (net) vs accidental prompt, in prompt-energy slices; delayed f likewise
    TCanvas* c3 = new TCanvas("cP3", "", 2100, 1400); c3->Divide(3, 2, 0.004, 0.004);
    const double eb[4] = {1.2, 3, 6, 10}; int cols[3] = {kAzure + 2, kGreen + 2, kOrange + 7};
    for (int s = 0; s < 2; s++) for (int c = 0; c < 3; c++) {
        c3->cd(3 * s + c + 1); pad();
        TH2D* net = (TH2D*)hP[0][s][c]->Clone(); net->Sumw2(); net->Add(hP[1][s][c], -sc); TH2D* acc = hP[1][s][c];
        TLegend* lg = new TLegend(0.17, 0.64, 0.72, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.038);
        bool first = true; double ym = 0; std::vector<TH1D*> hs;
        for (int k = 0; k < (s ? 1 : 3); k++) { double lo = s ? 6 : eb[k], hi = s ? 10 : eb[k + 1];
            TH1D* pn = net->ProjectionY(Form("pn%d%d%d", s, c, k), net->GetXaxis()->FindBin(lo + 1e-6), net->GetXaxis()->FindBin(hi - 1e-6), "e"); pn->Rebin(2);
            TH1D* pa = acc->ProjectionY(Form("pa%d%d%d", s, c, k), acc->GetXaxis()->FindBin(lo + 1e-6), acc->GetXaxis()->FindBin(hi - 1e-6), "e"); pa->Rebin(2);
            bool useA = pa->GetEntries() >= 200;   // skip sparse accidental slices (6-10 MeV prompt)
            if (pn->Integral() > 0) pn->Scale(1. / pn->Integral()); if (pa->Integral() > 0) pa->Scale(1. / pa->Integral());
            pn->SetLineColor(cols[k]); pn->SetMarkerColor(cols[k]); pn->SetLineWidth(2); pa->SetLineColor(cols[k]); pa->SetLineStyle(2); pa->SetLineWidth(2);
            ym = std::max(ym, pn->GetMaximum()); hs.push_back(pn); lg->AddEntry(pn, Form("%s %.1f-%.0f MeV, candidate #minus acci", s ? "delayed" : "prompt", lo, hi), "l");
            if (useA) { ym = std::max(ym, pa->GetMaximum()); hs.push_back(pa); lg->AddEntry(pa, "accidental", "l"); } }
        for (size_t i = 0; i < hs.size(); i++) { if (first) { ax(hs[i]); hs[i]->SetTitle(Form("%s, %s;Tail fraction (CFD + 40 ns);Normalized / 0.02", s ? "Delayed" : "Prompt", ttl[c])); hs[i]->GetXaxis()->SetRangeUser(0.2, 1.0); hs[i]->SetMinimum(0); hs[i]->SetMaximum(ym * 1.9); hs[i]->Draw("HIST E"); first = false; } else hs[i]->Draw("HIST E SAME"); }
        lg->Draw(); gPad->RedrawAxis();
    }
    save(c3, "p3");
    TString all = "results/ibd_background/PSD_IBDruns.pdf"; TString cmd = "pdfunite"; for (auto& p : pages) cmd += " " + p; cmd += " " + all; for (auto& p : pages) cmd += " && rm -f " + p; gSystem->Exec(cmd);
    // numbers: medians per channel in energy slices, singles vs net prompt vs acci prompt
    printf("%d runs\n%-14s %10s %10s %10s | %10s %10s %10s\n", nr, "E [MeV]", "singles A", "singles B", "singles AB", "prompt AB", "acci AB", "delayed AB");
    auto med = [](TH2D* h, double lo, double hi) { TH1D* p = h->ProjectionY("m", h->GetXaxis()->FindBin(lo + 1e-6), h->GetXaxis()->FindBin(hi - 1e-6)); double q = 0.5, v = 0; if (p->Integral() > 0) p->GetQuantiles(1, &v, &q); delete p; return v; };
    TH2D* netP = (TH2D*)hP[0][0][2]->Clone(); netP->Add(hP[1][0][2], -sc); TH2D* netD = (TH2D*)hP[0][1][2]->Clone(); netD->Add(hP[1][1][2], -sc);
    for (double lo : {1.2, 2.0, 3.0, 4.0, 6.0, 8.0}) { double hi = lo < 2 ? 2 : lo + (lo < 6 ? 1 : 2);
        printf("%4.1f-%4.1f      %10.3f %10.3f %10.3f | %10.3f %10.3f %10.3f\n", lo, hi, med(hS[0][0], lo, hi), med(hS[0][1], lo, hi), med(hS[0][2], lo, hi), med(netP, lo, hi), med(hP[1][0][2], lo, hi), lo >= 6 ? med(netD, lo, hi) : 0.); }
}

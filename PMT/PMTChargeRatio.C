#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <fstream>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

// PMT charge ratio Q_B/Q_A (q1/q0, no gain correction) of nGd delayed, n-H delayed and source n-Gd singles.
// A = (Q_B - Q_A)/(Q_A + Q_B). Pass 1 (PMTChargeRatioRun) fills per-run histograms, pass 2 (PMTChargeRatio) draws.
static const char* kCat[6] = {"gdC", "gdA", "hC", "hA", "sgl", "srcC"};

static long long Key(double t) { return std::llround(t * 100); }

// run: IBD or source run; dlo/dhi: delayed window for nGd pairs and singles (MeV)
void PMTChargeRatioRun(int run, const char* out, double dlo = 7.5, double dhi = 9.0, bool source = false) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    TString rs = Form("%06d", run), d3 = Form("%sStep3/", SAMPLE_DIR);
    const double qmax = MeVToNpe(10.5);
    TH1D *hA[6], *hQ0[6], *hQ1[6];
    for (int c = 0; c < 6; c++) {
        hA[c] = new TH1D(Form("hA_%s", kCat[c]), ";A;", 200, -1, 1);
        hQ0[c] = new TH1D(Form("hQ0_%s", kCat[c]), ";Q(A) [NPE];", 210, 0, qmax);
        hQ1[c] = new TH1D(Form("hQ1_%s", kCat[c]), ";Q(B) [NPE];", 210, 0, qmax);
    }
    // delayed times wanted: cat per key
    std::unordered_map<long long, int> want;
    auto collect = [&](const char* fn, bool nH) {
        TFile f(fn); if (f.IsZombie()) return;
        for (int o = 0; o < 2; o++) {
            TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); if (!t) continue;
            IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i); double ed = NpeToMeV(p._s2_energy);
                if (!nH && (ed < dlo || ed >= dhi)) continue;
                if (nH && (ed < 1.9 || ed >= 2.6)) continue;
                int c = nH ? 2 + o : o;
                if (source) { if (o || p._dt_coinc > 30) continue; c = 5; }   // sources: candidates with dT < 30 us (acci window over-subtracts)
                want[Key(p._s2_abs_time)] = c;
            }
        }
    };
    if (source) collect(d3 + Form("step4_Run%s_nGd.root", rs.Data()), false);
    else { collect(d3 + Form("step4_Run%s_nGd.root", rs.Data()), false); collect(d3 + Form("step4_Run%s_nH.root", rs.Data()), true); }
    // scan Step2 once
    TChain* ch = OpenStep2Clean(rs.Data(), MUON_VETO_US);   // new-layout parts first, old single file as fallback
    Double_t tu, dtmu = -1; Float_t q0, q1;
    const bool hasMu = ch->GetBranch("dt_mu") != nullptr;
    ch->SetBranchStatus("*", 0); for (auto b : {"t_us", "q0", "q1"}) ch->SetBranchStatus(b, 1);
    ch->SetBranchAddress("t_us", &tu); ch->SetBranchAddress("q0", &q0); ch->SetBranchAddress("q1", &q1);
    if (hasMu) { ch->SetBranchStatus("dt_mu", 1); ch->SetBranchAddress("dt_mu", &dtmu); }
    Long64_t n = ch->GetEntries();
    auto fill = [&](int c, double a0, double a1) { hA[c]->Fill((a1 - a0) / (a0 + a1)); hQ0[c]->Fill(a0); hQ1[c]->Fill(a1); };
    for (Long64_t i = 0; i < n; i++) {
        ch->GetEntry(i);
        if (hasMu && dtmu >= 0 && dtmu < MUON_VETO_US) continue;
        double a0 = std::max(0.f, q0), a1 = std::max(0.f, q1); if (a0 + a1 <= 0) continue;
        if (source) { double e = NpeToMeV(a0 + a1); if (e >= dlo && e < dhi) fill(4, a0, a1); }
        auto it = want.find(Key(tu)); if (it != want.end()) fill(it->second, a0, a1);
    }
    TFile fo(out, "RECREATE");
    for (int c = 0; c < 6; c++) { hA[c]->Write(); hQ0[c]->Write(); hQ1[c]->Write(); }
    printf("run %d: entries %lld, wanted %zu, gdC %.0f gdA %.0f hC %.0f hA %.0f sgl %.0f srcC %.0f\n", run, n, want.size(),
        hA[0]->GetEntries(), hA[1]->GetEntries(), hA[2]->GetEntries(), hA[3]->GetEntries(), hA[4]->GetEntries(), hA[5]->GetEntries());
}

struct RStat { double r, er, mA, emA, medA, q0, eq0, q1, eq1; };

// net = cand - s * acci; ratio = <Q_B>/<Q_A>
static RStat Stat(TH1D* A, TH1D* Q0, TH1D* Q1) {
    RStat s{}; double n = A->Integral(); if (n <= 0) return s;
    s.mA = A->GetMean(); s.emA = A->GetMeanError();
    double cum = 0; for (int b = 1; b <= A->GetNbinsX(); b++) { cum += A->GetBinContent(b); if (cum >= 0.5 * n) { s.medA = A->GetBinCenter(b); break; } }
    s.q0 = Q0->GetMean(); s.eq0 = Q0->GetMeanError(); s.q1 = Q1->GetMean(); s.eq1 = Q1->GetMeanError();
    s.r = s.q1 / s.q0; s.er = s.r * std::hypot(s.eq0 / s.q0, s.eq1 / s.q1);
    return s;
}

static int Cfg(int r) { return r <= 4334 ? 1 : r <= 4346 ? 2 : 5; }

void PMTChargeRatio(const char* dir, const char* runlist) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    auto get = [&](TFile& f, const char* nm) { return (TH1D*)f.Get(nm); };
    auto net = [&](TFile& f, const char* v, int c, int a, double s) { TH1D* h = (TH1D*)get(f, Form("%s_%s", v, kCat[c]))->Clone(); if (a >= 0) h->Add(get(f, Form("%s_%s", v, kCat[a])), -s); return h; };
    std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    TGraphErrors *gR = new TGraphErrors(), *gH = new TGraphErrors(), *g0 = new TGraphErrors(), *g1 = new TGraphErrors();
    TH1D *cfgA[3][3] = {{0}}, *cfgQ0[3][3] = {{0}}, *cfgQ1[3][3] = {{0}};   // [cfg][gd, nH, all]
    TH1D *aGd = nullptr;
    std::ofstream log(Form("%s/summary.txt", dir));
    TH1D *grA = nullptr, *grQ0 = nullptr, *grQ1 = nullptr; int gK = 0, gN = 0; double gLo = 1e9, gHi = 0;
    auto flush = [&]() {
        if (grA && grA->Integral() >= 30) { RStat g = Stat(grA, grQ0, grQ1); double x = 0.5 * (gLo + gHi), ex = 0.5 * (gHi - gLo);
            int i = gR->GetN(); gR->SetPoint(i, x, g.r); gR->SetPointError(i, ex, g.er);
            g0->SetPoint(i, x - 1, g.q0); g0->SetPointError(i, ex, g.eq0); g1->SetPoint(i, x + 1, g.q1); g1->SetPointError(i, ex, g.eq1);   // offset to separate A and B
            log << Form("group %.0f-%.0f C%d: R %.4f +- %.4f meanA %.4f QA %.1f QB %.1f\n", gLo, gHi, gK, g.r, g.er, g.mA, g.q0, g.q1); }
        grA = grQ0 = grQ1 = nullptr; gN = 0; gLo = 1e9; gHi = 0; };
    for (int r : runs) {
        TFile f(Form("%s/r_%d.root", dir, r)); if (f.IsZombie()) continue;
        TH1D *A = net(f, "hA", 0, 1, sc), *Q0 = net(f, "hQ0", 0, 1, sc), *Q1 = net(f, "hQ1", 0, 1, sc);
        const double scH = (400. - 2.) / 400.;   // n-H window 2-400 us
        TH1D *AH = net(f, "hA", 2, 3, scH), *H0 = net(f, "hQ0", 2, 3, scH), *H1 = net(f, "hQ1", 2, 3, scH);
        RStat s = Stat(A, Q0, Q1), h = Stat(AH, H0, H1);
        // groups of 5 consecutive runs within one configuration (one run has ~30 net pairs)
        if (gK != Cfg(r) || gN == 5) { flush(); gK = Cfg(r); }
        auto addg = [&](TH1D*& d, TH1D* x) { if (!d) d = (TH1D*)x->Clone(); else d->Add(x); };
        addg(grA, A); addg(grQ0, Q0); addg(grQ1, Q1); gN++; gLo = std::min(gLo, (double)r); gHi = std::max(gHi, (double)r);
        int k = Cfg(r) == 1 ? 0 : Cfg(r) == 2 ? 1 : 2;
        auto add = [&](TH1D*& d, TH1D* x) { if (!d) d = (TH1D*)x->Clone(); else d->Add(x); };
        add(cfgA[k][0], A); add(cfgQ0[k][0], Q0); add(cfgQ1[k][0], Q1); add(cfgA[k][1], AH); add(cfgQ0[k][1], H0); add(cfgQ1[k][1], H1);
        add(aGd, A);
        log << Form("%d C%d gd R %.4f %.4f meanA %.4f %.4f medA %.3f QA %.1f QB %.1f | nH R %.4f %.4f meanA %.4f medA %.3f QA %.1f QB %.1f\n",
            r, Cfg(r), s.r, s.er, s.mA, s.emA, s.medA, s.q0, s.q1, h.r, h.er, h.mA, h.medA, h.q0, h.q1);
    }
    flush();
    const char* cn[3] = {"C1", "C2-C4", "C5"};
    for (int k = 0; k < 3; k++) for (int j = 0; j < 2; j++) if (cfgA[k][j]) { RStat s = Stat(cfgA[k][j], cfgQ0[k][j], cfgQ1[k][j]);
        log << Form("%s %s: R %.4f +- %.4f  meanA %.4f +- %.4f  medA %.3f  QA %.1f +- %.1f  QB %.1f +- %.1f\n", cn[k], j ? "nH 1.9-2.6" : "nGd 7.5-9", s.r, s.er, s.mA, s.emA, s.medA, s.q0, s.eq0, s.q1, s.eq1); }
    // sources
    struct Src { int run; const char* nm; RStat sg, pr; } src[6] = {{4221, "AmBe 4221", {}, {}}, {4223, "AmBe 4223", {}, {}}, {4230, "Cf 4230", {}, {}},
        {4231, "Cf 4231", {}, {}}, {4232, "Cf 4232", {}, {}}, {4234, "Cf 4234", {}, {}}};
    TH1D* aSrc = nullptr;
    for (auto& s : src) {
        TFile f(Form("%s/s_%d.root", dir, s.run)); if (f.IsZombie()) continue;
        s.sg = Stat(get(f, "hA_sgl"), get(f, "hQ0_sgl"), get(f, "hQ1_sgl"));
        s.pr = Stat(get(f, "hA_srcC"), get(f, "hQ0_srcC"), get(f, "hQ1_srcC"));
        if (s.run == 4221) aSrc = (TH1D*)get(f, "hA_srcC")->Clone("aSrc");
        log << Form("%s: singles in window R %.4f +- %.4f meanA %.4f medA %.3f QA %.1f QB %.1f | pairs dT<30 R %.4f +- %.4f meanA %.4f +- %.4f medA %.3f QA %.1f QB %.1f\n",
            s.nm, s.sg.r, s.sg.er, s.sg.mA, s.sg.medA, s.sg.q0, s.sg.q1, s.pr.r, s.pr.er, s.pr.mA, s.pr.emA, s.pr.medA, s.pr.q0, s.pr.q1);
    }
    log.close(); gSystem->Exec(Form("cat %s/summary.txt", dir));

    TCanvas* cv = new TCanvas("cR", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); h->GetXaxis()->SetNdivisions(505); };
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.036);
    // 1. ratio vs run
    cv->cd(1); pad();
    TH1D* fr = new TH1D("fr1", ";Run;Q(B) / Q(A)", 10, 4215, 4370); ax(fr); fr->SetMinimum(0.85); fr->SetMaximum(1.6); fr->Draw("AXIS");
    gR->SetMarkerStyle(20); gR->SetMarkerColor(kAzure + 2); gR->SetLineColor(kAzure + 2); gR->SetLineWidth(2); gR->Draw("P same");
    TGraphErrors* gS = new TGraphErrors(); TGraphErrors* gSs = new TGraphErrors();
    for (auto& s : src) { if (s.pr.r <= 0) continue; int i = gS->GetN(); gS->SetPoint(i, s.run, s.pr.r); gS->SetPointError(i, 0, s.pr.er); gSs->SetPoint(i, s.run, s.sg.r); gSs->SetPointError(i, 0, s.sg.er); }
    gS->SetMarkerStyle(29); gS->SetMarkerSize(2.2); gS->SetMarkerColor(kRed + 1); gS->SetLineColor(kRed + 1); gS->Draw("P same");
    gSs->SetMarkerStyle(30); gSs->SetMarkerSize(2.2); gSs->SetMarkerColor(kRed + 1); gSs->SetLineColor(kRed + 1); gSs->Draw("P same");
    for (double x : {4334.5, 4346.5}) { TLine* l = new TLine(x, 0.85, x, 1.25); l->SetLineStyle(2); l->SetLineColor(kGray + 1); l->Draw(); }
    TLegend* lg = new TLegend(0.40, 0.75, 0.96, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
    lg->AddEntry(gR, "IBD n-Gd delayed, 5 runs / point", "pe"); lg->AddEntry(gS, "source n-Gd pairs", "p");
    lg->AddEntry(gSs, "source singles", "p"); lg->Draw();
    TLatex tu; tu.SetTextFont(132); tu.SetTextSize(0.036); tu.SetTextColor(kGray + 2); tu.SetTextAlign(21);
    tu.DrawLatex(4300, 1.27, "C1"); tu.DrawLatex(4340.5, 1.27, "C2-4"); tu.DrawLatex(4356, 1.27, "C5"); gPad->RedrawAxis();
    // 2. each PMT's mean charge of n-Gd delayed vs run
    cv->cd(2); pad();
    double ymin = 1e9, ymax = 0; for (auto* g : {g0, g1}) for (int i = 0; i < g->GetN(); i++) { ymin = std::min(ymin, g->GetY()[i]); ymax = std::max(ymax, g->GetY()[i]); }
    for (auto& s : src) { if (s.pr.r <= 0) continue; ymin = std::min({ymin, s.pr.q0, s.pr.q1}); ymax = std::max({ymax, s.pr.q0, s.pr.q1}); }
    TH1D* f2 = new TH1D("fr2", ";Run;Mean charge of n-Gd delayed [NPE]", 10, 4215, 4370); ax(f2); f2->SetMinimum(ymin * 0.85); f2->SetMaximum(ymax * 1.35); f2->Draw("AXIS");
    g0->SetMarkerStyle(20); g0->SetMarkerColor(kBlack); g0->SetLineColor(kBlack); g0->SetLineWidth(2); g0->Draw("P same");
    g1->SetMarkerStyle(21); g1->SetMarkerColor(kAzure + 2); g1->SetLineColor(kAzure + 2); g1->SetLineWidth(2); g1->Draw("P same");
    TGraphErrors *s0 = new TGraphErrors(), *s1 = new TGraphErrors();
    for (auto& s : src) { if (s.pr.r <= 0) continue; int i = s0->GetN(); s0->SetPoint(i, s.run, s.pr.q0); s0->SetPointError(i, 0, s.pr.eq0); s1->SetPoint(i, s.run, s.pr.q1); s1->SetPointError(i, 0, s.pr.eq1); }
    s0->SetMarkerStyle(24); s0->SetMarkerSize(1.8); s0->SetMarkerColor(kBlack); s0->Draw("P same");
    s1->SetMarkerStyle(25); s1->SetMarkerSize(1.8); s1->SetMarkerColor(kAzure + 2); s1->Draw("P same");
    TLegend* l2 = new TLegend(0.20, 0.76, 0.96, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.036); l2->SetNColumns(2);
    l2->AddEntry(g0, "Q(A) (ch0), IBD", "pe"); l2->AddEntry(s0, "Q(A), source pairs", "p"); l2->AddEntry(g1, "Q(B) (ch1), IBD", "pe"); l2->AddEntry(s1, "Q(B), source pairs", "p"); l2->Draw();
    gPad->RedrawAxis();
    // 3. A distribution: AmBe n-Gd vs IBD n-Gd (net), normalized
    cv->cd(3); pad();
    TH1D *h3 = (TH1D*)aGd->Clone("h3"), *h4 = (TH1D*)aSrc->Clone("h4"); h3->Rebin(5); h4->Rebin(5);
    h3->Scale(1. / h3->Integral()); h4->Scale(1. / h4->Integral());
    h3->SetTitle(";A = (Q(B) − Q(A)) / (Q(A) + Q(B));Normalized / 0.05"); ax(h3); h3->GetXaxis()->SetRangeUser(-0.8, 0.8);
    h3->SetLineColor(kAzure + 2); h3->SetMarkerColor(kAzure + 2); h3->SetLineWidth(2); h4->SetLineColor(kRed + 1); h4->SetMarkerColor(kRed + 1); h4->SetLineWidth(2);
    h3->SetMinimum(0); h3->SetMaximum(std::max(h3->GetMaximum(), h4->GetMaximum()) * 1.45); h3->Draw("HIST E"); h4->Draw("HIST E same");
    TLegend* l3 = new TLegend(0.18, 0.80, 0.96, 0.93); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.036);
    l3->AddEntry(h3, Form("IBD n-Gd delayed (net), mean %.3f", aGd->GetMean()), "l"); l3->AddEntry(h4, Form("AmBe 4221 n-Gd (ΔT < 30 μs), mean %.3f", aSrc->GetMean()), "l"); l3->Draw();
    gPad->RedrawAxis();
    TString svg = "results/ibd_background/PMTChargeRatio.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PMTChargeRatio.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

// PSDAmBe.C
//   AmBe (4221) PSD checks and PMT B templates.
//   n-like: AmBe n-Gd prompt (delayed 6-10 MeV, nearest preceding single in dT 2-30 us) minus off-time (1002-1030 us).
//   gamma-like: isolated singles (no other single within 300 us) of the same run, or of the no-source run 4084.
//   Controls: AmBe 4.2-4.6 MeV photopeak singles split in two halves (FOM ~0 expected); n-like even vs odd.
//   Templates: PMT B only, |A| < 0.2, f80B and f40B, slices 1.2-2, 2-3, 3-4 MeV; n-like acceptance above the gamma 90% / 95% quantiles.
//
// Usage:   root -l -b -q 'PSD/PSDAmBe.C+(4221, 0, 600, "outdir")'   extract subruns [0,600) -> outdir/amb_Run<run>_<s0>.root
//          root -l -b -q 'PSD/PSDAmBe.C+(0, -1, 0, "outdir")'       analyse (uses 4221 and, if present, 4084)
// Output:  results/ibd_background/PSD_AmBeChecks.pdf, results/misc/psd/templates_ambe4221.root

#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"

struct Ev { double t, q0, q1, a0, b0, a1, b1; double q() const { return q0 + q1; } };
static const int NS = 3;
static const double SL[NS + 1] = {1.2, 2, 3, 4};
static const int NV = 4;
static const char* VN[NV] = {"f40comb", "f80comb", "f40B", "f80B"};

static std::vector<Ev> loadSub(int run, int sub) {
    std::vector<Ev> ev;
    TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%06d_sub%05d.root", run, sub);
    if (gSystem->AccessPathName(fn)) return ev;
    TFile f(fn); TTree* t = (TTree*)f.Get("T_Event"); if (!t || !t->GetBranch("qtA0")) return ev;
    Double_t tu, dmu; Float_t q0, q1, a0, b0, a1, b1;
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dmu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1);
    ev.reserve(t->GetEntries());
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (dmu >= 0 && dmu < MUON_VETO_US) continue;
        if (q0 < 5.0 && q1 < 5.0) continue;
        ev.push_back({tu, std::max(0.f, q0), std::max(0.f, q1), a0, b0, a1, b1});
    }
    std::sort(ev.begin(), ev.end(), [](const Ev& x, const Ev& y) { return x.t < y.t; });
    // DAQ re-trigger echoes, as in RunBothChannels
    std::vector<Ev> k; k.reserve(ev.size());
    for (const auto& e : ev) {
        if (!k.empty()) { double d = e.t - k.back().t; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e.q() < ECHO_FRAC * k.back().q()) continue; }
        k.push_back(e);
    }
    return k;
}

static void extract(int run, int s0, int s1, TString outDir) {
    TFile fo(Form("%s/amb_Run%06d_%05d.root", outDir.Data(), run, s0), "RECREATE");
    TTree tr("T", "AmBe PSD sample");
    Float_t v[NV], E, A; Int_t cls, par, rn = run;   // cls 0 isolated single, 1 on-time prompt, 2 off-time prompt
    for (int i = 0; i < NV; i++) tr.Branch(VN[i], &v[i]);
    tr.Branch("E", &E); tr.Branch("A", &A); tr.Branch("cls", &cls); tr.Branch("par", &par); tr.Branch("run", &rn);
    long cnt = 0, nIso = 0;
    auto fill = [&](const Ev& e, int c) {
        if (e.q0 <= 0 || e.q1 <= 0) return; E = NpeToMeV(e.q()); if (E < 1.2 || E > 4.6) return;
        if (c == 0 && E < 4.2 && (nIso++) % 4) return;   // keep 1 in 4 isolated singles below the photopeak
        v[0] = (e.a0 + e.a1) / e.q(); v[1] = (e.b0 + e.b1) / e.q(); v[2] = e.a1 / e.q1; v[3] = e.b1 / e.q1; A = (e.q1 - e.q0) / e.q();
        cls = c; par = (cnt++) % 2; tr.Fill(); };
    for (int sub = s0; sub < s1; sub++) {
        std::vector<Ev> ev = loadSub(run, sub); const long n = ev.size();
        if (run != 4084) for (long i2 = 0; i2 < n; i2++) {
            double e2 = NpeToMeV(ev[i2].q()); if (e2 < 6 || e2 > 10) continue;
            // nearest preceding single in the on-time [2,30] and off-time [1002,1030] us windows
            for (int k = 0; k < 2; k++) { double lo = k ? 1002 : 2, hi = k ? 1030 : 30;
                for (long i1 = i2 - 1; i1 >= 0; i1--) { double dt = ev[i2].t - ev[i1].t; if (dt > hi) break; if (dt < lo) continue; fill(ev[i1], 1 + k); break; } }
        }
        for (long i = 0; i < n; i++)
            if ((i == 0 || ev[i].t - ev[i - 1].t > 300) && (i == n - 1 || ev[i + 1].t - ev[i].t > 300)) fill(ev[i], 0);
    }
    fo.cd(); tr.Write(); fo.Close();
    printf("[DONE] run %d subruns %d-%d: %ld entries\n", run, s0, s1 - 1, cnt);
}

static void peak(TH1D* h, double& mu, double& fwhm) {
    double c = h->GetBinCenter(h->GetMaximumBin()), rms = std::max(2 * h->GetBinWidth(1), h->GetRMS());
    TF1 g("g", "gaus", c - rms, c + rms); g.SetParameters(h->GetMaximum(), c, rms * 0.6);
    h->Fit(&g, "QRN0"); mu = g.GetParameter(1); fwhm = 2.3548 * std::fabs(g.GetParameter(2));
}
static double fomOf(TH1D* n, TH1D* g) { double mn, fn, mg, fg; peak(n, mn, fn); peak(g, mg, fg); return std::fabs(mn - mg) / (fn + fg); }

static void analyse(TString dir) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.05, "xyz"); gStyle->SetTitleSize(0.055, "xyz");
    TChain c("T"); c.Add(dir + "/amb_Run004221_*.root"); TChain c0("T"); c0.Add(dir + "/amb_Run004084_*.root");
    bool has84 = c0.GetEntries() > 0;
    // histograms: [sample][var][slice]; samples: 0 n on, 1 n off, 2 gamma AmBe, 3 gamma 4084, 4 n on even, 5 n off even, 6 n on odd, 7 n off odd
    const int NSM = 8; TH1D* h[NSM][NV][NS + 1];   // slice NS = photopeak 4.2-4.6
    TH1D *pk[2][NV];   // photopeak halves
    for (int m = 0; m < NSM; m++) for (int v = 0; v < NV; v++) for (int s = 0; s <= NS; s++) { h[m][v][s] = new TH1D(Form("h%d_%d_%d", m, v, s), "", 400, 0, 1); h[m][v][s]->Sumw2(); }
    for (int k = 0; k < 2; k++) for (int v = 0; v < NV; v++) { pk[k][v] = new TH1D(Form("pk%d_%d", k, v), "", 400, 0, 1); pk[k][v]->Sumw2(); }
    Float_t v[NV], E, A; Int_t cls, par;
    auto loop = [&](TChain& ch, bool ambe) {
        for (int i = 0; i < NV; i++) ch.SetBranchAddress(VN[i], &v[i]);
        ch.SetBranchAddress("E", &E); ch.SetBranchAddress("A", &A); ch.SetBranchAddress("cls", &cls); ch.SetBranchAddress("par", &par);
        for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.GetEntry(i);
            if (std::fabs(A) >= 0.2) continue;   // central, both PMTs see the event alike
            int s = -1; for (int k = 0; k < NS; k++) if (E >= SL[k] && E < SL[k + 1]) s = k; if (E >= 4.2 && E < 4.6) s = NS; if (s < 0) continue;
            for (int j = 0; j < NV; j++) {
                if (!ambe) { if (cls == 0) h[3][j][s]->Fill(v[j]); continue; }
                if (cls == 0) { h[2][j][s]->Fill(v[j]); if (s == NS) pk[par][j]->Fill(v[j]); }
                else { int on = cls == 1; h[on ? 0 : 1][j][s]->Fill(v[j]); h[(par ? 6 : 4) + (on ? 0 : 1)][j][s]->Fill(v[j]); }
            }
        }
    };
    loop(c, true); if (has84) loop(c0, false);
    auto net = [&](int on, int off, int j, int s) { TH1D* x = (TH1D*)h[on][j][s]->Clone(); x->Add(h[off][j][s], -1); return x; };
    printf("AmBe 4221, |A| < 0.2. FOM = |mu_n - mu_g| / (FWHM_n + FWHM_g)\n");
    printf("%-8s %-8s %8s %8s %10s %10s %12s\n", "slice", "var", "N_n net", "N_g", "FOM(AmBe g)", "FOM(4084 g)", "n even/odd");
    double fomA[NV][NS], fom84[NV][NS], fomEO[NV][NS];
    for (int s = 0; s < NS; s++) for (int j = 0; j < NV; j++) {
        TH1D *n = net(0, 1, j, s), *ne = net(4, 5, j, s), *no = net(6, 7, j, s);
        fomA[j][s] = fomOf(n, h[2][j][s]); fom84[j][s] = has84 ? fomOf(n, h[3][j][s]) : -1; fomEO[j][s] = fomOf(ne, no);
        printf("%.1f-%.1f  %-8s %8.0f %8.0f %10.3f %10.3f %12.3f\n", SL[s], SL[s + 1], VN[j], n->Integral(), h[2][j][s]->GetEntries(), fomA[j][s], fom84[j][s], fomEO[j][s]);
    }
    printf("\nphotopeak 4.2-4.6 MeV singles, half vs half (expect ~0):");
    for (int j = 0; j < NV; j++) printf("  %s %.3f", VN[j], fomOf(pk[0][j], pk[1][j]));
    printf("   (N %.0f / %.0f)\n", pk[0][0]->GetEntries(), pk[1][0]->GetEntries());

    // templates, PMT B only, |A| < 0.2; acceptance of n-like above the gamma quantiles of f80B
    gSystem->mkdir("results/misc/psd", true);
    TFile ft("results/misc/psd/templates_ambe4221.root", "RECREATE");
    printf("\nf80B cut keeping 90%% / 95%% of gammas: n-like (net) acceptance above the cut\n");
    for (int s = 0; s < NS; s++) {
        for (int j : {2, 3}) {
            TH1D *n = net(0, 1, j, s); n->SetName(Form("tmpl_n_%s_%d", VN[j], s));
            TH1D *g = (TH1D*)h[2][j][s]->Clone(Form("tmpl_g_%s_%d", VN[j], s)), *g4 = (TH1D*)h[3][j][s]->Clone(Form("tmpl_g4084_%s_%d", VN[j], s));
            TParameter<double>(Form("N_n_%s_%d", VN[j], s), n->Integral()).Write(); TParameter<double>(Form("N_g_%s_%d", VN[j], s), g->Integral()).Write();
            TParameter<double>(Form("N_g4084_%s_%d", VN[j], s), g4->Integral()).Write();
            for (TH1D* x : {n, g, g4}) { if (x->Integral() > 0) x->Scale(1. / x->Integral()); x->Write(); }
        }
        TH1D *n = net(0, 1, 3, s); double tot = n->Integral();
        for (int gi : {2, 3}) { TH1D* g = h[gi][3][s]; if (g->GetEntries() < 100) continue; double q[2], p[2] = {0.90, 0.95}; g->GetQuantiles(2, q, p);
            printf("  %.1f-%.1f MeV, gamma %s: q90 %.3f -> n acc %.3f;  q95 %.3f -> n acc %.3f\n", SL[s], SL[s + 1], gi == 2 ? "AmBe isolated" : "run 4084",
                   q[0], n->Integral(n->FindBin(q[0]), 400) / tot, q[1], n->Integral(n->FindBin(q[1]), 400) / tot); }
    }
    ft.Close();

    // figure: f80B and combined f80, n-like vs gamma (AmBe and 4084), |A| < 0.2
    TCanvas* cv = new TCanvas("cAB", "", 1800, 1000); cv->Divide(NS, 2, 0.003, 0.003);
    TLatex tl; tl.SetTextFont(132); tl.SetNDC(); tl.SetTextSize(0.055);
    const int show[2] = {3, 1};
    for (int r = 0; r < 2; r++) for (int s = 0; s < NS; s++) { int j = show[r]; cv->cd(r * NS + s + 1);
        gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.08);
        TH1D *n = net(0, 1, j, s), *g = (TH1D*)h[2][j][s]->Clone(), *g4 = (TH1D*)h[3][j][s]->Clone();
        for (TH1D* x : {n, g, g4}) { x->Rebin(2); if (x->Integral() > 0) x->Scale(1. / x->Integral()); }
        n->SetLineColor(kRed + 1); n->SetLineWidth(2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->SetFillColorAlpha(kAzure + 2, 0.2); g4->SetLineColor(kBlack); g4->SetLineWidth(2); g4->SetLineStyle(2);
        double c0 = g->GetBinCenter(g->GetMaximumBin()); g->GetXaxis()->SetRangeUser(c0 - 0.15, c0 + 0.2);
        g->GetXaxis()->SetTitle(j == 3 ? "PMT B tail fraction (80 ns)" : "combined tail fraction (80 ns)"); g->GetYaxis()->SetTitle("fraction / 0.005");
        g->SetMaximum(std::max({n->GetMaximum(), g->GetMaximum(), g4->GetMaximum()}) * 2.0); g->SetMinimum(0);
        g->Draw("hist e"); if (has84) g4->Draw("hist e same"); n->Draw("hist e same");
        tl.SetTextAlign(11); tl.DrawLatex(0.15, 0.94, Form("AmBe, |A| < 0.2, %.1f-%.1f MeV", SL[s], SL[s + 1]));
        tl.SetTextAlign(31); tl.DrawLatex(0.95, 0.84, Form("FOM %.2f", fomA[j][s])); if (has84) tl.DrawLatex(0.95, 0.77, Form("FOM vs 4084: %.2f", fom84[j][s]));
        if (r == 0 && s == 0) { TLegend* lg = new TLegend(0.17, 0.62, 0.60, 0.86); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
            lg->AddEntry(n, "n-like (acci-sub.)", "l"); lg->AddEntry(g, "#gamma-like, AmBe run", "f"); if (has84) lg->AddEntry(g4, "#gamma-like, run 4084", "l"); lg->Draw(); } }
    TString svg = "results/ibd_background/PSD_AmBeChecks.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_AmBeChecks.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/PSD_AmBeChecks.pdf, results/misc/psd/templates_ambe4221.root\n");
}

void PSDAmBe(int run = 0, int s0 = -1, int s1 = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (s0 >= 0) extract(run, s0, s1, dir); else analyse(dir);
}

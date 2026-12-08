// PSDClean.C
//   PSD separation with a cleaner neutron sample and a gamma-referenced tail fraction (follow-up of PSDRef.C).
//   Singles: Step2 T_Event, 150 us muon veto, echo removal. Tail fraction f = qtA / q (from CFD+40 ns), qtB (CFD+80 ns).
//   Neutron-like: prompt of n-Gd pairs (delayed 6-10 MeV, nearest preceding single in dT 2-30 us), minus the same
//   with dT 1002-1030 us (accidentals). Gamma-like: isolated singles (no other single within 300 us).
//   Gamma map: median f_gamma(A, q_c) per PMT from isolated singles 1.2-10 MeV; r_c = f_c / f_gamma - 1.
//   Definitions: combined f (40 ns), combined f with |A| < 0.2 (40 and 80 ns), charge-weighted r, mean r.
//
// Usage:   root -l -b -q 'PSD/PSDClean.C+(4230, 0, 200, 0, "outdir")'   pass 0 (gamma map), subruns [0,200)
//          root -l -b -q 'PSD/PSDClean.C+(4230, 0, 200, 1, "outdir")'   pass 1 (samples), needs outdir/map_Run<run>.root
//          root -l -b -q 'PSD/PSDClean.C+(4230, -1, 0, 2, "outdir")'    merge maps (mode 2) / draw (mode 3)
// Output:  results/ibd_background/PSDClean_Cf<run>.pdf (PSD_AmBe4221.pdf for run 4221)

#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH3D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"

struct Ev { double t, q0, q1, a0, b0, a1, b1; double q() const { return q0 + q1; } };
static const int NA = 12, NQ = 20;
static const double A0 = -0.6, A1 = 0.6, QMAX = 5000;
static const int ND = 10;
static const char* DN[ND] = {"comb", "combA02", "combB02", "rq", "rm", "f40A", "f40B", "f80A", "f80B", "f80comb"};
static const char* DT[ND] = {"combined f, 40 ns", "combined f, 40 ns, |A| < 0.2", "combined f, 80 ns, |A| < 0.2", "r (charge weighted), 40 ns", "r (mean of PMTs), 40 ns",
                             "PMT A, 40 ns", "PMT B, 40 ns", "PMT A, 80 ns", "PMT B, 80 ns", "combined f, 80 ns"};
// prompt-energy slices; AmBe (4221): 4.2-4.6 MeV holds the 4.44 MeV photopeak, 4.8-8 MeV is above it (recoil-dominated)
static const int MS = 8;
static std::vector<double> SLv = {1.2, 2, 3, 4, 6, 8, 10};
#define NS ((int)SLv.size() - 1)
#define SL SLv

static std::vector<Ev> loadSub(int run, int sub) {
    std::vector<Ev> ev;
    TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%06d_sub%05d.root", run, sub);
    if (gSystem->AccessPathName(fn)) return ev;
    TFile f(fn); TTree* t = (TTree*)f.Get("T_Event"); if (!t) return ev;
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

static bool isolated(const std::vector<Ev>& ev, long i) {
    return (i == 0 || ev[i].t - ev[i - 1].t > 300) && (i == (long)ev.size() - 1 || ev[i + 1].t - ev[i].t > 300);
}

// gamma map: median f per (A bin, own-charge bin) and channel; fallback to the A-bin median over all charges
struct Map { double m[2][NA][NQ]; };
static Map readMap(TString fn) {
    Map M; TFile f(fn);
    for (int c = 0; c < 2; c++) {
        TH3D* h = (TH3D*)f.Get(Form("hM%d", c));
        for (int a = 0; a < NA; a++) {
            TH1D* pa = h->ProjectionZ(Form("pa%d_%d", c, a), a + 1, a + 1, 1, NQ); double qa[1], pr[1] = {0.5}, fb = 0.43;
            if (pa->Integral() > 100) { pa->GetQuantiles(1, qa, pr); fb = qa[0]; }
            for (int q = 0; q < NQ; q++) {
                TH1D* p = h->ProjectionZ(Form("p%d_%d_%d", c, a, q), a + 1, a + 1, q + 1, q + 1);
                if (p->Integral() > 200) { p->GetQuantiles(1, qa, pr); M.m[c][a][q] = qa[0]; } else M.m[c][a][q] = fb;
                delete p;
            }
            delete pa;
        }
    }
    return M;
}

static void pass(int run, int s0, int s1, int mode, TString outDir) {
    TH1::AddDirectory(true);
    if (mode == 0) {
        TFile fo(Form("%s/map_Run%06d_%05d.root", outDir.Data(), run, s0), "RECREATE");
        TH3D* hM[2]; for (int c = 0; c < 2; c++) hM[c] = new TH3D(Form("hM%d", c), "", NA, A0, A1, NQ, 0, QMAX, 200, 0, 1);
        for (int sub = s0; sub < s1; sub++) {
            std::vector<Ev> ev = loadSub(run, sub);
            for (long i = 0; i < (long)ev.size(); i++) { const Ev& e = ev[i]; if (e.q0 <= 0 || e.q1 <= 0) continue;
                double E = NpeToMeV(e.q()); if (E < 1.2 || E > 10 || !isolated(ev, i)) continue;
                double A = (e.q1 - e.q0) / e.q(); hM[0]->Fill(A, e.q0, e.a0 / e.q0); hM[1]->Fill(A, e.q1, e.a1 / e.q1); }
        }
        fo.Write(); fo.Close(); printf("[DONE] map run %d subruns %d-%d\n", run, s0, s1 - 1); return;
    }
    Map M = readMap(Form("%s/map_Run%06d.root", outDir.Data(), run));
    auto r = [&](const Ev& e, int c) { double A = (e.q1 - e.q0) / e.q(), q = c ? e.q1 : e.q0, f = (c ? e.a1 : e.a0) / q;
        int a = std::min(NA - 1, std::max(0, (int)((A - A0) / (A1 - A0) * NA))), b = std::min(NQ - 1, std::max(0, (int)(q / QMAX * NQ)));
        return f / M.m[c][a][b] - 1; };
    // value of definition d, or NAN when the event is outside its A range
    auto val = [&](const Ev& e, int d) {
        double A = (e.q1 - e.q0) / e.q();
        switch (d) {
            case 0: return (e.a0 + e.a1) / e.q();
            case 1: return std::fabs(A) < 0.2 ? (e.a0 + e.a1) / e.q() : NAN;
            case 2: return std::fabs(A) < 0.2 ? (e.b0 + e.b1) / e.q() : NAN;
            case 3: return (e.q0 * r(e, 0) + e.q1 * r(e, 1)) / e.q();
            case 4: return 0.5 * (r(e, 0) + r(e, 1));
            case 5: return e.a0 / e.q0;
            case 6: return e.a1 / e.q1;
            case 7: return e.b0 / e.q0;
            case 8: return e.b1 / e.q1;
            default: return (e.b0 + e.b1) / e.q();
        }
    };
    TFile fo(Form("%s/smp_Run%06d_%05d.root", outDir.Data(), run, s0), "RECREATE");
    TH1D* h[3][ND][MS];   // [n on-time, n off-time, gamma][def][slice]
    for (int k = 0; k < 3; k++) for (int d = 0; d < ND; d++) for (int s = 0; s < NS; s++)
        h[k][d][s] = (d < 3 || d > 4) ? new TH1D(Form("h%d_%s_%d", k, DN[d], s), "", 200, 0, 1) : new TH1D(Form("h%d_%s_%d", k, DN[d], s), "", 200, -0.7, 0.7);
    auto fill = [&](int k, const Ev& e) { if (e.q0 <= 0 || e.q1 <= 0) return; double E = NpeToMeV(e.q());
        for (int s = 0; s < NS; s++) if (E >= SL[s] && E < SL[s + 1]) for (int d = 0; d < ND; d++) { double v = val(e, d); if (!std::isnan(v)) h[k][d][s]->Fill(v); } };
    for (int sub = s0; sub < s1; sub++) {
        std::vector<Ev> ev = loadSub(run, sub); const long n = ev.size();
        for (long i2 = 0; i2 < n; i2++) {
            double e2 = NpeToMeV(ev[i2].q()); if (e2 < 6 || e2 > 10) continue;
            // nearest preceding single in the on-time [2,30] and off-time [1002,1030] us windows
            for (int k = 0; k < 2; k++) { double lo = k ? 1002 : 2, hi = k ? 1030 : 30;
                for (long i1 = i2 - 1; i1 >= 0; i1--) { double dt = ev[i2].t - ev[i1].t; if (dt > hi) break; if (dt < lo) continue; fill(k, ev[i1]); break; } }
        }
        for (long i = 0; i < n; i++) if (isolated(ev, i)) fill(2, ev[i]);
    }
    fo.Write(); fo.Close(); printf("[DONE] samples run %d subruns %d-%d\n", run, s0, s1 - 1);
}

static void peak(TH1D* h, double& mu, double& fwhm) {
    double c = h->GetBinCenter(h->GetMaximumBin()), rms = std::max(0.02, h->GetRMS());
    TF1 g("g", "gaus", c - rms, c + rms); g.SetParameters(h->GetMaximum(), c, rms * 0.6);
    h->Fit(&g, "QRN0"); mu = g.GetParameter(1); fwhm = 2.3548 * std::fabs(g.GetParameter(2));
}

static void draw(int run, TString inDir) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.05, "xyz"); gStyle->SetTitleSize(0.055, "xyz");
    TH1D* h[3][ND][MS] = {{{nullptr}}}; int np = 0;
    for (int s0 = 0; s0 < 20000; s0++) {
        TString fn = Form("%s/smp_Run%06d_%05d.root", inDir.Data(), run, s0); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); np++;
        for (int k = 0; k < 3; k++) for (int d = 0; d < ND; d++) for (int s = 0; s < NS; s++) {
            TH1D* g = (TH1D*)f.Get(Form("h%d_%s_%d", k, DN[d], s));
            if (!h[k][d][s]) { h[k][d][s] = (TH1D*)g->Clone(); h[k][d][s]->SetDirectory(0); h[k][d][s]->Sumw2(); } else h[k][d][s]->Add(g); }
    }
    if (!np) return;
    // net neutron-like = on-time - off-time (same 28 us width)
    TH1D* hn[ND][MS];
    for (int d = 0; d < ND; d++) for (int s = 0; s < NS; s++) { hn[d][s] = (TH1D*)h[0][d][s]->Clone(Form("n_%d_%d", d, s)); hn[d][s]->Add(h[1][d][s], -1); }
    double fom[ND][MS];
    printf("net n-like (on - off) and gamma-like counts, combined 40 ns:\n");
    for (int s = 0; s < NS; s++) printf("  %.1f-%.1f MeV: on %.0f, off %.0f, net %.0f, gamma %.0f\n", SL[s], SL[s + 1], h[0][0][s]->GetEntries(), h[1][0][s]->GetEntries(), hn[0][s]->Integral(), h[2][0][s]->GetEntries());
    printf("\nFOM = |mu_n - mu_g| / (FWHM_n + FWHM_g)  (n: acci-subtracted n-Gd prompt)\n%-9s", "slice"); for (int d = 0; d < ND; d++) printf(" %9s", DN[d]); printf("\n");
    for (int s = 0; s < NS; s++) { printf("%.1f-%.1f  ", SL[s], SL[s + 1]);
        for (int d = 0; d < ND; d++) { double mn, fn, mg, fg; peak(hn[d][s], mn, fn); peak(h[2][d][s], mg, fg); fom[d][s] = std::fabs(mn - mg) / (fn + fg); printf(" %9.3f", fom[d][s]); }
        printf("\n"); }
    // AmBe-style check: n-like above the 4.44 MeV photopeak (4.8-8) vs the photopeak gammas (4.2-4.6), small energy offset
    int sN = -1, sG = -1; for (int s = 0; s < NS; s++) { if (SL[s] == 4.8) sN = s; if (SL[s] == 4.2) sG = s; }
    if (sN >= 0 && sG >= 0) { printf("\nn-like 4.8-8 MeV vs gamma-like 4.2-4.6 MeV:"); for (int d = 0; d < ND; d++) { double mn, fn, mg, fg; peak(hn[d][sN], mn, fn); peak(h[2][d][sG], mg, fg); printf(" %s %.3f", DN[d], std::fabs(mn - mg) / (fn + fg)); } printf("\n"); }
    TCanvas* cv = new TCanvas("cPC", "", 2100, 1000); TString pages = "";
    const int show[2][3] = {{5, 6, 0}, {7, 8, 9}};
    TLatex tl; tl.SetTextFont(132); tl.SetNDC(); tl.SetTextSize(0.065);
    for (int pg = 0; pg < 2; pg++) {
        cv->Clear(); cv->Divide(NS, 3, 0.003, 0.003);
        for (int row = 0; row < 3; row++) for (int s = 0; s < NS; s++) {
            int d = show[pg][row]; cv->cd(row * NS + s + 1); gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.09);
            TH1D *n = (TH1D*)hn[d][s]->Clone(), *g = (TH1D*)h[2][d][s]->Clone(); n->Scale(1. / n->Integral()); g->Scale(1. / g->Integral());
            n->SetLineColor(kRed + 1); n->SetLineWidth(2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->SetFillColorAlpha(kAzure + 2, 0.2);
            double c = g->GetBinCenter(g->GetMaximumBin()); g->GetXaxis()->SetRangeUser(c - 0.15, c + 0.15);
            g->GetXaxis()->SetTitle("tail fraction f"); g->GetYaxis()->SetTitle("fraction / 0.005");
            g->SetMaximum(std::max(n->GetMaximum(), g->GetMaximum()) * 1.6); g->SetMinimum(0); g->Draw("hist e"); n->Draw("hist e same");
            tl.SetTextAlign(11); tl.DrawLatex(0.17, 0.935, Form("%s, %.1f-%.1f MeV", DT[d], SL[s], SL[s + 1]));
            tl.SetTextAlign(31); tl.DrawLatex(0.95, 0.82, Form("FOM %.2f", fom[d][s]));
            if (row == 0 && s == 0) { TLegend* lg = new TLegend(0.19, 0.64, 0.62, 0.86); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.06);
                lg->AddEntry(n, "n-like (acci-sub.)", "l"); lg->AddEntry(g, "#gamma-like", "f"); lg->Draw(); }
        }
        TString sv = Form("results/ibd_background/PSD_Src%d_p%d.svg", run, pg); cv->Print(sv, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", sv.Data(), sv.Data(), sv.Data(), sv.Data()));
        pages += sv + ".pdf ";
    }
    TString out = run == 4221 ? "results/ibd_background/PSD_AmBe4221.pdf" : Form("results/ibd_background/PSDClean_Cf%d.pdf", run);
    gSystem->Exec(Form("pdfunite %s %s && rm -f %s", pages.Data(), out.Data(), pages.Data()));
    printf("-> %s\n", out.Data());
}

void PSDClean(int run = 4230, int s0 = -1, int s1 = 0, int mode = 3, TString dir = ".") {
    TH1::AddDirectory(false);
    SLv = {1.2, 2, 3, 4, 4.2, 4.6, 4.8, 8};
    if (mode <= 1) { pass(run, s0, s1, mode, dir); return; }
    if (mode == 2) { gSystem->Exec(Form("hadd -f %s/map_Run%06d.root %s/map_Run%06d_*.root > /dev/null", dir.Data(), run, dir.Data(), run)); return; }
    draw(run, dir);
}

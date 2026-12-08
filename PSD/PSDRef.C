// PSDRef.C
//   PSD reference from a neutron-source run: tail fraction f = qt / q per PMT (qtA: from CFD+40 ns, qtB: from CFD+80 ns)
//   and combined (qt0 + qt1) / (q0 + q1), vs energy; neutron-like vs gamma-like separation; dependence on A and q.
//   Singles: Step2 T_Event (saturated excluded), 150 us muon veto, echo removal.
//   Neutron-like: prompt of n-Gd pairs (delayed 6-10 MeV, nearest preceding single in dT 2-30 us, prompt 1.2-10 MeV), no acci subtraction.
//   Gamma-like: isolated singles (no other single within 300 us before or after), and the n-Gd delayed (6-10 MeV).
//
// Usage:   root -l -b -q 'PSD/PSDRef.C+(4230, 0, 200, "outdir")'   subruns [0,200) -> outdir/psd_Run<run>_<s0>.root
//          root -l -b -q 'PSD/PSDRef.C+(4230, -1, 0, "outdir")'    sum the parts, draw
// Output:  results/ibd_background/PSD_Cf<run>.pdf

#include <cstdio>
#include <vector>
#include <algorithm>
#include <type_traits>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"

struct Ev { double t, q0, q1, a0, b0, a1, b1; double q() const { return q0 + q1; } };
static const int ND = 6;   // tail-fraction definitions
static const char* DN[ND] = {"fA0", "fA1", "fA", "fB0", "fB1", "fB"};
static const char* DT[ND] = {"PMT A, 40 ns", "PMT B, 40 ns", "combined, 40 ns", "PMT A, 80 ns", "PMT B, 80 ns", "combined, 80 ns"};
static const int NS = 4;
static const double SL[NS + 1] = {1.2, 2, 3, 4, 6};
static double fval(const Ev& e, int d) {
    switch (d) { case 0: return e.a0 / e.q0; case 1: return e.a1 / e.q1; case 2: return (e.a0 + e.a1) / e.q();
                 case 3: return e.b0 / e.q0; case 4: return e.b1 / e.q1; default: return (e.b0 + e.b1) / e.q(); }
}

static void processPart(int run, int s0, int s1, TString outDir) {
    TFile fo(Form("%s/psd_Run%06d_%05d.root", outDir.Data(), run, s0), "RECREATE");
    TH2D* hE[ND]; TH1D *hN[ND][NS], *hG[ND][NS], *hD[ND];
    TH2D *hFA[2][2], *hFQ[2][2];   // [gamma, neutron][channel]: f(40 ns) vs A, f(40 ns) vs channel charge, 1.2-4 MeV
    for (int d = 0; d < ND; d++) {
        hE[d] = new TH2D(Form("hE_%s", DN[d]), "", 115, 0.5, 12, 140, -0.2, 1.2);
        for (int s = 0; s < NS; s++) { hN[d][s] = new TH1D(Form("hN_%s_%d", DN[d], s), "", 140, -0.2, 1.2); hG[d][s] = (TH1D*)hN[d][s]->Clone(Form("hG_%s_%d", DN[d], s)); }
        hD[d] = new TH1D(Form("hD_%s", DN[d]), "", 140, -0.2, 1.2);
    }
    for (int k = 0; k < 2; k++) for (int c = 0; c < 2; c++) {
        hFA[k][c] = new TH2D(Form("hFA_%d_%d", k, c), "", 30, -0.6, 0.6, 140, -0.2, 1.2);
        hFQ[k][c] = new TH2D(Form("hFQ_%d_%d", k, c), "", 40, 0, 2000, 140, -0.2, 1.2);
    }
    long nSing = 0, nPair = 0, nIso = 0;
    const double qLo = MeVToNpe(0.5), qHi = MeVToNpe(12.0);
    for (int sub = s0; sub < s1; sub++) {
        TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%06d_sub%05d.root", run, sub);
        if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); TTree* t = (TTree*)f.Get("T_Event"); if (!t) continue;
        Double_t tu, dmu; Float_t q0, q1, a0, b0, a1, b1;
        t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dmu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
        t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1);
        std::vector<Ev> ev; ev.reserve(t->GetEntries());
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i);
            if (dmu >= 0 && dmu < MUON_VETO_US) continue;
            if (q0 < 5.0 && q1 < 5.0) continue;
            ev.push_back({tu, std::max(0.f, q0), std::max(0.f, q1), a0, b0, a1, b1});
        }
        std::sort(ev.begin(), ev.end(), [](const Ev& x, const Ev& y) { return x.t < y.t; });
        // DAQ re-trigger echoes, as in RunBothChannels
        { std::vector<Ev> k; k.reserve(ev.size());
          for (const auto& e : ev) {
              if (!k.empty()) { double d = e.t - k.back().t; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e.q() < ECHO_FRAC * k.back().q()) continue; }
              k.push_back(e);
          }
          ev.swap(k); }
        const long n = ev.size();
        std::vector<char> isN(n, 0);
        // n-Gd pairs: delayed 6-10 MeV, nearest preceding single in [2,30] us as prompt (1.2-10 MeV)
        for (long i2 = 0; i2 < n; i2++) {
            double e2 = NpeToMeV(ev[i2].q()); if (e2 < 6 || e2 > 10) continue;
            for (long i1 = i2 - 1; i1 >= 0; i1--) {
                double dt = ev[i2].t - ev[i1].t; if (dt > 30) break; if (dt < 2) continue;
                double e1 = NpeToMeV(ev[i1].q());
                if (e1 >= 1.2 && e1 <= 10 && ev[i1].q0 > 0 && ev[i1].q1 > 0) {
                    isN[i1] = 1; nPair++;
                    if (ev[i2].q0 > 0 && ev[i2].q1 > 0) for (int d = 0; d < ND; d++) hD[d]->Fill(fval(ev[i2], d));
                }
                break;
            }
        }
        for (long i = 0; i < n; i++) {
            const Ev& e = ev[i]; if (e.q() < qLo || e.q() > qHi || e.q0 <= 0 || e.q1 <= 0) continue;
            double E = NpeToMeV(e.q()), A = (e.q1 - e.q0) / e.q(); nSing++;
            for (int d = 0; d < ND; d++) hE[d]->Fill(E, fval(e, d));
            bool iso = (i == 0 || e.t - ev[i - 1].t > 300) && (i == n - 1 || ev[i + 1].t - e.t > 300);
            int s = -1; for (int k = 0; k < NS; k++) if (E >= SL[k] && E < SL[k + 1]) s = k;
            if (s >= 0) {
                if (isN[i]) for (int d = 0; d < ND; d++) hN[d][s]->Fill(fval(e, d));
                if (iso) { nIso++; for (int d = 0; d < ND; d++) hG[d][s]->Fill(fval(e, d)); }
            }
            if (E >= 1.2 && E < 4 && (iso || isN[i])) {
                int k = isN[i] ? 1 : 0;
                hFA[k][0]->Fill(A, fval(e, 0)); hFA[k][1]->Fill(A, fval(e, 1));
                hFQ[k][0]->Fill(e.q0, fval(e, 0)); hFQ[k][1]->Fill(e.q1, fval(e, 1));
            }
        }
    }
    fo.Write(); fo.Close();
    printf("[DONE] run %d subruns %d-%d: singles %ld, n-like prompts %ld, isolated singles in slices %ld\n", run, s0, s1 - 1, nSing, nPair, nIso);
}

// median and the half-width of the central 68% from a histogram
static void quant(TH1D* h, double& med, double& w) {
    double q[3], p[3] = {0.16, 0.5, 0.84};
    if (h->Integral() <= 0) { med = w = 0; return; }
    h->GetQuantiles(3, q, p); med = q[1]; w = 0.5 * (q[2] - q[0]);
}
// peak position and FWHM from a Gaussian fit around the most populated bin
static void peak(TH1D* h, double& mu, double& fwhm) {
    double c = h->GetBinCenter(h->GetMaximumBin()), rms = std::max(0.03, h->GetRMS());
    TF1 g("g", "gaus", c - rms, c + rms); g.SetParameters(h->GetMaximum(), c, rms * 0.6);
    h->Fit(&g, "QRN0"); mu = g.GetParameter(1); fwhm = 2.3548 * std::fabs(g.GetParameter(2));
}

static void draw(int run, TString inDir) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.05, "xyz"); gStyle->SetTitleSize(0.055, "xyz"); gStyle->SetPalette(kRainBow);
    TH2D* hE[ND] = {nullptr}; TH1D *hN[ND][NS] = {{nullptr}}, *hG[ND][NS] = {{nullptr}}, *hD[ND] = {nullptr}; TH2D *hFA[2][2] = {{nullptr}}, *hFQ[2][2] = {{nullptr}};
    auto add = [](auto*& h, TFile& f, const char* n) { auto* g = (std::remove_reference_t<decltype(h)>)f.Get(n); if (!g) return; if (!h) { h = (std::remove_reference_t<decltype(h)>)g->Clone(); h->SetDirectory(0); h->Sumw2(); } else h->Add(g); };
    int np = 0;
    for (int s0 = 0; s0 < 20000; s0++) {
        TString fn = Form("%s/psd_Run%06d_%05d.root", inDir.Data(), run, s0); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); np++;
        for (int d = 0; d < ND; d++) { add(hE[d], f, Form("hE_%s", DN[d])); add(hD[d], f, Form("hD_%s", DN[d]));
            for (int s = 0; s < NS; s++) { add(hN[d][s], f, Form("hN_%s_%d", DN[d], s)); add(hG[d][s], f, Form("hG_%s_%d", DN[d], s)); } }
        for (int k = 0; k < 2; k++) for (int c = 0; c < 2; c++) { add(hFA[k][c], f, Form("hFA_%d_%d", k, c)); add(hFQ[k][c], f, Form("hFQ_%d_%d", k, c)); }
    }
    if (!np) return;
    printf("%d parts; singles %.0f\n", np, hE[2]->GetEntries());
    TCanvas* cv = new TCanvas("cPSD", "", 1800, 1000);
    TString pdf = Form("results/ibd_background/PSD_Cf%d.pdf", run), pages = "";
    auto page = [&](int k) { TString sv = Form("results/ibd_background/PSD_Cf%d_p%d.svg", run, k); cv->Print(sv, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", sv.Data(), sv.Data(), sv.Data(), sv.Data()));
        pages += sv + ".pdf "; };
    auto pad = [](double r = 0.03) { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(r); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.08); };
    TLatex tl; tl.SetTextFont(132); tl.SetNDC(); tl.SetTextSize(0.055);

    // page 1: f vs E, all singles
    cv->Clear(); cv->Divide(3, 2, 0.003, 0.003);
    for (int d = 0; d < ND; d++) { cv->cd(d + 1); pad(0.15); gPad->SetLogz();
        hE[d]->GetXaxis()->SetTitle("Energy [MeV]"); hE[d]->GetYaxis()->SetTitle("tail fraction f"); hE[d]->Draw("colz");
        tl.SetTextAlign(11); tl.DrawLatex(0.15, 0.935, DT[d]); }
    page(0);
    // page 2: median and 68% half-width vs E
    printf("\nmedian f (68%% half-width) per energy, all singles\n%8s", "E[MeV]"); for (int d = 0; d < ND; d++) printf(" %16s", DN[d]); printf("\n");
    TGraphErrors* gm[ND];
    for (int d = 0; d < ND; d++) gm[d] = new TGraphErrors;
    for (int b = 1; b <= hE[0]->GetNbinsX(); b += 5) {
        double E = hE[0]->GetXaxis()->GetBinLowEdge(b) + 0.25; bool pr = false;
        for (int d = 0; d < ND; d++) { TH1D* p = hE[d]->ProjectionY(Form("p%d_%d", d, b), b, b + 4); if (p->Integral() < 200) continue;
            double m, w; quant(p, m, w); gm[d]->SetPoint(gm[d]->GetN(), E, m); gm[d]->SetPointError(gm[d]->GetN() - 1, 0, w);
            if (!pr) { printf("%8.2f", E); pr = true; } printf("   %.3f (%.3f)", m, w); }
        if (pr) printf("\n");
    }
    cv->Clear(); cv->Divide(2, 1, 0.003, 0.003);
    const int col[3] = {kRed + 1, kAzure + 2, kBlack};
    for (int h = 0; h < 2; h++) { cv->cd(h + 1); pad();
        TH1D* fr = new TH1D(Form("frm%d", h), ";Energy [MeV];median tail fraction (bar: 68% half-width)", 10, 0.5, 12); fr->SetMinimum(0); fr->SetMaximum(1.15); fr->Draw();
        TLegend* lg = new TLegend(0.45, 0.76, 0.96, 0.91); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        for (int c = 0; c < 3; c++) { TGraphErrors* g = gm[3 * h + c]; g->SetMarkerStyle(20 + c); g->SetMarkerSize(1.2); g->SetMarkerColor(col[c]); g->SetLineColor(col[c]); g->Draw("P same"); lg->AddEntry(g, DT[3 * h + c], "pe"); }
        lg->Draw(); }
    page(1);
    // pages 3-4: neutron-like vs gamma-like per slice, FOM
    printf("\nFOM = |mu_n - mu_g| / (FWHM_n + FWHM_g), Gaussian fit around each peak; N_n / N_g per slice\n%-8s", "slice"); for (int d = 0; d < ND; d++) printf(" %7s", DN[d]); printf("\n");
    double fom[ND][NS], mun[ND][NS], mug[ND][NS];
    for (int s = 0; s < NS; s++) { printf("%.1f-%.1f ", SL[s], SL[s + 1]);
        for (int d = 0; d < ND; d++) { double mn, fn, mg, fg; peak(hN[d][s], mn, fn); peak(hG[d][s], mg, fg); mun[d][s] = mn; mug[d][s] = mg; fom[d][s] = std::fabs(mn - mg) / (fn + fg); printf(" %7.3f", fom[d][s]); }
        printf("   (N_n %.0f, N_g %.0f)\n", hN[2][s]->GetEntries(), hG[2][s]->GetEntries()); }
    for (int s = 0; s < NS; s++) { printf("peak mu_n / mu_g %.1f-%.1f:", SL[s], SL[s + 1]); for (int d = 0; d < ND; d++) printf("  %s %.3f/%.3f", DN[d], mun[d][s], mug[d][s]); printf("\n"); }
    for (int h = 0; h < 2; h++) {
        cv->Clear(); cv->Divide(4, 3, 0.003, 0.003);
        for (int c = 0; c < 3; c++) for (int s = 0; s < NS; s++) { int d = 3 * h + c; cv->cd(c * 4 + s + 1); pad();
            TH1D *n = (TH1D*)hN[d][s]->Clone(), *g = (TH1D*)hG[d][s]->Clone(); n->Scale(1. / n->Integral()); g->Scale(1. / g->Integral());
            n->SetLineColor(kRed + 1); n->SetLineWidth(2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->SetFillColorAlpha(kAzure + 2, 0.2);
            g->GetXaxis()->SetTitle("tail fraction f"); g->GetYaxis()->SetTitle("fraction / 0.01"); g->GetXaxis()->SetRangeUser(h ? 0.05 : 0.28, h ? 0.33 : 0.62);
            g->SetMaximum(std::max(n->GetMaximum(), g->GetMaximum()) * 1.5); g->SetMinimum(0); g->Draw("hist e"); n->Draw("hist e same");
            tl.SetTextSize(0.06); tl.SetTextAlign(11); tl.DrawLatex(0.17, 0.935, Form("%s, %.1f-%.1f MeV", DT[d], SL[s], SL[s + 1]));
            tl.SetTextAlign(31); tl.DrawLatex(0.95, 0.83, Form("FOM %.2f", fom[d][s]));
            if (c == 0 && s == 0) { TLegend* lg = new TLegend(0.17, 0.72, 0.60, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.055);
                lg->AddEntry(n, "n-like (n-Gd prompt)", "l"); lg->AddEntry(g, "#gamma-like (isolated)", "f"); lg->Draw(); } }
        page(2 + h);
    }
    // page 5: f vs A and vs channel charge, 1.2-4 MeV
    cv->Clear(); cv->Divide(4, 2, 0.003, 0.003);
    const char* kn[2] = {"#gamma-like", "n-like"}; const char* cn[2] = {"PMT A", "PMT B"};
    for (int k = 0; k < 2; k++) for (int c = 0; c < 2; c++) {
        cv->cd(k * 4 + c + 1); pad(0.15); gPad->SetLogz(); hFA[k][c]->GetXaxis()->SetTitle("A = (q_{1} #minus q_{0}) / (q_{0} + q_{1})"); hFA[k][c]->GetYaxis()->SetTitle("f, 40 ns"); hFA[k][c]->Draw("colz");
        tl.SetTextSize(0.055); tl.DrawLatex(0.15, 0.935, Form("%s, %s, 1.2-4 MeV", cn[c], kn[k]));
        cv->cd(k * 4 + c + 3); pad(0.15); gPad->SetLogz(); hFQ[k][c]->GetXaxis()->SetTitle(Form("q_{%d} [NPE]", c)); hFQ[k][c]->GetYaxis()->SetTitle("f, 40 ns"); hFQ[k][c]->Draw("colz");
        tl.DrawLatex(0.15, 0.935, Form("%s, %s, 1.2-4 MeV", cn[c], kn[k]));
    }
    page(4);
    printf("\nmedian f (40 ns) of gamma-like vs A, 1.2-4 MeV:   A   PMT A   PMT B\n");
    for (int b = 1; b <= 30; b += 3) { TH1D *p0 = hFA[0][0]->ProjectionY("pa0", b, b + 2), *p1 = hFA[0][1]->ProjectionY("pa1", b, b + 2); if (p0->Integral() < 200) continue;
        double m0, w0, m1, w1; quant(p0, m0, w0); quant(p1, m1, w1); printf("  %+.2f  %.3f  %.3f\n", hFA[0][0]->GetXaxis()->GetBinLowEdge(b) + 0.06, m0, m1); }
    printf("\nmedian f (40 ns) of gamma-like vs own channel charge, 1.2-4 MeV:   q   PMT A   PMT B\n");
    for (int b = 1; b <= 40; b += 4) { TH1D *p0 = hFQ[0][0]->ProjectionY("pq0", b, b + 3), *p1 = hFQ[0][1]->ProjectionY("pq1", b, b + 3);
        double m0 = 0, w0, m1 = 0, w1; if (p0->Integral() > 200) quant(p0, m0, w0); if (p1->Integral() > 200) quant(p1, m1, w1);
        if (m0 || m1) printf("  %5.0f  %.3f  %.3f\n", hFQ[0][0]->GetXaxis()->GetBinLowEdge(b) + 100, m0, m1); }
    gSystem->Exec(Form("pdfunite %s %s && rm -f %s", pages.Data(), pdf.Data(), pages.Data()));
    printf("-> %s\n", pdf.Data());
}

void PSDRef(int run = 4230, int s0 = -1, int s1 = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (s0 >= 0) { TH1::AddDirectory(true); processPart(run, s0, s1, dir); } else draw(run, dir);
}

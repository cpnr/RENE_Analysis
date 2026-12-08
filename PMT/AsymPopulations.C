#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TLine.h"
#include "TLatex.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <functional>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// The two charge-asymmetry populations of the nGd IBD pairs (A = (Q_B - Q_A)/(Q_A + Q_B)):
// P1 = delayed A < +0.05, P2 = delayed A > +0.08, each candidate - 0.98 x accidental (results/misc/psd/pairs_all.root).
// Page 1: two-Gaussian fits, delayed E vs A with the PMT B clipping line, delayed / prompt spectra per population, Q_A / Q_B.
// Page 2: dT (26 + 183 us), prompt PSD f80B vs the accidental 90 % quantile, |A_p - A_d|, P2 fraction vs run.
// -> results/ibd_background/AsymPopulations_nGd.pdf
struct APPair { int run, acci; double dt; float E[2], A[2], f80B[2]; };

void AsymPopulations(double days = 102.05) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetPalette(kBird);
    TFile f("results/misc/psd/pairs_all.root"); TTree* t = (TTree*)f.Get("T_Pairs");
    Int_t run, acci; Double_t dt; Float_t E[2], A[2], f80B[2];
    t->SetBranchAddress("run", &run); t->SetBranchAddress("acci", &acci); t->SetBranchAddress("dt", &dt); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A); t->SetBranchAddress("f80B", f80B);
    std::vector<APPair> v; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (dt < DT_MIN_US || dt > DT_MAX_US) continue; v.push_back({run, acci, dt, {E[0], E[1]}, {A[0], A[1]}, {f80B[0], f80B[1]}}); }
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;   // accidental window scale 0.98
    const double P1HI = 0.05, P2LO = 0.08; const char* pn[3] = {"all", "P1 (A_{d} < 0.05)", "P2 (A_{d} > 0.08)"}; int pc[3] = {kBlack, kAzure + 2, kRed + 1};
    auto pop = [&](const APPair& p) { return p.A[1] < P1HI ? 1 : (p.A[1] > P2LO ? 2 : 0); };
    // net histogram: candidates - sc x accidentals of the pairs passing sel, filled with val
    auto net = [&](const char* n, int nb, double lo, double hi, std::function<bool(const APPair&)> sel, std::function<double(const APPair&)> val, TH1D** hacc = nullptr) {
        TH1D* hc = new TH1D(Form("%s_c", n), "", nb, lo, hi); TH1D* ha = new TH1D(Form("%s_a", n), "", nb, lo, hi); hc->Sumw2(); ha->Sumw2();
        for (auto& p : v) if (sel(p)) (p.acci ? ha : hc)->Fill(val(p));
        TH1D* hn = (TH1D*)hc->Clone(n); hn->Add(ha, -sc); if (hacc) { ha->Scale(sc); *hacc = ha; } return hn; };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.35); };
    auto pad = [] { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    auto leg = [](double x1, double y1, double x2, double y2, double ts = 0.038) { TLegend* l = new TLegend(x1, y1, x2, y2); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(ts); return l; };
    auto style = [](TH1* h, int c, int w = 2) { h->SetLineColor(c); h->SetMarkerColor(c); h->SetLineWidth(w); };
    auto inD = [](const APPair& p, double lo, double hi) { return p.E[1] >= lo && p.E[1] < hi; };
    TString svgs;
    printf("\n[AsymPopulations] %zu pairs in [%.0f, %.0f] us, acci scale %.2f, %.2f live days\n", v.size(), DT_MIN_US, DT_MAX_US, sc, days);

    // ---------- page 1 ----------
    TCanvas* c1 = new TCanvas("cAP1", "", 2100, 1400); c1->Divide(3, 2, 0.004, 0.004);
    // (a), (b): net delayed / prompt A at delayed 7.5-9 MeV, two-Gaussian fit; accidental A as the singles reference
    TF1* f2g[2]; TF1* f2a[2]; double fr[2][2] = {{0, 0}, {0, 0}};
    for (int k = 0; k < 2; k++) {
        c1->cd(k + 1); pad(); TH1D* ha;
        TH1D* h = net(Form("hA%d", k), 24, -0.6, 0.6, [&](const APPair& p) { return inD(p, 7.5, 9); }, [&](const APPair& p) { return (double)p.A[k ? 0 : 1]; }, &ha);
        TF1* g1 = new TF1(Form("g1_%d", k), "gaus", -0.5, 0.5); g1->SetParameters(h->GetMaximum(), 0, 0.1); h->Fit(g1, "QN0", "", -0.5, 0.5);
        f2g[k] = new TF1(Form("g2_%d", k), "gaus(0)+gaus(3)", -0.5, 0.5); f2g[k]->SetParameters(h->GetMaximum(), -0.05, 0.08, h->GetMaximum() * 0.6, 0.17, 0.06);
        f2g[k]->SetParLimits(1, -0.3, 0.05); f2g[k]->SetParLimits(2, 0.02, 0.3); f2g[k]->SetParLimits(4, 0.05, 0.4); f2g[k]->SetParLimits(5, 0.02, 0.2); h->Fit(f2g[k], "QN0", "", -0.5, 0.5);
        f2a[k] = new TF1(Form("g2a_%d", k), "gaus(0)+gaus(3)", -0.5, 0.5); f2a[k]->SetParameters(ha->GetMaximum(), -0.05, 0.08, ha->GetMaximum() * 0.4, 0.17, 0.06);
        f2a[k]->SetParLimits(1, -0.3, 0.05); f2a[k]->SetParLimits(2, 0.02, 0.3); f2a[k]->SetParLimits(4, 0.05, 0.4); f2a[k]->SetParLimits(5, 0.02, 0.2); ha->Fit(f2a[k], "QN0", "", -0.5, 0.5);
        for (int o = 0; o < 2; o++) { TF1* g = o ? f2a[k] : f2g[k]; double n1 = g->GetParameter(0) * g->GetParameter(2), n2 = g->GetParameter(3) * g->GetParameter(5); fr[k][o] = n2 / (n1 + n2); }
        ax(h); h->SetTitle(Form(";%s A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});Events / 0.05", k ? "Prompt" : "Delayed")); style(h, kBlack); h->SetMinimum(0); h->SetMaximum(h->GetMaximum() * 1.75);
        ha->SetFillColorAlpha(kGray + 1, 0.35); ha->SetLineColor(kGray + 2); ha->SetLineWidth(1);
        h->Draw("HIST E"); ha->Draw("HIST SAME"); f2g[k]->SetLineColor(kRed + 1); f2g[k]->SetLineWidth(2); f2g[k]->Draw("SAME");
        TF1* ga = new TF1(Form("ga%d", k), "gaus", -0.5, 0.5); ga->SetParameters(f2g[k]->GetParameter(0), f2g[k]->GetParameter(1), f2g[k]->GetParameter(2)); ga->SetLineColor(kAzure + 2); ga->SetLineStyle(2); ga->SetLineWidth(2); ga->Draw("SAME");
        TF1* gb = new TF1(Form("gb%d", k), "gaus", -0.5, 0.5); gb->SetParameters(f2g[k]->GetParameter(3), f2g[k]->GetParameter(4), f2g[k]->GetParameter(5)); gb->SetLineColor(kOrange + 7); gb->SetLineStyle(2); gb->SetLineWidth(2); gb->Draw("SAME");
        if (!k) for (double x : {P1HI, P2LO}) { TLine* l = new TLine(x, 0, x, h->GetMaximum() * 0.55); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw(); }
        TLegend* lg = leg(0.17, 0.66, 0.97, 0.94, 0.034); lg->SetHeader(Form("delayed 7.5-9 MeV, %s A", k ? "prompt" : "delayed"));
        lg->AddEntry(h, "candidate #minus 0.98 acci", "l"); lg->AddEntry(ha, "accidental #times 0.98 (singles)", "f");
        lg->AddEntry(f2g[k], Form("2 Gauss #chi^{2}/ndf %.0f/%d (1 Gauss %.0f/%d)", f2g[k]->GetChisquare(), f2g[k]->GetNDF(), g1->GetChisquare(), g1->GetNDF()), "l");
        lg->AddEntry(ga, Form("#mu_{1} = %+.3f, #sigma_{1} = %.3f, %.0f%%", f2g[k]->GetParameter(1), f2g[k]->GetParameter(2), 100 * (1 - fr[k][0])), "l");
        lg->AddEntry(gb, Form("#mu_{2} = %+.3f, #sigma_{2} = %.3f, %.0f%%", f2g[k]->GetParameter(4), f2g[k]->GetParameter(5), 100 * fr[k][0]), "l");
        lg->AddEntry((TObject*)0, Form("acci: #mu_{2} = %+.3f, #sigma_{2} = %.3f, %.0f%%", f2a[k]->GetParameter(4), f2a[k]->GetParameter(5), 100 * fr[k][1]), ""); lg->Draw(); gPad->RedrawAxis();
        printf("%s A 7.5-9: 2G mu1 %+.3f s1 %.3f (%.0f%%) mu2 %+.3f s2 %.3f (%.0f%%) chi2/ndf %.1f/%d | 1G %.1f/%d | acci 2G mu1 %+.3f mu2 %+.3f s2 %.3f (%.0f%%) chi2/ndf %.1f/%d\n", k ? "prompt " : "delayed",
               f2g[k]->GetParameter(1), f2g[k]->GetParameter(2), 100 * (1 - fr[k][0]), f2g[k]->GetParameter(4), f2g[k]->GetParameter(5), 100 * fr[k][0], f2g[k]->GetChisquare(), f2g[k]->GetNDF(), g1->GetChisquare(), g1->GetNDF(),
               f2a[k]->GetParameter(1), f2a[k]->GetParameter(4), f2a[k]->GetParameter(5), 100 * fr[k][1], f2a[k]->GetChisquare(), f2a[k]->GetNDF());
    }
    // (c): net delayed E vs delayed A, with the fixed-Q_B edge expected from the PMT B clipping (saturated events are dropped as muons)
    c1->cd(3); pad(); gPad->SetRightMargin(0.14);
    TH2D* h2c = new TH2D("h2c", "", 20, 6, 10, 30, -0.5, 0.5); TH2D* h2a = new TH2D("h2a", "", 20, 6, 10, 30, -0.5, 0.5); h2c->Sumw2(); h2a->Sumw2();
    std::vector<double> qb, qa; for (auto& p : v) { (p.acci ? h2a : h2c)->Fill(p.E[1], p.A[1]); if (!p.acci) { qb.push_back((1 + p.A[1]) / 2 * MeVToNpe(p.E[1])); qa.push_back((1 - p.A[1]) / 2 * MeVToNpe(p.E[1])); } }
    h2c->Add(h2a, -sc); std::sort(qb.begin(), qb.end()); std::sort(qa.begin(), qa.end()); const double qbMax = qb[(size_t)(0.99 * qb.size())], qaMax = qa[(size_t)(0.99 * qa.size())];
    h2c->SetTitle(";Delayed energy [MeV];Delayed A"); h2c->GetXaxis()->SetTitleSize(0.05); h2c->GetYaxis()->SetTitleSize(0.05); h2c->GetXaxis()->SetLabelSize(0.045); h2c->GetYaxis()->SetLabelSize(0.045); h2c->GetZaxis()->SetLabelSize(0.04); h2c->GetYaxis()->SetTitleOffset(1.35);
    h2c->SetMinimum(0); h2c->Draw("COLZ");
    TF1* edge = new TF1("edge", [&](double* x, double* p) { return 2 * p[0] / MeVToNpe(x[0]) - 1; }, 6, 10, 1); edge->SetParameter(0, qbMax); edge->SetLineColor(kRed + 1); edge->SetLineWidth(3); edge->SetLineStyle(1); edge->Draw("SAME");
    for (double x : {P1HI, P2LO}) { TLine* l = new TLine(6, x, 10, x); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 1); l->Draw(); }
    { TLegend* lg = leg(0.17, 0.15, 0.75, 0.31, 0.032); lg->SetFillStyle(1001); lg->SetFillColor(kWhite); lg->AddEntry(h2c, "candidate #minus 0.98 acci", ""); lg->AddEntry(edge, Form("Q_{B} ceiling %.0f NPE (99%%)", qbMax), "l"); lg->AddEntry((TObject*)0, "A = 2 Q_{B} / Q(E) #minus 1", ""); lg->Draw(); }
    // (d): delayed energy per population, Gaussian 7-9.5 MeV ; (e): prompt energy per population (unit area)
    TH1D *hEd[3], *hEp[3]; TF1 *gd[3], *gnH[3]; double rate[3], nH[3], nHe[3], loP[3], loPe[3];
    for (int q = 0; q < 3; q++) {
        auto sel = [&, q](const APPair& p) { return q == 0 || pop(p) == q; };
        hEd[q] = net(Form("hEd%d", q), 20, 6, 10, sel, [](const APPair& p) { return (double)p.E[1]; });
        hEp[q] = net(Form("hEp%d", q), 44, 1.2, 10, sel, [](const APPair& p) { return (double)p.E[0]; });
        gd[q] = new TF1(Form("gd%d", q), "gaus", 7, 9.5); gd[q]->SetParameters(hEd[q]->GetMaximum(), 8, 0.5); hEd[q]->Fit(gd[q], "QN0", "", 7, 9.5);
        rate[q] = hEd[q]->Integral() / days;
        double e1, e2; double nb = hEp[q]->IntegralAndError(hEp[q]->FindBin(1.9 + 1e-6), hEp[q]->FindBin(2.6 - 1e-6), e1), nt = hEp[q]->IntegralAndError(1, hEp[q]->GetNbinsX(), e2);
        nH[q] = nb / nt; nHe[q] = nH[q] * std::sqrt(e1 * e1 / (nb * nb) + e2 * e2 / (nt * nt));
        double e3; double nl = hEp[q]->IntegralAndError(1, hEp[q]->FindBin(1.6 - 1e-6), e3); loP[q] = nl / nt; loPe[q] = loP[q] * std::sqrt(e3 * e3 / (nl * nl) + e2 * e2 / (nt * nt));
        gnH[q] = new TF1(Form("gnH%d", q), "gaus(0)+pol1(3)", 1.7, 2.9); gnH[q]->SetParameters(hEp[q]->GetMaximum() * 0.5, 2.2, 0.15, hEp[q]->GetMaximum() * 0.3, 0); gnH[q]->SetParLimits(1, 1.9, 2.6); gnH[q]->SetParLimits(2, 0.08, 0.4); hEp[q]->Fit(gnH[q], "QN0", "", 1.7, 2.9);
    }
    c1->cd(4); pad(); double ym = 0; for (int q = 1; q < 3; q++) ym = std::max(ym, hEd[q]->GetMaximum());
    for (int q = 1; q < 3; q++) { ax(hEd[q]); style(hEd[q], pc[q]); hEd[q]->SetTitle(";Delayed energy [MeV];(Candidate #minus 0.98 acci) / 0.2 MeV"); hEd[q]->SetMinimum(0); hEd[q]->SetMaximum(ym * 1.6); hEd[q]->Draw(q == 1 ? "HIST E" : "HIST E SAME");
        gd[q]->SetLineColor(pc[q]); gd[q]->SetLineWidth(2); gd[q]->SetLineStyle(2); gd[q]->Draw("SAME"); }
    { TLegend* lg = leg(0.17, 0.64, 0.97, 0.94, 0.032); lg->SetHeader("Gaussian fit 7-9.5 MeV");
      for (int q = 1; q < 3; q++) { lg->AddEntry(hEd[q], Form("%s: %.1f /day", pn[q], rate[q]), "l"); lg->AddEntry((TObject*)0, Form("#mu = %.3f #pm %.3f MeV, #sigma = %.2f MeV", gd[q]->GetParameter(1), gd[q]->GetParError(1), gd[q]->GetParameter(2)), ""); }
      lg->AddEntry((TObject*)0, Form("peak ratio P2 / P1 = %.3f #pm %.3f", gd[2]->GetParameter(1) / gd[1]->GetParameter(1), gd[2]->GetParameter(1) / gd[1]->GetParameter(1) * std::hypot(gd[2]->GetParError(1) / gd[2]->GetParameter(1), gd[1]->GetParError(1) / gd[1]->GetParameter(1))), ""); lg->Draw(); gPad->RedrawAxis(); }
    c1->cd(5); pad(); ym = 0; for (int q = 1; q < 3; q++) { hEp[q]->Scale(1. / hEp[q]->Integral()); ym = std::max(ym, hEp[q]->GetMaximum()); }
    for (int q = 1; q < 3; q++) { ax(hEp[q]); style(hEp[q], pc[q]); hEp[q]->SetTitle(";Prompt energy [MeV];Normalized (Candidate #minus 0.98 acci) / 0.2 MeV"); hEp[q]->SetMinimum(0); hEp[q]->SetMaximum(ym * 1.6); hEp[q]->Draw(q == 1 ? "HIST E" : "HIST E SAME"); }
    for (double x : {1.9, 2.6}) { TLine* l = new TLine(x, 0, x, ym * 1.1); l->SetLineStyle(3); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw(); }
    { TLegend* lg = leg(0.30, 0.70, 0.97, 0.94, 0.034); lg->SetHeader("n-H bump = net fraction in 1.9-2.6 MeV");
      for (int q = 1; q < 3; q++) lg->AddEntry(hEp[q], Form("%s: %.1f #pm %.1f %%", pn[q], 100 * nH[q], 100 * nHe[q]), "l"); lg->Draw(); gPad->RedrawAxis(); }
    // (f): Q_A and Q_B of the net delayed: the B ceiling
    c1->cd(6); pad();
    TH1D* hQ[2]; for (int k = 0; k < 2; k++) hQ[k] = net(Form("hQ%d", k), 50, 0, 5000, [](const APPair&) { return true; }, [&, k](const APPair& p) { return (k ? (1 + p.A[1]) : (1 - p.A[1])) / 2 * MeVToNpe(p.E[1]); });
    ym = std::max(hQ[0]->GetMaximum(), hQ[1]->GetMaximum());
    for (int k = 0; k < 2; k++) { ax(hQ[k]); style(hQ[k], k ? kRed + 1 : kAzure + 2); hQ[k]->SetTitle(";Delayed charge per PMT [NPE];(Candidate #minus 0.98 acci) / 100 NPE"); hQ[k]->SetMinimum(0); hQ[k]->SetMaximum(ym * 1.6); hQ[k]->Draw(k ? "HIST E SAME" : "HIST E"); }
    { TLine* l = new TLine(qbMax, 0, qbMax, ym * 1.1); l->SetLineStyle(2); l->SetLineWidth(2); l->SetLineColor(kRed + 1); l->Draw();
      TLegend* lg = leg(0.17, 0.72, 0.97, 0.94, 0.034); lg->AddEntry(hQ[0], Form("Q_{A} (99%% at %.0f NPE)", qaMax), "l"); lg->AddEntry(hQ[1], Form("Q_{B} (99%% at %.0f NPE)", qbMax), "l"); lg->AddEntry(l, "Q_{B} ceiling (saturated B tagged as muon)", "l"); lg->Draw(); gPad->RedrawAxis(); }
    { TString svg = "results/ibd_background/AsymPopulations_nGd_p1.svg"; c1->Print(svg, "svg"); gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", svg.Data())); svgs += " " + svg; }

    // ---------- page 2 ----------
    TCanvas* c2 = new TCanvas("cAP2", "", 2100, 1400); c2->Divide(3, 2, 0.004, 0.004);
    // (a), (b): dT per population, fast (26 us) + slow (183 us) with both taus fixed, normalised in [2, 100] us
    const double tf = 26, ts = 183; double fslow[3], fslowE[3];
    auto norm = [](double tau) { return tau * (std::exp(-DT_MIN_US / tau) - std::exp(-DT_MAX_US / tau)); };
    TF1* fdt[3]; TH1D* hDt[3];
    for (int q = 1; q < 3; q++) {
        c2->cd(q); pad();
        hDt[q] = net(Form("hDt%d", q), 14, 2, 100, [&, q](const APPair& p) { return pop(p) == q; }, [](const APPair& p) { return p.dt; });
        fdt[q] = new TF1(Form("fdt%d", q), [&](double* x, double* p) { return p[0] * 7 * ((1 - p[1]) * std::exp(-x[0] / tf) / norm(tf) + p[1] * std::exp(-x[0] / ts) / norm(ts)); }, 2, 100, 2);
        fdt[q]->SetParameters(hDt[q]->Integral(), 0.3); fdt[q]->SetParLimits(1, 0, 1); hDt[q]->Fit(fdt[q], "QN0", "", 2, 100); fslow[q] = fdt[q]->GetParameter(1); fslowE[q] = fdt[q]->GetParError(1);
        ax(hDt[q]); style(hDt[q], pc[q]); hDt[q]->SetTitle(";#DeltaT (prompt #minus delayed) [#mus];(Candidate #minus 0.98 acci) / 7 #mus"); hDt[q]->SetMinimum(0); hDt[q]->SetMaximum(hDt[q]->GetMaximum() * 1.6); hDt[q]->Draw("HIST E");
        fdt[q]->SetLineColor(kBlack); fdt[q]->SetLineWidth(2); fdt[q]->Draw("SAME");
        TF1* ff = new TF1(Form("ff%d", q), [&](double* x, double* p) { return p[0] * 7 * (1 - p[1]) * std::exp(-x[0] / tf) / norm(tf); }, 2, 100, 2); ff->SetParameters(fdt[q]->GetParameter(0), fslow[q]); ff->SetLineColor(kGreen + 2); ff->SetLineStyle(2); ff->SetLineWidth(2); ff->Draw("SAME");
        TF1* fs = new TF1(Form("fs%d", q), [&](double* x, double* p) { return p[0] * 7 * p[1] * std::exp(-x[0] / ts) / norm(ts); }, 2, 100, 2); fs->SetParameters(fdt[q]->GetParameter(0), fslow[q]); fs->SetLineColor(kOrange + 7); fs->SetLineStyle(2); fs->SetLineWidth(2); fs->Draw("SAME");
        TLegend* lg = leg(0.40, 0.66, 0.97, 0.94, 0.036); lg->SetHeader(pn[q]); lg->AddEntry(hDt[q], Form("net %.0f events", hDt[q]->Integral()), "l");
        lg->AddEntry(fdt[q], Form("fit, #chi^{2}/ndf = %.1f/%d", fdt[q]->GetChisquare(), fdt[q]->GetNDF()), "l"); lg->AddEntry(ff, "#tau = 26 #mus (fixed)", "l"); lg->AddEntry(fs, Form("#tau = 183 #mus (fixed): %.1f #pm %.1f %%", 100 * fslow[q], 100 * fslowE[q]), "l"); lg->Draw(); gPad->RedrawAxis();
    }
    // (c), (d): prompt f80B (1.2-3 MeV) per population, fraction above the same-population accidental 90 % quantile; delayed 6-10 MeV as control
    double psd[3][2], psdE[3][2], q90[3][2]; TH1D* hF[3][2]; TH1D* hFa[3][2];
    for (int q = 1; q < 3; q++) for (int s = 0; s < 2; s++) {
        auto sel = [&, q, s](const APPair& p) { return pop(p) == q && (s ? inD(p, 6, 10) : (p.E[0] >= 1.2 && p.E[0] < 3)); };
        std::vector<double> xa; for (auto& p : v) if (p.acci && sel(p)) xa.push_back(p.f80B[s]); std::sort(xa.begin(), xa.end()); q90[q][s] = xa[(size_t)(0.9 * xa.size())];
        double nc = 0, na = 0, ncA = 0, naA = 0; for (auto& p : v) if (sel(p)) { bool ab = p.f80B[s] > q90[q][s]; if (p.acci) { na++; naA += ab; } else { nc++; ncA += ab; } }
        double nnet = nc - sc * na, nab = ncA - sc * naA; psd[q][s] = nab / nnet; psdE[q][s] = std::sqrt(ncA + sc * sc * naA) / nnet;
        hF[q][s] = net(Form("hF%d%d", q, s), 40, 0, 0.4, sel, [s](const APPair& p) { return (double)p.f80B[s]; }, &hFa[q][s]);
        printf("PSD %s %s: q90(acci) %.4f, acci %.0f, net %.1f, net above %.1f%% +- %.1f%%\n", pn[q], s ? "delayed 6-10" : "prompt 1.2-3", q90[q][s], na, nnet, 100 * psd[q][s], 100 * psdE[q][s]);
    }
    for (int q = 1; q < 3; q++) { c2->cd(q + 2); pad(); TH1D* hn = hF[q][0]; TH1D* ha = hFa[q][0];
        ax(hn); style(hn, pc[q]); hn->SetTitle(";Prompt f80B (PMT B tail fraction, 1.2-3 MeV);Events / 0.01"); hn->SetMinimum(0); hn->SetMaximum(std::max(hn->GetMaximum(), ha->GetMaximum()) * 1.9); hn->Draw("HIST E");
        ha->SetFillColorAlpha(kGray + 1, 0.35); ha->SetLineColor(kGray + 2); ha->SetLineWidth(1); ha->Draw("HIST SAME"); hn->Draw("HIST E SAME");
        TLine* l = new TLine(q90[q][0], 0, q90[q][0], hn->GetMaximum() * 0.6); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
        TLegend* lg = leg(0.32, 0.64, 0.97, 0.94, 0.029); lg->SetHeader(pn[q]); lg->AddEntry(hn, "candidate #minus 0.98 acci", "l"); lg->AddEntry(ha, "accidental #times 0.98", "f");
        lg->AddEntry(l, Form("acci 90%% quantile (%.3f)", q90[q][0]), "l"); lg->AddEntry((TObject*)0, Form("net above: %.1f #pm %.1f %% (acci 10 %%)", 100 * psd[q][0], 100 * psdE[q][0]), "");
        lg->AddEntry((TObject*)0, Form("delayed 6-10 control: %.1f #pm %.1f %%", 100 * psd[q][1], 100 * psdE[q][1]), ""); lg->Draw(); gPad->RedrawAxis(); }
    // (e): |A_p - A_d| per population (unit area)
    c2->cd(5); pad(); TH1D* hDA[3]; double mDA[3], mDAe[3], sDA[3];
    for (int q = 1; q < 3; q++) { hDA[q] = net(Form("hDA%d", q), 30, 0, 0.6, [&, q](const APPair& p) { return pop(p) == q; }, [](const APPair& p) { return std::fabs((double)p.A[0] - p.A[1]); });
        mDA[q] = hDA[q]->GetMean(); mDAe[q] = hDA[q]->GetMeanError(); sDA[q] = hDA[q]->GetRMS(); hDA[q]->Scale(1. / hDA[q]->Integral()); }
    ym = std::max(hDA[1]->GetMaximum(), hDA[2]->GetMaximum());
    for (int q = 1; q < 3; q++) { ax(hDA[q]); style(hDA[q], pc[q]); hDA[q]->SetTitle(";|A_{p} #minus A_{d}|;Normalized (Candidate #minus 0.98 acci) / 0.02"); hDA[q]->SetMinimum(0); hDA[q]->SetMaximum(ym * 1.6); hDA[q]->Draw(q == 1 ? "HIST E" : "HIST E SAME"); }
    { TLegend* lg = leg(0.30, 0.66, 0.97, 0.94, 0.031); for (int q = 1; q < 3; q++) { lg->AddEntry(hDA[q], pn[q], "l"); lg->AddEntry((TObject*)0, Form("mean %.3f #pm %.3f, RMS %.3f", mDA[q], mDAe[q], sDA[q]), ""); } lg->Draw(); gPad->RedrawAxis(); }
    // (f): P2 fraction of the net pairs and of the accidentals per run group (delayed 7.5-9 MeV)
    c2->cd(6); pad();
    const int ng = 6; const int glo[ng] = {4237, 4241, 4280, 4313, 4340, 4353}, ghi[ng] = {4240, 4246, 4307, 4334, 4352, 4363};
    TGraphErrors* gP = new TGraphErrors(); TGraphErrors* gA = new TGraphErrors();
    for (int g = 0; g < ng; g++) { double c[2] = {0, 0}, a[2] = {0, 0}; for (auto& p : v) { if (p.run < glo[g] || p.run > ghi[g] || !inD(p, 7.5, 9) || !pop(p)) continue; int k = pop(p) - 1; (p.acci ? a : c)[k]++; }
        double n[2] = {c[0] - sc * a[0], c[1] - sc * a[1]}, fn = n[1] / (n[0] + n[1]), fa = a[1] / (a[0] + a[1]);
        double en = std::sqrt(c[1] + sc * sc * a[1]) / (n[0] + n[1]), ea = std::sqrt(fa * (1 - fa) / (a[0] + a[1]));
        gP->SetPoint(g, g + 1, fn); gP->SetPointError(g, 0, en); gA->SetPoint(g, g + 1, fa); gA->SetPointError(g, 0, ea);
        printf("runs %d-%d: net P1 %.0f P2 %.0f  P2 frac net %.3f +- %.3f | acci P2 frac %.3f +- %.3f\n", glo[g], ghi[g], n[0], n[1], fn, en, fa, ea); }
    TH1D* fr0 = new TH1D("fr0", ";Run group;P2 fraction (delayed 7.5-9 MeV)", ng, 0.5, ng + 0.5); for (int g = 0; g < ng; g++) fr0->GetXaxis()->SetBinLabel(g + 1, Form("%d-%d", glo[g], ghi[g]));
    ax(fr0); fr0->GetXaxis()->SetLabelSize(0.04); fr0->SetMinimum(0); fr0->SetMaximum(0.8); fr0->Draw();
    gP->SetMarkerStyle(20); gP->SetMarkerSize(1.4); gP->SetLineWidth(2); gP->SetMarkerColor(kRed + 1); gP->SetLineColor(kRed + 1); gP->Draw("P SAME");
    gA->SetMarkerStyle(24); gA->SetMarkerSize(1.4); gA->SetLineWidth(2); gA->SetMarkerColor(kGray + 2); gA->SetLineColor(kGray + 2); gA->Draw("P SAME");
    { TLegend* lg = leg(0.17, 0.76, 0.80, 0.94, 0.036); lg->AddEntry(gP, "candidate #minus 0.98 acci", "p"); lg->AddEntry(gA, "accidental (singles)", "p"); lg->Draw(); gPad->RedrawAxis(); }
    { TString svg = "results/ibd_background/AsymPopulations_nGd_p2.svg"; c2->Print(svg, "svg"); gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", svg.Data())); svgs += " " + svg; }
    gSystem->Exec(Form("rsvg-convert -f pdf -o results/ibd_background/AsymPopulations_nGd.pdf%s && rm -f%s", svgs.Data(), svgs.Data()));

    // ---------- summary ----------
    // n-Gd peak vs delayed A: energy scale along the axis
    printf("\nn-Gd peak (Gaussian 7-9.5 MeV) vs delayed A:\n");
    for (double a0 = -0.3; a0 < 0.3 - 1e-6; a0 += 0.1) { TH1D* h = net("tmpE", 20, 6, 10, [&, a0](const APPair& p) { return p.A[1] >= a0 && p.A[1] < a0 + 0.1; }, [](const APPair& p) { return (double)p.E[1]; });
        TF1 g("tg", "gaus", 7, 9.5); g.SetParameters(h->GetMaximum(), 8, 0.5); g.SetParLimits(1, 7, 9.5); g.SetParLimits(2, 0.2, 1.5); h->Fit(&g, "QN0", "", 7, 9.5); printf("  A_d [%+.1f, %+.1f): net %6.0f  peak %.3f +- %.3f  sigma %.3f\n", a0, a0 + 0.1, h->Integral(), g.GetParameter(1), g.GetParError(1), g.GetParameter(2)); delete h; }
    printf("\nnet <A_p> vs delayed A (delayed 7.5-9 MeV): does the prompt follow the delayed position?\n");
    for (double a0 = -0.3; a0 < 0.3 - 1e-6; a0 += 0.1) { TH1D* h = net("tmpA", 60, -0.6, 0.6, [&, a0](const APPair& p) { return inD(p, 7.5, 9) && p.A[1] >= a0 && p.A[1] < a0 + 0.1; }, [](const APPair& p) { return (double)p.A[0]; });
        printf("  A_d [%+.1f, %+.1f): net %6.0f  <A_p> %+.3f +- %.3f  RMS %.3f\n", a0, a0 + 0.1, h->Integral(), h->GetMean(), h->GetMeanError(), h->GetRMS()); delete h; }
    printf("\n%-34s %14s %14s\n", "quantity", "P1 (A_d<0.05)", "P2 (A_d>0.08)");
    printf("%-34s %14.1f %14.1f\n", "net rate /day (delayed 6-10)", rate[1], rate[2]);
    printf("%-34s %14.1f %14.1f\n", "net events", hEd[1]->Integral(), hEd[2]->Integral());
    printf("%-34s %14s %14s\n", "n-Gd peak [MeV] (7-9.5 fit)", Form("%.3f+-%.3f", gd[1]->GetParameter(1), gd[1]->GetParError(1)), Form("%.3f+-%.3f", gd[2]->GetParameter(1), gd[2]->GetParError(1)));
    printf("%-34s %14.3f %14.3f\n", "n-Gd sigma [MeV]", gd[1]->GetParameter(2), gd[2]->GetParameter(2));
    printf("%-34s %14s %14s\n", "prompt n-H bump 1.9-2.6 [%]", Form("%.1f+-%.1f", 100 * nH[1], 100 * nHe[1]), Form("%.1f+-%.1f", 100 * nH[2], 100 * nHe[2]));
    printf("%-34s %14s %14s\n", "prompt n-H bump peak [MeV]", Form("%.3f+-%.3f", gnH[1]->GetParameter(1), gnH[1]->GetParError(1)), Form("%.3f+-%.3f", gnH[2]->GetParameter(1), gnH[2]->GetParError(1)));
    printf("%-34s %14s %14s\n", "prompt n-H bump sigma [MeV]", Form("%.3f", gnH[1]->GetParameter(2)), Form("%.3f", gnH[2]->GetParameter(2)));
    printf("%-34s %14s %14s\n", "prompt 1.2-1.6 MeV fraction [%]", Form("%.1f+-%.1f", 100 * loP[1], 100 * loPe[1]), Form("%.1f+-%.1f", 100 * loP[2], 100 * loPe[2]));
    printf("%-34s %14s %14s\n", "dT slow (183 us) fraction [%]", Form("%.1f+-%.1f", 100 * fslow[1], 100 * fslowE[1]), Form("%.1f+-%.1f", 100 * fslow[2], 100 * fslowE[2]));
    printf("%-34s %14s %14s\n", "dT fit chi2/ndf", Form("%.1f/%d", fdt[1]->GetChisquare(), fdt[1]->GetNDF()), Form("%.1f/%d", fdt[2]->GetChisquare(), fdt[2]->GetNDF()));
    printf("%-34s %14s %14s\n", "prompt f80B > acci q90 [%]", Form("%.1f+-%.1f", 100 * psd[1][0], 100 * psdE[1][0]), Form("%.1f+-%.1f", 100 * psd[2][0], 100 * psdE[2][0]));
    printf("%-34s %14s %14s\n", "delayed f80B > acci q90 [%]", Form("%.1f+-%.1f", 100 * psd[1][1], 100 * psdE[1][1]), Form("%.1f+-%.1f", 100 * psd[2][1], 100 * psdE[2][1]));
    printf("%-34s %14s %14s\n", "<|A_p - A_d|> (RMS)", Form("%.3f (%.3f)", mDA[1], sDA[1]), Form("%.3f (%.3f)", mDA[2], sDA[2]));
    printf("%-34s %14.0f %14.0f NPE (99%% of delayed candidates)\n", "Q_A / Q_B ceiling", qaMax, qbMax);
    // 2025 source scan (results/misc/calibration/source_position_scan_2025.md): PMT A at +X, B at -X, target +-60 cm;
    // dA/dx = -0.004 /cm (n-Gd, +-23 cm), -0.005 to -0.007 /cm (gammas); centre taken at A = 0 for the IBD runs (B/A = 1.0)
    const double sGd = -0.004, sG[2] = {-0.005, -0.007};
    printf("\nPositions from the 2025 scan slopes (centre at A = 0 assumed, slopes from the pre-HV-cycle state):\n");
    for (int k = 0; k < 2; k++) for (int j = 0; j < 2; j++) { double mu = f2g[k]->GetParameter(j ? 4 : 1), sg = f2g[k]->GetParameter(j ? 5 : 2);
        if (!k) printf("  delayed P%d: mu %+.3f -> x = %+.0f cm, sigma %.3f -> +-%.0f cm\n", j + 1, mu, mu / sGd, sg, sg / -sGd);
        else printf("  prompt  P%d: mu %+.3f -> x = %+.0f to %+.0f cm, sigma %.3f -> +-%.0f to %.0f cm\n", j + 1, mu, mu / sG[0], mu / sG[1], sg, sg / -sG[1], sg / -sG[0]); }
    printf("  Q_B ceiling at delayed 7.5 / 8 / 9 MeV: A = %+.2f / %+.2f / %+.2f -> x = %+.0f / %+.0f / %+.0f cm\n", edge->Eval(7.5), edge->Eval(8), edge->Eval(9), edge->Eval(7.5) / sGd, edge->Eval(8) / sGd, edge->Eval(9) / sGd);
}

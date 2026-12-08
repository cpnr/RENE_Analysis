// PositionMap.C
//   Charge asymmetry mapped to position along the PMT axis: x = -L ln(r / r0), r = Q_B / Q_A = (1 + A) / (1 - A), L = 127 cm
//   (acrylic Cf X-scan), r0 = 1 (x > 0 = PMT A side). Alternative centre r0 = exp(13/127), i.e. x' = x + 13 cm.
//   Pairs: AsymCheck trees (n-Gd step4 cuts, delayed 3-12 MeV; candidates and [1000,1100) us accidentals x 0.98).
//   Singles: Step2 of a few IBD runs, 150 us veto, 1.2-3 and 6-10 MeV.
//   PMT B clip boundary: A_max(E) = 2 Q_B^max / Q(E) - 1 with Q_B^max = 3100 NPE.
//
// Usage:   root -l -b -q 'PMT/PositionMap.C+("asymdir")'
// Output:  results/ibd_background/PositionMap_nGd.pdf

#include <cstdio>
#include <cmath>
#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const double L = 127, X0ALT = 13, QBMAX = 3100;
static double xOf(double qa, double qb) { return -L * log(qb / qa); }
static double xClip(double E) { double a = 2 * QBMAX / MeVToNpe(E) - 1; return a >= 1 ? -1e9 : -L * log((1 + a) / (1 - a)); }

void PositionMap(TString asymDir = ".") {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    const int NX = 100; const double XL = -200, XH = 200;   // 4 cm bins
    // pairs: [0] net delayed 7.5-9, [1] net prompt (delayed 6-10), [2] acci delayed 7.5-9, [3] acci prompt (delayed 6-10)
    TH1D* hp[4]; const char* pn[4] = {"net delayed (7.5-9 MeV)", "net prompt", "accidental delayed (7.5-9 MeV)", "accidental prompt"};
    for (int k = 0; k < 4; k++) { hp[k] = new TH1D(Form("hp%d", k), "", NX, XL, XH); hp[k]->Sumw2(); }
    TChain c("T"); c.Add(asymDir + "/asym_Run*.root");
    Int_t acci; Double_t qaP, qbP, qaD, qbD;
    c.SetBranchAddress("acci", &acci); c.SetBranchAddress("qaP", &qaP); c.SetBranchAddress("qbP", &qbP); c.SetBranchAddress("qaD", &qaD); c.SetBranchAddress("qbD", &qbD);
    for (Long64_t i = 0; i < c.GetEntries(); i++) {
        c.GetEntry(i); if (qaP <= 0 || qbP <= 0 || qaD <= 0 || qbD <= 0) continue;
        double eD = NpeToMeV(qaD + qbD); if (eD < 6 || eD > 10) continue;
        double w = acci ? -0.98 : 1.0, xd = xOf(qaD, qbD), xp = xOf(qaP, qbP);
        if (eD >= 7.5 && eD < 9) { hp[0]->Fill(xd, w); if (acci) hp[2]->Fill(xd); }
        hp[1]->Fill(xp, w); if (acci) hp[3]->Fill(xp);
    }
    // singles from a few IBD runs
    TH1D* hs[2]; const char* sn[2] = {"singles 1.2-3 MeV", "singles 6-10 MeV"};
    for (int k = 0; k < 2; k++) { hs[k] = new TH1D(Form("hs%d", k), "", NX, XL, XH); hs[k]->Sumw2(); }
    for (int run : {4331, 4332, 4333, 4350, 4351, 4352}) {
        char rs[16]; sprintf(rs, "%06d", run);
        TChain* t = OpenStep2Clean(rs, MUON_VETO_US); if (!t || !t->GetBranch("q0")) continue;
        Double_t dmu = -1; Float_t q0, q1; t->SetBranchStatus("*", 0); for (const char* b : {"q0", "q1", "dt_mu"}) t->SetBranchStatus(b, 1);
        t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("dt_mu", &dmu);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i);
            if (dmu >= 0 && dmu < MUON_VETO_US) continue; if (q0 <= 0 || q1 <= 0) continue;
            double E = NpeToMeV(q0 + q1), x = xOf(q0, q1);
            if (E >= 1.2 && E < 3) hs[0]->Fill(x); else if (E >= 6 && E <= 10) hs[1]->Fill(x); }
        delete t;
    }
    // numbers: end-to-end ratios in +-60 cm, for r0 = 1 and the shifted centre
    auto I = [](TH1D* h, double a, double b) { return h->Integral(h->FindBin(a + 1e-6), h->FindBin(b - 1e-6)); };
    printf("PMT B clip boundary (Q_B max %.0f NPE): x_clip = %.0f cm at 7.5 MeV, %.0f at 8.25, %.0f at 9; %.0f at 6, %.0f at 10\n", QBMAX, xClip(7.5), xClip(8.25), xClip(9), xClip(6), xClip(10));
    printf("%-34s %9s  %24s  %24s\n", "sample", "N", "r0=1: [30,60]/[-60,-30]", "x0=+13: [30,60]/[-60,-30]");
    std::vector<std::pair<const char*, TH1D*>> all = {{pn[0], hp[0]}, {pn[1], hp[1]}, {pn[2], hp[2]}, {pn[3], hp[3]}, {sn[0], hs[0]}, {sn[1], hs[1]}};
    for (auto& [n, h] : all) {
        double a = I(h, 30, 60), b = I(h, -60, -30), a2 = I(h, 30 + X0ALT, 60 + X0ALT), b2 = I(h, -60 + X0ALT, -30 + X0ALT);
        double ea = sqrt(a / std::max(1.0, b) * (1 / std::max(1.0, a) + 1 / std::max(1.0, b)));
        printf("%-34s %9.0f  %10.2f (+-%.2f)  %20.2f;  [0,60]/[-60,0]: %.2f / %.2f\n", n, h->Integral(), a / b, ea, a2 / b2,
               I(h, 0, 60) / I(h, -60, 0), I(h, X0ALT, 60 + X0ALT) / I(h, -60 + X0ALT, X0ALT));
    }
    // figure: per-cm distributions at unit area; top pairs, bottom singles; clip boundary for 7.5-9 MeV
    TCanvas* cv = new TCanvas("cPM", "", 1800, 1000); cv->Divide(2, 2, 0.003, 0.003);
    auto pad = [] { gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    auto drawSet = [&](std::vector<TH1D*> hh, std::vector<const char*> nn, std::vector<int> col, double clipLo, double clipHi) {
        double ym = 0; for (auto* h : hh) { h->Scale(1. / h->Integral(), "width"); ym = std::max(ym, h->GetMaximum()); }
        TLegend* lg = new TLegend(0.15, 0.80, 0.70, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        for (size_t k = 0; k < hh.size(); k++) { hh[k]->SetLineColor(col[k]); hh[k]->SetLineWidth(2);
            if (!k) { hh[k]->GetXaxis()->SetTitle("x = #minus127 cm #times ln(Q_{B}/Q_{A})  [cm]   (+x: PMT A side)"); hh[k]->GetYaxis()->SetTitle("unit area / cm");
                hh[k]->GetXaxis()->SetRangeUser(-150, 150); hh[k]->SetMinimum(0); hh[k]->SetMaximum(ym * 1.9); hh[k]->Draw("hist e"); }
            else hh[k]->Draw("hist e same");
            lg->AddEntry(hh[k], nn[k], "l"); }
        lg->Draw();
        for (double xc : {clipLo, clipHi}) if (xc > -150) { TLine* l = new TLine(xc, 0, xc, ym * 1.25); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->SetLineWidth(2); l->Draw(); }
        for (double xc : {-60.0, 60.0}) { TLine* l = new TLine(xc, 0, xc, ym * 0.25); l->SetLineStyle(3); l->Draw(); }
    };
    for (int k = 0; k < 4; k++) hp[k]->Rebin(2);   // 8 cm bins for the pair samples
    cv->cd(1); pad(); drawSet({hp[0], hp[2]}, {pn[0], pn[2]}, {kRed + 1, kAzure + 2}, xClip(7.5), xClip(9));
    cv->cd(2); pad(); drawSet({hp[1], hp[3]}, {pn[1], pn[3]}, {kRed + 1, kAzure + 2}, -1e9, -1e9);
    cv->cd(3); pad(); drawSet({hs[1]}, {"singles 6-10 MeV (runs 4331-33, 4350-52)"}, {kBlack}, xClip(6), xClip(10));
    cv->cd(4); pad(); drawSet({hs[0]}, {"singles 1.2-3 MeV (runs 4331-33, 4350-52)"}, {kBlack}, -1e9, -1e9);
    TString svg = "results/ibd_background/PositionMap_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PositionMap_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/PositionMap_nGd.pdf  (dashed: PMT B clip boundary for the energy range; dotted: +-60 cm)\n");
}

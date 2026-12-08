#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// Position (charge asymmetry A = (Q_B - Q_A) / (Q_A + Q_B)) of nGd IBD pairs vs delayed energy.
// DelayedBandPosRun(run) -> results/misc/delayed_band_pos/dbp_<run>.root (delayed E vs delayed A, delayed E vs prompt A; candidates and accidentals)
// DelayedBandPosDraw() -> results/ibd_background/DelayedBandPos_nGd.pdf
static const char* DBP_DIR = "results/misc/delayed_band_pos/";

void DelayedBandPosRun(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); TFile f4(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, run));
    if (f2.IsZombie() || f4.IsZombie()) { printf("missing %d\n", run); return; }
    struct S { double t; float q0, q1; }; std::vector<S> sg;
    TTree* t = (TTree*)f2.Get("T_Event"); Double_t tu; Float_t q0, q1;
    t->SetBranchStatus("*", 0); for (auto b : {"t_us", "q0", "q1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    const double thr = MeVToNpe(1.0);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (std::max(0.f, q0) + std::max(0.f, q1) > thr) sg.push_back({tu, q0, q1}); }
    std::sort(sg.begin(), sg.end(), [](const S& x, const S& y) { return x.t < y.t; });
    auto find = [&](double tt) -> const S* { auto it = std::lower_bound(sg.begin(), sg.end(), tt, [](const S& x, double v) { return x.t < v; });
        return (it != sg.end() && std::fabs(it->t - tt) < 1e-3) ? &*it : nullptr; };
    auto asym = [](const S* s) { double a = std::max(0.f, s->q0), b = std::max(0.f, s->q1); return (b - a) / (a + b); };
    TH2D *hD[2], *hP[2];
    for (int o = 0; o < 2; o++) { hD[o] = new TH2D(Form("hD%d", o), "", 40, 6, 10, 40, -1, 1); hP[o] = new TH2D(Form("hP%d", o), "", 40, 6, 10, 40, -1, 1); }
    long miss = 0;
    for (int o = 0; o < 2; o++) {
        TTree* tp = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i++) { tp->GetEntry(i);
            const S *sp = find(p._s1_abs_time), *sd = find(p._s2_abs_time); if (!sp || !sd) { miss++; continue; }
            double ed = NpeToMeV(p._s2_energy); hD[o]->Fill(ed, asym(sd)); hP[o]->Fill(ed, asym(sp)); }
    }
    TFile fo(Form("%sdbp_%d.root", DBP_DIR, run), "RECREATE"); for (int o = 0; o < 2; o++) { hD[o]->Write(); hP[o]->Write(); }
    printf("[DelayedBandPosRun] %d pair members not found %ld\n", run, miss);
}

template <class T> static void dbpAdd(T*& h, TFile& f, const char* n) { T* g = (T*)f.Get(n); if (!h) h = (T*)g->Clone(); else h->Add(g); }

void DelayedBandPosDraw(double days = 102.05, bool norm = false) {   // norm = false: event counts, true: unit area
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH2D *hD[2] = {nullptr}, *hP[2] = {nullptr}; int nr = 0;
    for (int r = 4237; r <= 4369; r++) { TFile f(Form("%sdbp_%d.root", DBP_DIR, r)); if (f.IsZombie()) continue; nr++;
        for (int o = 0; o < 2; o++) { dbpAdd(hD[o], f, Form("hD%d", o)); dbpAdd(hP[o], f, Form("hP%d", o)); } }
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TH2D* nD = (TH2D*)hD[0]->Clone("nD"); nD->Sumw2(); nD->Add(hD[1], -sc);
    TH2D* nP = (TH2D*)hP[0]->Clone("nP"); nP->Sumw2(); nP->Add(hP[1], -sc);
    auto band = [](TH2D* h, double lo, double hi, const char* n) { return h->ProjectionY(n, h->GetXaxis()->FindBin(lo + 1e-6), h->GetXaxis()->FindBin(hi - 1e-6), "e"); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    const double lo[2] = {6.0, 7.5}, hi[2] = {7.5, 9.0}; int col[2] = {kOrange + 7, kAzure + 2};
    TCanvas* cv = new TCanvas("cDBP", "", 2100, 700); cv->Divide(3, 1, 0.004, 0.004);
    auto pad = [] { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    // (a) delayed position, (b) prompt position: per band, area normalised
    TH1D* bD[2]; TH1D* bP[2];
    for (int pnl = 0; pnl < 2; pnl++) {
        cv->cd(pnl + 1); pad();
        TLegend* lg = new TLegend(0.18, 0.80, 0.80, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
        double ymax = 0; TH1D** b = pnl ? bP : bD;
        for (int k = 0; k < 2; k++) { b[k] = band(pnl ? nP : nD, lo[k], hi[k], Form("b%d%d", pnl, k)); if (norm) b[k]->Scale(1. / b[k]->Integral()); ymax = std::max(ymax, b[k]->GetMaximum() + b[k]->GetBinError(b[k]->GetMaximumBin())); }
        for (int k = 0; k < 2; k++) { b[k]->SetLineColor(col[k]); b[k]->SetMarkerColor(col[k]); b[k]->SetLineWidth(2);
            if (!k) { ax(b[k]); b[k]->SetTitle(Form(";%s (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});%s(Candidate #minus Acci) %s/ 0.05", pnl ? "Prompt" : "Delayed", norm ? "Normalized " : "", norm ? "" : "events "));
                b[k]->SetMinimum(0); b[k]->SetMaximum(ymax * 1.45); b[k]->Draw("HIST E"); } else b[k]->Draw("HIST E SAME");
            lg->AddEntry(b[k], Form("delayed %.1f-%.1f MeV", lo[k], hi[k]), "l"); }
        lg->Draw(); gPad->RedrawAxis();
    }
    // (c) delayed energy spectrum in delayed-position bins
    cv->cd(3); pad();
    const double ab[4] = {-1, -0.3, 0.3, 1}; int ca[3] = {kRed + 1, kBlack, kGreen + 2}; const char* an[3] = {"PMT A side (A < #minus0.3)", "Center (|A| < 0.3)", "PMT B side (A > 0.3)"};
    TLegend* lc = new TLegend(0.45, 0.76, 0.96, 0.94); lc->SetBorderSize(0); lc->SetFillStyle(0); lc->SetTextSize(0.042);
    TH1D* eA[3]; double ym = 0;
    for (int k = 0; k < 3; k++) { eA[k] = nD->ProjectionX(Form("eA%d", k), nD->GetYaxis()->FindBin(ab[k] + 1e-6), nD->GetYaxis()->FindBin(ab[k + 1] - 1e-6), "e"); eA[k]->Rebin(2); if (norm) eA[k]->Scale(1. / eA[k]->Integral()); ym = std::max(ym, eA[k]->GetMaximum() + eA[k]->GetBinError(eA[k]->GetMaximumBin())); }
    // edges as filled histograms, center as a black line drawn last
    for (int k : {0, 2, 1}) { eA[k]->SetLineColor(ca[k]); eA[k]->SetMarkerColor(ca[k]); eA[k]->SetLineWidth(2); if (k != 1) eA[k]->SetFillColorAlpha(ca[k], 0.35);
        if (!k) { ax(eA[k]); eA[k]->SetTitle(norm ? ";Delayed energy [MeV];Normalized (Candidate #minus Acci) / 0.2 MeV" : ";Delayed energy [MeV];(Candidate #minus Acci) events / 0.2 MeV"); eA[k]->SetMinimum(0); eA[k]->SetMaximum(ym * 1.45); eA[k]->Draw("HIST E"); } else eA[k]->Draw("HIST E SAME"); }
    for (int k = 0; k < 3; k++) lc->AddEntry(eA[k], an[k], k == 1 ? "l" : "f");
    lc->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/DelayedBandPos_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/DelayedBandPos_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    // numbers
    printf("%d runs, %.1f d\n", nr, days);
    for (int k = 0; k < 2; k++) { auto f = [&](TH1D* h, double a, double b) { return h->Integral(h->FindBin(a + 1e-6), h->FindBin(b - 1e-6)); };
        printf("delayed %.1f-%.1f: net %.1f /d | delayed A mean %.3f rms %.3f, |A|>0.3 %.3f | prompt A mean %.3f rms %.3f, |A|>0.3 %.3f\n", lo[k], hi[k],
               band(nD, lo[k], hi[k], "tmp")->Integral() / days * 1.0 + 0 * sc, bD[k]->GetMean(), bD[k]->GetRMS(), (f(bD[k], -1, -0.3) + f(bD[k], 0.3, 1)) / bD[k]->Integral(),
               bP[k]->GetMean(), bP[k]->GetRMS(), (f(bP[k], -1, -0.3) + f(bP[k], 0.3, 1)) / bP[k]->Integral()); }
    for (int k = 0; k < 3; k++) { TH1D* h = eA[k]; int b0 = h->FindBin(6 + 1e-6), b1 = h->FindBin(7.5 - 1e-6), b2 = h->FindBin(9 - 1e-6);
        double wsum = 0, w = 0; for (int b = h->FindBin(7.5 + 1e-6); b <= b2; b++) { wsum += h->GetBinContent(b) * h->GetBinCenter(b); w += h->GetBinContent(b); }
        TH1D* raw = nD->ProjectionX(Form("r%d", k), nD->GetYaxis()->FindBin(ab[k] + 1e-6), nD->GetYaxis()->FindBin(ab[k + 1] - 1e-6), "e");
        printf("%-28s net %.1f /d | frac 6-7.5 %.3f | mean E in 7.5-9 %.3f MeV\n", an[k], raw->Integral() / days, h->Integral(b0, b1) / h->Integral(b0, b2), wsum / w); }
}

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

// Do weak (non-saturating) PMT B flashes enter the IBD sample? A = (q_B - q_A) / (q_A + q_B); saturated flashers sit at A = +0.69.
// FlasherIBDRun(run): singles A vs E (outside the 150 us muon veto) and prompt/delayed A of nGd candidates and accidentals,
// written to results/misc/flasher_ibd/fi_<run>.root. FlasherIBDDraw(): sums all runs and draws results/ibd_background/FlasherIBD.pdf.
static const char* FI_DIR = "results/misc/flasher_ibd/";

void FlasherIBDRun(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); TFile f4(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, run));
    if (f2.IsZombie() || f4.IsZombie()) { printf("missing %d\n", run); return; }
    TH2D* hS = new TH2D("hS", ";E [MeV];A", 60, 0, 12, 100, -1, 1);
    TH1D *hP[2], *hD[2]; TH2D* hPE[2];
    for (int o = 0; o < 2; o++) { hP[o] = new TH1D(Form("hP%d", o), "", 40, -1, 1); hD[o] = new TH1D(Form("hD%d", o), "", 40, -1, 1); hPE[o] = new TH2D(Form("hPE%d", o), "", 44, 1.2, 10, 40, -1, 1); }
    struct S { double t; float q0, q1; }; std::vector<S> sg;
    TTree* t = (TTree*)f2.Get("T_Event"); Double_t tu, dm; Float_t q0, q1;
    t->SetBranchStatus("*", 0); for (auto b : {"t_us", "dt_mu", "q0", "q1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dm); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    const double thr = MeVToNpe(1.0);
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i); if (q0 < 5 && q1 < 5) continue;
        double a = std::max(0.f, q0), b = std::max(0.f, q1), pe = a + b; if (pe <= thr) continue;
        sg.push_back({tu, q0, q1});
        if (!(dm >= 0 && dm < MUON_VETO_US)) hS->Fill(NpeToMeV(pe), (b - a) / pe);
    }
    std::sort(sg.begin(), sg.end(), [](const S& x, const S& y) { return x.t < y.t; });
    auto find = [&](double tt) -> const S* { auto it = std::lower_bound(sg.begin(), sg.end(), tt, [](const S& x, double v) { return x.t < v; });
        return (it != sg.end() && std::fabs(it->t - tt) < 1e-3) ? &*it : nullptr; };
    auto asym = [](const S* s) { double a = std::max(0.f, s->q0), b = std::max(0.f, s->q1); return (b - a) / (a + b); };
    long miss = 0;
    for (int o = 0; o < 2; o++) {
        TTree* tp = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i++) { tp->GetEntry(i);
            const S *sp = find(p._s1_abs_time), *sd = find(p._s2_abs_time); if (!sp || !sd) { miss++; continue; }
            hP[o]->Fill(asym(sp)); hD[o]->Fill(asym(sd)); hPE[o]->Fill(NpeToMeV(p._s1_energy), asym(sp)); }
    }
    TFile fo(Form("%sfi_%d.root", FI_DIR, run), "RECREATE"); hS->Write(); for (int o = 0; o < 2; o++) { hP[o]->Write(); hD[o]->Write(); hPE[o]->Write(); }
    printf("[FlasherIBDRun] %d singles %zu, pair members not found %ld\n", run, sg.size(), miss);
}

template <class T> static void fiAdd(T*& h, TFile& f, const char* n) { T* g = (T*)f.Get(n); if (!h) h = (T*)g->Clone(); else h->Add(g); }

void FlasherIBDDraw() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH2D* hS = nullptr; TH1D *hP[2] = {nullptr}, *hD[2] = {nullptr}; TH2D* hPE[2] = {nullptr}; int nr = 0;
    for (int r = 4237; r <= 4363; r++) {
        TFile f(Form("%sfi_%d.root", FI_DIR, r)); if (f.IsZombie()) continue; nr++;
        fiAdd(hS, f, "hS"); for (int o = 0; o < 2; o++) { fiAdd(hP[o], f, Form("hP%d", o)); fiAdd(hD[o], f, Form("hD%d", o)); fiAdd(hPE[o], f, Form("hPE%d", o)); }
    }
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    auto net = [&](TH1D* c, TH1D* a) { TH1D* h = (TH1D*)c->Clone(); h->Sumw2(); h->Add(a, -sc); return h; };
    TH1D *nP = net(hP[0], hP[1]), *nD = net(hD[0], hD[1]);
    TCanvas* cv = new TCanvas("cFI", "", 2100, 700); cv->Divide(3, 1, 0.004, 0.004);
    auto pad = [](double r = 0.03) { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(r); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.35); };
    // (a) singles: A vs E
    cv->cd(1); pad(0.13); gPad->SetLogz(); ax(hS); hS->SetTitle(";Energy [MeV];(Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})"); hS->GetXaxis()->SetRangeUser(1, 12); hS->Draw("COLZ");
    TLine* l = new TLine(1, 0.69, 12, 0.69); l->SetLineStyle(2); l->SetLineWidth(2); l->SetLineColor(kRed + 1); l->Draw(); gPad->RedrawAxis();
    // (b) singles: A in energy bands, area = 1
    cv->cd(2); pad(); gPad->SetLogy();
    const double eb[4] = {1.2, 3, 6, 10}; int cb[3] = {kAzure + 2, kGreen + 2, kOrange + 7}; TH1D* pb[3];
    TLegend* lb = new TLegend(0.18, 0.80, 0.70, 0.94); lb->SetBorderSize(0); lb->SetFillStyle(0); lb->SetTextSize(0.042);
    for (int k = 0; k < 3; k++) { pb[k] = hS->ProjectionY(Form("pb%d", k), hS->GetXaxis()->FindBin(eb[k] + 1e-6), hS->GetXaxis()->FindBin(eb[k + 1] - 1e-6));
        pb[k]->Scale(1. / pb[k]->Integral()); pb[k]->SetLineColor(cb[k]); pb[k]->SetLineWidth(2);
        if (!k) { ax(pb[k]); pb[k]->SetTitle(";(Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});Fraction of singles / 0.02"); pb[k]->SetMinimum(1e-6); pb[k]->SetMaximum(1); pb[k]->Draw("HIST"); } else pb[k]->Draw("HIST SAME");
        lb->AddEntry(pb[k], Form("singles %.1f-%.0f MeV", eb[k], eb[k + 1]), "l"); }
    lb->Draw(); TLine* l2 = new TLine(0.69, 1e-6, 0.69, 1e-2); l2->SetLineStyle(2); l2->SetLineWidth(2); l2->SetLineColor(kRed + 1); l2->Draw(); gPad->RedrawAxis();
    // (c) IBD candidates: net prompt and delayed A, accidentals for shape
    cv->cd(3); pad();
    TH1D* aP = (TH1D*)hP[1]->Clone("aP"); aP->Scale(sc * nP->Integral() / std::max(1e-9, aP->Integral() * sc));
    nP->SetLineColor(kAzure + 2); nP->SetMarkerColor(kAzure + 2); nD->SetLineColor(kRed + 1); nD->SetMarkerColor(kRed + 1); aP->SetLineColor(kGray + 2); aP->SetLineStyle(2);
    for (TH1D* h : {nP, nD, aP}) h->SetLineWidth(2);
    ax(nP); nP->SetTitle(";(Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B});(Candidate #minus Acci) / 0.05");
    nP->SetMinimum(std::min(0., std::min(nP->GetMinimum(), nD->GetMinimum()) * 1.2)); nP->SetMaximum(std::max(nP->GetMaximum(), nD->GetMaximum()) * 1.45);
    nP->Draw("HIST E"); nD->Draw("HIST E SAME"); aP->Draw("HIST SAME");
    TLegend* lc = new TLegend(0.18, 0.78, 0.80, 0.94); lc->SetBorderSize(0); lc->SetFillStyle(0); lc->SetTextSize(0.042);
    lc->AddEntry(nP, "prompt (net)", "l"); lc->AddEntry(nD, "delayed (net)", "l"); lc->AddEntry(aP, "accidental prompt (scaled)", "l"); lc->Draw();
    TLine* l3 = new TLine(0.69, nP->GetMinimum(), 0.69, nP->GetMaximum() / 1.45); l3->SetLineStyle(2); l3->SetLineWidth(2); l3->SetLineColor(kRed + 1); l3->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/FlasherIBD.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/FlasherIBD.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    // numbers: fraction with A > 0.6
    auto frac = [](TH1D* h, double lo) { return h->Integral(h->FindBin(lo + 1e-6), h->GetNbinsX()) / std::max(1e-9, h->Integral()); };
    auto cnt = [](TH1D* h, double lo) { double e; double v = h->IntegralAndError(h->FindBin(lo + 1e-6), h->GetNbinsX(), e); return std::make_pair(v, e); };
    printf("%d runs\nsingles A > 0.6: 1.2-3 %.4f%%  3-6 %.4f%%  6-10 %.4f%%\n", nr, 100 * frac(pb[0], 0.6), 100 * frac(pb[1], 0.6), 100 * frac(pb[2], 0.6));
    for (double lo : {0.5, 0.6, 0.7}) { auto p = cnt(nP, lo), d = cnt(nD, lo);
        printf("A > %.1f: prompt cand %.0f acci %.0f net %.1f +- %.1f (of %.0f) | delayed cand %.0f acci %.0f net %.1f +- %.1f\n", lo, cnt(hP[0], lo).first, cnt(hP[1], lo).first, p.first, p.second, nP->Integral(), cnt(hD[0], lo).first, cnt(hD[1], lo).first, d.first, d.second); }
}

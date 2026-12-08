#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include <fstream>
#include <vector>
#include <set>
#include "../Essential/AnalysisCondition.h"

// nGd net rate vs muon veto window, and the prompt spectrum of the pairs removed between two windows
// Usage: root -l -b -q 'Veto/VetoWindowScan.C' -> results/ibd_background/VetoWindowScan_nGd.pdf
static TTree* vwTree(TFile& f, int o) { return (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); }

void VetoWindowScan(const char* runlist = "results/misc/AllRuns75_runlist.txt", double vShort = 150, double vLong = 500) {
    TH1::AddDirectory(false); SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    const std::vector<double> win = {150, 300, 500, 1000};
    TGraphErrors* g = new TGraphErrors(); double dShort = 0;
    for (double v : win) {
        double live = 0, dead = 0, c = 0, a = 0;
        for (int r : runs) { TFile f(Form("%sStep3/step4_Run%06d_nGd%s.root", SAMPLE_DIR, r, VetoTag(v).Data())); if (f.IsZombie()) { printf("missing run %d veto %.0f\n", r, v); continue; }
            live += ((TParameter<double>*)f.Get("live_sec"))->GetVal(); dead += ((TParameter<double>*)f.Get("veto_dead_sec"))->GetVal();
            c += vwTree(f, 0)->GetEntries(); a += vwTree(f, 1)->GetEntries(); }
        double d = (live - dead) / 86400; if (v == vShort) dShort = d;
        int n = g->GetN(); g->SetPoint(n, v, (c - sc * a) / d); g->SetPointError(n, 0, sqrt(c + sc * sc * a) / d);
        printf("veto %5.0f us: live %.2f d dead %.3f%% cand %.0f acci %.0f net %.2f +- %.2f /day\n", v, d, 100 * dead / live, c, a, (c - sc * a) / d, sqrt(c + sc * sc * a) / d);
    }
    // prompt spectra: short window, long window, removed
    TH1D* h[3][2]; for (int k = 0; k < 3; k++) for (int o = 0; o < 2; o++) { h[k][o] = new TH1D(Form("h%d%d", k, o), "", 44, 1.2, 10); h[k][o]->Sumw2(); }
    for (int r : runs) for (int o = 0; o < 2; o++) {
        std::set<std::pair<int, int>> keep; IBD_Pair p;
        { TFile f(Form("%sStep3/step4_Run%06d_nGd%s.root", SAMPLE_DIR, r, VetoTag(vLong).Data())); if (f.IsZombie()) continue; TTree* t = vwTree(f, o); t->SetBranchAddress("pair", &p);
          for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); keep.insert({p._s1_subrun, p._s1_evt_num}); h[1][o]->Fill(NpeToMeV(p._s1_energy)); } }
        TFile f(Form("%sStep3/step4_Run%06d_nGd%s.root", SAMPLE_DIR, r, VetoTag(vShort).Data())); if (f.IsZombie()) continue; TTree* t = vwTree(f, o); t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); double e = NpeToMeV(p._s1_energy); h[0][o]->Fill(e); if (!keep.count({p._s1_subrun, p._s1_evt_num})) h[2][o]->Fill(e); }
    }
    TH1D* net[3]; int col[3] = {kGray + 2, kRed + 1, kAzure + 2};
    for (int k = 0; k < 3; k++) { net[k] = (TH1D*)h[k][0]->Clone(Form("net%d", k)); net[k]->Add(h[k][1], -sc); net[k]->Scale(1. / dShort); net[k]->SetLineColor(col[k]); net[k]->SetLineWidth(2); }
    auto ax = [](TH1* x) { x->GetXaxis()->SetTitleSize(0.05); x->GetYaxis()->SetTitleSize(0.05); x->GetXaxis()->SetLabelSize(0.045); x->GetYaxis()->SetLabelSize(0.045); x->GetYaxis()->SetTitleOffset(1.35); };
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    TCanvas* cv = new TCanvas("cVW", "", 2400, 800); cv->Divide(3, 1, 0.004, 0.004);
    cv->cd(1); pad(); TH1D* fr = new TH1D("fr", ";Muon veto window [#mus];(Candidates #minus accidental) / day", 10, 0, 1100); ax(fr); fr->SetMinimum(40); fr->SetMaximum(50); fr->Draw("AXIS");
    g->SetMarkerStyle(20); g->SetMarkerSize(1.6); g->SetLineWidth(2); g->Draw("P SAME"); gPad->RedrawAxis();
    cv->cd(2); pad(); ax(net[0]); net[0]->SetTitle(";Prompt energy [MeV];(Candidates #minus accidental) / day / 0.2 MeV"); net[0]->SetMinimum(0); net[0]->SetMaximum(1.35 * net[0]->GetMaximum()); net[0]->Draw("HIST E"); net[1]->Draw("HIST E SAME");
    TLegend* l2 = new TLegend(0.60, 0.78, 0.94, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.045);
    l2->AddEntry(net[0], Form("%.0f #mus", vShort), "l"); l2->AddEntry(net[1], Form("%.0f #mus", vLong), "l"); l2->Draw(); gPad->RedrawAxis();
    cv->cd(3); pad(); ax(net[2]); net[2]->SetTitle(";Prompt energy [MeV];Removed / day / 0.2 MeV"); net[2]->SetMaximum(1.25 * net[2]->GetMaximum()); net[2]->Draw("HIST E"); gPad->RedrawAxis();
    TString svg = "results/ibd_background/VetoWindowScan_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/VetoWindowScan_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

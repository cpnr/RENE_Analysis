// IsoWindow.C
//   n-Gd isolation (multiplicity) window scan from the step3 all-pairs trees (T_Paired, T_Paired_Acci; before multiplicity).
//   For (pre, post) = (100,200), (200,400), (300,600), (600,1000) us: reject a pair if the previous single (>= LOWER_LIMIT)
//   is within pre before S1, the next single within post after S2, or another single sits in the S1 window (_veto_extra),
//   as passMult in RunBothChannels. Rate = (candidates - 0.98 x accidentals) / live time (step4 live_sec - veto_dead_sec).
//
// Usage:   root -l -b -q 'IBD/IsoWindow.C+("results/misc/AllRuns75_runlist.txt")'
// Output:  results/ibd_background/IsoWindow_Prompt_nGd.pdf, IsoWindow_Delayed_nGd.pdf

#include <cstdio>
#include <fstream>
#include <vector>
#include <string>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"

static const int NI = 4;
static const double PRE[NI] = {100, 200, 300, 600}, POST[NI] = {200, 400, 600, 1000};

void IsoWindow(TString runList = "results/misc/AllRuns75_runlist.txt") {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.055, "xyz"); gStyle->SetTitleSize(0.06, "xyz");
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TH1D *h[NI][2], *hd[NI][2]; double n[NI][2] = {{0}}, ng[NI][2] = {{0}};   // hd: delayed energy; ng: delayed 7.5-9 MeV
    for (int k = 0; k < NI; k++) for (int o = 0; o < 2; o++) {
        h[k][o] = new TH1D(Form("h%d_%d", k, o), "", 44, 1.2, 10); h[k][o]->Sumw2(); hd[k][o] = new TH1D(Form("hd%d_%d", k, o), "", 20, 6, 10); hd[k][o]->Sumw2(); }
    std::ifstream in(runList.Data()); int run; double live = 0; int nr = 0;
    while (in >> run) {
        TFile f3(Form(SAMPLE_DIR "Step3/step3_Run%06d_nGd.root", run)), f4(Form(SAMPLE_DIR "Step3/step4_Run%06d_nGd.root", run));
        if (f3.IsZombie() || f4.IsZombie()) { printf("missing %d\n", run); continue; }
        live += ((TParameter<double>*)f4.Get("live_sec"))->GetVal() - ((TParameter<double>*)f4.Get("veto_dead_sec"))->GetVal(); nr++;
        for (int o = 0; o < 2; o++) {
            TTree* t = (TTree*)f3.Get(o ? "T_Paired_Acci" : "T_Paired"); IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i); if (p._veto_extra > 0) continue;
                for (int k = 0; k < NI; k++) {
                    if (p._prev_energy >= LOWER_LIMIT && p._s1_abs_time - p._prev_t_us < PRE[k]) continue;
                    if (p._next_energy >= LOWER_LIMIT && p._next_t_us - p._s2_abs_time < POST[k]) continue;
                    double eD = NpeToMeV(p._s2_energy);
                    h[k][o]->Fill(NpeToMeV(p._s1_energy)); hd[k][o]->Fill(eD); n[k][o]++; if (eD >= 7.5 && eD < 9) ng[k][o]++;
                }
            }
        }
    }
    double day = live / 86400;
    printf("%d runs, live %.2f d\n%-14s %10s %10s %14s\n", nr, day, "(pre, post)", "cand/day", "acci/day", "cand-0.98acci");
    TH1D *d[NI], *dd[NI];
    for (int k = 0; k < NI; k++) {
        printf("(-%3.0f, +%4.0f) %10.2f %10.2f %8.2f +- %.2f /day;  delayed 7.5-9 MeV: %.2f +- %.2f /day\n", PRE[k], POST[k], n[k][0] / day, n[k][1] / day,
               (n[k][0] - sc * n[k][1]) / day, sqrt(n[k][0] + sc * sc * n[k][1]) / day, (ng[k][0] - sc * ng[k][1]) / day, sqrt(ng[k][0] + sc * sc * ng[k][1]) / day);
        d[k] = (TH1D*)h[k][0]->Clone(Form("d%d", k)); d[k]->Add(h[k][1], -sc); d[k]->Scale(1. / day);
        dd[k] = (TH1D*)hd[k][0]->Clone(Form("dd%d", k)); dd[k]->Add(hd[k][1], -sc); dd[k]->Scale(1. / day);
    }
    const int col[NI] = {kAzure + 2, kBlack, kOrange + 7, kRed + 1};
    // one page per variable, same style
    auto page = [&](TH1D** x, const char* xt, const char* name) {
        TCanvas* cv = new TCanvas(Form("c%s", name), "", 1000, 800);
        cv->SetLeftMargin(0.16); cv->SetRightMargin(0.04); cv->SetBottomMargin(0.15); cv->SetTopMargin(0.05);
        double ym = 0, yl = 0; for (int k = 0; k < NI; k++) for (int b = 1; b <= x[k]->GetNbinsX(); b++) {
            ym = std::max(ym, x[k]->GetBinContent(b) + x[k]->GetBinError(b)); yl = std::min(yl, x[k]->GetBinContent(b) - x[k]->GetBinError(b)); }
        TLegend* lg = new TLegend(0.58, 0.68, 0.94, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
        for (int k = 0; k < NI; k++) {
            x[k]->SetLineColor(col[k]); x[k]->SetMarkerColor(col[k]); x[k]->SetLineWidth(2);
            if (!k) { x[k]->GetXaxis()->SetTitle(xt); x[k]->GetYaxis()->SetTitle("(Candidates – accidental) / day / 0.2 MeV"); x[k]->GetYaxis()->SetTitleSize(0.05); x[k]->GetYaxis()->SetTitleOffset(1.4);
                      x[k]->SetMinimum(yl * 1.2); x[k]->SetMaximum(ym * (std::string(name) == "Delayed" ? 1.6 : 1.15)); x[k]->Draw("hist e"); }
            else x[k]->Draw("hist e same");
            lg->AddEntry(x[k], Form("(–%.0f, +%.0f) µs", PRE[k], POST[k]), "l");
        }
        lg->Draw(); gPad->RedrawAxis();
        TString svg = Form("results/ibd_background/IsoWindow_%s_nGd.svg", name); cv->Print(svg, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/IsoWindow_%s_nGd.pdf %s && rm -f %s", svg.Data(), name, svg.Data(), svg.Data()));
        printf("-> results/ibd_background/IsoWindow_%s_nGd.pdf\n", name);
    };
    page(d, "Prompt energy [MeV]", "Prompt");
    page(dd, "Delayed energy [MeV]", "Delayed");
}

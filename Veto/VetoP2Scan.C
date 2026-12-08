#include "TFile.h"
#include "TTree.h"
#include "TParameter.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <fstream>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// Muon veto = saturation OR panel ADC sum > 1000 OR >= 2 panels. How much does the ">= 2 panels" term add,
// and what if it also needs the largest panel sum above a floor? Applied offline to the no-veto pairing (step4_*_veto0).
static int p2Group(int r) { return r <= 4334 ? 1 : r <= 4346 ? 0 : 5; }
static double p2Dead(const std::vector<double>& t, double w) {
    double d = 0, end = -1;
    for (double x : t) { double s = std::max(x, end), e = x + w; if (e > s) d += e - s; end = std::max(end, e); }
    return d;
}
static bool p2Vetoed(const std::vector<double>& mu, double t, double w) {
    auto it = std::lower_bound(mu.begin(), mu.end(), t);
    return it != mu.begin() && t - *(it - 1) < w && t != *(it - 1);
}

void VetoP2Scan(double w = MUON_VETO_US) {
    TH1::AddDirectory(false);
    std::vector<int> R; { std::ifstream in("results/misc/AllRuns_v2_runlist.txt"); int x; while (in >> x) R.push_back(x); }
    for (int r = 4340; r <= 4363; r++) if (r != 4342 && r != 4343) R.push_back(r);
    const int NS = 6; const double floorADC[NS] = {-1, 0, 300, 500, 700, 1e9};   // -1: no veto; 1e9: >= 2 panels term dropped
    const char* SN[NS] = {"no veto", "sat | >1000 | >=2p (now)", "  >=2p needs max > 300", "  >=2p needs max > 500", "  >=2p needs max > 700", "sat | >1000 (no >=2p)"};
    double on[NS] = {0}, ac[NS] = {0}, dead[NS] = {0}, nmu[NS] = {0}, live = 0, nP2only = 0;
    TH1D* hAmax = new TH1D("hAmax", ";largest panel ADC sum;>= 2 panel only tags", 50, 0, 1000);
    int nr = 0;
    for (int r : R) {
        TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, r));
        TFile f4(Form("%sStep3/step4_Run%06d_nGd_veto0.root", SAMPLE_DIR, r));
        if (f2.IsZombie() || f4.IsZombie()) { printf("missing %d\n", r); continue; }
        nr++;
        std::vector<double> mu[NS];
        for (const char* tn : {"T_Muon", "T_Saturated"}) {
            TTree* t = (TTree*)f2.Get(tn); if (!t) continue;
            EventID c0, c1; Int_t np; Float_t am;
            t->SetBranchStatus("*", 0); for (auto b : {"ch0", "ch1", "sadc_np", "sadc_amax"}) t->SetBranchStatus(b, 1);
            t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1); t->SetBranchAddress("sadc_np", &np); t->SetBranchAddress("sadc_amax", &am);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i);
                double tu = c0._timestamp * DAQ_NS_TO_US; bool sat = c0._saturate || c1._saturate, hi = am > SADC_MU_ADC, p2 = np >= 2;
                if (p2 && !sat && !hi) { nP2only++; hAmax->Fill(am); }
                for (int s = 1; s < NS; s++) if (sat || hi || (p2 && am > floorADC[s])) mu[s].push_back(tu);
            }
        }
        for (int s = 1; s < NS; s++) std::sort(mu[s].begin(), mu[s].end());
        double lv = ((TParameter<double>*)f4.Get("live_sec"))->GetVal(); live += lv;
        for (int s = 1; s < NS; s++) { dead[s] += p2Dead(mu[s], w) * 1e-6; nmu[s] += mu[s].size(); }
        for (int o = 0; o < 2; o++) {
            TTree* t = (TTree*)f4.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i);
                for (int s = 0; s < NS; s++) {
                    if (s > 0 && (p2Vetoed(mu[s], p._s1_abs_time, w) || p2Vetoed(mu[s], p._s2_abs_time, w))) continue;
                    (o ? ac : on)[s]++;
                }
            }
        }
    }
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    printf("\n%d runs, live %.2f d, veto %.0f us, nGd\n'>= 2 panels only' tags (no saturation, no panel > 1000): %.3f Hz\n", nr, live / 86400, w, nP2only / live);
    printf("%-28s %9s %8s %8s %8s %14s\n", "muon definition", "tags[Hz]", "dead[%]", "cand", "acci", "net/day");
    for (int s = 0; s < NS; s++) {
        double lv = live - dead[s];
        printf("%-28s %9.3f %8.3f %8.0f %8.0f %7.2f +- %4.2f\n", SN[s], nmu[s] / live, 100 * dead[s] / live, on[s], ac[s], (on[s] - sc * ac[s]) / lv * 86400, std::sqrt(on[s] + sc * sc * ac[s]) / lv * 86400);
    }
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz");
    TCanvas* cv = new TCanvas("cP2", "", 900, 650); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.04);
    hAmax->Scale(1. / (live / 86400)); hAmax->SetTitle(";largest panel ADC sum (PMT1 + PMT2);'#geq 2 panels only' tags / day / 20 ADC");
    hAmax->SetLineColor(kAzure + 2); hAmax->SetFillColorAlpha(kAzure + 2, 0.3); hAmax->SetLineWidth(1); hAmax->GetYaxis()->SetTitleOffset(1.3);
    hAmax->SetMaximum(hAmax->GetMaximum() * 1.3); hAmax->Draw("HIST");
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextSize(0.04); t.DrawLatex(0.45, 0.85, Form("%d IBD runs, %.0f d", nr, live / 86400));
    t.DrawLatex(0.45, 0.79, "no saturation, every panel sum #leq 1000"); gPad->RedrawAxis();
    TString svg = "results/ibd_background/VetoP2Only_Amax.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/VetoP2Only_Amax.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

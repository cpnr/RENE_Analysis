#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TSystem.h"
#include <vector>
#include "../Essential/HelperFunctions.cc"
#include "../Essential/Format.cc"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/LangausFit.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TLine.h"
#include "TLegend.h"
#include "TStyle.h"

// Underground VETO PMT spectra for target-saturated muons, one file per run (same layout as underground_4331_4333.root).
// Event: inner PMT A or B saturated. Panel filled only when both of its PMTs have the trigger bit.
static const char* UG_DIR = "results/misc/veto_pmt_history/underground/";

void VetoPMTUnderground(int run, int step = 1) {
    TH1::AddDirectory(false); gSystem->mkdir(UG_DIR, true);
    char rs[16]; sprintf(rs, "%06d", run);
    TH1D *hS[30], *hA[15]; int pid[30] = {0}; unsigned short thr[30] = {0};
    for (int p = 0; p < 15; p++) hA[p] = new TH1D(Form("asym_%d", p), "", 120, -3, 3);
    for (int c = 0; c < 30; c++) hS[c] = new TH1D(Form("sat_%d", c), "", 10000, -1000, 99000);
    double live = 0; long nSat = 0;
    for (int s = 0; s < 1441; s += step) {
        TFile f1(Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, s)); if (f1.IsZombie()) continue;
        TTree* st = (TTree*)f1.Get("T_State"); Double_t a = 0, b = 0; st->SetBranchAddress("start_time", &a); st->SetBranchAddress("end_time", &b); st->GetEntry(0); live += (b - a) * 1e-9;
        TTree* t = (TTree*)f1.Get("T_Event"); EventID c0, c1;
        t->SetBranchStatus("*", 0); t->SetBranchStatus("ch0", 1); t->SetBranchStatus("ch1", 1);
        t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1);
        Long64_t n = t->GetEntries(); std::vector<char> sat(n, 0);
        for (Long64_t i = 0; i < n; i++) { t->GetEntry(i); sat[i] = c0._saturate || c1._saturate; }
        TChain c("Event"); c.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s));
        c.SetBranchStatus("*", 0); for (auto br : {"S_Triggered", "S_ADC", "S_THR", "S_PmtID"}) c.SetBranchStatus(br, 1); setbranch(&c);
        Long64_t m = std::min(n, c.GetEntries());
        for (Long64_t i = 0; i < m; i++) {
            if (!sat[i]) continue;
            initializing(); c.GetEntry(i); nSat++;
            if (pid[0] == 0) for (int k = 0; k < 30; k++) { pid[k] = Spid[k]; thr[k] = Sthr[k]; }
            for (int p = 0; p < 15; p++) {
                if (!(Sbit[2 * p] > 0 && Sbit[2 * p + 1] > 0)) continue;
                hS[2 * p]->Fill(Sadc[2 * p]); hS[2 * p + 1]->Fill(Sadc[2 * p + 1]);
                if (Sadc[2 * p] > 0 && Sadc[2 * p + 1] > 0) hA[p]->Fill(log((double)Sadc[2 * p] / Sadc[2 * p + 1]));
            }
        }
    }
    TFile fo(Form("%ssat_%d.root", UG_DIR, run), "RECREATE");
    for (int c = 0; c < 30; c++) hS[c]->Write();
    for (int p = 0; p < 15; p++) hA[p]->Write();
    TH1D hp("pid", "", 30, 0, 30), ht("thr", "", 30, 0, 30), hl("live", "", 1, 0, 1);
    for (int c = 0; c < 30; c++) { hp.SetBinContent(c + 1, pid[c]); ht.SetBinContent(c + 1, thr[c]); }
    hl.SetBinContent(1, live); hp.Write(); ht.Write(); hl.Write();
    printf("[VetoPMTUnderground] run %d live %.2f h saturated %ld\n", run, live / 3600, nSat);
}

// Merge per-run files into one (same histogram names) for the fit.
void mergeUnderground(const char* out, std::vector<int> runs) {
    TH1::AddDirectory(false); std::vector<TH1D*> h; double live = 0; TH1D *hp = nullptr, *ht = nullptr;
    for (int r : runs) {
        TFile f(Form("%ssat_%d.root", UG_DIR, r)); if (f.IsZombie()) { printf("missing %d\n", r); continue; }
        live += ((TH1D*)f.Get("live"))->GetBinContent(1);
        if (!hp) { hp = (TH1D*)f.Get("pid")->Clone(); ht = (TH1D*)f.Get("thr")->Clone(); }
        int k = 0;
        for (const char* pre : {"sat_", "asym_"}) for (int c = 0; c < (pre[0] == 's' ? 30 : 15); c++, k++) {
            TH1D* g = (TH1D*)f.Get(Form("%s%d", pre, c));
            if ((int)h.size() <= k) h.push_back((TH1D*)g->Clone()); else h[k]->Add(g);
        }
    }
    TFile fo(Form("results/misc/veto_pmt_history/%s", out), "RECREATE");
    for (auto g : h) g->Write(); hp->Write(); ht->Write();
    TH1D hl("live", "", 1, 0, 1); hl.SetBinContent(1, live); hl.Write();
    printf("[mergeUnderground] %zu runs, live %.1f h -> %s\n", runs.size(), live / 3600, out);
}

// Run-by-run Landau(x)Gauss MPV per PMT (C1 and C5), relative to the C1 mean: checks that HV/gain stayed constant
void stabilityUnderground(std::vector<int> c1, std::vector<int> c5) {
    TH1::AddDirectory(false); gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    std::vector<int> runs = c1; runs.insert(runs.end(), c5.begin(), c5.end());
    std::vector<std::vector<double>> mpv(30, std::vector<double>(runs.size(), 0)); int pid[30] = {0}; double thr1[30] = {0}, thr5[30] = {0};
    for (size_t i = 0; i < runs.size(); i++) {
        TFile f(Form("%ssat_%d.root", UG_DIR, runs[i])); if (f.IsZombie()) continue;
        TH1D* hp = (TH1D*)f.Get("pid"); TH1D* ht = (TH1D*)f.Get("thr");
        for (int c = 0; c < 30; c++) {
            pid[c] = (int)hp->GetBinContent(c + 1); double thr = ht->GetBinContent(c + 1); (i < c1.size() ? thr1 : thr5)[c] = thr;
            TH1D* h = (TH1D*)f.Get(Form("sat_%d", c)); if (!h || h->GetEntries() < 300) continue;
            TH1D* g = (TH1D*)h->Clone(Form("s%d_%d", runs[i], c)); g->Rebin(2); LGFit r = langausFit(g, g->GetName());
            if (r.ok && r.mpv > thr) mpv[c][i] = r.mpv; delete g;
        }
    }
    int vetoOf[15] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 14, 13};
    TCanvas* cv = new TCanvas("cStab", "", 2400, 1700); cv->Divide(6, 5, 0.003, 0.004);
    printf(" ch PID VETO  THR(C1/C5) | C1: N  mean  rms%% | C5/C1\n");
    for (int c = 0; c < 30; c++) {
        cv->cd(c + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.1);
        double s1 = 0, s2 = 0, s5 = 0; int n1 = 0, n5 = 0;
        for (size_t i = 0; i < runs.size(); i++) if (mpv[c][i] > 0) { if (i < c1.size()) { s1 += mpv[c][i]; s2 += mpv[c][i] * mpv[c][i]; n1++; } else { s5 += mpv[c][i]; n5++; } }
        double m1 = n1 ? s1 / n1 : 0, rms = n1 > 1 ? sqrt(std::max(0., s2 / n1 - m1 * m1)) : 0;
        TH1D* fr = new TH1D(Form("fs%d", c), Form("PID %d  (VETO #%d), THR %.0f / %.0f;IBD run;MPV / C1 mean", pid[c], vetoOf[c / 2], thr1[c], thr5[c]), 10, 4280, 4370);
        fr->SetMinimum(0.6); fr->SetMaximum(1.6); fr->GetXaxis()->SetNdivisions(505); fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05);
        fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleOffset(1.3); fr->Draw();
        TLine* one = new TLine(4280, 1, 4370, 1); one->SetLineStyle(2); one->Draw();
        TGraph *g1 = new TGraph, *g5 = new TGraph;
        for (size_t i = 0; i < runs.size(); i++) if (mpv[c][i] > 0 && m1 > 0) (i < c1.size() ? g1 : g5)->SetPoint((i < c1.size() ? g1 : g5)->GetN(), runs[i], mpv[c][i] / m1);
        g1->SetMarkerStyle(22); g1->SetMarkerSize(1.4); g1->SetMarkerColor(kOrange + 7); if (g1->GetN()) g1->Draw("P same");
        g5->SetMarkerStyle(33); g5->SetMarkerSize(1.8); g5->SetMarkerColor(kMagenta + 1); if (g5->GetN()) g5->Draw("P same");
        if (c == 0) { TLegend* lg = new TLegend(0.18, 0.70, 0.70, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05);
            lg->AddEntry(g1, "C1", "p"); lg->AddEntry(g5, "C5", "p"); lg->Draw(); }
        gPad->RedrawAxis();
        printf(" %2d %3d  #%-2d %5.0f/%-5.0f | %2d %6.0f %5.1f | %5.2f\n", c, pid[c], vetoOf[c / 2], thr1[c], thr5[c], n1, m1, m1 > 0 ? 100 * rms / m1 : 0, m1 > 0 && n5 ? s5 / n5 / m1 : 0);
    }
    TString svg = "results/ibd_background/VetoPMT_IBDrunStability.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/VetoPMT_IBDrunStability.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

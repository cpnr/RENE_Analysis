#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// SADC hit time relative to the TCB trigger (TCBTRGTime - S_VETO_DeltaT), per VETO panel (both PMTs triggered),
// for event classes built from Step1 parts (same entry order as PRD).
// VetoHitTimeRun(run) -> results/misc/veto_hit_time/vht_<run>.root; VetoHitTimeDraw() -> results/ibd_background/VetoHitTime.pdf
static const int VH_N = 6;
static const char* VH_NAME[VH_N] = {"VETO only", "FADC + 1 panel (#leq 1000 ADC)", "FADC + #geq 2 panels only", "FADC + panel > 1000 ADC", "Flasher", "Muon (A and B saturated)"};
static const char* VH_DIR = "results/misc/veto_hit_time/";

void VetoHitTimeRun(int run, int nSub = 9999) {
    TH1::AddDirectory(false);
    char rs[16]; sprintf(rs, "%06d", run);
    TH1D *hT[VH_N], *hS[VH_N]; TH2D* hTA[VH_N];
    for (int c = 0; c < VH_N; c++) { hT[c] = new TH1D(Form("hT%d", c), "", 400, 0, 3200); hS[c] = new TH1D(Form("hS%d", c), "", 100, 0, 800);
        hTA[c] = new TH2D(Form("hTA%d", c), "", 200, 0, 3200, 60, 0, 6000); }
    TH1D* hN = new TH1D("hN", "", 2 * VH_N, 0, 2 * VH_N);   // bin c+1: events, bin VH_N+c+1: events with a panel hit
    for (int s = 0; s < nSub; s++) {
        TString p1 = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, s);
        if (gSystem->AccessPathName(p1)) { if (s > 5) break; else continue; }
        TFile f1(p1); TTree* t = (TTree*)f1.Get("T_Event"); if (!t) continue;
        EventID c0, c1; t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1);
        TChain c("Event"); c.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s));
        if (c.GetEntries() != t->GetEntries()) { printf("entry mismatch run %d sub %d\n", run, s); continue; }
        const int N = 30; Int_t trg[N], adc[N], ftrg[8] = {0}, et; Double_t vd[N], tcb;
        c.SetBranchStatus("*", 0); for (auto b : {"S_Triggered", "S_ADC", "S_VETO_DeltaT", "EventType", "TCBTRGTime", "F_Triggered"}) c.SetBranchStatus(b, 1);
        c.SetBranchAddress("S_Triggered", trg); c.SetBranchAddress("S_ADC", adc); c.SetBranchAddress("S_VETO_DeltaT", vd);
        c.SetBranchAddress("EventType", &et); c.SetBranchAddress("TCBTRGTime", &tcb); c.SetBranchAddress("F_Triggered", ftrg);
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); c.GetEntry(i);
            std::vector<double> pt, pa;
            for (int p = 0; p < 15; p++) if (trg[2 * p] > 0 && trg[2 * p + 1] > 0) { pt.push_back(tcb - 0.5 * (vd[2 * p] + vd[2 * p + 1])); pa.push_back(adc[2 * p] + adc[2 * p + 1]); }
            double amax = pa.empty() ? 0 : *std::max_element(pa.begin(), pa.end());
            bool fadc = ftrg[0] || ftrg[1], sa = c0._saturate, sb = c1._saturate;
            double E = NpeToMeV(std::max(0.0, c0._qsum) + std::max(0.0, c1._qsum));
            int k = -1;
            if (sa && sb) k = 5;
            else if (!sa && sb && E < 6) k = 4;
            else if (sa || sb) k = -1;
            else if (!fadc) k = (et == 2) ? 0 : -1;
            else if (!pt.empty()) k = amax > SADC_MU_ADC ? 3 : (pt.size() >= 2 ? 2 : 1);
            if (k < 0) continue;
            hN->Fill(k + 0.5); if (!pt.empty()) hN->Fill(VH_N + k + 0.5);
            for (size_t j = 0; j < pt.size(); j++) { hT[k]->Fill(pt[j]); hTA[k]->Fill(pt[j], pa[j]); }
            if (pt.size() >= 2) hS[k]->Fill(*std::max_element(pt.begin(), pt.end()) - *std::min_element(pt.begin(), pt.end()));
        }
    }
    TFile fo(Form("%svht_%d.root", VH_DIR, run), "RECREATE"); hN->Write();
    for (int c = 0; c < VH_N; c++) { hT[c]->Write(); hS[c]->Write(); hTA[c]->Write(); }
    printf("[VetoHitTimeRun] %d done\n", run);
}

template <class T> static void vhAdd(T*& h, TFile& f, const char* n) { T* g = (T*)f.Get(n); if (!h) h = (T*)g->Clone(); else h->Add(g); }

void VetoHitTimeDraw() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH1D *hT[VH_N] = {nullptr}, *hS[VH_N] = {nullptr}, *hN = nullptr; TH2D* hTA[VH_N] = {nullptr}; int nr = 0;
    for (int r = 4237; r <= 4363; r++) {
        TFile f(Form("%svht_%d.root", VH_DIR, r)); if (f.IsZombie()) continue; nr++; vhAdd(hN, f, "hN");
        for (int c = 0; c < VH_N; c++) { vhAdd(hT[c], f, Form("hT%d", c)); vhAdd(hS[c], f, Form("hS%d", c)); vhAdd(hTA[c], f, Form("hTA%d", c)); }
    }
    int col[VH_N] = {kGray + 2, kGreen + 2, kOrange + 7, kAzure + 2, kRed + 1, kMagenta + 2};
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    TCanvas* cv = new TCanvas("cVH", "", 2000, 800); cv->Divide(2, 1, 0.004, 0.004);
    // (a) panel hit time, area normalised
    cv->cd(1); gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.04);
    TLegend* la = new TLegend(0.15, 0.68, 0.62, 0.95); la->SetBorderSize(0); la->SetFillStyle(0); la->SetTextSize(0.038);
    bool first = true;
    for (int c = 0; c < VH_N; c++) { if (hT[c]->Integral() <= 0) continue; TH1D* h = (TH1D*)hT[c]->Clone(); h->Scale(1. / h->Integral());
        h->SetLineColor(col[c]); h->SetLineWidth(2);
        if (first) { ax(h); h->SetTitle(";T_{trigger} #minus T_{panel} [ns];Fraction of panel hits / 8 ns"); h->GetXaxis()->SetRangeUser(600, 2000); h->SetMinimum(1e-5); h->SetMaximum(3); h->Draw("HIST E"); first = false; }
        else h->Draw("HIST E SAME");
        la->AddEntry(h, Form("%s (%.0f)", VH_NAME[c], hT[c]->GetEntries()), "l"); }
    la->Draw(); gPad->RedrawAxis();
    // (b) spread between panels for events with >= 2 panels
    cv->cd(2); gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.04);
    TLegend* lb = new TLegend(0.45, 0.72, 0.96, 0.95); lb->SetBorderSize(0); lb->SetFillStyle(0); lb->SetTextSize(0.038);
    first = true;
    for (int c = 0; c < VH_N; c++) { if (hS[c]->Integral() <= 0) continue; TH1D* h = (TH1D*)hS[c]->Clone(); h->Scale(1. / h->Integral());
        h->SetLineColor(col[c]); h->SetLineWidth(2);
        if (first) { ax(h); h->SetTitle(";Max #minus min panel time [ns];Fraction of events / 8 ns"); h->SetMinimum(1e-5); h->SetMaximum(3); h->Draw("HIST E"); first = false; }
        else h->Draw("HIST E SAME");
        lb->AddEntry(h, Form("%s (%.0f)", VH_NAME[c], hS[c]->GetEntries()), "l"); }
    lb->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/VetoHitTime.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/VetoHitTime.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    // numbers
    printf("%d runs\n%-34s %10s %10s %7s | panel time: %8s %8s %8s %8s | spread<50ns\n", nr, "class", "events", "w/ panel", "frac", "<1100", "1100-1250", "1250-1500", ">1500");
    for (int c = 0; c < VH_N; c++) { TH1D* h = hT[c]; double n = h->Integral(0, h->GetNbinsX() + 1); auto I = [&](double a, double b) { return h->Integral(h->FindBin(a), h->FindBin(b) - 1) / std::max(1., n); };
        double ns = hS[c]->Integral(0, hS[c]->GetNbinsX() + 1);
        printf("%-34s %10.0f %10.0f %6.3f%% | %8.3f %8.3f %8.3f %8.3f | %.3f (%.0f)\n", VH_NAME[c], hN->GetBinContent(c + 1), hN->GetBinContent(VH_N + c + 1), 100 * hN->GetBinContent(VH_N + c + 1) / std::max(1., hN->GetBinContent(c + 1)),
               I(0, 1100), I(1100, 1250), I(1250, 1500), I(1500, 3200), hS[c]->Integral(1, hS[c]->FindBin(50) - 1) / std::max(1., ns), ns); }
}

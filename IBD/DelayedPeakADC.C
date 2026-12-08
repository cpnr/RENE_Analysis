#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TSystemDirectory.h"
#include "TList.h"
#include <map>
#include <fstream>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// Raw-waveform pulse peak (pedestal included) of PMT A and PMT B for the delayed member of nGd pairs (T_IBD and T_IBD_Acci).
// Pair delayed -> Step2 part (t_us) -> evt_id = PRD entry of that subrun. One line per pair: C/A, E_delayed, peakA, peakB, qA, qB.
void DelayedPeakADC(int run, const char* out) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    std::map<int, std::map<long long, int>> tmap;   // subrun -> (t_us x 100 -> evt_id)
    auto sub = [&](int s) -> std::map<long long, int>& {
        auto it = tmap.find(s); if (it != tmap.end()) return it->second;
        auto& m = tmap[s];
        TFile f(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f.IsZombie()) return m;
        TTree* t = (TTree*)f.Get("T_Event"); Double_t tu; Int_t ev;
        t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("evt_id", &ev);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); m[std::llround(tu * 100)] = ev; }
        return m;
    };
    std::ofstream o(out);
    TFile f(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, rs));
    for (int k = 0; k < 2; k++) {
        TTree* tr = (TTree*)f.Get(k ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tr->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tr->GetEntries(); i++) {
            tr->GetEntry(i);
            long long key = std::llround(p._s2_abs_time * 100); int s = -1, ev = -1;
            for (int d = 0; d <= 1 && ev < 0; d++) { auto& m = sub(p._s1_subrun + d); auto it = m.find(key); if (it != m.end()) { s = p._s1_subrun + d; ev = it->second; } }
            if (ev < 0) continue;
            TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (fr.IsZombie()) continue;
            TTree* t = (TTree*)fr.Get("Event");
            std::vector<unsigned short>* w[2] = {nullptr, nullptr};
            t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1);
            t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]);
            t->GetEntry(ev);
            double pk[2] = {0, 0}, q[2] = {0, 0};
            for (int c = 0; c < 2; c++) { if (!w[c] || w[c]->size() < 200) continue; const auto& v = *w[c];
                double ped = 0; for (int j = 0; j < 100; j++) ped += v[j]; ped /= 100;
                int im = 0; for (size_t j = 1; j < v.size(); j++) if (v[j] > v[im]) im = j;
                pk[c] = v[im]; for (int j = std::max(0, im - 30); j < std::min((int)v.size(), im + 220); j++) q[c] += v[j] - ped; }
            o << (k ? "A " : "C ") << NpeToMeV(p._s2_energy) << " " << pk[0] << " " << pk[1] << " " << q[0] / 45.87 << " " << q[1] / 45.87 << "\n";
            if (tmap.size() > 4) tmap.clear();
        }
    }
}

#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TGraphErrors.h"
// draw from the merged per-pair text file: net (cand - 0.98 acci) peak distributions per delayed slice, and fraction with B > 3800
void DelayedPeakADCDraw(const char* in) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const int NSL = 3; double lo[NSL] = {6.5, 7.5, 8.5}; int col[NSL] = {kOrange + 7, kGreen + 2, kAzure + 2};
    TH1D *h[2][NSL][2];   // [ch][slice][cand/acci]
    for (int c = 0; c < 2; c++) for (int s = 0; s < NSL; s++) for (int k = 0; k < 2; k++) h[c][s][k] = new TH1D(Form("h%d%d%d", c, s, k), "", 42, 0, 4200);
    const int NE = 8; TH1D *nAll[2], *nHi[2]; for (int k = 0; k < 2; k++) { nAll[k] = new TH1D(Form("na%d", k), "", NE, 6, 10); nHi[k] = new TH1D(Form("nh%d", k), "", NE, 6, 10); }
    std::ifstream f(in); std::string t; double e, pa, pb, qa, qb;
    while (f >> t >> e >> pa >> pb >> qa >> qb) { int k = t == "C" ? 0 : 1;
        for (int s = 0; s < NSL; s++) if (e >= lo[s] && e < lo[s] + 0.5) { h[0][s][k]->Fill(pa); h[1][s][k]->Fill(pb); }
        nAll[k]->Fill(e); if (pb >= 3800) nHi[k]->Fill(e); }
    TCanvas* cv = new TCanvas("cD", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto ax = [](TH1* x) { x->GetXaxis()->SetTitleSize(0.05); x->GetYaxis()->SetTitleSize(0.05); x->GetXaxis()->SetLabelSize(0.045); x->GetYaxis()->SetLabelSize(0.045); x->GetYaxis()->SetTitleOffset(1.45); x->GetXaxis()->SetNdivisions(505); };
    const char* cn[2] = {"PMT A", "PMT B"};
    for (int c = 0; c < 2; c++) {
        cv->cd(c + 1); pad();
        TH1D* N[NSL]; double ym = 0;
        for (int s = 0; s < NSL; s++) { N[s] = (TH1D*)h[c][s][0]->Clone(); N[s]->Add(h[c][s][1], -0.98); ym = std::max(ym, N[s]->GetMaximum()); }
        N[0]->SetTitle(Form(";%s pulse peak, pedestal included [ADC];(Candidate − 0.98 Acci) / 100 ADC", cn[c])); ax(N[0]);
        N[0]->SetMinimum(std::min(0., N[0]->GetMinimum())); N[0]->SetMaximum(ym * 1.5);
        TLegend* l = new TLegend(0.18, 0.78, 0.70, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.038);
        for (int s = 0; s < NSL; s++) { N[s]->SetLineColor(col[s]); N[s]->SetMarkerColor(col[s]); N[s]->SetLineWidth(2); N[s]->Draw(s ? "HIST E same" : "HIST E");
            l->AddEntry(N[s], Form("delayed %.1f-%.1f MeV", lo[s], lo[s] + 0.5), "l"); }
        TLine* ln = new TLine(4095, 0, 4095, ym * 1.1); ln->SetLineStyle(2); ln->SetLineColor(kGray + 2); ln->Draw(); l->Draw(); gPad->RedrawAxis();
    }
    cv->cd(3); pad();
    TGraphErrors* g = new TGraphErrors();
    for (int b = 1; b <= NE; b++) { double a = nAll[0]->GetBinContent(b) - 0.98 * nAll[1]->GetBinContent(b), x = nHi[0]->GetBinContent(b) - 0.98 * nHi[1]->GetBinContent(b);
        double ex = sqrt(nHi[0]->GetBinContent(b) + 0.96 * nHi[1]->GetBinContent(b)); if (a <= 0) continue;
        int i = g->GetN(); g->SetPoint(i, nAll[0]->GetBinCenter(b), 100 * x / a); g->SetPointError(i, 0, 100 * ex / a); }
    TH1D* fr = new TH1D("frD", ";Delayed energy [MeV];Net delayed with PMT B peak > 3800 ADC [%]", 8, 6, 10); ax(fr); fr->SetMinimum(0); fr->SetMaximum(45); fr->Draw("AXIS");
    g->SetMarkerStyle(20); g->SetMarkerColor(kAzure + 2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->Draw("P same");
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.038);
    tx.DrawLatex(0.18, 0.88, "nGd pairs, 69 IBD runs, raw waveforms"); tx.DrawLatex(0.18, 0.83, "kept delayed (no sample at 4095)"); gPad->RedrawAxis();
    TString svg = "results/ibd_background/DelayedPeakADC_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/DelayedPeakADC_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

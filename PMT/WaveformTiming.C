#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/PathCondition.h"

// PMT A vs PMT B arrival time from raw waveforms (same event, same FADC clock): CFD-50% time per channel, before (Cf 4230) and after
// (Cf 4234) the HV off/on, with example waveforms. Output: results/ibd_background/PMT_A_Timing.pdf
struct WT { double ped, cfd, peak, q; };
static WT wtAna(const std::vector<unsigned short>& w) {
    WT r{0, -1, 0, 0}; int n = w.size(); if (n < 150) return r;
    for (int i = 0; i < 100; i++) r.ped += w[i]; r.ped /= 100;
    int im = 0; for (int i = 0; i < n; i++) if (w[i] > w[im]) im = i; r.peak = w[im] - r.ped;
    for (int i = std::max(0, im - 10); i < std::min(n, im + 240); i++) r.q += w[i] - r.ped;
    double half = 0.5 * r.peak; for (int k = im; k > 0; k--) { double y1 = w[k] - r.ped, y0 = w[k - 1] - r.ped; if (y0 < half && y1 >= half) { r.cfd = 2.0 * ((k - 1) + (half - y0) / (y1 - y0)); break; } }
    return r;
}

void WaveformTiming(int nEx = 3, int nSub = 3) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    const int runs[2] = {4230, 4234}; const char* lab[2] = {"Cf 4230, before the HV off/on", "Cf 4234, after the HV off/on"};
    TH1D* hD[2]; TH1D* hAvg[2][2]; std::vector<std::vector<unsigned short>> ex[2][2]; std::vector<double> exT[2];
    for (int r = 0; r < 2; r++) { hD[r] = new TH1D(Form("hD%d", r), "", 120, -120, 120); for (int c = 0; c < 2; c++) hAvg[r][c] = new TH1D(Form("hAvg%d%d", r, c), "", 496, 0, 992); }
    for (int r = 0; r < 2; r++) {
        char rs[16]; sprintf(rs, "%06d", runs[r]); TChain ch("Event"); for (int s = 10; s < 10 + nSub; s++) ch.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s));
        std::vector<unsigned short> *w0 = nullptr, *w1 = nullptr; Int_t et; ch.SetBranchStatus("*", 0); ch.SetBranchStatus("F_Waveform_0", 1); ch.SetBranchStatus("F_Waveform_1", 1); ch.SetBranchStatus("EventType", 1);
        ch.SetBranchAddress("F_Waveform_0", &w0); ch.SetBranchAddress("F_Waveform_1", &w1); ch.SetBranchAddress("EventType", &et);
        int nav = 0;
        for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.GetEntry(i); if (et != 1 || !w0 || !w1 || w0->empty() || w1->empty()) continue;
            WT a = wtAna(*w0), b = wtAna(*w1); if (a.cfd < 0 || b.cfd < 0) continue;
            if (a.peak < 300 || a.peak > 1500 || b.peak < 300 || b.peak > 1500) continue;   // ordinary pulses, both channels, far from saturation
            if (std::fabs((b.q - a.q) / (a.q + b.q)) > 0.3) continue;
            hD[r]->Fill(a.cfd - b.cfd);
            if (nav < 2000) { nav++; for (int k = 0; k < (int)w0->size() && k < 496; k++) { hAvg[r][0]->Fill(2 * k + 1, (*w0)[k] - a.ped); hAvg[r][1]->Fill(2 * k + 1, (*w1)[k] - b.ped); } }
            if ((int)ex[r][0].size() < nEx) { ex[r][0].push_back(*w0); ex[r][1].push_back(*w1); exT[r].push_back(a.cfd - b.cfd); } }
        for (int c = 0; c < 2; c++) hAvg[r][c]->Scale(1. / std::max(1, nav));
        printf("%s: N %.0f, CFD(A) - CFD(B) mean %.1f ns, rms %.1f ns\n", lab[r], hD[r]->GetEntries(), hD[r]->GetMean(), hD[r]->GetRMS());
    }
    TCanvas* cv = new TCanvas("cWT", "", 2100, 1400); cv->Divide(3, 2, 0.004, 0.004);
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    auto pad = [] { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09); };
    for (int r = 0; r < 2; r++) {
        // example waveforms (first two) and average, both channels on the same clock
        for (int e = 0; e < 2; e++) { cv->cd(3 * r + e + 1); pad(); if (e >= (int)ex[r][0].size()) continue;
            int n = ex[r][0][e].size(); TH1D* hA = new TH1D(Form("eA%d%d", r, e), Form("%s: example %d;Time [ns];ADC #minus pedestal", lab[r], e + 1), n, 0, 2. * n); TH1D* hB = (TH1D*)hA->Clone(Form("eB%d%d", r, e));
            WT a = wtAna(ex[r][0][e]), b = wtAna(ex[r][1][e]); for (int k = 0; k < n; k++) { hA->SetBinContent(k + 1, ex[r][0][e][k] - a.ped); hB->SetBinContent(k + 1, ex[r][1][e][k] - b.ped); }
            hA->SetLineColor(kAzure + 2); hB->SetLineColor(kRed + 1); hA->SetLineWidth(2); hB->SetLineWidth(2); ax(hA); hA->GetXaxis()->SetRangeUser(350, 900); hA->SetMinimum(-0.1 * std::max(a.peak, b.peak)); hA->SetMaximum(1.4 * std::max(a.peak, b.peak)); hA->Draw("HIST"); hB->Draw("HIST SAME");
            TLegend* lg = new TLegend(0.40, 0.70, 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.038); lg->AddEntry(hA, "PMT A", "l"); lg->AddEntry(hB, "PMT B", "l"); lg->AddEntry((TObject*)0, Form("CFD(A) #minus CFD(B) = %+.0f ns", exT[r][e]), ""); lg->Draw(); gPad->RedrawAxis(); }
        cv->cd(3 * r + 3); pad(); gPad->SetLogy();
        TH1D *A = hAvg[r][0], *B = hAvg[r][1]; A->SetLineColor(kAzure + 2); B->SetLineColor(kRed + 1); A->SetLineWidth(2); B->SetLineWidth(2); ax(A);
        A->SetTitle(Form("%s: average pulse;Time [ns];ADC #minus pedestal (mean)", lab[r])); A->GetXaxis()->SetRangeUser(350, 992); A->SetMinimum(0.5); A->SetMaximum(std::max(A->GetMaximum(), B->GetMaximum()) * 5); A->Draw("HIST"); B->Draw("HIST SAME");
        TLegend* lg = new TLegend(0.33, 0.70, 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.038); lg->AddEntry(A, "PMT A", "l"); lg->AddEntry(B, "PMT B", "l"); lg->AddEntry((TObject*)0, Form("mean CFD(A) #minus CFD(B) = %+.0f ns", hD[r]->GetMean()), ""); lg->Draw(); gPad->RedrawAxis();
    }
    TString svg = "results/ibd_background/PMT_A_Timing.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PMT_A_Timing.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

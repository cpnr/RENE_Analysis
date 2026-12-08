#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>

// Capture time of the n-Gd pairs split by the prompt PSD class (PROSPECT-50 A+B tail fraction, results/misc/psd/pairs_methods.root):
// gamma-like = below the accidental-prompt 90 % quantile, recoil-like = above it (contains 10 % of the gammas by construction).
// Net = candidate - 0.98 x accidental, prompt 1.2-4 MeV, |A_prompt| < 0.2; each dT fitted on 2-100 us with the two fixed capture-time
// components (fast 28 us, slow 183 us), amplitudes free.
// -> results/ibd_background/PSD_dT_nGd.pdf
void PSDdT(const char* method = "prospect_p50_AB", double eLo = 1.2, double eHi = 4.0) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TFile f("results/misc/psd/pairs_methods.root"); TTree* t = (TTree*)f.Get("T_PairsMethods"); Int_t acci, ok[2]; Float_t E[2], A[2], v[2]; Double_t dt;
    t->SetBranchAddress("acci", &acci); t->SetBranchAddress("ok", ok); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A); t->SetBranchAddress(method, v); t->SetBranchAddress("dt", &dt);
    const double sc = 0.98; auto sel = [&]() { return ok[0] && E[0] >= eLo && E[0] < eHi && std::fabs(A[0]) < 0.2 && v[0] != -9.f; };
    std::vector<double> xa; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (sel() && acci) xa.push_back(v[0]); }
    std::sort(xa.begin(), xa.end()); double q90 = xa[(size_t)(0.9 * xa.size())];
    // dT histograms per class: [class][cand/acci]
    TH1D* h[2][2]; const char* cn[2] = {"#gamma-like", "recoil-like"}; int col[2] = {kAzure + 2, kRed + 1};
    for (int c = 0; c < 2; c++) for (int k = 0; k < 2; k++) { h[c][k] = new TH1D(Form("h%d%d", c, k), "", 20, 0, 100); h[c][k]->Sumw2(); }
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (!sel()) continue; h[v[0] > q90][acci]->Fill(dt); }
    TCanvas* cv = new TCanvas("cPdT", "", 2100, 700); cv->Divide(3, 1, 0.004, 0.004);
    auto ax = [](TH1* hh) { hh->GetXaxis()->SetTitleSize(0.05); hh->GetYaxis()->SetTitleSize(0.05); hh->GetXaxis()->SetLabelSize(0.045); hh->GetYaxis()->SetLabelSize(0.045); hh->GetYaxis()->SetTitleOffset(1.4); };
    TH1D* net[2]; double tau[2], etau[2], flatFrac[2], eflat[2], nNet[2];
    for (int c = 0; c < 2; c++) {
        net[c] = (TH1D*)h[c][0]->Clone(Form("net%d", c)); net[c]->Add(h[c][1], -sc); nNet[c] = net[c]->Integral(1, 20);
        // two fixed capture-time components (fast 28 us = Gd capture in the target, slow 183 us), free amplitudes only
        TF1* fit = new TF1(Form("fit%d", c), "[0]*exp(-x/28)+[1]*exp(-x/183)", 2, 100); fit->SetParameters(net[c]->GetBinContent(1), net[c]->GetBinContent(18)); fit->SetParLimits(0, 0, 1e6); fit->SetParLimits(1, 0, 1e6);
        net[c]->Fit(fit, "QR0"); double nF = fit->GetParameter(0) * 28 * (std::exp(-2 / 28.) - std::exp(-100 / 28.)) / 5.0, nS = fit->GetParameter(1) * 183 * (std::exp(-2 / 183.) - std::exp(-100 / 183.)) / 5.0;
        tau[c] = nF; etau[c] = nF * fit->GetParError(0) / std::max(1e-9, fit->GetParameter(0)); flatFrac[c] = nS / (nF + nS); eflat[c] = flatFrac[c] * fit->GetParError(1) / std::max(1e-9, fit->GetParameter(1));
        cv->cd(c + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        net[c]->SetLineColor(col[c]); net[c]->SetMarkerColor(col[c]); net[c]->SetLineWidth(2); ax(net[c]); net[c]->SetTitle(Form("%s prompt (f %s acci 90%% line);#DeltaT [#mus];Net pairs / 5 #mus", cn[c], c ? ">" : "#leq"));
        net[c]->SetMinimum(0); net[c]->SetMaximum(net[c]->GetMaximum() * 2.0); net[c]->Draw("hist e"); fit->SetLineColor(kBlack); fit->SetLineWidth(2); fit->Draw("same");
        TF1* fl = new TF1(Form("fl%d", c), "[0]*exp(-x/183)", 2, 100); fl->SetParameter(0, fit->GetParameter(1)); fl->SetLineColor(kGray + 2); fl->SetLineStyle(2); fl->SetLineWidth(2); fl->Draw("same");
        TLegend* lg = new TLegend(0.34, 0.66, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
        lg->AddEntry(net[c], Form("candidate #minus acci (%.0f)", nNet[c]), "l"); lg->AddEntry(fit, Form("fast #tau 28 #mus: %.0f #pm %.0f pairs", tau[c], etau[c]), "l"); lg->AddEntry(fl, Form("slow #tau 183 #mus: %.0f #pm %.0f %% of 2-100 #mus", 100 * flatFrac[c], 100 * eflat[c]), "l"); lg->Draw(); gPad->RedrawAxis(); }
    // overlay, unit area
    cv->cd(3); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
    TH1D* u[2]; for (int c = 0; c < 2; c++) { u[c] = (TH1D*)net[c]->Clone(Form("u%d", c)); u[c]->Scale(1. / nNet[c]); }
    u[0]->SetTitle(Form("Prompt %.1f-%.0f MeV, |A| < 0.2, 68 IBD runs;#DeltaT [#mus];Fraction / 5 #mus", eLo, eHi)); u[0]->SetMinimum(0); u[0]->SetMaximum(std::max(u[0]->GetMaximum(), u[1]->GetMaximum()) * 2.0); u[0]->Draw("hist e"); u[1]->Draw("hist e same");
    double r1[2], r2[2]; for (int c = 0; c < 2; c++) { r1[c] = net[c]->Integral(1, 6); r2[c] = net[c]->Integral(7, 20); }
    TLegend* lg = new TLegend(0.18, 0.64, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
    for (int c = 0; c < 2; c++) lg->AddEntry(u[c], Form("%s: %.0f / %.0f pairs in 2-30 / 30-100 #mus (%.0f %% late)", cn[c], r1[c], r2[c], 100 * r2[c] / (r1[c] + r2[c])), "l");
    lg->AddEntry((TObject*)0, Form("cut: %s > %.3f (acci 90%% quantile)", method, q90), ""); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/PSD_dT_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_dT_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    for (int c = 0; c < 2; c++) printf("%-12s net %.0f  fast(28us) %.0f +- %.0f  slow share %.2f +- %.2f  2-30: %.0f  30-100: %.0f\n", cn[c], nNet[c], tau[c], etau[c], flatFrac[c], eflat[c], r1[c], r2[c]);
}

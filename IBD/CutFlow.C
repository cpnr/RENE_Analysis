#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"

// Cut flow of the nGd selection for the poster (numbers from the 69-run study, results/ibd_background/BkgFinalCuts_nGd.pdf):
// candidates - accidental and accidental per day after each additional cut. -> results/ibd_background/CutFlow_nGd.pdf
void CutFlow() {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const int N = 4; const char* lab[N] = {"Base selection", "+ #mu veto 1 ms", "+ E_{p} < 8 MeV", "+ |#DeltaA| < 0.3"};
    const double sig[N] = {46.8, 43.3, 40.3, 37.3}, esig[N] = {1.06, 1.04, 1.03, 0.79}, acc[N] = {34.1, 34.0, 34.0, 13.3};
    TH1D* hs = new TH1D("hs", ";;Pairs / day", N, 0, N); TH1D* ha = new TH1D("ha", "", N, 0, N);
    for (int i = 0; i < N; i++) { hs->SetBinContent(i + 1, sig[i]); hs->SetBinError(i + 1, esig[i]); ha->SetBinContent(i + 1, acc[i]); ha->SetBinError(i + 1, 0); hs->GetXaxis()->SetBinLabel(i + 1, lab[i]); }
    TCanvas* cv = new TCanvas("cCF", "", 1000, 800); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.05);
    hs->SetMinimum(0); hs->SetMaximum(70); hs->GetYaxis()->SetTitleSize(0.065); hs->GetYaxis()->SetLabelSize(0.055); hs->GetXaxis()->SetLabelSize(0.06); hs->GetYaxis()->SetTitleOffset(1.0); hs->GetXaxis()->SetLabelOffset(0.012);
    hs->SetLineColor(kAzure + 2); hs->SetMarkerColor(kAzure + 2); hs->SetMarkerStyle(20); hs->SetMarkerSize(1.6); hs->SetLineWidth(3); ha->SetLineColor(kRed + 1); ha->SetLineWidth(3); ha->SetLineStyle(2);
    hs->Draw("HIST"); hs->Draw("E1 SAME"); ha->Draw("HIST SAME");
    TLegend* lg = new TLegend(0.17, 0.74, 0.70, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.055);
    lg->AddEntry(hs, "Candidates #minus accidental", "lp"); lg->AddEntry(ha, "Accidental", "l"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/CutFlow_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/CutFlow_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

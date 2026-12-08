#include "TFile.h"
#include "TTree.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"

// IBD candidates after the time coincidence (2-100 us) and isolation: prompt vs delayed energy, candidates and the accidental
// control sample (1000-1100 us, x 0.98), same colour scale. -> results/ibd_background/IBDCandidate2D_nGd.pdf
void IBDCandidate2D(const char* tag = "AllRuns75", double days = 107.75) {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetNumberContours(60); gStyle->SetPalette(kBird);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US; TFile f(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, tag));
    TH2D* h[2]; const char* nm[2] = {"IBD candidates", "Accidental control sample (#times 0.98)"};
    for (int o = 0; o < 2; o++) { h[o] = new TH2D(Form("h2%d", o), Form("%s;Prompt energy [MeV];Delayed energy [MeV]", nm[o]), 44, 1.2, 10, 20, 6, 10);
        TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); h[o]->Fill(NpeToMeV(p._s1_energy), NpeToMeV(p._s2_energy)); }
        h[o]->Scale((o ? sc : 1.0) / days); }
    double zmax = std::max(h[0]->GetMaximum(), h[1]->GetMaximum());
    TCanvas* cv = new TCanvas("c2D", "", 1600, 700); cv->Divide(2, 1, 0.003, 0.003);
    for (int o = 0; o < 2; o++) { cv->cd(o + 1); gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.15); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.09);
        h[o]->SetMaximum(zmax); h[o]->GetXaxis()->SetTitleSize(0.055); h[o]->GetYaxis()->SetTitleSize(0.055); h[o]->GetXaxis()->SetLabelSize(0.05); h[o]->GetYaxis()->SetLabelSize(0.05); h[o]->GetZaxis()->SetLabelSize(0.045); h[o]->GetYaxis()->SetTitleOffset(1.0);
        h[o]->GetZaxis()->SetTitle("Pairs / day / bin"); h[o]->GetZaxis()->SetTitleSize(0.05); h[o]->GetZaxis()->SetTitleOffset(1.1); h[o]->SetTitleSize(0.06, ""); h[o]->Draw("COLZ"); gPad->RedrawAxis(); }
    TString svg = "results/ibd_background/IBDCandidate2D_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/IBDCandidate2D_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("candidates %.1f /day, accidental %.1f /day\n", h[0]->Integral(), h[1]->Integral());
}

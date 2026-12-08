#include "TFile.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TF1.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include <fstream>
#include <vector>
#include "../Essential/AnalysisCondition.h"

// Net nGd rate per run (candidate - 0.98 x accidental) for a run list, grouped by VETO configuration (C1-C5) and the runs added
// after 4363; constant fit over all runs. Runs shorter than 0.3 day are skipped. -> results/ibd_background/RunTrend_nGd.pdf
void RunTrend(const char* runlist = "results/misc/AllRuns75_runlist.txt") {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    auto grp = [](int r) { return r <= 4334 ? 0 : r == 4340 ? 1 : r == 4341 ? 2 : r <= 4346 ? 3 : r <= 4363 ? 4 : 5; };
    const char* gn[6] = {"C1", "C2", "C3", "C4", "C5", "4364-4369 (new)"}; int col[6] = {kAzure + 2, kOrange + 7, kGreen + 2, kMagenta + 1, kRed + 1, kBlack};
    TGraphErrors* g[6]; for (int k = 0; k < 6; k++) g[k] = new TGraphErrors(); TGraphErrors* all = new TGraphErrors();
    double sC[6] = {0}, sA[6] = {0}, sL[6] = {0};
    for (int r : runs) { TFile f(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, r)); if (f.IsZombie()) continue;
        double c = ((TTree*)f.Get("T_IBD"))->GetEntries(), a = ((TTree*)f.Get("T_IBD_Acci"))->GetEntries();
        double lv = (((TParameter<double>*)f.Get("live_sec"))->GetVal() - ((TParameter<double>*)f.Get("veto_dead_sec"))->GetVal()) / 86400; if (lv < 0.3) continue;
        int k = grp(r); double y = (c - sc * a) / lv, e = std::sqrt(c + sc * sc * a) / lv;
        g[k]->SetPoint(g[k]->GetN(), r, y); g[k]->SetPointError(g[k]->GetN() - 1, 0, e); all->SetPoint(all->GetN(), r, y); all->SetPointError(all->GetN() - 1, 0, e);
        sC[k] += c; sA[k] += a; sL[k] += lv; }
    TF1* f0 = new TF1("f0", "pol0", 4230, 4375); all->Fit(f0, "QN");
    TCanvas* cv = new TCanvas("cRT", "", 1400, 700); gPad->SetLeftMargin(0.09); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05);
    TH1D* fr = new TH1D("fr", ";Run;(Candidate #minus Acci) / day", 1, 4230, 4375); fr->SetMinimum(0); fr->SetMaximum(130);
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(0.85); fr->Draw();
    TLine* l = new TLine(4230, f0->GetParameter(0), 4375, f0->GetParameter(0)); l->SetLineStyle(2); l->SetLineWidth(2); l->SetLineColor(kGray + 2); l->Draw();
    TLegend* lg = new TLegend(0.11, 0.70, 0.96, 0.93); lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.040);
    for (int k = 0; k < 6; k++) { if (!g[k]->GetN()) continue; g[k]->SetMarkerStyle(20); g[k]->SetMarkerSize(1.0); g[k]->SetMarkerColor(col[k]); g[k]->SetLineColor(col[k]); g[k]->SetLineWidth(2); g[k]->Draw("P SAME");
        lg->AddEntry(g[k], Form("%s: %.1f #pm %.1f / day", gn[k], (sC[k] - sc * sA[k]) / sL[k], std::sqrt(sC[k] + sc * sc * sA[k]) / sL[k]), "p"); }
    lg->AddEntry(l, Form("constant fit: %.1f / day, #chi^{2}/ndf = %.0f / %d", f0->GetParameter(0), f0->GetChisquare(), f0->GetNDF()), "l"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/RunTrend_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/RunTrend_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("%d runs, constant %.2f +- %.2f /day, chi2/ndf %.1f/%d\n", all->GetN(), f0->GetParameter(0), f0->GetParError(0), f0->GetChisquare(), f0->GetNDF());
}

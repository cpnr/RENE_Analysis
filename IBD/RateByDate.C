#include "TFile.h"
#include "TTree.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TDatime.h"
#include "TParameter.h"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include "../Essential/AnalysisCondition.h"

// Net nGd rate per run vs calendar date (poster version: one series, mean line, large fonts). Run start dates from
// results/misc/ibd_status/run_power_table.csv; runs after its last entry are placed one day apart. -> results/ibd_background/RateByDate_nGd.pdf
void RateByDate(const char* runlist = "results/misc/AllRuns75_runlist.txt", const char* dates = "results/misc/ibd_status/run_power_table.csv") {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    std::map<int, double> t0; { std::ifstream in(dates); std::string line; std::getline(in, line);
        while (std::getline(in, line)) { std::stringstream ss(line); std::string r, d; std::getline(ss, r, ','); std::getline(ss, d, ','); int y, mo, da, h, mi; if (sscanf(d.c_str(), "%d-%d-%d %d:%d", &y, &mo, &da, &h, &mi) == 5) t0[std::stoi(r)] = TDatime(y, mo, da, h, mi, 0).Convert(); } }
    std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    int lastKnown = 0; for (auto& kv : t0) lastKnown = std::max(lastKnown, kv.first);
    TGraphErrors* g = new TGraphErrors(); double sC = 0, sA = 0, sL = 0, tmin = 1e12, tmax = 0;
    for (int r : runs) { TFile f(Form("%sStep3/step4_Run%06d_nGd.root", SAMPLE_DIR, r)); if (f.IsZombie()) continue;
        double c = ((TTree*)f.Get("T_IBD"))->GetEntries(), a = ((TTree*)f.Get("T_IBD_Acci"))->GetEntries();
        double lv = (((TParameter<double>*)f.Get("live_sec"))->GetVal() - ((TParameter<double>*)f.Get("veto_dead_sec"))->GetVal()) / 86400; if (lv < 0.3) continue;
        double t = t0.count(r) ? t0[r] : t0[lastKnown] + 86400.0 * (r - lastKnown); t += 0.5 * lv * 86400;   // centre of the run
        int k = g->GetN(); g->SetPoint(k, t, (c - sc * a) / lv); g->SetPointError(k, 0.5 * lv * 86400, std::sqrt(c + sc * sc * a) / lv); sC += c; sA += a; sL += lv; tmin = std::min(tmin, t - lv * 43200); tmax = std::max(tmax, t + lv * 43200); }
    double mean = (sC - sc * sA) / sL, emean = std::sqrt(sC + sc * sc * sA) / sL;
    TCanvas* cv = new TCanvas("cRD", "", 1600, 640); gPad->SetLeftMargin(0.10); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.17); gPad->SetTopMargin(0.05);
    TH1D* fr = new TH1D("fr", ";Date (2026);Candidates – accidentals / day", 1, tmin - 3 * 86400, tmax + 3 * 86400); fr->SetMinimum(0); fr->SetMaximum(120);
    fr->GetXaxis()->SetTimeDisplay(1); fr->GetXaxis()->SetTimeFormat("%b %d"); fr->GetXaxis()->SetTimeOffset(0, "gmt"); fr->GetXaxis()->SetNdivisions(508);
    fr->GetXaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetTitleSize(0.07); fr->GetXaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetTitleOffset(0.65); fr->GetXaxis()->SetTitleOffset(1.1); fr->Draw();
    TLine* l = new TLine(tmin - 3 * 86400, mean, tmax + 3 * 86400, mean); l->SetLineStyle(1); l->SetLineWidth(3); l->SetLineColor(kRed + 1); l->Draw();
    g->SetMarkerStyle(20); g->SetMarkerSize(1.3); g->SetMarkerColor(kAzure + 2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->Draw("P SAME");
    TLegend* lg = new TLegend(0.12, 0.80, 0.50, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.06);
    lg->AddEntry(l, Form("%.1f \u00b1 %.1f / day", mean, emean), "l"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/RateByDate_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/RateByDate_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    TDatime a((UInt_t)tmin), b((UInt_t)tmax); printf("%d runs, %s to %s, mean %.2f +- %.2f /day\n", g->GetN(), a.AsSQLString(), b.AsSQLString(), mean, emean);
}

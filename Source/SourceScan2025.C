#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TH1D.h"
#include "TStyle.h"
#include "TSystem.h"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <string>
#include <cmath>

// 2025 source position scans (from the user's slides, results/misc/calibration/source_position_scan_2025.csv, pre-processed into
// Source/SourceScan2025.txt: axis source pos QA QB): charge asymmetry A = (QB-QA)/(QA+QB) vs X (PMT axis) and vs Z (vertical), and the total
// NPE vs Z relative to the centre. PMT A at +X, PMT B at -X; Z = 0 is the target centre. -> results/calibration/SourceScan2025.pdf
void SourceScan2025(const char* in = "Source/SourceScan2025.txt") {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    struct P { double pos, qa, qb; }; std::map<std::string, std::vector<P>> X, Z; std::ifstream f(in); std::string line;
    while (std::getline(f, line)) { std::stringstream ss(line); std::string ax, lab; double pos, qa, qb; std::getline(ss, ax, '\t'); std::getline(ss, lab, '\t'); ss >> pos >> qa >> qb; (ax == "X" ? X : Z)[lab].push_back({pos, qa, qb}); }
    auto asym = [](const P& p) { return (p.qb - p.qa) / (p.qa + p.qb); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    auto pad = [] { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); gPad->SetGridy(); };
    int cols[4] = {kAzure + 2, kRed + 1, kGreen + 2, kOrange + 7}; int mk[4] = {20, 21, 22, 23};
    TCanvas* cv = new TCanvas("cSS", "", 2100, 700); cv->Divide(3, 1, 0.004, 0.004);
    // (a) A vs X
    cv->cd(1); pad(); TH1D* fa = new TH1D("fa", ";Source X [cm]  (PMT A at +X, PMT B at #minusX);A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})", 1, -30, 30); fa->SetMinimum(-0.1); fa->SetMaximum(0.3); ax(fa); fa->Draw();
    TLegend* la = new TLegend(0.50, 0.72, 0.96, 0.94); la->SetBorderSize(0); la->SetFillStyle(0); la->SetTextSize(0.04); int k = 0;
    for (auto& kv : X) { TGraph* g = new TGraph(); for (auto& p : kv.second) g->SetPoint(g->GetN(), p.pos, asym(p)); g->Sort(); g->SetMarkerStyle(mk[k % 4]); g->SetMarkerColor(cols[k % 4]); g->SetLineColor(cols[k % 4]); g->SetMarkerSize(1.4); g->SetLineWidth(2); g->Draw("PL SAME"); la->AddEntry(g, kv.first.c_str(), "pl"); k++; }
    TLine* z1 = new TLine(-30, 0, 30, 0); z1->SetLineStyle(2); z1->Draw(); la->Draw(); gPad->RedrawAxis();
    // (b) A vs Z
    cv->cd(2); pad(); TH1D* fb = new TH1D("fb", ";Source Z [cm]  (0 = centre, + = up);A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})", 1, -35, 30); fb->SetMinimum(0.0); fb->SetMaximum(0.2); ax(fb); fb->Draw();
    TLegend* lb = new TLegend(0.18, 0.72, 0.80, 0.94); lb->SetBorderSize(0); lb->SetFillStyle(0); lb->SetTextSize(0.04); k = 0; std::vector<TGraph*> gz;
    for (auto& kv : Z) { TGraph* g = new TGraph(); for (auto& p : kv.second) g->SetPoint(g->GetN(), p.pos, asym(p)); g->Sort(); g->SetMarkerStyle(mk[k % 4]); g->SetMarkerColor(cols[k % 4]); g->SetLineColor(cols[k % 4]); g->SetMarkerSize(1.4); g->SetLineWidth(2); g->Draw("PL SAME"); lb->AddEntry(g, kv.first.c_str(), "pl"); gz.push_back(g); k++; }
    lb->Draw(); gPad->RedrawAxis();
    // (c) total NPE vs Z relative to Z = 0
    cv->cd(3); pad(); TH1D* fc = new TH1D("fc", ";Source Z [cm]  (0 = centre, + = up);(Q_{A} + Q_{B}) / value at Z = 0", 1, -35, 30); fc->SetMinimum(0.85); fc->SetMaximum(1.1); ax(fc); fc->Draw();
    TLegend* lc = new TLegend(0.18, 0.18, 0.80, 0.40); lc->SetBorderSize(0); lc->SetFillStyle(0); lc->SetTextSize(0.04); k = 0;
    for (auto& kv : Z) { double q0 = 0; for (auto& p : kv.second) if (std::fabs(p.pos) < 1e-6) q0 = p.qa + p.qb; if (q0 <= 0) continue;
        TGraph* g = new TGraph(); for (auto& p : kv.second) g->SetPoint(g->GetN(), p.pos, (p.qa + p.qb) / q0); g->Sort(); g->SetMarkerStyle(mk[k % 4]); g->SetMarkerColor(cols[k % 4]); g->SetLineColor(cols[k % 4]); g->SetMarkerSize(1.4); g->SetLineWidth(2); g->Draw("PL SAME"); lc->AddEntry(g, kv.first.c_str(), "pl"); k++; }
    TLine* z3 = new TLine(-35, 1, 30, 1); z3->SetLineStyle(2); z3->Draw(); lc->Draw(); gPad->RedrawAxis();
    TString svg = "results/calibration/SourceScan2025.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/calibration/SourceScan2025.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    for (auto& kv : Z) { printf("%s:", kv.first.c_str()); for (auto& p : kv.second) printf("  Z%+.0f A %.3f tot %.0f", p.pos, asym(p), p.qa + p.qb); printf("\n"); }
}

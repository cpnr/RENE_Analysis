#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TLatex.h"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>

// In-situ ranking of the PSD methods on the IBD runs (results/misc/psd/psd_methods_ibd.csv from PSDMethodsIBD.C): recoil-like excess of
// net candidate prompts beyond the accidental 90 % (or 10 %) quantile, minus the same for the delayed n-Gd gammas (control),
// per prompt-energy slice; PMT B and A+B only (PMT A cannot be calibrated in the IBD state). -> results/ibd_background/PSD_MethodsIBD.pdf
void PSDMethodsDraw(int nTop = 14) {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(3);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    struct R { double exl, exh, err; }; std::map<std::string, std::map<std::string, R>> D; std::ifstream in("results/misc/psd/psd_methods_ibd.csv"); std::string line; std::getline(in, line);
    while (std::getline(in, line)) { std::stringstream ss(line); std::string c[11]; for (int i = 0; i < 11; i++) std::getline(ss, c[i], ','); D[c[0]][c[1]] = {std::stod(c[9]), std::stod(c[10]), std::stod(c[8])}; }
    struct M { std::string name; bool high; double ctrl, v[3], e[3]; }; std::vector<M> ms;
    for (auto& kv : D) { const std::string& n = kv.first; if (n.size() < 3 || (n.substr(n.size() - 2) != "_B" && n.substr(n.size() - 3) != "_AB")) continue;
        auto& s = kv.second; if (!s.count("p1.2-2") || !s.count("d6-10")) continue; bool high = s["p1.2-2"].exh >= s["p1.2-2"].exl;
        auto ex = [&](const std::string& k) { return high ? s[k].exh : s[k].exl; }; M m; m.name = n; m.high = high; m.ctrl = ex("d6-10");
        const char* sl[3] = {"p1.2-2", "p2-3", "p3-4"}; for (int i = 0; i < 3; i++) { if (!s.count(sl[i])) { m.v[i] = -9; m.e[i] = 0; continue; } m.v[i] = ex(sl[i]) - m.ctrl; m.e[i] = std::sqrt(s[sl[i]].err * s[sl[i]].err + s["d6-10"].err * s["d6-10"].err); }
        ms.push_back(m); }
    std::sort(ms.begin(), ms.end(), [](const M& a, const M& b) { return a.v[0] > b.v[0]; }); if ((int)ms.size() > nTop) ms.resize(nTop);
    int n = ms.size(); TCanvas* cv = new TCanvas("cPM", "", 1600, 900); cv->cd(); gPad->SetLeftMargin(0.33); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.04); gPad->SetGridx();
    TH1D* fr = new TH1D("fr", ";Net prompt excess beyond the accidental 90% quantile #minus delayed-#gamma control;", 1, -0.05, 0.40); fr->SetMinimum(0); fr->SetMaximum(n);
    fr->GetXaxis()->SetTitleSize(0.035); fr->GetXaxis()->SetTitleOffset(1.4); fr->GetXaxis()->SetLabelSize(0.035); fr->GetYaxis()->SetLabelSize(0.0); fr->GetYaxis()->SetTickLength(0); fr->Draw();
    TLine* z = new TLine(0, 0, 0, n); z->SetLineStyle(2); z->Draw();
    int col[3] = {kAzure + 2, kGreen + 2, kOrange + 7}; const char* sn[3] = {"prompt 1.2-2 MeV", "2-3 MeV", "3-4 MeV"}; TGraphErrors* g[3];
    TLegend* lg = new TLegend(0.74, 0.76, 0.96, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    for (int i = 0; i < 3; i++) { g[i] = new TGraphErrors(); for (int k = 0; k < n; k++) { if (ms[k].v[i] < -8) continue; int p = g[i]->GetN(); g[i]->SetPoint(p, ms[k].v[i], n - k - 0.5 + 0.22 * (1 - i)); g[i]->SetPointError(p, ms[k].e[i], 0); }
        g[i]->SetMarkerStyle(i == 0 ? 20 : i == 1 ? 21 : 22); g[i]->SetMarkerSize(1.3); g[i]->SetMarkerColor(col[i]); g[i]->SetLineColor(col[i]); g[i]->SetLineWidth(2); g[i]->Draw("P SAME"); lg->AddEntry(g[i], sn[i], "p"); }
    lg->Draw();
    TLatex tx; tx.SetTextFont(132); tx.SetTextSize(0.031); tx.SetTextAlign(32); tx.SetNDC();
    for (int k = 0; k < n; k++) tx.DrawLatex(0.325, 0.12 + 0.84 * (n - k - 0.5) / n, Form("%s (%s tail, ctrl %+.2f)", ms[k].name.c_str(), ms[k].high ? "upper" : "lower", ms[k].ctrl));
    gPad->RedrawAxis();
    TString svg = "results/ibd_background/PSD_MethodsIBD.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_MethodsIBD.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("%d methods drawn\n", n);
}

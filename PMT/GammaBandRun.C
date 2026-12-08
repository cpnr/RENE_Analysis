#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TH1D.h"
#include "TStyle.h"
#include "TSystem.h"
#include <fstream>
#include <string>

// Per-run gamma band of the PSD variables (results/misc/psd/gamma_band_per_run.txt, RENE4): median of accidental prompts, 1.2-3 MeV,
// |A| < 0.2, for PMT B tail fraction (CFD+80..480) and the PROSPECT short window (A+B, CFD+40..120 / -12..120). The AmBe n-gamma
// separation of each variable is drawn as a dashed band for scale. -> results/ibd_background/PSD_GammaBand_perRun.pdf
void GammaBandRun(const char* in = "results/misc/psd/gamma_band_per_run.txt") {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TGraphErrors* gB = new TGraphErrors(); TGraphErrors* gP = new TGraphErrors(); std::ifstream f(in); std::string line; double sB = 0, sP = 0, s2B = 0, s2P = 0; int n = 0;
    while (std::getline(f, line)) { if (line.empty() || line[0] == '#') continue; int run, na; double mb, mp; if (sscanf(line.c_str(), "%d %d %lf %lf", &run, &na, &mb, &mp) != 4) continue;
        double eb = 1.25 * 0.0335 / std::sqrt(na), ep = 1.25 * 0.0291 / std::sqrt(na);   // median error ~ 1.25 sigma / sqrt(N), sigma from the IBD accidental widths
        gB->SetPoint(n, run, mb); gB->SetPointError(n, 0, eb); gP->SetPoint(n, run, mp); gP->SetPointError(n, 0, ep); sB += mb; sP += mp; s2B += mb * mb; s2P += mp * mp; n++; }
    double mB = sB / n, mP = sP / n, rB = std::sqrt(s2B / n - mB * mB), rP = std::sqrt(s2P / n - mP * mP);
    TCanvas* cv = new TCanvas("cGB", "", 1400, 1000); cv->Divide(1, 2, 0.004, 0.004);
    auto panel = [&](int ip, TGraphErrors* g, double mean, double rms, double sep, const char* ttl, const char* ytit, int col) {
        cv->cd(ip); gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10);
        TH1D* fr = new TH1D(Form("fr%d", ip), Form("%s;Run;%s", ttl, ytit), 1, 4230, 4370); fr->SetMinimum(mean - 2.2 * sep); fr->SetMaximum(mean + 1.4 * sep);   // legend sits in the empty band below the points
        fr->GetXaxis()->SetTitleSize(0.055); fr->GetYaxis()->SetTitleSize(0.055); fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetTitleOffset(0.95); fr->Draw();
        TLine* l0 = new TLine(4230, mean, 4370, mean); l0->SetLineColor(kGray + 2); l0->Draw();
        TLine* l1 = new TLine(4230, mean + sep, 4370, mean + sep); l1->SetLineStyle(2); l1->SetLineColor(kRed + 1); l1->SetLineWidth(2); l1->Draw();
        g->SetMarkerStyle(20); g->SetMarkerSize(1.1); g->SetMarkerColor(col); g->SetLineColor(col); g->Draw("P SAME");
        TLegend* lg = new TLegend(0.13, 0.16, 0.75, 0.34); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        lg->AddEntry(g, Form("accidental-prompt median per run: mean %.4f, rms %.4f", mean, rms), "p"); lg->AddEntry(l1, Form("AmBe neutron median (+%.3f above the #gamma band)", sep), "l"); lg->Draw(); gPad->RedrawAxis(); };
    panel(1, gB, mB, rB, 0.045, "PMT B tail fraction, Q(CFD+80..480) / Q(total)", "median (1.2-3 MeV, |A| < 0.2)", kAzure + 2);
    panel(2, gP, mP, rP, 0.033, "PROSPECT short window, A+B, Q(CFD+40..120) / Q(CFD-12..120)", "median (1.2-3 MeV, |A| < 0.2)", kGreen + 2);
    TString svg = "results/ibd_background/PSD_GammaBand_perRun.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_GammaBand_perRun.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("runs %d: B mean %.4f rms %.4f | P50 AB mean %.4f rms %.4f\n", n, mB, rB, mP, rP);
}

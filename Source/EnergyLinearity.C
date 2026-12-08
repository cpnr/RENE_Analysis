#include "TGraphErrors.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "TStyle.h"
#include "TSystem.h"

// Conference version of the energy conversion (EnergyConversion2.C inputs: centre-run charge with spatial and measurement errors,
// MC correction factors c1*c2*c3): (left) charge vs energy with the conversion function, (right) charge/energy with the fit and
// the residual. -> results/ibd_background/EnergyConversion.pdf
void EnergyLinearity() {
    gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz");
    const int N = 4; const char* nm[N] = {"^{65}Zn", "n-H", "^{60}Co", "^{252}Cf (n-Gd)"};
    double E[N] = {1.1116, 2.223, 2.506, 8.000}, ez[N] = {0, 0, 0, 0};
    double q[N] = {622.80, 1341.53, 1459.09, 4563.70}, es[N] = {4.80, 14.76, 12.18, 22.91}, em[N] = {1.11, 0.83, 0.26, 2.04};
    double c1[N] = {0.9995, 0.9993, 1.0549, 1.0604}, e1[N] = {0.0004, 0.0008, 0.0003, 0.0004};
    double c2[N] = {0.9220, 0.9578, 0.9632, 0.9915}, e2[N] = {0.0003, 0.0003, 0.0002, 0.0002};
    double c3[N] = {1.0194, 1.0168, 1.0162, 1.0078}, e3[N] = {0.0006, 0.0004, 0.0003, 0.0003};
    double Q[N], eQ[N], L[N], eL[N];
    for (int i = 0; i < N; i++) { Q[i] = q[i] * c1[i] * c2[i] * c3[i];
        double r2 = (es[i] * es[i] + em[i] * em[i]) / (q[i] * q[i]) + std::pow(e1[i] / c1[i], 2) + std::pow(e2[i] / c2[i], 2) + std::pow(e3[i] / c3[i], 2);
        eQ[i] = Q[i] * std::sqrt(r2); L[i] = Q[i] / E[i]; eL[i] = eQ[i] / E[i]; }
    TGraphErrors* gQ = new TGraphErrors(N, E, Q, ez, eQ); TGraphErrors* gL = new TGraphErrors(N, E, L, ez, eL);
    TF1* fQ = new TF1("fQ", "x*([0]*(1.0-[1]/(1.0-TMath::Exp(-[2]*x-[3]))))", 0.8, 8.5); fQ->SetParameters(607, 0.32, 1.375, 0.0101); fQ->FixParameter(2, 1.375); fQ->FixParameter(3, 0.0101);
    fQ->SetParLimits(0, 400, 900); fQ->SetParLimits(1, 0, 0.99); gQ->Fit(fQ, "QRMBN");
    TF1* fL = new TF1("fL", "[0]*(1.0-[1]/(1.0-TMath::Exp(-[2]*x-[3])))", 0.5, 9.0); for (int k = 0; k < 4; k++) fL->SetParameter(k, fQ->GetParameter(k));
    for (TF1* f : {fQ, fL}) { f->SetLineColor(kRed + 1); f->SetLineWidth(2); f->SetNpx(400); }
    for (TGraphErrors* g : {gQ, gL}) { g->SetMarkerStyle(20); g->SetMarkerSize(2.0); g->SetLineWidth(2); g->SetMarkerColor(kBlack); }
    TCanvas* cv = new TCanvas("cEL", "", 1800, 800);
    TPad* pl = new TPad("pl", "", 0.0, 0.0, 0.5, 1.0); pl->SetLeftMargin(0.17); pl->SetRightMargin(0.04); pl->SetBottomMargin(0.14); pl->SetTopMargin(0.05); pl->Draw();
    TPad* pt = new TPad("pt", "", 0.5, 0.36, 1.0, 1.0); pt->SetLeftMargin(0.17); pt->SetRightMargin(0.04); pt->SetBottomMargin(0.0); pt->SetTopMargin(0.0725); pt->Draw();
    TPad* pb = new TPad("pb", "", 0.5, 0.0, 1.0, 0.36); pb->SetLeftMargin(0.17); pb->SetRightMargin(0.04); pb->SetBottomMargin(0.42); pb->SetTopMargin(0.0); pb->Draw();
    TLatex lab; lab.SetTextFont(132);
    // left: charge vs energy
    pl->cd(); TH1D* fr = new TH1D("frl", ";Energy [MeV];Charge [p.e.]", 1, 0, 9); fr->SetMinimum(0); fr->SetMaximum(6000);
    fr->GetXaxis()->SetTitleSize(0.06); fr->GetYaxis()->SetTitleSize(0.06); fr->GetXaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetLabelSize(0.05); fr->GetYaxis()->SetTitleOffset(1.35); fr->Draw();
    fQ->Draw("SAME"); gQ->Draw("P SAME"); lab.SetTextSize(0.05);
    // labels on the side away from the rising line: upper-left (align 32) or lower-right (align 12)
    const double dxL[N] = {+0.25, -0.25, +0.25, -0.25}, dyL[N] = {-250, +250, -250, +250}; const int alL[N] = {13, 31, 13, 31};
    for (int i = 0; i < N; i++) { lab.SetTextAlign(alL[i]); lab.DrawLatex(E[i] + dxL[i], Q[i] + dyL[i], nm[i]); }
    pl->RedrawAxis();
    // right top: charge / energy
    pt->cd(); TH1D* ft = new TH1D("frt", ";;Charge / energy [p.e./MeV]", 1, 0, 9); ft->SetMinimum(491); ft->SetMaximum(650);
    ft->GetYaxis()->SetTitleSize(0.065); ft->GetYaxis()->SetLabelSize(0.055); ft->GetYaxis()->SetTitleOffset(1.2); ft->GetXaxis()->SetLabelSize(0); ft->Draw();
    fL->Draw("SAME"); gL->Draw("P SAME"); lab.SetTextSize(0.055);
    const double dxR[N] = {+0.25, -0.25, +0.10, -0.20}, dyR[N] = {-8, +10, +14, -14}; const int alR[N] = {13, 31, 11, 33};
    for (int i = 0; i < N; i++) { lab.SetTextAlign(alR[i]); lab.DrawLatex(E[i] + dxR[i], L[i] + dyR[i], nm[i]); }
    pt->RedrawAxis();
    // right bottom: residual
    pb->cd(); pb->SetGridy(); double r[N], er[N]; for (int i = 0; i < N; i++) { double v = fL->Eval(E[i]); r[i] = (L[i] - v) / v * 100; er[i] = eL[i] / v * 100; }
    TGraphErrors* gR = new TGraphErrors(N, E, r, ez, er); gR->SetMarkerStyle(20); gR->SetMarkerSize(2.0); gR->SetLineWidth(2);
    TH1D* fb = new TH1D("frb", ";Energy [MeV];Residual [%]", 1, 0, 9); fb->SetMinimum(-2.5); fb->SetMaximum(2.5);
    fb->GetXaxis()->SetTitleSize(0.12); fb->GetYaxis()->SetTitleSize(0.11); fb->GetXaxis()->SetLabelSize(0.10); fb->GetYaxis()->SetLabelSize(0.10); fb->GetYaxis()->SetTitleOffset(0.70); fb->GetXaxis()->SetTitleOffset(1.2); fb->GetYaxis()->SetNdivisions(505); fb->Draw();
    TLine* z = new TLine(0, 0, 9, 0); z->SetLineColor(kRed + 1); z->SetLineWidth(2); z->Draw(); gR->Draw("P SAME"); pb->RedrawAxis();
    TString svg = "results/ibd_background/EnergyConversion.svg"; cv->Print(svg, "svg");
    gSystem->Exec("sed -i -e 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' -e 's/\\&#8722;/\\&#8211;/g' " + svg + " && rsvg-convert -f pdf -o results/ibd_background/EnergyConversion.pdf " + svg + " && rm -f " + svg);
    printf("p0 = %.1f +- %.1f, p1 = %.3f +- %.3f; residuals:", fQ->GetParameter(0), fQ->GetParError(0), fQ->GetParameter(1), fQ->GetParError(1)); for (int i = 0; i < N; i++) printf(" %.2f%%", r[i]); printf("\n");
}

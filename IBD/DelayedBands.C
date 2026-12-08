#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <algorithm>
#include "../Essential/AnalysisCondition.h"

// nGd IBD candidates (all 69 runs): split by delayed energy (low band 6-7.5 MeV vs n-Gd peak 7.5-9 MeV)
// and show which prompts and dT each band is paired with. Candidate - Acci, per day.
// dT fit: A exp(-dT/tau) + slow exp(-dT/tauSlow); slow shape and mean level in 2-100 us (per 5 us per day) fixed from the off-window scan (AcciSlowScan).
void DelayedBands(const char* tag = "AllRuns69", double days = 102.05, double lo1 = 6.0, double hi1 = 7.5, double lo2 = 7.5, double hi2 = 9.0, double tauSlow = 183, double slow1 = 0.689, double slow2 = 0.725) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TFile f(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, tag));
    TH1D *hD[2], *hP[3][2], *hT[3][2];
    for (int o = 0; o < 2; o++) {
        hD[o] = new TH1D(Form("D%d", o), ";Delayed energy [MeV];(Candidate #minus Acci) / day / 0.1 MeV", 40, 6, 10);
        hD[o]->Sumw2();
        for (int k = 0; k < 3; k++) { hP[k][o] = new TH1D(Form("P%d%d", k, o), "", 44, 1.2, 10); hT[k][o] = new TH1D(Form("T%d%d", k, o), "", 20, 0, 100); hP[k][o]->Sumw2(); hT[k][o]->Sumw2(); }
        TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); double ep = NpeToMeV(p._s1_energy), ed = NpeToMeV(p._s2_energy), dt = o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
            hD[o]->Fill(ed);
            int k = (ed >= lo1 && ed < hi1) ? 0 : (ed >= lo2 && ed < hi2) ? 1 : 2;
            hP[k][o]->Fill(ep); hT[k][o]->Fill(dt);
        }
    }
    auto net = [&](TH1D* c, TH1D* a) { TH1D* h = (TH1D*)c->Clone(); h->Add(a, -sc); h->Scale(1. / days); return h; };
    // shape test: chi2 between the two area-normalised spectra over bins [b0, b1]
    auto shape = [](TH1D* a, TH1D* b, int b0, int b1, int& nd) { double na = a->Integral(b0, b1), nb = b->Integral(b0, b1), chi = 0; nd = -1;
        for (int i = b0; i <= b1; i++) { double ex = a->GetBinError(i) / na, ey = b->GetBinError(i) / nb; if (ex * ex + ey * ey <= 0) continue;
            chi += std::pow(a->GetBinContent(i) / na - b->GetBinContent(i) / nb, 2) / (ex * ex + ey * ey); nd++; } return chi; };
    TH1D* D = net(hD[0], hD[1]); TH1D *P[3], *T[3]; for (int k = 0; k < 3; k++) { P[k] = net(hP[k][0], hP[k][1]); T[k] = net(hT[k][0], hT[k][1]); }
    int col[2] = {kOrange + 7, kAzure + 2};
    const char* nm[2] = {Form("delayed %.1f-%.1f MeV", lo1, hi1), Form("delayed %.1f-%.1f MeV", lo2, hi2)};
    TCanvas* cv = new TCanvas("cDB", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto style = [](TH1D* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); };
    // 1. delayed spectrum with the two bands coloured
    cv->cd(1); pad(); style(D);
    D->SetLineColor(kBlack); D->SetMarkerColor(kBlack); D->SetLineWidth(1); D->SetMinimum(0); D->SetMaximum(D->GetMaximum() * 1.45); D->Draw("HIST E");
    TH1D* B[2]; double lo[2] = {lo1, lo2}, hi[2] = {hi1, hi2};
    for (int k = 0; k < 2; k++) { B[k] = (TH1D*)D->Clone(Form("B%d", k)); for (int b = 1; b <= B[k]->GetNbinsX(); b++) { double x = B[k]->GetBinCenter(b); if (x < lo[k] || x > hi[k]) { B[k]->SetBinContent(b, 0); B[k]->SetBinError(b, 0); } }
        B[k]->SetFillColorAlpha(col[k], 0.35); B[k]->SetLineColor(col[k]); B[k]->Draw("HIST same"); }
    D->Draw("E same");
    TLegend* l1 = new TLegend(0.18, 0.78, 0.95, 0.92); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.042);
    for (int k = 0; k < 2; k++) l1->AddEntry(B[k], Form("%s: %.1f / day", nm[k], P[k]->Integral()), "f"); l1->Draw(); gPad->RedrawAxis();
    // 2. prompt spectra of the two bands
    cv->cd(2); pad();
    for (int k = 0; k < 2; k++) { P[k]->SetLineColor(col[k]); P[k]->SetMarkerColor(col[k]); P[k]->SetLineWidth(1); P[k]->SetFillColorAlpha(col[k], 0.25); }
    P[0]->SetTitle(";Prompt energy [MeV];(Candidate #minus Acci) / day / 0.2 MeV"); style(P[0]);
    P[0]->SetMinimum(std::min(0., std::min(P[0]->GetMinimum(), P[1]->GetMinimum()) * 1.2)); P[0]->SetMaximum(std::max(P[0]->GetMaximum(), P[1]->GetMaximum()) * 1.45);
    P[0]->Draw("HIST E"); P[1]->Draw("HIST E same");
    TLegend* l2 = new TLegend(0.40, 0.80, 0.95, 0.92); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.042);
    for (int k = 0; k < 2; k++) l2->AddEntry(P[k], nm[k], "f"); l2->Draw();
    int ndP; double chP = shape(P[0], P[1], 1, P[0]->GetNbinsX(), ndP);
    gPad->RedrawAxis();
    // 3. dT of the two bands, with exponential + flat fits
    cv->cd(3); pad();
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.042);
    for (int k = 0; k < 2; k++) { T[k]->SetLineColor(col[k]); T[k]->SetMarkerColor(col[k]); T[k]->SetLineWidth(1); T[k]->SetFillColorAlpha(col[k], 0.25); }
    T[0]->SetTitle(";#DeltaT [#mus];(Candidate #minus Acci) / day / 5 #mus"); style(T[0]);
    T[0]->SetMinimum(0); T[0]->SetMaximum(std::max(T[0]->GetMaximum(), T[1]->GetMaximum()) * 1.65); T[0]->Draw("HIST E"); T[1]->Draw("HIST E same");
    // fit A exp(-dT/tau) + slow component over 5-100 us; solid = fit, dashed = slow component
    double mslow = 0; for (double x = 2; x < 100; x += 0.01) mslow += std::exp(-x / tauSlow) * 0.01 / 98;   // mean of exp(-t/tauSlow) over 2-100 us
    const double lvl[2] = {slow1, slow2};
    for (int k = 0; k < 2; k++) { TF1* fe = new TF1(Form("fe%d", k), Form("[0]*exp(-x/[1])+[2]*exp(-x/%g)", tauSlow), 5, 100);
        fe->SetParameters(T[k]->GetMaximum(), 30, lvl[k] / mslow); fe->FixParameter(2, lvl[k] / mslow); T[k]->Fit(fe, "QRN");
        fe->SetLineColor(col[k] + 2); fe->SetLineWidth(2); fe->SetNpx(300); fe->Draw("same");
        TF1* fc = new TF1(Form("fc%d", k), Form("[0]*exp(-x/%g)", tauSlow), 5, 100); fc->SetParameter(0, lvl[k] / mslow); fc->SetLineColor(col[k] + 2); fc->SetLineStyle(2); fc->SetLineWidth(2); fc->Draw("same");
        tx.SetTextColor(col[k]); tx.DrawLatex(0.30, 0.88 - 0.06 * k, Form("#tau = %.0f #pm %.0f #mus", fe->GetParameter(1), fe->GetParError(1)));
        printf("dT fit %s: tau %.1f +- %.1f us, slow level %.3f /day/5us fixed, chi2/ndf %.1f/%d\n", nm[k], fe->GetParameter(1), fe->GetParError(1), lvl[k], fe->GetChisquare(), fe->GetNDF()); }
    tx.SetTextColor(kBlack); tx.DrawLatex(0.30, 0.76, Form("dashed: slow component, #tau = %.0f #mus", tauSlow));
    int ndT; double chT = shape(T[0], T[1], T[0]->FindBin(5.01), T[0]->GetNbinsX(), ndT);
    printf("shape test: prompt %.1f/%d p %.3f | dT %.1f/%d p %.3f\n", chP, ndP, TMath::Prob(chP, ndP), chT, ndT, TMath::Prob(chT, ndT));
    gPad->RedrawAxis();
    TString svg = "results/ibd_background/DelayedBands_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/DelayedBands_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("delayed %.1f-%.1f: %.2f /day, prompt mean %.2f MeV | delayed %.1f-%.1f: %.2f /day, prompt mean %.2f MeV\n", lo1, hi1, P[0]->Integral(), P[0]->GetMean(), lo2, hi2, P[1]->Integral(), P[1]->GetMean());
}

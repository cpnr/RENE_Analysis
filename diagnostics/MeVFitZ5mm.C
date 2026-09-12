// Z=5mm(center) calibration sources: convert the background-subtracted raw
// NPE spectrum (hTotQ_raw) to MeV via NpeToMeV, then fit the peak directly
// in MeV (not NPE-then-relabel) so mean/sigma/resolution are all computed
// in MeV space for direct comparison against the NPE-space numbers.
//
// Usage:  root -l -b -q 'diagnostics/MeVFitZ5mm.C+()'
#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TString.h>
#include <TMath.h>
#include <TStyle.h>
#include <iostream>
#include "../essential/AnalysisCondition.h"
#include "../essential/PathCondition.h"

struct SourceDef {
    const char* name;    // display label (LaTeX-style, for plot titles)
    const char* tag;     // filesystem-safe label (for filenames)
    int run;
    double eKnown;      // MeV, known source energy
    double npeLo, npeHi; // hTotQ fit window (NPE), from SourceFitRange.dat
};

static TH1D* RemapToMeV(TH1D* h, const char* nm) {
    int n = h->GetNbinsX();
    std::vector<double> edges(n + 1);
    for (int b = 1; b <= n + 1; ++b) edges[b - 1] = NpeToMeV(h->GetBinLowEdge(b));
    TH1D* out = new TH1D(nm, "", n, edges.data());
    for (int b = 1; b <= n; ++b) { out->SetBinContent(b, h->GetBinContent(b)); out->SetBinError(b, h->GetBinError(b)); }
    return out;
}

void MeVFitZ5mm(int bkgRun = 4084) {
    gStyle->SetOptStat(0); gStyle->SetOptFit(1111);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");

    TString inputDir = "/scratch/junkyo/SampleFiles/Results_Step2/";
    TFile *fBkg = TFile::Open(inputDir + Form("Result_Run%06d.root", bkgRun), "READ");
    if (!fBkg || fBkg->IsZombie()) { std::cerr << "[ERROR] background file missing\n"; return; }
    TH1D *hBkg = (TH1D*)fBkg->Get("hTotQ_raw");

    std::vector<SourceDef> sources = {
        { "^{137}Cs",      "Cs137",     3917, 0.662,  300.0,  500.0 },
        { "^{65}Zn",       "Zn65",      3930, 1.1116, 600.0,  700.0 },
        { "^{22}Na(1.27)", "Na22_127",  3981, 1.277,  600.0,  800.0 },
        { "^{22}Na(Sum)",  "Na22_Sum",  3981, 2.299, 1100.0, 1400.0 },
        { "n-H",           "nH",        3969, 2.223, 1200.0, 1500.0 },
        { "^{60}Co",       "Co60",      3943, 2.506, 1250.0, 1800.0 },
        { "n-Gd(Cf252)",   "nGd_Cf252", 3969, 8.000, 4200.0, 4800.0 },
    };

    TString pdf = RESULT_DIR "MeVFitZ5mm.pdf";
    TCanvas *cDummy = new TCanvas("cDummy", "", 900, 700);
    cDummy->Print(pdf + "[");

    std::cout << "\nSource            Run   E_known(MeV)   MeV_mean         MeV_sigma        Resolution(%)\n";
    std::cout << "---------------------------------------------------------------------------------------\n";

    for (size_t i = 0; i < sources.size(); ++i) {
        const SourceDef& s = sources[i];
        TFile *fSrc = TFile::Open(inputDir + Form("Result_Run%06d.root", s.run), "READ");
        if (!fSrc || fSrc->IsZombie()) { std::cout << "[WARN] missing " << s.name << " run " << s.run << "\n"; continue; }
        TH1D *hSrc = (TH1D*)fSrc->Get("hTotQ_raw");
        if (!hSrc) { std::cout << "[WARN] no hTotQ_raw for run " << s.run << "\n"; continue; }

        TH1D *hSig = (TH1D*)hSrc->Clone(Form("hSig_%zu", i));
        hSig->Add(hBkg, -1.0);

        TH1D *hMeV = RemapToMeV(hSig, Form("hMeV_%zu", i));

        double mevLo = NpeToMeV(s.npeLo), mevHi = NpeToMeV(s.npeHi);

        TCanvas *c = new TCanvas(Form("c_%zu", i), s.name, 900, 700);
        c->SetLeftMargin(0.13); c->SetBottomMargin(0.13);
        hMeV->SetTitle(Form("%s (Run %d)  Z=5mm;Energy [MeV];Entries", s.name, s.run));
        hMeV->GetXaxis()->SetRangeUser(std::max(0.0, mevLo - 1.0), mevHi + 1.5);
        hMeV->SetLineColor(kBlue + 1); hMeV->SetLineWidth(1);
        hMeV->Draw("HIST");

        TF1 *f = new TF1(Form("f_%zu", i), "gaus", mevLo, mevHi);
        f->SetParameters(hMeV->GetMaximum(), s.eKnown, 0.1 * s.eKnown);
        hMeV->Fit(f, "RQ");
        f->SetLineColor(kRed); f->SetLineWidth(2); f->Draw("SAME");

        double mean = f->GetParameter(1), meanErr = f->GetParError(1);
        double sigma = f->GetParameter(2), sigmaErr = f->GetParError(2);
        double resPct = (mean != 0) ? sigma / mean * 100.0 : 0.0;

        TLatex tex; tex.SetNDC(); tex.SetTextFont(132); tex.SetTextSize(0.035);
        tex.DrawLatex(0.55, 0.80, Form("mean = %.4f #pm %.4f MeV", mean, meanErr));
        tex.DrawLatex(0.55, 0.74, Form("sigma = %.4f #pm %.4f MeV", sigma, sigmaErr));
        tex.DrawLatex(0.55, 0.68, Form("Resolution = %.3f %%", resPct));

        c->Print(pdf);
        c->SaveAs(RESULT_DIR + TString(Form("MeVFit_%s_Run%d.png", s.tag, s.run)));

        printf("%-16s  %5d  %10.4f     %8.4f+-%.4f   %8.4f+-%.4f   %8.3f\n",
               s.tag, s.run, s.eKnown, mean, meanErr, sigma, sigmaErr, resPct);

        fSrc->Close();
    }

    TCanvas *cClose = new TCanvas("cClose", "", 900, 700);
    cClose->Print(pdf + "]");
    std::cout << "\n[OUTPUT] " << pdf << "\n";
}

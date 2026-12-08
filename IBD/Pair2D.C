// Pair2D.C
//   Prompt vs delayed energy of time-coincident pairs only (2 < dT < 100 us, no energy or isolation cut), 1.2-20 MeV, 0.2 MeV bins.
//   Per-run input: PromptDelayed2D.C outputs (pd2d_Run<run>.root, histogram h0 = dT [2,100] us, 0.1 MeV bins from 0),
//   rebinned and written to results/misc/pair2d/p2d_<run>.root, then summed.
//
// Usage:   root -l -b -q 'IBD/Pair2D.C+("pd2d_dir", "results/misc/AllRuns75_runlist.txt")'
// Output:  results/ibd_background/Pair2D_nGd.pdf

#include <cstdio>
#include <fstream>
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"

void Pair2D(TString inDir, TString runList = "results/misc/AllRuns75_runlist.txt") {
    TH1::AddDirectory(false);
    gSystem->mkdir("results/misc/pair2d", true);
    TH2D* sum = new TH2D("sum", "", 94, 1.2, 20, 94, 1.2, 20);
    std::ifstream in(runList.Data()); int run, nr = 0;
    while (in >> run) {
        TFile f(Form("%s/pd2d_Run%06d.root", inDir.Data(), run)); if (f.IsZombie()) { printf("missing %d\n", run); continue; }
        TH2D* h = (TH2D*)f.Get("h0"); TH2D* r = (TH2D*)h->Rebin2D(2, 2, "r");   // 0.2 MeV bins from 0
        TH2D* p = new TH2D("p2d", "", 94, 1.2, 20, 94, 1.2, 20);
        for (int i = 1; i <= 94; i++) for (int j = 1; j <= 94; j++) p->SetBinContent(i, j, r->GetBinContent(i + 6, j + 6));   // drop 0-1.2 MeV
        TFile fo(Form("results/misc/pair2d/p2d_%d.root", run), "RECREATE"); p->Write(); fo.Close();
        sum->Add(p); nr++;
    }
    printf("%d runs, %.0f pairs\n", nr, sum->GetEntries() ? sum->Integral() : 0.);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz");
    gStyle->SetLabelSize(0.055, "xyz"); gStyle->SetTitleSize(0.06, "xyz"); gStyle->SetPalette(kRainBow); gStyle->SetNumberContours(50);
    TCanvas* cv = new TCanvas("cP2", "", 1000, 900);
    cv->SetLeftMargin(0.15); cv->SetRightMargin(0.20); cv->SetBottomMargin(0.14); cv->SetTopMargin(0.05); cv->SetLogz();
    sum->UseCurrentStyle();
    sum->GetXaxis()->SetTitle("Prompt energy [MeV]"); sum->GetYaxis()->SetTitle("Delayed energy [MeV]"); sum->GetZaxis()->SetTitle("Pairs");
    sum->GetYaxis()->SetTitleOffset(1.1); sum->GetZaxis()->SetTitleOffset(1.35); sum->SetMinimum(1); sum->Draw("colz");
    TLatex t; t.SetTextFont(132); t.SetNDC(); t.SetTextSize(0.05); t.SetTextAlign(13); t.DrawLatex(0.17, 0.92, "Time coincidence [2, 100] #mus");
    TString svg = "results/ibd_background/Pair2D_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/Pair2D_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/Pair2D_nGd.pdf\n");
}

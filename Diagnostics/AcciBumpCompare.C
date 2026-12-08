// AcciBumpCompare.C
// Compare the S1 (prompt) energy spectrum shape between:
//   - T_Paired      : real coincidence-window pairs (IBD Candidate)
//   - T_Paired_Acci : far-window accidental pairs (already computed, all-pairs)
// If the ~10 MeV bump in T_Paired has the same shape/relative size as in
// T_Paired_Acci, that's strong evidence the bump is accidental (e.g. two
// independent Gd-capture-like events randomly paired), not a real physics
// feature or fast-neutron signal.
//
// Usage:  root -l -b -q 'AcciBumpCompare.C+(4237, CH_NGD)'

#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"

void AcciBumpCompare(int run, int channel = CH_NGD, double veto_cut_us = 150.0,
        double bumpLo = 8.0, double bumpHi = 11.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);

    TFile *f = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str, chTag.Data(), vtag.Data()));
    if (!f || f->IsZombie()) { std::cout << "[ERROR] step3 file missing." << std::endl; return; }

    TTree *tClean = (TTree*)f->Get("T_Paired");
    TTree *tAcci  = (TTree*)f->Get("T_Paired_Acci");
    if (!tClean || !tAcci) { std::cout << "[ERROR] T_Paired/T_Paired_Acci missing." << std::endl; return; }

    IBD_Pair p;
    int nBins = 24; double eMax = 12.0;   // 0.5 MeV/bin
    TH1D *hClean = new TH1D("hClean", "IBD Candidate (real window)", nBins, 0, eMax);
    TH1D *hAcci  = new TH1D("hAcci",  "Accidental (far window)",     nBins, 0, eMax);
    hClean->SetDirectory(0);
    hAcci->SetDirectory(0);

    tClean->SetBranchAddress("pair", &p);
    Long64_t nClean = tClean->GetEntries();
    for (Long64_t i = 0; i < nClean; i++) { tClean->GetEntry(i); hClean->Fill(p._s1_energy / _NPE_MEV); }

    tAcci->SetBranchAddress("pair", &p);
    Long64_t nAcci = tAcci->GetEntries();
    for (Long64_t i = 0; i < nAcci; i++) { tAcci->GetEntry(i); hAcci->Fill(p._s1_energy / _NPE_MEV); }
    f->Close();

    double bumpClean = hClean->Integral(hClean->FindBin(bumpLo), hClean->FindBin(bumpHi) - 1);
    double bumpAcci  = hAcci->Integral(hAcci->FindBin(bumpLo), hAcci->FindBin(bumpHi) - 1);
    double fracClean = bumpClean / nClean;
    double fracAcci  = bumpAcci / nAcci;

    std::cout << "\n==========================================================\n";
    std::cout << "  AcciBumpCompare  Run " << run_str << "  " << chTag.Data()
               << "  bump=[" << bumpLo << "," << bumpHi << "] MeV\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << "  T_Paired      total : " << nClean << ",  in bump : " << bumpClean
               << "  (" << 100.0 * fracClean << "%)\n";
    std::cout << "  T_Paired_Acci total : " << nAcci  << ",  in bump : " << bumpAcci
               << "  (" << 100.0 * fracAcci << "%)\n";
    std::cout << "  Bump fraction ratio (Clean/Acci)   : " << fracClean / fracAcci << "\n";
    std::cout << "==========================================================\n\n";

    hClean->Scale(1.0 / nClean);
    hAcci->Scale(1.0 / nAcci);
    hClean->GetYaxis()->SetTitle("Fraction / 0.5 MeV");
    hClean->GetXaxis()->SetTitle("Prompt (S1) Energy [MeV]");
    hClean->SetTitle(Form("Run %s %s  Normalized S1 spectrum: real vs accidental", run_str, chTag.Data()));

    TCanvas *c = new TCanvas("cBump", "AcciBumpCompare", 900, 600);
    gPad->SetLogy();
    hClean->SetLineColor(kBlack); hClean->SetLineWidth(2);
    hAcci->SetLineColor(kRed);    hAcci->SetLineWidth(2);
    hClean->Draw("HIST");
    hAcci->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.5, 0.75, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hClean, "T_Paired (real window)", "l");
    lg->AddEntry(hAcci,  "T_Paired_Acci (far window)", "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "AcciBumpCompare_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] AcciBumpCompare_Run" << run_str << chTag.Data() << ".pdf" << std::endl;
}

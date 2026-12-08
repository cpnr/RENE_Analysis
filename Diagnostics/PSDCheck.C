// PSDCheck.C
// Usage:  root -l -b -q 'PSDCheck.C+(4231)'
//         root -l -b -q 'PSDCheck.C+(4231, 1)'   // use the B (80 ns) offset

#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "TSystem.h"
#include "../Essential/Step1Reader.h"

void PSDCheck(int run, int tailChoice = 0, int subMin = 0, int subMax = 99999,
              double eMaxMeV = 12.0) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char run_str[100]; sprintf(run_str, "%06d", run);

    TChain *t = new TChain("T_Event");
    int nAdded = 0;
    for (int sid = subMin; sid <= subMax; ++sid) {
        TString f = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, sid);
        if (gSystem->AccessPathName(f)) continue;
        t->Add(f); nAdded++;
    }
    std::cout << "[INFO] Run " << run_str << ": " << nAdded << " Step1 parts in subrun ["
              << subMin << ", " << subMax << "]\n";
    if (nAdded == 0 || t->GetEntries() == 0) { std::cout << "[ERROR] no Step1 events for Run " << run_str << "\n"; return; }
    t->LoadTree(0);   // TChain::GetBranch needs a tree loaded first

    const char* bn0 = (tailChoice == 0) ? "qtA0" : "qtB0";
    const char* bn1 = (tailChoice == 0) ? "qtA1" : "qtB1";
    if (!t->GetBranch(bn0)) {
        std::cout << "[ERROR] Run " << run_str << " Step1 has no '" << bn0 << "' branch.\n"
                  << "        These files predate PSD. Re-run AnalysisStep1.C(" << run
                  << ") (PSD-aware) on the subruns you want to test.\n";
        delete t; return;
    }

    EventID ch0, ch1;
    Double_t qt0 = 0, qt1 = 0;
    t->SetBranchAddress("ch0", &ch0);
    t->SetBranchAddress("ch1", &ch1);
    t->SetBranchAddress(bn0, &qt0);
    t->SetBranchAddress(bn1, &qt1);

    TH2D *h2 = new TH2D("h2", Form("Run %s  PSD (tail offset %s);Energy [MeV];Tail fraction q_{tail}/q_{sum}",
                        run_str, tailChoice == 0 ? "40 ns" : "80 ns"),
                        120, 0, eMaxMeV, 120, 0, 1.0);
    TH1D *hPSD = new TH1D("hPSD", Form("Run %s  tail fraction (1-8 MeV);q_{tail}/q_{sum};Events", run_str),
                          120, 0, 1.0);
    h2->SetDirectory(0); hPSD->SetDirectory(0);

    Long64_t n = t->GetEntries(), nUsed = 0;
    std::cout << "[INFO] scanning " << n << " Step1 events\n";
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        if (ch0._is_muon || ch0._saturate || ch1._saturate) continue;
        double q  = ch0._qsum + ch1._qsum;
        double qt = qt0 + qt1;
        if (q <= 0 || qt < 0) continue;
        double e = q / _NPE_MEV;
        double f = qt / q;
        h2->Fill(e, f);
        if (e > 1.0 && e < 8.0) hPSD->Fill(f);
        nUsed++;
        if ((i & 0xFFFFF) == 0) printProgress(Form("PSDCheck %s", run_str), i, n);
    }
    delete t;

    printf("\n==========================================================\n");
    printf("  PSDCheck  Run %s   (tail offset %s)\n", run_str, tailChoice == 0 ? "40 ns" : "80 ns");
    printf("----------------------------------------------------------\n");
    printf("  events used            : %lld\n", nUsed);
    printf("  tail fraction mean/RMS : %.4f / %.4f  (1-8 MeV)\n", hPSD->GetMean(), hPSD->GetRMS());
    printf("----------------------------------------------------------\n");
    printf("  Look for TWO bands in the 2D plot. One band = no PSD power.\n");
    printf("==========================================================\n\n");

    TCanvas *c = new TCanvas("cPSD", "PSDCheck", 1200, 500);
    c->Divide(2, 1);
    c->cd(1); gPad->SetLogz(); gPad->SetRightMargin(0.13); gPad->SetLeftMargin(0.14);
    h2->Draw("COLZ");
    c->cd(2); gPad->SetLeftMargin(0.14);
    hPSD->SetLineColor(kBlack); hPSD->SetLineWidth(2); hPSD->Draw("HIST");

    TString outPdf = ResultDir() + Form("PSDCheck_Run%s_tail%c.pdf", run_str, tailChoice == 0 ? 'A' : 'B');
    c->SaveAs(outPdf);
    std::cout << "[OUTPUT] " << outPdf << "\n";
}

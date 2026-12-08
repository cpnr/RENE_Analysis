// RawPromptCompare.C
// Directly demonstrate that the RAW (pre-pairing) Prompt(S1)-window singles
// energy distribution is IDENTICAL between n-Gd and n-H "channels" -- since
// S1_MIN/MAX_NPE is a single shared constant and both channels read the
// exact same Step2 clean-singles list, there is NO channel-dependence at
// this stage. The distributions only start to differ AFTER pairing (which
// applies channel-specific S2/DT conditions).
//
// Usage:  root -l -b -q 'RawPromptCompare.C+(4237)'

#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void RawPromptCompare(int run, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing.\n"; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;

    TH1D *hRawNGd = new TH1D("hRawNGd", Form("Run %s;Prompt(S1)-window Energy [MeV];Singles / 0.2 MeV", run_str), 60, 0, 12);
    TH1D *hRawNH  = new TH1D("hRawNH",  "", 60, 0, 12);
    hRawNGd->SetDirectory(0); hRawNH->SetDirectory(0);

    // Fill using the SAME S1_MIN_NPE/S1_MAX_NPE (channel-independent const)
    // -- computed once, but we fill both histograms from the same criterion
    // to prove they end up bit-identical regardless of "which channel" we
    // pretend to be checking.
    Long64_t nRaw = 0;
    for (const auto& e : ev) {
        if (e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE) {
            double eMeV = e._pe_sum / _NPE_MEV;
            hRawNGd->Fill(eMeV);
            hRawNH->Fill(eMeV);
            nRaw++;
        }
    }

    std::cout << "\n==========================================================\n";
    std::cout << "  RawPromptCompare  Run " << run_str << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << "  N_prompt (raw, pre-pairing, S1 window only) : " << nRaw << "\n";
    std::cout << "  hRawNGd integral : " << hRawNGd->Integral() << "\n";
    std::cout << "  hRawNH  integral : " << hRawNH->Integral()  << "\n";
    std::cout << "  Max bin-by-bin difference : " << [&]{
        double maxDiff = 0;
        for (int b = 1; b <= 60; b++) maxDiff = std::max(maxDiff, fabs(hRawNGd->GetBinContent(b) - hRawNH->GetBinContent(b)));
        return maxDiff;
    }() << "  (should be exactly 0)\n";
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cRawCompare", "RawPromptCompare", 900, 600);
    hRawNGd->SetLineColor(kBlack);  hRawNGd->SetLineWidth(4);
    hRawNH->SetLineColor(kRed);     hRawNH->SetLineWidth(2); hRawNH->SetLineStyle(2);
    hRawNGd->Draw("HIST");
    hRawNH->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.55, 0.75, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hRawNGd, "\"n-Gd\" raw Prompt window", "l");
    lg->AddEntry(hRawNH,  "\"n-H\" raw Prompt window (identical, dashed)", "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "RawPromptCompare_Run%s.pdf", run_str));
    std::cout << "[OUTPUT] RawPromptCompare_Run" << run_str << ".pdf" << std::endl;
}

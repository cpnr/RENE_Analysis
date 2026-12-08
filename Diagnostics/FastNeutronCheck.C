// FastNeutronCheck.C
// Extend the S1 (prompt) energy window well above the normal IBD analysis
// cutoff (S1_MAX_NPE = 12 MeV) to see whether a flat fast-neutron continuum
// exists at high energy, and whether the ~10 MeV bump seen in the normal
// window is the low-energy tail of that same continuum.
//
// Uses the same true nearest-neighbor pairing algorithm as RunBothChannels.C,
// but with S1's upper energy bound raised to eMaxMeV (default 100 MeV) while
// keeping the normal S2 delayed-window condition unchanged.
//
// Usage:  root -l -b -q 'FastNeutronCheck.C(4237, CH_NGD)'
//         root -l -b -q 'FastNeutronCheck.C(4221, CH_NGD, 150.0, 100.0)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void FastNeutronCheck(int run, int channel = CH_NGD, double veto_cut_us = 150.0, double eMaxMeV = 100.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }

    double eMaxNPE = eMaxMeV * _NPE_MEV;
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    // S1 condition extended up to eMaxMeV (instead of the normal S1_MAX_NPE cutoff).
    // S2 (delayed) condition stays exactly as defined for this channel.
    auto isS1ext = [&](const S1S2_Candidate& e){ return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= eMaxNPE; };
    auto isS2    = [](const S1S2_Candidate& e){ return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };

    std::vector<size_t> idxS1, idxS2;
    for (size_t i = 0; i < ev.size(); ++i) {
        if (isS1ext(ev[i])) idxS1.push_back(i);
        if (isS2(ev[i]))    idxS2.push_back(i);
    }

    int nBins = (int)(eMaxMeV / 0.5);   // 0.5 MeV/bin
    TH1D *hS1 = new TH1D("hS1", Form("Run %s %s  S1 energy (extended window);Prompt Energy [MeV];Events / 0.5 MeV",
                                      run_str, chTag.Data()), nBins, 0, eMaxMeV);

    size_t j = 0;
    Long64_t nMatched = 0;
    for (size_t k = 0; k < idxS1.size(); ++k) {
        printProgress("FastNeutronCheck pairing", (Long64_t)k, (Long64_t)idxS1.size());
        size_t i1 = idxS1[k];
        const auto& s1 = ev[i1];
        while (j < idxS2.size() && ev[idxS2[j]]._t_us <= s1._t_us) j++;
        if (j >= idxS2.size()) break;
        size_t i2 = idxS2[j];
        const auto& s2 = ev[i2];
        double dt = s2._t_us - s1._t_us;
        if (dt >= DT_MIN_US && dt <= DT_MAX_US) {
            hS1->Fill(s1._pe_sum / _NPE_MEV);
            nMatched++;
        }
    }

    std::cout << "\n==========================================================\n";
    std::cout << "  FastNeutronCheck  Run " << run_str << "  " << chTag.Data()
              << "   S1 window extended to " << eMaxMeV << " MeV\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << "  Total IBD-like pairs (extended S1)   : " << nMatched << "\n";

    // Report the rate in the normal signal window vs. the high-energy tail,
    // to see whether a flat continuum extends above the usual 12 MeV cutoff.
    double nNormal = hS1->Integral(hS1->FindBin(1.2), hS1->FindBin(12.0) - 1);
    double nBump   = hS1->Integral(hS1->FindBin(8.0), hS1->FindBin(11.0) - 1);
    double nTail   = hS1->Integral(hS1->FindBin(12.0), hS1->FindBin(eMaxMeV) - 1);
    double tailWidth = eMaxMeV - 12.0;
    double bumpWidth = 3.0;
    std::cout << "  Pairs in [1.2,12] MeV (normal window) : " << nNormal << "\n";
    std::cout << "  Pairs in [8,11] MeV (the bump)         : " << nBump << "\n";
    std::cout << "  Pairs in [12," << eMaxMeV << "] MeV (tail)          : " << nTail
              << "   (rate = " << (tailWidth > 0 ? nTail / tailWidth : 0) << " /MeV)\n";
    std::cout << "  Bump rate                              : " << nBump / bumpWidth << " /MeV\n";
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cFN", "FastNeutronCheck", 900, 600);
    gPad->SetLogy();
    hS1->Draw("HIST");
    TLine *l1 = new TLine(12.0, hS1->GetMinimum() > 0 ? hS1->GetMinimum() : 0.5, 12.0, hS1->GetMaximum());
    l1->SetLineColor(kRed); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
    TLine *l2 = new TLine(8.0, hS1->GetMinimum() > 0 ? hS1->GetMinimum() : 0.5, 8.0, hS1->GetMaximum());
    l2->SetLineColor(kBlue); l2->SetLineStyle(3); l2->Draw();
    TLine *l3 = new TLine(11.0, hS1->GetMinimum() > 0 ? hS1->GetMinimum() : 0.5, 11.0, hS1->GetMaximum());
    l3->SetLineColor(kBlue); l3->SetLineStyle(3); l3->Draw();

    c->SaveAs(Form(RESULT_DIR "FastNeutronCheck_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] FastNeutronCheck_Run" << run_str << chTag.Data() << ".pdf" << std::endl;
}

// LowerLimitCheck.C
// Check whether events between LOWER_LIMIT (0.8 MeV) and the current load
// threshold thr (= min(S1_MIN_NPE, S2_MIN_NPE), currently 1.2 MeV) are being
// silently dropped from `ev`, and if so, how many there are and how that
// could bias the isolation (multiplicity) cut's prev/next neighbor check.
//
// Usage:  root -l -b -q 'LowerLimitCheck.C(4221)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

void LowerLimitCheck(int run, double veto_cut_us = 150.0) {
    char run_str[100]; sprintf(run_str, "%06d", run);

    SetChannel(CH_NH);  double thrNH = std::min(S1_MIN_NPE, S2_MIN_NPE);
    SetChannel(CH_NGD); double thrGd = std::min(S1_MIN_NPE, S2_MIN_NPE);
    double thrCurrent = std::min(thrNH, thrGd);          // what the pipeline currently uses
    double thrCorrect  = std::min(thrCurrent, LOWER_LIMIT); // what it SHOULD use to cover isolation neighbors

    printf("\n=====================================================\n");
    printf("  LowerLimitCheck  Run %s\n", run_str);
    printf("-----------------------------------------------------\n");
    printf("  LOWER_LIMIT (isolation neighbor floor) = %.3f MeV\n", LOWER_LIMIT / _NPE_MEV);
    printf("  thr (current load threshold)           = %.3f MeV\n", thrCurrent / _NPE_MEV);
    printf("  thr (correct, should be)                = %.3f MeV\n", thrCorrect / _NPE_MEV);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing." << std::endl; return; }

    // Load with the LOWER (correct) threshold, so we can see both populations at once.
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thrCorrect, "Load Step2 (low thr)");
    delete t;
    std::sort(ev.begin(), ev.end());

    Long64_t nGap = 0, nAboveCurrent = 0;
    for (auto& e : ev) {
        double eMeV = e._pe_sum / _NPE_MEV;
        if (eMeV >= LOWER_LIMIT / _NPE_MEV && eMeV < thrCurrent / _NPE_MEV) nGap++;
        if (eMeV >= thrCurrent / _NPE_MEV) nAboveCurrent++;
    }

    printf("-----------------------------------------------------\n");
    printf("  Total singles (loaded w/ correct thr)  : %zu\n", ev.size());
    printf("  Singles in the gap [%.2f, %.2f) MeV     : %lld  (%.3f%% of total)\n",
           LOWER_LIMIT / _NPE_MEV, thrCurrent / _NPE_MEV, nGap, 100.0 * nGap / ev.size());
    printf("  Singles currently loaded (>= thr)       : %lld\n", nAboveCurrent);
    printf("=====================================================\n\n");
}

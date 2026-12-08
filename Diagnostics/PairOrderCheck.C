// PairOrderCheck.C
// Does the ORDER of (energy vs time) selection change the SIGNAL pair count?
// Count coincidence pairs in the signal window [DT_MIN,DT_MAX] three ways:
//   (A) consecutive, energy+time applied together   (current signal method)
//   (B) energy pre-filtered singles, then consecutive pairing
//   (C) all-pairs in the signal window
// If A==B==C, the consecutive approximation is order-independent here.
//
// Usage:  root -l -b -q 'PairOrderCheck.C(4221, CH_NGD)'
//         root -l -b -q 'PairOrderCheck.C(4237, CH_NH)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void PairOrderCheck(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    auto isS1 = [](const S1S2_Candidate& e){ return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e){ return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };
    auto inWin = [](double dt){ return dt >= DT_MIN_US && dt <= DT_MAX_US; };

    // ---- (A) current consecutive: s2 = ev[i+1], energy+time together ----
    Long64_t nA = 0;
    for (size_t i = 1; i + 2 < ev.size(); ) {
        const auto& s1 = ev[i];
        const auto& s2 = ev[i+1];
        if (isS1(s1) && isS2(s2) && inWin(s2._t_us - s1._t_us)) { nA++; i += 3; }
        else i += 1;
    }

    // ---- (B) energy pre-filter, then consecutive pairing among survivors ----
    // Keep only events in EITHER band, then pair each S1 with the NEXT survivor
    // if that survivor is an S2 in the time window.
    std::vector<const S1S2_Candidate*> keep;
    for (auto& e : ev) if (isS1(e) || isS2(e)) keep.push_back(&e);
    Long64_t nB = 0;
    for (size_t i = 0; i + 1 < keep.size(); ) {
        const auto& s1 = *keep[i];
        const auto& s2 = *keep[i+1];
        if (isS1(s1) && isS2(s2) && inWin(s2._t_us - s1._t_us)) { nB++; i += 2; }
        else i += 1;
    }

    // ---- (C) all-pairs in the signal window ----
    Long64_t nC = 0;
    for (size_t i = 0; i < ev.size(); ++i) {
        const auto& s1 = ev[i];
        if (!isS1(s1)) continue;
        for (size_t j = i + 1; j < ev.size(); ++j) {
            double dt = ev[j]._t_us - s1._t_us;
            if (dt > DT_MAX_US) break;
            if (dt < DT_MIN_US) continue;
            if (isS2(ev[j])) nC++;
        }
    }

    printf("\n==========================================================\n");
    printf("  Pair-order check  Run %s  %s   window [%.0f,%.0f] us\n",
           run_str, chTag.Data(), DT_MIN_US, DT_MAX_US);
    printf("----------------------------------------------------------\n");
    printf("  (A) consecutive (energy+time together)   : %lld\n", nA);
    printf("  (B) energy pre-filter, then consecutive  : %lld  (A/B = %.4f)\n",
           nB, nB > 0 ? (double)nA/nB : 0.0);
    printf("  (C) all-pairs in signal window           : %lld  (A/C = %.4f)\n",
           nC, nC > 0 ? (double)nA/nC : 0.0);
    printf("==========================================================\n\n");
}

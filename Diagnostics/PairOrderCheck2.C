// Usage:  root -l -b -q 'PairOrderCheck2.C(4221, CH_NGD)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void PairOrderCheck2(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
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

    // ---- (A) current consecutive: s2 = ev[i+1], energy+time together ----
    Long64_t nA = 0;
    for (size_t i = 1; i + 2 < ev.size(); ) {
        const auto& s1 = ev[i];
        const auto& s2 = ev[i+1];
        if (isS1(s1) && isS2(s2) && s2._t_us - s1._t_us >= DT_MIN_US && s2._t_us - s1._t_us <= DT_MAX_US) { nA++; i += 3; }
        else i += 1;
    }

    // ---- (D) true nearest-neighbor: identical algorithm to RunBothChannels.C ----
    Long64_t nD = 0;
    {
        std::vector<size_t> idxS1, idxS2;
        for (size_t i = 0; i < ev.size(); ++i) {
            if (isS1(ev[i])) idxS1.push_back(i);
            if (isS2(ev[i])) idxS2.push_back(i);
        }
        size_t j = 0;
        for (size_t k = 0; k < idxS1.size(); ++k) {
            size_t i1 = idxS1[k];
            const auto& s1 = ev[i1];
            while (j < idxS2.size() && ev[idxS2[j]]._t_us <= s1._t_us) j++;
            if (j >= idxS2.size()) break;
            size_t i2 = idxS2[j];
            const auto& s2 = ev[i2];
            double dt = s2._t_us - s1._t_us;
            if (dt >= DT_MIN_US && dt <= DT_MAX_US) nD++;
        }
    }

    printf("\n==========================================================\n");
    printf("  Pair-order check v2  Run %s  %s   window [%.0f,%.0f] us\n",
           run_str, chTag.Data(), DT_MIN_US, DT_MAX_US);
    printf("----------------------------------------------------------\n");
    printf("  (A) consecutive (old method)              : %lld\n", nA);
    printf("  (D) true nearest-neighbor (actual fix)     : %lld  (D/A = %.4f)\n", nD, (double)nD / nA);
    printf("==========================================================\n\n");
}

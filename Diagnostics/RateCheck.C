#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

void RateCheck(int run, int channel) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, 150.0);
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    double T = ev.back()._t_us - ev.front()._t_us;  // total livetime in us
    Long64_t nS1 = 0, nS2 = 0;
    for (auto& e : ev) {
        if (e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE) nS1++;
        if (e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE) nS2++;
    }
    double R_S2 = nS2 / T;   // Hz-equivalent (events per us)
    double W = DT_MAX_US;
    double N_acci_pred = nS1 * R_S2 * W;

    printf("\n===== Rate check  Run %s %s =====\n", run_str, chTag.Data());
    printf("  livetime T   = %.3f us (%.1f s)\n", T, T*1e-6);
    printf("  N_S1         = %lld  (rate %.5f /us)\n", nS1, nS1/T);
    printf("  N_S2         = %lld  (rate %.5f /us)\n", nS2, R_S2);
    printf("  window W     = %.0f us\n", W);
    printf("  N_acci predicted (N_S1 * R_S2 * W) = %.0f\n", N_acci_pred);
    printf("==================================================\n\n");
}

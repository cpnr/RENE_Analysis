#include "TFile.h"
#include "TChain.h"
#include <cstdio>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

void CheckLoadedSingles(const char* run_str) {
    TChain *tIn = OpenStep2Clean(run_str, 150.0);
    Long64_t nRaw = tIn->GetEntries();
    double thr = LOWER_LIMIT;   // same as RunBothChannels: min(S1_MIN_NPE, S2_MIN_NPE) both channels = 1.2 MeV floor
    auto ev = LoadCleanSingles(tIn, thr, "scan", 150.0);
    printf("%s: T_Event raw=%lld  LoadCleanSingles(thr=%.1f, veto150)=%zu  (%.1f%% of raw)\n",
            run_str, nRaw, thr, ev.size(), 100.0 * ev.size() / nRaw);
}

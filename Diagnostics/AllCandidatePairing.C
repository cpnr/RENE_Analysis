// AllCandidatePairing.C
// Reviewer feedback: the current Step3 pairing picks only the NEAREST valid
// S2 for each S1 (nearest-neighbor), discarding other S2 candidates that
// also satisfy the energy+DT window. There's no physical justification for
// "nearest is the right one" -- the reviewer suggests storing ALL valid
// (S1,S2) candidate pairs first, then letting the multiplicity/isolation
// cut (which already checks for nearby extra events) decide what survives.
//
// This script builds BOTH methods on the same in-memory singles list and
// reports:
//   (D) nearest-neighbor  -- current production method (RunBothChannels.C)
//   (C) all-candidates    -- every (S1,S2) pair with S2 energy+DT valid,
//                            each independently subjected to the SAME
//                            multiplicity/isolation rule as Step4
// so the actual final-count difference can be judged directly.
//
// Usage:  root -l -b -q 'AllCandidatePairing.C+(4237, CH_NGD)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void AllCandidatePairing(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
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

    std::vector<size_t> idxS1, idxS2;
    for (size_t i = 0; i < ev.size(); ++i) {
        if (isS1(ev[i])) idxS1.push_back(i);
        if (isS2(ev[i])) idxS2.push_back(i);
    }

    auto passMult = [&](size_t i1, size_t i2) {
        if (i1 > 0) {
            const auto& prev = ev[i1 - 1];
            if (prev._pe_sum >= LOWER_LIMIT && ev[i1]._t_us - prev._t_us < ISO_PRE_US) return false;
        }
        if (i2 + 1 < ev.size()) {
            const auto& next = ev[i2 + 1];
            if (next._pe_sum >= LOWER_LIMIT && next._t_us - ev[i2]._t_us < ISO_POST_US) return false;
        }
        return true;
    };

    // ---- (D) nearest-neighbor: current production method ----
    Long64_t nD_pairs = 0, nD_final = 0;
    {
        size_t j = 0;
        for (size_t k = 0; k < idxS1.size(); ++k) {
            size_t i1 = idxS1[k];
            const auto& s1 = ev[i1];
            while (j < idxS2.size() && ev[idxS2[j]]._t_us <= s1._t_us) j++;
            if (j >= idxS2.size()) break;
            size_t i2 = idxS2[j];
            double dt = ev[i2]._t_us - s1._t_us;
            if (dt >= DT_MIN_US && dt <= DT_MAX_US) {
                nD_pairs++;
                if (passMult(i1, i2)) nD_final++;
            }
        }
    }

    // ---- (C) all-candidates: every valid (S1,S2) pair within the DT window ----
    // For each S1, find the S2-candidate index RANGE [first, last) within
    // [S1.t+DT_MIN, S1.t+DT_MAX] via binary search on idxS2's times, then
    // enumerate every one (not just the first/nearest).
    Long64_t nC_pairs = 0, nC_final = 0;
    Long64_t nS1_withMultipleCandidates = 0;
    std::vector<double> idxS2Times; idxS2Times.reserve(idxS2.size());
    for (size_t i2 : idxS2) idxS2Times.push_back(ev[i2]._t_us);

    for (size_t k = 0; k < idxS1.size(); ++k) {
        size_t i1 = idxS1[k];
        const auto& s1 = ev[i1];
        double loT = s1._t_us + DT_MIN_US, hiT = s1._t_us + DT_MAX_US;
        auto loIt = std::lower_bound(idxS2Times.begin(), idxS2Times.end(), loT);
        auto hiIt = std::upper_bound(idxS2Times.begin(), idxS2Times.end(), hiT);
        size_t nCand = hiIt - loIt;
        if (nCand == 0) continue;
        if (nCand > 1) nS1_withMultipleCandidates++;
        for (auto itT = loIt; itT != hiIt; ++itT) {
            size_t pos = itT - idxS2Times.begin();
            size_t i2 = idxS2[pos];
            nC_pairs++;
            if (passMult(i1, i2)) nC_final++;
        }
        printProgress(Form("AllCandidate%s", chTag.Data()), (Long64_t)k, (Long64_t)idxS1.size());
    }

    printf("\n\n==========================================================\n");
    printf("  AllCandidatePairing  Run %s  %s\n", run_str, chTag.Data());
    printf("----------------------------------------------------------\n");
    printf("  S1 candidates (energy-filtered)      : %zu\n", idxS1.size());
    printf("  S1 with >1 valid S2 in DT window      : %lld  (%.2f%% of S1)\n",
           nS1_withMultipleCandidates, 100.0 * nS1_withMultipleCandidates / idxS1.size());
    printf("----------------------------------------------------------\n");
    printf("  (D) nearest-neighbor  : pairs=%lld  final(after mult.)=%lld\n", nD_pairs, nD_final);
    printf("  (C) all-candidates    : pairs=%lld  final(after mult.)=%lld\n", nC_pairs, nC_final);
    printf("----------------------------------------------------------\n");
    printf("  Final count ratio (C/D)               : %.4f\n", nD_final > 0 ? (double)nC_final / nD_final : 0.0);
    printf("  Extra final candidates from method C  : %lld\n", nC_final - nD_final);
    printf("==========================================================\n\n");
}

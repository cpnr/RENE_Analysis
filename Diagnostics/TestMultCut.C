// TestMultCut.C
// Quick multiplicity-cut sensitivity test: reruns the SAME pairing logic as
// RunBothChannels.C's PairAndSelect, but with caller-supplied ISO_PRE/POST
// values, printing only the summary counts (no ROOT files written, no PDFs).
// Lets us scan several isolation-window settings for a run without touching
// the production Step3/Step4 outputs.
//
// Usage:  root -l -b -q 'TestMultCut.C+(3969, CH_NH, 600, 1000)'   // baseline
//         root -l -b -q 'TestMultCut.C+(3969, CH_NH, 100, 150)'    // relaxed
//         root -l -b -q 'TestMultCut.C+(3969, CH_NH, 1200, 2000)'  // tightened
#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TChainElement.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

// Same as LoadCleanSingles, but stops after maxEntries raw entries scanned --
// for runs whose Step2 is one big merged file (no /parts/ split, e.g. AmBe
// 4221) where a subrun-file cap can't apply.
static std::vector<S1S2_Candidate> LoadCleanSinglesCapped(TTree* t, double thr, Long64_t maxEntries,
        const char* label = "Load", double veto_cut_us = -1.0) {
    std::vector<S1S2_Candidate> out;
    if (!t) return out;
    Long64_t n = t->GetEntries();
    if (maxEntries > 0 && maxEntries < n) n = maxEntries;
    out.reserve(n);
    const bool slim  = (t->GetBranch("q0") != nullptr);
    const bool hasMu = (t->GetBranch("dt_mu") != nullptr);
    if (slim) {
        Int_t evt_id = 0, sub_id = 0; Double_t t_us = 0, dt_mu = -1; Float_t q0 = 0, q1 = 0;
        t->SetBranchAddress("evt_id", &evt_id); t->SetBranchAddress("sub_id", &sub_id);
        t->SetBranchAddress("t_us", &t_us); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
        if (hasMu) t->SetBranchAddress("dt_mu", &dt_mu);
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (hasMu && veto_cut_us >= 0 && dt_mu >= 0 && dt_mu < veto_cut_us) continue;
            if (q0 < 5.0 && q1 < 5.0) continue;
            double pe = (double)q0 + (double)q1;
            if (pe > thr) out.push_back({evt_id, sub_id, t_us, pe});
            printProgress(label, i, n);
        }
    } else {
        EventID ch0, ch1;
        t->SetBranchAddress("ch0", &ch0); t->SetBranchAddress("ch1", &ch1);
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (ch0._qsum < 5.0 && ch1._qsum < 5.0) continue;
            double pe = ch0._qsum + ch1._qsum;
            if (pe > thr) out.push_back({ch0._event_num, ch0._subrun_id, ch0._timestamp * DAQ_NS_TO_US, pe});
            printProgress(label, i, n);
        }
    }
    return out;
}

void TestMultCut(int run, Channel ch, double isoPre, double isoPost, double veto_cut_us = 150.0, double dtAcci = -1, int nSubrunCap = -1) {
    char run_str[16]; sprintf(run_str, "%06d", run);

    SetChannel(ch);
    ISO_PRE_US = isoPre; ISO_POST_US = isoPost;   // override AFTER SetChannel
    if (dtAcci > 0) DT_ACCI_US = dtAcci;

    TChain *tIn = nullptr;
    Long64_t maxEntries = -1;
    if (nSubrunCap > 0) {
        TChain *tAll = OpenStep2Clean(run_str, veto_cut_us);
        tIn = new TChain("T_Event");
        int nAdded = 0;
        {
            TObjArray *elems = tAll->GetListOfFiles();
            for (int i = 0; i < elems->GetEntries() && nAdded < nSubrunCap; ++i) {
                tIn->Add(((TChainElement*)elems->At(i))->GetTitle());
                ++nAdded;
            }
        }
        delete tAll;
        std::cout << "[INFO] capped load: " << nAdded << " subrun parts\n";
        if (nAdded == 0) {
            // No /parts/ split for this run (e.g. AmBe 4221 has one big
            // merged Step2 file) -- fall back to it, capping by entry count
            // instead (rough: ~60k events/subrun, same order as IBD runs).
            delete tIn;
            tIn = OpenStep2Clean(run_str, veto_cut_us);
            maxEntries = (Long64_t)nSubrunCap * 60000;
            std::cout << "[INFO] no parts found -- using merged file, capped at " << maxEntries << " entries\n";
        }
    } else {
        tIn = OpenStep2Clean(run_str, veto_cut_us);
    }
    if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing\n"; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSinglesCapped(tIn, thr, maxEntries, "Load", veto_cut_us);
    delete tIn;
    std::sort(ev.begin(), ev.end());

    auto isS1 = [](const S1S2_Candidate& e) { return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e) { return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };

    auto windowEnd = [&](Long64_t i1) {
        Long64_t w = i1; double tLimit = ev[i1]._t_us + DT_MAX_US;
        while (w + 1 < (Long64_t)ev.size() && ev[w + 1]._t_us <= tLimit) ++w;
        return w;
    };
    auto passMult = [&](double s1t, double prevE, double prevT, double s2t, double nextE, double nextT, double vetoExtra) {
        if (prevE >= LOWER_LIMIT && s1t - prevT < ISO_PRE_US)  return false;
        if (nextE >= LOWER_LIMIT && nextT - s2t < ISO_POST_US) return false;
        if (vetoExtra > 0) return false;
        return true;
    };

    Long64_t nCoinc = 0, nAcci = 0, nCoincMult = 0, nAcciMult = 0;
    Long64_t nEv = (Long64_t)ev.size();

    for (Long64_t i2 = 0; i2 < nEv; ++i2) {
        const auto& s2 = ev[i2];
        if (!isS2(s2)) continue;
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = s2._t_us - ev[i1]._t_us;
            if (dt > DT_MAX_US) break;
            if (dt < DT_MIN_US) continue;
            const auto& s1 = ev[i1];
            if (!isS1(s1)) continue;
            const Long64_t wEnd = windowEnd(i1);
            const auto& prev = (i1 > 0) ? ev[i1 - 1] : s1;
            const auto& next = (i2 + 1 < nEv) ? ev[i2 + 1] : s2;
            double vetoExtra = (double)(wEnd - i1) - ((i2 <= wEnd) ? 1.0 : 0.0);
            nCoinc++;
            if (passMult(s1._t_us, prev._pe_sum, prev._t_us, s2._t_us, next._pe_sum, next._t_us, vetoExtra)) nCoincMult++;
            break;
        }
    }

    double accLo = DT_ACCI_US, accHi = DT_ACCI_US + DT_MAX_US;
    for (Long64_t j = 0; j < nEv; ++j) {
        const auto& s2 = ev[j];
        if (!isS2(s2)) continue;
        for (Long64_t i = j - 1; i >= 1; --i) {
            double dt = s2._t_us - ev[i]._t_us;
            if (dt > accHi) break;
            if (dt < accLo) continue;
            const auto& s1 = ev[i];
            if (!isS1(s1)) continue;
            const Long64_t wEnd = windowEnd(i);
            const auto& prev = ev[i-1];
            const auto& next = (j + 1 < nEv) ? ev[j+1] : ev[j];
            double vetoExtra = (double)(wEnd - i) - ((j <= wEnd) ? 1.0 : 0.0);
            nAcci++;
            if (passMult(s1._t_us, prev._pe_sum, prev._t_us, s2._t_us, next._pe_sum, next._t_us, vetoExtra)) nAcciMult++;
            break;
        }
    }

    printf("\n=====================================================\n");
    printf("  Run %s  %s   ISO_PRE=%.0f  ISO_POST=%.0f  DT_ACCI=%.0f\n", run_str, ChannelTag(ch).Data(), isoPre, isoPost, DT_ACCI_US);
    printf("-----------------------------------------------------\n");
    printf("  Raw pairs      : clean=%lld  acci=%lld  (acci/pairs=%.4f)\n", nCoinc, nAcci, (double)nAcci/nCoinc);
    printf("  After Mult cut : clean=%lld  acci=%lld  (acci/pairs=%.4f)\n", nCoincMult, nAcciMult, (double)nAcciMult/nCoincMult);
    printf("  Mult rejected  : %.1f%%\n", 100.0 * (1.0 - (double)nCoincMult/nCoinc));
    printf("  Est. real signal (clean-acci) after mult : %lld\n", nCoincMult - nAcciMult);
    printf("=====================================================\n\n");
}

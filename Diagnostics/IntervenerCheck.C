// IntervenerCheck.C
// Quantify a real gap in the multiplicity/isolation cut.
//
// The cut as implemented (RunBothChannels.C / AnalysisStep4_v2.C) only ever
// looks at TWO neighbours of a pair:
//     prev = ev[i1 - 1]   (the event immediately BEFORE S1)
//     next = ev[i2 + 1]   (the event immediately AFTER  S2)
// Events sitting strictly BETWEEN S1 and S2 (indices i1+1 .. i2-1) are never
// examined, so a pair with extra activity in the middle still passes.
//
// That matters because every event in the Step2 singles list is already
// above LOWER_LIMIT by construction (the list is loaded at
// thr = min(S1_MIN, S2_MIN) = 1.2 MeV, and LOWER_LIMIT is 1.2 MeV), so ANY
// intervening event would have caused rejection had it landed in the
// prev/next slot instead. Detecting one is therefore just "i2 > i1 + 1".
//
// RENO applies its post-window from the PROMPT ("any subsequent ID trigger
// within 800 us FROM their prompt candidate"), which does cover the
// prompt->delayed interval; our ISO_POST is measured from S2 and only
// checks the single adjacent event, so the middle is left unchecked.
//
// Reports, for on-time pairs: how many survivors have an intervening event,
// i.e. how many would disappear if the cut were tightened to cover the gap.
//
// Usage:  root -l -b -q 'IntervenerCheck.C+(4221, CH_NGD)'
//         root -l -b -q 'IntervenerCheck.C+(4237, CH_NH, 150.0, 10)'
//         (run, channel, veto_cut_us, subrunStride)

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

// Sample every Nth Step2 part file; fall back to the merged single file for
// runs that have no parts (e.g. 4221).
static TChain* openStep2Sampled(const char* run_str, double veto_cut_us, int stride) {
    TString partDir = Form(SAMPLE_DIR "Step2/parts");
    TSystemDirectory d("d", partDir);
    TList *files = d.GetListOfFiles();
    std::vector<TString> parts;
    TString pref = Form("step2_Run%s_sub", run_str);
    TString suf  = Form("_veto%.0f.root", veto_cut_us);
    if (files) {
        TIter next(files); TSystemFile *sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(suf)) parts.push_back(nm);
        }
    }
    std::sort(parts.begin(), parts.end());
    TChain *ch = new TChain("T_Event");
    if (parts.empty() || stride <= 1) {
        if (parts.empty()) {
            TString single = Form(SAMPLE_DIR "Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);
            ch->Add(single);
            std::cout << "[INFO] no parts -- using merged Step2 file (no sampling)\n";
        } else {
            for (auto& p : parts) ch->Add(partDir + "/" + p);
            std::cout << "[INFO] using all " << parts.size() << " Step2 parts\n";
        }
    } else {
        int n = 0;
        for (size_t k = 0; k < parts.size(); k += stride) { ch->Add(partDir + "/" + parts[k]); n++; }
        std::cout << "[INFO] sampling " << n << " / " << parts.size()
                  << " Step2 parts (stride=" << stride << ")\n";
    }
    return ch;
}

void IntervenerCheck(int run, int channel = CH_NGD, double veto_cut_us = 150.0,
                     int subrunStride = 10) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = openStep2Sampled(run_str, veto_cut_us, subrunStride);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << "\n"; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    auto isS1 = [](const S1S2_Candidate& e){ return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e){ return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };

    Long64_t nEv = (Long64_t)ev.size();
    Long64_t nPairs = 0;          // on-time pairs formed (= T_Paired)
    Long64_t nPassNow = 0;        // survive the CURRENT cut (= T_IBD)
    Long64_t nPassNowWithGap = 0; //   ...of which have >=1 intervening event
    Long64_t nPassStrict = 0;     // survive a cut that ALSO checks the middle

    for (Long64_t i1 = 0; i1 < nEv; ++i1) {
        if ((i1 & 0xFFFFF) == 0) printProgress(Form("Intervener%s", chTag.Data()), i1, nEv);
        const auto& s1 = ev[i1];
        if (!isS1(s1)) continue;
        for (Long64_t i2 = i1 + 1; i2 < nEv; ++i2) {
            double dt = ev[i2]._t_us - s1._t_us;
            if (dt > DT_MAX_US) break;
            if (dt < DT_MIN_US) continue;
            const auto& s2 = ev[i2];
            if (!isS2(s2)) continue;
            nPairs++;

            // --- reproduce the CURRENT multiplicity cut exactly ---
            bool pass = true;
            if (i1 > 0) {
                const auto& prev = ev[i1 - 1];
                if (prev._pe_sum >= LOWER_LIMIT && s1._t_us - prev._t_us < ISO_PRE_US) pass = false;
            }
            if (pass && i2 + 1 < nEv) {
                const auto& next = ev[i2 + 1];
                if (next._pe_sum >= LOWER_LIMIT && next._t_us - s2._t_us < ISO_POST_US) pass = false;
            }
            if (!pass) continue;
            nPassNow++;

            // --- does anything sit strictly between S1 and S2? ---
            // every ev[] entry is >= LOWER_LIMIT by construction, so the
            // mere existence of an index in (i1, i2) is enough.
            bool hasIntervener = (i2 > i1 + 1);
            if (hasIntervener) nPassNowWithGap++;
            else               nPassStrict++;
        }
    }

    printf("\n\n==========================================================\n");
    printf("  IntervenerCheck  Run %s  %s   (DT=[%.0f,%.0f] us)\n",
           run_str, chTag.Data(), DT_MIN_US, DT_MAX_US);
    printf("----------------------------------------------------------\n");
    printf("  on-time pairs formed (T_Paired)      : %lld\n", nPairs);
    printf("  survive CURRENT mult. cut (T_IBD)    : %lld\n", nPassNow);
    printf("----------------------------------------------------------\n");
    printf("  ...of which have an event BETWEEN    : %lld  (%.2f%% of survivors)\n",
           nPassNowWithGap, nPassNow ? 100.0 * nPassNowWithGap / nPassNow : 0.0);
    printf("  ...clean (S2 immediately follows S1) : %lld\n", nPassStrict);
    printf("----------------------------------------------------------\n");
    printf("  => tightening the cut to cover the gap would REMOVE\n");
    printf("     %lld of %lld surviving pairs (%.2f%%)\n",
           nPassNowWithGap, nPassNow, nPassNow ? 100.0 * nPassNowWithGap / nPassNow : 0.0);
    printf("==========================================================\n\n");
}

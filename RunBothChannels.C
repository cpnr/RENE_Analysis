// RunBothChannels.C
//     Step3/step3_Run<run><tag>.root : T_Paired , T_Paired_Acci   (all pairs)
//     Step3/step4_Run<run><tag>.root : T_IBD    , T_IBD_Acci       (after multiplicity)
//
// Usage:   root -l -b -q 'RunBothChannels.C(4221)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "./essential/AnalysisCondition.h"
#include "./essential/StepProfiler.h"
#include "./essential/Step2Reader.h"

// Pairing mode.
//   false : delayed-first / nearest-preceding prompt inside the coincidence
//           window. Singles landing between S1 and S2 do not kill the pair --
//           they are counted in _veto_extra and rejected by multiplicity.
//   true  : "train" (Pairing_v1_202502). S1 and S2 must be ADJACENT in the
//           singles stream: only ev[i2-1] is ever tried as the prompt. Anything
//           in between kills the pair at the pairing stage instead.
// Both give the same T_IBD to within ~1% (measured 3090 vs 3110 on 4237-4240),
// because _veto_extra > 0 already rejects exactly the pairs train never forms.
// The difference is visible in T_Paired -- the IBD Candidate spectrum.
static bool PAIR_TRAIN = false;

static void PairAndSelect(const std::vector<S1S2_Candidate>& ev,
        const char* run_str, TString tag, double veto_cut_us) {
    TString dir = SAMPLE_DIR;
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
    if (PAIR_TRAIN) vtag += "_train";
    TString f3name = Form("%sStep3/step3_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());
    TString f4name = Form("%sStep3/step4_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());

    TString leaf = "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:"
        "_total_energy/D:_s1_abs_time/D:_s2_abs_time/D:_prev_t_us/D:"
        "_prev_energy/D:_next_t_us/D:_next_energy/D:_veto_extra/D";

    IBD_Pair p;
    TFile *f3 = new TFile(f3name, "RECREATE");
    TTree *t3Clean = new TTree("T_Paired",      "Clean Pairs"); // IBD Candidates
    TTree *t3Acci  = new TTree("T_Paired_Acci", "Accidental Pairs"); // Accidental estimation while finding IBD Pairing 
    t3Clean->Branch("pair", &p, leaf);
    t3Acci ->Branch("pair", &p, leaf);

    IBD_Pair p4;
    TFile *f4 = new TFile(f4name, "RECREATE");
    TTree *t4Clean = new TTree("T_IBD",      "Final IBD Candidates (Clean)"); // After Multiplicity 
    TTree *t4Acci  = new TTree("T_IBD_Acci", "Final IBD Candidates (Accidental)"); // Signal (Multiplicity - Accidental events)
    t4Clean->Branch("pair", &p4, leaf);
    t4Acci ->Branch("pair", &p4, leaf);

    // Coincidence, Accidental, Coincidence Multiplicity, Multiplicity - Accidental
    Long64_t nCoinc = 0, nAcci = 0, nCoincMult = 0, nAcciMult = 0;
    size_t nEv = ev.size();

    // Sanity check for the fast window count below: it counts events by INDEX
    // (every entry in ev[] is assumed to be >= LOWER_LIMIT, which holds because
    // Step2 singles are loaded at thr = min(S1_MIN, S2_MIN) = LOWER_LIMIT).
    // If that ever stops being true the count would include sub-threshold
    // events and over-reject, so warn loudly instead of failing silently.
    {
        double thrUsed = std::min(S1_MIN_NPE, S2_MIN_NPE);
        if (thrUsed < LOWER_LIMIT)
            std::cerr << "[WARN] Step2 load threshold (" << thrUsed / _NPE_MEV
                      << " MeV) is below LOWER_LIMIT (" << LOWER_LIMIT / _NPE_MEV
                      << " MeV): _veto_extra will over-count." << std::endl;
    }

    // Sentinel for "there is no neighbour on this side" (first event in the
    // run has no preceding event, last has no following one). Using the pair's
    // own S1/S2 as the stand-in -- as this code used to -- makes passMult see a
    // full-energy neighbour at dt = 0 and reject the pair unconditionally, so
    // the first and last candidate of every run were always thrown away.
    // Energy 0 is below LOWER_LIMIT, so the isolation tests correctly treat it
    // as "nothing there".
    const S1S2_Candidate kNoPrev{-1, -1, -1e30, 0.0};   // "nothing before"
    const S1S2_Candidate kNoNext{-1, -1,  1e30, 0.0};   // "nothing after"

    // Event definition
    auto fillPair = [&](IBD_Pair& q, const S1S2_Candidate& s1, const S1S2_Candidate& s2,
            const S1S2_Candidate& prev, const S1S2_Candidate& next, double vetoExtra) {
        q._s1_evt_num   = s1._evt_id;
        q._s1_subrun    = s1._sub_id;
        q._dt_coinc     = s2._t_us - s1._t_us;
        q._s1_energy    = s1._pe_sum;
        q._s2_energy    = s2._pe_sum;
        q._total_energy = s1._pe_sum + s2._pe_sum;
        q._s1_abs_time  = s1._t_us;
        q._s2_abs_time  = s2._t_us;
        q._prev_t_us    = prev._t_us;
        q._prev_energy  = prev._pe_sum;
        q._next_t_us    = next._t_us;
        q._next_energy  = next._pe_sum;
        q._veto_extra   = vetoExtra;
    };

    // Number of events strictly after i1 whose time is within DT_MAX_US of
    // ev[i1] -- i.e. the occupancy of the fixed veto window anchored on S1.
    // Returns the index of the last such event (== i1 when the window is
    // empty); the caller turns that into a count and drops its own S2.
    auto windowEnd = [&](Long64_t i1) {
        Long64_t w = i1;
        double tLimit = ev[i1]._t_us + DT_MAX_US;
        while (w + 1 < (Long64_t)nEv && ev[w + 1]._t_us <= tLimit) ++w;
        return w;
    };

    // multiplicity condition
    //   (1) nothing >= LOWER_LIMIT within ISO_PRE  before S1
    //   (2) nothing >= LOWER_LIMIT within ISO_POST after  S2
    //   (3) nothing else inside the fixed veto window [S1, S1 + DT_MAX_US]
    // (3) is what closes the old blind spot between S1 and S2. Because every
    // event in the Step2 singles list is already >= LOWER_LIMIT, checking the
    // single adjacent event is equivalent to scanning the whole window for
    // (1) and (2); (3) needs a real window count, carried in _veto_extra.
    // NOTE: the ">= LOWER_LIMIT" tests below are always true for a real
    // neighbour, because LoadCleanSingles already dropped everything at or
    // below LOWER_LIMIT before this list was built -- the isolation therefore
    // applies to every single above 1.2 MeV, which is the intent. They are not
    // redundant, though: they are what makes the "no neighbour on this side"
    // sentinel (energy 0, see kNoPrev/kNoNext) fall through instead of
    // rejecting the run's first and last candidate.
    auto passMult = [&](const IBD_Pair& q) {
        if (q._prev_energy >= LOWER_LIMIT && q._s1_abs_time - q._prev_t_us < ISO_PRE_US)  return false;
        if (q._next_energy >= LOWER_LIMIT && q._next_t_us - q._s2_abs_time < ISO_POST_US) return false;
        if (q._veto_extra > 0) return false;
        return true;
    };

    auto isS1 = [](const S1S2_Candidate& e) { 
        return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; 
    };
    auto isS2 = [](const S1S2_Candidate& e) { 
        return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; 
    };

    // Pairing is DELAYED-FIRST: walk the delayed candidates and, for each one,
    // take the single nearest preceding prompt inside the coincidence window.
    //
    // The previous prompt-first "all candidates" loop filled every (S1,S2)
    // combination in the window. Because the S2 energy window sits entirely
    // inside the S1 window, a neutron capture also passes the prompt cut, so a
    // muon that drops several neutrons produced capture-capture pairs AND
    // reused the same capture as the delayed for ~1.93 different prompts
    // (measured on 4237-4240: 13648 pairs from only 7056 distinct delayed
    // events). That multiple counting inflates the candidate spectrum without
    // adding information -- one neutron capture is one event.
    //
    // Nearest-preceding is the standard choice: for a real IBD the positron is
    // the last thing to happen before the capture, and anything else in the
    // window is handled by the multiplicity cut (_veto_extra), not by pairing
    // the capture a second time.
    {
        Long64_t nEv2 = (Long64_t)ev.size();
        for (Long64_t i2 = 0; i2 < nEv2; ++i2) {
            if ((i2 & 0xFFFF) == 0) printProgress(Form("Clean%s", tag.Data()), i2, nEv2);
            const auto& s2 = ev[i2];
            if (!isS2(s2)) continue;
            for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
                // Train mode: the prompt must be the single immediately before
                // the delayed. One trial only -- give up rather than reaching
                // further back past an intervening single.
                if (PAIR_TRAIN && i1 != i2 - 1) break;
                double dt = s2._t_us - ev[i1]._t_us; // Time Coincidence
                if (dt > DT_MAX_US) break;           // walked past the window
                if (dt < DT_MIN_US) continue;        // still inside the dead band
                const auto& s1 = ev[i1];
                if (!isS1(s1)) continue;
                const Long64_t wEnd = windowEnd(i1);   // fixed veto window [S1, S1+DT_MAX_US]
                const auto& prev = (i1 > 0)          ? ev[i1 - 1] : kNoPrev; // previous event before Prompt
                const auto& next = (i2 + 1 < nEv2)   ? ev[i2 + 1] : kNoNext; // next event after Delayed
                // Occupancy of the veto window, excluding this pair's own S2
                // (which always lies inside it here, since dt <= DT_MAX_US).
                double vetoExtra = (double)(wEnd - i1) - ((i2 <= wEnd) ? 1.0 : 0.0);
                fillPair(p, s1, s2, prev, next, vetoExtra); // If the event matching finishied, then filling to Pairs vector
                t3Clean->Fill(); nCoinc++; // Go to IBD Candidate
                if (passMult(p)) {
                    p4 = p;
                    t4Clean->Fill();  // Filling Clean events
                    nCoincMult++; // Counting After multiplicity
                }
                break;   // one prompt per delayed -- no re-use
            }
        }
    }

    // Accidental Timing cut nH = [1000, 1400], nGd = [1000, 1100] usec
    double accLo = DT_ACCI_US; 
    double accHi = DT_ACCI_US + DT_MAX_US;

    // Delayed-first, one prompt per delayed -- the SAME rule as the on-time
    // branch above. This has to match: the accidental sample is subtracted from
    // the on-time one after only a window-width rescale, so if one side counted
    // every combination and the other only the nearest pair, the subtraction
    // would be comparing two different quantities and over-subtract.
    {
        Long64_t nEvA = (Long64_t)ev.size();
        for (Long64_t j = 0; j < nEvA; ++j) {
            if ((j & 0xFFFF) == 0) printProgress(Form("Acci%s", tag.Data()), j, nEvA);
            const auto& s2 = ev[j];
            if (!isS2(s2)) continue;
            for (Long64_t i = j - 1; i >= 0; --i) {   // >= 0 to match the on-time branch
                // NOTE: train adjacency is deliberately NOT applied here.
                // Requiring S1,S2 adjacent at dt ~ 1 ms is Poisson-suppressed by
                // exp(-R*dt) relative to the on-time window at dt ~ 100 us
                // (measured on 4237: acci 254 -> 219, -14%), which would bias
                // the accidental estimate LOW and under-subtract. The off-time
                // sample keeps the nearest-preceding rule so it still estimates
                // the same uncorrelated-pair rate the on-time window contains.
                double dt = s2._t_us - ev[i]._t_us; // Timing Condition?
                if (dt > accHi) break;    // STOP searching
                if (dt < accLo) continue; // KEEP searching
                const auto& s1 = ev[i];
                if (!isS1(s1)) continue;
                // SAME fixed-length window as the on-time branch, anchored on the same
                // S1. Here S2 sits ~DT_ACCI_US away so it is outside the window, which
                // is exactly the point: both samples must be quiet over an equal span,
                // otherwise the accidental estimate is biased low.
                const Long64_t wEnd = windowEnd(i);
                const auto& prev = (i > 0)         ? ev[i - 1] : kNoPrev;
                const auto& next = (j + 1 < nEvA)  ? ev[j + 1] : kNoNext;

                double vetoExtra = (double)(wEnd - i) - ((j <= wEnd) ? 1.0 : 0.0);
                fillPair(p, s1, s2, prev, next, vetoExtra);
                t3Acci->Fill();
                nAcci++;

                if (passMult(p)) { p4 = p; t4Acci->Fill(); nAcciMult++; }
                break;   // one prompt per delayed -- no re-use
            }
        }
    }

    f3->cd(); t3Clean->Write(); t3Acci->Write();
    f4->cd(); t4Clean->Write(); t4Acci->Write();
    f3->Close(); f4->Close();

    printf("\n  [%s] Step3 pairs : clean=%lld  acci=%lld\n", tag.Data(), nCoinc, nAcci);
    printf("  [%s] Step4 final : clean=%lld  acci=%lld\n",   tag.Data(), nCoincMult, nAcciMult);
}

void RunBothChannels(int run, double veto_cut_us = 150.0, bool trainPairing = false) {
    PAIR_TRAIN = trainPairing;
    if (PAIR_TRAIN) printf("[MODE] TRAIN pairing (S1,S2 adjacent) -> files tagged _train\n");
    StepProfiler prof; prof.Start();
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString dir = SAMPLE_DIR;
    gSystem->mkdir(Form("%sStep3/", dir.Data()), true);

    TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
    if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing for Run " << run_str << std::endl; return; }
    TString inFileName = Form("%sStep2/step2_Run%s_veto%.0f", dir.Data(), run_str, veto_cut_us);

    SetChannel(CH_NH);  double thrNH = std::min(S1_MIN_NPE, S2_MIN_NPE);
    SetChannel(CH_NGD); double thrGd = std::min(S1_MIN_NPE, S2_MIN_NPE);
    double thr = std::min(thrNH, thrGd);

    std::vector<S1S2_Candidate> all_events = LoadCleanSingles(tIn, thr, "Load Step2", veto_cut_us);
    delete tIn;
    std::sort(all_events.begin(), all_events.end());
    std::cout << "\n[INFO] Loaded " << all_events.size() << " singles (read once)." << std::endl;

    Channel chans[2] = { CH_NGD, CH_NH };
    for (Channel ch : chans) {
        SetChannel(ch);
        TString tag = ChannelTag(ch);
        printf("\n=====================================================\n");
        printf("  Channel %s  |  Run %s\n", tag.Data(), run_str);
        printf("    S2 %.2f-%.2f MeV | DT [%.0f,%.0f] acci@%.0f | ISO %.0f/%.0f\n",
                S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, DT_ACCI_US,
                ISO_PRE_US, ISO_POST_US);
        printf("=====================================================\n");
        PairAndSelect(all_events, run_str, tag, veto_cut_us);
    }

    prof.Stop("RunBothChannels", inFileName.Data(), "Step3/4 _nGd + _nH");
    printf("\n[DONE] Both channels processed for Run %s (Step2 read once).\n", run_str);
}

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
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static void PairAndSelectWide(const std::vector<S1S2_Candidate>& ev,
        const char* run_str, TString tag, double veto_cut_us) {
    TString dir = SAMPLE_DIR;
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
    TString f3name = Form("%sStep3/step3wide_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());
    TString f4name = Form("%sStep3/step4wide_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());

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

    {
        Long64_t nEv2 = (Long64_t)ev.size();
        for (Long64_t i1 = 0; i1 < nEv2; ++i1) {
            if ((i1 & 0xFFFF) == 0) printProgress(Form("Clean%s", tag.Data()), i1, nEv2);
            const auto& s1 = ev[i1];
            if (!isS1(s1)) continue;
            const Long64_t wEnd = windowEnd(i1);   // fixed veto window [S1, S1+DT_MAX_US]
            for (Long64_t i2 = i1 + 1; i2 < nEv2; ++i2) {
                double dt = ev[i2]._t_us - s1._t_us; // Time Coincidence
                if (dt > DT_MAX_US) break;
                if (dt < DT_MIN_US) continue;
                const auto& s2 = ev[i2];
                if (!isS2(s2)) continue;
                const auto& prev = (i1 > 0) ? ev[i1 - 1] : s1; // Finding at previous event from Prompt
                const auto& next = (i2 + 1 < nEv2) ? ev[i2 + 1] : s2; // Finding at Next event from Delayed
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
            }
        }
    }

    // Accidental Timing cut nH = [2000, 2400], nGd = [1000, 1100] usec
    double accLo = DT_ACCI_US; 
    double accHi = DT_ACCI_US + DT_MAX_US;

    for (size_t i = 1; i < ev.size(); ++i) {
        if ((i & 0xFFFF) == 0) printProgress(Form("Acci%s", tag.Data()), (Long64_t)i, (Long64_t)nEv);
        const auto& s1 = ev[i];

        if (!isS1(s1)) continue;
        // SAME fixed-length window as the on-time branch, anchored on the same
        // S1. Here S2 sits ~DT_ACCI_US away so it is outside the window, which
        // is exactly the point: both samples must be quiet over an equal span,
        // otherwise the accidental estimate is biased low.
        const Long64_t wEnd = windowEnd((Long64_t)i);
        for (size_t j = i + 1; j < ev.size(); ++j) {

            double dt = ev[j]._t_us - s1._t_us; // Timing Condition?
            if (dt > accHi) break;  // STOP searching
            if (dt < accLo) continue; // KEEP searching

            const auto& s2 = ev[j];
            if (!isS2(s2)) continue;

            const auto& prev = ev[i-1];
            const auto& next = (j + 1 < ev.size()) ? ev[j+1] : ev[j];

            double vetoExtra = (double)(wEnd - (Long64_t)i) - (((Long64_t)j <= wEnd) ? 1.0 : 0.0);
            fillPair(p, s1, s2, prev, next, vetoExtra);
            t3Acci->Fill(); 
            nAcci++;

            if (passMult(p)) { p4 = p; t4Acci->Fill(); nAcciMult++; }
        }
    }

    f3->cd(); t3Clean->Write(); t3Acci->Write();
    f4->cd(); t4Clean->Write(); t4Acci->Write();
    f3->Close(); f4->Close();

    printf("\n  [%s] Step3 pairs : clean=%lld  acci=%lld\n", tag.Data(), nCoinc, nAcci);
    printf("  [%s] Step4 final : clean=%lld  acci=%lld\n",   tag.Data(), nCoincMult, nAcciMult);
}

void RunBothChannelsWide(int run, double veto_cut_us = 150.0) {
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

    std::vector<S1S2_Candidate> all_events = LoadCleanSingles(tIn, thr, "Load Step2");
    delete tIn;
    std::sort(all_events.begin(), all_events.end());
    std::cout << "\n[INFO] Loaded " << all_events.size() << " singles (read once)." << std::endl;

    Channel chans[2] = { CH_NGD, CH_NH };
    for (Channel ch : chans) {
        SetChannel(ch);
        // Widen the S2 window from the default mu+-2sigma to mu+-5sigma so the
        // capture peak is not hard-truncated: fitting a sigma inside a +-2sigma
        // window biases it low (and that window came from this same calibration).
        if (ch == CH_NH) { S2_E_MIN_MEV = 2.580 - 5*0.215; S2_E_MAX_MEV = 2.580 + 5*0.215; }
        else             { S2_E_MIN_MEV = 8.567 - 5*0.397; S2_E_MAX_MEV = 8.567 + 5*0.397; }
        S2_MIN_NPE = S2_E_MIN_MEV * _NPE_MEV;
        S2_MAX_NPE = S2_E_MAX_MEV * _NPE_MEV;
        TString tag = ChannelTag(ch);
        printf("\n=====================================================\n");
        printf("  Channel %s  |  Run %s\n", tag.Data(), run_str);
        printf("    S2 %.2f-%.2f MeV | DT [%.0f,%.0f] acci@%.0f | ISO %.0f/%.0f\n",
                S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, DT_ACCI_US,
                ISO_PRE_US, ISO_POST_US);
        printf("=====================================================\n");
        PairAndSelectWide(all_events, run_str, tag, veto_cut_us);
    }

    prof.Stop("RunBothChannelsWide", inFileName.Data(), "Step3/4 _nGd + _nH");
    printf("\n[DONE] Both channels processed for Run %s (Step2 read once).\n", run_str);
}

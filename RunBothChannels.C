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
#include "TParameter.h"
#include "./Essential/AnalysisCondition.h"
#include "./Essential/StepProfiler.h"
#include "./Essential/Step2Reader.h"

// Pairing mode.
//   false : delayed-first / nearest-preceding prompt inside the coincidence
//           window. Singles landing between S1 and S2 do not kill the pair --
//           they are counted in _veto_extra and rejected by multiplicity.
//   true  : "train" (Pairing_v1_202502). S1 and S2 must be ADJACENT in the
//           singles stream: only ev[i2-1] is ever tried as the prompt.
static bool PAIR_TRAIN = false;

static void PairAndSelect(const std::vector<S1S2_Candidate>& ev,
        const char* run_str, TString tag, double veto_cut_us, double liveSec, double deadSec) {
    TString dir = SAMPLE_DIR;
    TString vtag = VetoTag(veto_cut_us);
    if (PAIR_TRAIN) vtag += "_train";
    TString f3name = Form("%sStep3/step3_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());
    TString f4name = Form("%sStep3/step4_Run%s%s%s.root", dir.Data(), run_str, tag.Data(), vtag.Data());

    TString leaf = "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:"
        "_total_energy/D:_s1_abs_time/D:_s2_abs_time/D:_prev_t_us/D:"
        "_prev_energy/D:_next_t_us/D:_next_energy/D:_veto_extra/D";

    IBD_Pair p;
    TFile *f3 = new TFile(f3name, "RECREATE");
    TTree *t3Clean = new TTree("T_Paired",      "Clean Pairs");
    TTree *t3Acci  = new TTree("T_Paired_Acci", "Accidental Pairs");
    t3Clean->Branch("pair", &p, leaf);
    t3Acci ->Branch("pair", &p, leaf);

    IBD_Pair p4;
    TFile *f4 = new TFile(f4name, "RECREATE");
    TTree *t4Clean = new TTree("T_IBD",      "Final IBD Candidates (Clean)");
    TTree *t4Acci  = new TTree("T_IBD_Acci", "Final IBD Candidates (Accidental)");
    t4Clean->Branch("pair", &p4, leaf);
    t4Acci ->Branch("pair", &p4, leaf);

    Long64_t nCoinc = 0, nAcci = 0, nCoincMult = 0, nAcciMult = 0;
    size_t nEv = ev.size();

    {
        double thrUsed = std::min(S1_MIN_NPE, S2_MIN_NPE);
        if (thrUsed < LOWER_LIMIT)
            std::cerr << "[WARN] Step2 load threshold (" << thrUsed / _NPE_MEV
                      << " MeV) is below LOWER_LIMIT (" << LOWER_LIMIT / _NPE_MEV
                      << " MeV): _veto_extra will over-count." << std::endl;
    }

    const S1S2_Candidate kNoPrev{-1, -1, -1e30, 0.0};
    const S1S2_Candidate kNoNext{-1, -1,  1e30, 0.0};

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

    auto windowEnd = [&](Long64_t i1) {
        Long64_t w = i1;
        double tLimit = ev[i1]._t_us + DT_MAX_US;
        while (w + 1 < (Long64_t)nEv && ev[w + 1]._t_us <= tLimit) ++w;
        return w;
    };

    // Multiplicity: nothing >= LOWER_LIMIT within ISO_PRE before S1, nothing
    // within ISO_POST after S2, and nothing else inside the S1 window
    // (_veto_extra, which covers the S1-S2 gap that the two isolation tests
    // alone would miss).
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

    // Pairing is DELAYED-FIRST: for each S2, take the nearest preceding S1.
    // The S2 window sits entirely inside the S1 window, so a neutron capture
    // also passes the prompt cut -- pairing prompt-first (or keeping every
    // (S1,S2) combination) lets one capture be reused as the delayed of
    // several different prompts, inflating the candidate spectrum.
    {
        Long64_t nEv2 = (Long64_t)ev.size();
        for (Long64_t i2 = 0; i2 < nEv2; ++i2) {
            if ((i2 & 0xFFFF) == 0) printProgress(Form("Clean%s", tag.Data()), i2, nEv2);
            const auto& s2 = ev[i2];
            if (!isS2(s2)) continue;
            for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
                if (PAIR_TRAIN && i1 != i2 - 1) break;   // train: prompt must be adjacent
                double dt = s2._t_us - ev[i1]._t_us;
                if (dt > DT_MAX_US) break;
                if (dt < DT_MIN_US) continue;
                const auto& s1 = ev[i1];
                if (!isS1(s1)) continue;
                const Long64_t wEnd = windowEnd(i1);
                const auto& prev = (i1 > 0)        ? ev[i1 - 1] : kNoPrev;
                const auto& next = (i2 + 1 < nEv2) ? ev[i2 + 1] : kNoNext;
                double vetoExtra = (double)(wEnd - i1) - ((i2 <= wEnd) ? 1.0 : 0.0);
                fillPair(p, s1, s2, prev, next, vetoExtra);
                t3Clean->Fill(); nCoinc++;
                if (passMult(p)) { p4 = p; t4Clean->Fill(); nCoincMult++; }
                break;   // one prompt per delayed -- no re-use
            }
        }
    }

    // Accidental: same delayed-first / nearest-preceding rule, shifted to
    // [DT_ACCI_US, DT_ACCI_US+DT_MAX_US). Must match the on-time rule exactly,
    // since the subtraction only rescales by window width.
        double accLo = DT_ACCI_US, accHi = DT_ACCI_US + DT_MAX_US;
    {
        Long64_t nEvA = (Long64_t)ev.size();
        for (Long64_t j = 0; j < nEvA; ++j) {
            if ((j & 0xFFFF) == 0) printProgress(Form("Acci%s", tag.Data()), j, nEvA);
            const auto& s2 = ev[j];
            if (!isS2(s2)) continue;
            for (Long64_t i = j - 1; i >= 0; --i) {
                double dt = s2._t_us - ev[i]._t_us;
                if (dt > accHi) break;
                if (dt < accLo) continue;
                const auto& s1 = ev[i];
                if (!isS1(s1)) continue;
                const Long64_t wEnd = windowEnd(i);
                const auto& prev = (i > 0)        ? ev[i - 1] : kNoPrev;
                const auto& next = (j + 1 < nEvA) ? ev[j + 1] : kNoNext;
                double vetoExtra = (double)(wEnd - i) - ((j <= wEnd) ? 1.0 : 0.0);
                fillPair(p, s1, s2, prev, next, vetoExtra);
                t3Acci->Fill(); nAcci++;
                if (passMult(p)) { p4 = p; t4Acci->Fill(); nAcciMult++; }
                break;
            }
        }
    }

    f3->cd(); t3Clean->Write(); t3Acci->Write();
    f4->cd(); t4Clean->Write(); t4Acci->Write();
    TParameter<double>("live_sec", liveSec).Write();
    TParameter<double>("veto_dead_sec", deadSec).Write();
    f3->Close(); f4->Close();

    printf("\n  [%s] Step3 pairs : clean=%lld  acci=%lld\n", tag.Data(), nCoinc, nAcci);
    printf("  [%s] Step4 final : clean=%lld  acci=%lld\n",   tag.Data(), nCoincMult, nAcciMult);
}

void RunBothChannels(int run, double veto_cut_us = MUON_VETO_US, bool trainPairing = false) {
    PAIR_TRAIN = trainPairing;
    if (PAIR_TRAIN) printf("[MODE] TRAIN pairing (S1,S2 adjacent) -> files tagged _train\n");
    StepProfiler prof; prof.Start();
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString dir = SAMPLE_DIR;
    gSystem->mkdir(Form("%sStep3/", dir.Data()), true);

    TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
    if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing for Run " << run_str << std::endl; return; }
    TString inFileName = Form("%sStep2/step2_Run%s_veto%.0f", dir.Data(), run_str, veto_cut_us);

    double liveSec = 0;
    double deadSec = MuonVetoDeadSec(run_str, veto_cut_us, &liveSec);
    if (deadSec < 0) {
        std::cerr << "[ERROR] Step2 of Run " << run_str << " has no T_MuonTime: it was made with the old "
            "any-SADC muon definition. Rerun AnalysisStep1 and AnalysisStep2 first." << std::endl;
        return;
    }
    printf("[INFO] Muon veto %.0f us : live %.0f s, dead %.0f s, live fraction %.4f\n",
            veto_cut_us, liveSec, deadSec, liveSec > 0 ? 1.0 - deadSec / liveSec : 0.0);

    SetChannel(CH_NH);  double thrNH = std::min(S1_MIN_NPE, S2_MIN_NPE);
    SetChannel(CH_NGD); double thrGd = std::min(S1_MIN_NPE, S2_MIN_NPE);
    double thr = std::min(thrNH, thrGd);

    std::vector<S1S2_Candidate> all_events = LoadCleanSingles(tIn, thr, "Load Step2", veto_cut_us);
    delete tIn;
    std::sort(all_events.begin(), all_events.end());
    std::cout << "\n[INFO] Loaded " << all_events.size() << " singles (read once)." << std::endl;

    // DAQ re-trigger after the readout window of a large pulse: fixed delay
    // (~1.95, ~2.85 us), charge ~25% of the parent. Not a physics event.
    {
        std::vector<S1S2_Candidate> kept; kept.reserve(all_events.size());
        Long64_t nEcho = 0;
        for (const auto& e : all_events) {
            if (!kept.empty()) {
                double d = e._t_us - kept.back()._t_us;
                if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * kept.back()._pe_sum) { nEcho++; continue; }
            }
            kept.push_back(e);
        }
        all_events.swap(kept);
        printf("[INFO] Removed %lld re-trigger echoes (%.1f-%.1f us after a parent, < %.0f%% of its charge)\n",
               nEcho, ECHO_DT_MIN_US, ECHO_DT_MAX_US, 100 * ECHO_FRAC);
    }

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
        PairAndSelect(all_events, run_str, tag, veto_cut_us, liveSec, deadSec);
    }

    prof.Stop("RunBothChannels", inFileName.Data(), "Step3/4 _nGd + _nH");
    printf("\n[DONE] Both channels processed for Run %s (Step2 read once).\n", run_str);
}

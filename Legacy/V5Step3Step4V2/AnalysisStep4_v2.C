#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "../../Essential/AnalysisCondition.h"
#include "../../Essential/StepProfiler.h"

void AnalysisStep4_v2(int run, TString tag="") {
    StepProfiler prof; prof.Start();
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString dir = SAMPLE_DIR;

    TString fileStep3 = Form("%sStep3/step3_Run%s%s.root", dir.Data(), run_str, tag.Data());
    TString fileStep4 = Form("%sStep3/step4_Run%s%s.root", dir.Data(), run_str, tag.Data());

    TFile *f3 = TFile::Open(fileStep3);
    if (!f3 || f3->IsZombie()) return;

    TTree *t3Clean = (TTree*)f3->Get("T_Paired");
    TTree *t3Acci  = (TTree*)f3->Get("T_Paired_Acci");

    TFile *f4 = new TFile(fileStep4, "RECREATE");
    TTree *t4Clean = new TTree("T_IBD", "Final IBD Candidates (Clean)");
    TTree *t4Acci  = new TTree("T_IBD_Acci", "Final IBD Candidates (Accidental)");

    IBD_Pair p;
    TString leaf = "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:_total_energy/D:_s1_abs_time/D:_s2_abs_time/D:_prev_t_us/D:_prev_energy/D:_next_t_us/D:_next_energy/D:_veto_extra/D";
    t4Clean->Branch("pair", &p, leaf);
    t4Acci->Branch("pair", &p, leaf);

    Long64_t nCleanPass = 0, nAcciPass = 0;

    // Pairs check
    if (t3Clean) {
        t3Clean->SetBranchAddress("pair", &p);
        Long64_t n = t3Clean->GetEntries();
        for (Long64_t i = 0; i < n; ++i) {
            t3Clean->GetEntry(i);
            bool pass = true;

            if (p._dt_coinc > DT_MAX_US) pass = false;
            if (pass && p._prev_energy >= LOWER_LIMIT)
                if (p._s1_abs_time - p._prev_t_us < ISO_PRE_US) pass = false;
            if (pass && p._next_energy >= LOWER_LIMIT)
                if (p._next_t_us - p._s2_abs_time < ISO_POST_US) pass = false;
            if (pass && p._veto_extra > 0) pass = false;   // fixed veto window [S1, S1+DT_MAX]

            if (pass) { t4Clean->Fill(); nCleanPass++; }
            printProgress("Step4 IBD Candidate", i, n);
        }
    }

    // 2. Accidental Pairs
    if (t3Acci) {
        t3Acci->SetBranchAddress("pair", &p);
        Long64_t n = t3Acci->GetEntries();
        for (Long64_t i = 0; i < n; ++i) {
            t3Acci->GetEntry(i);
            bool pass = true;

            if (p._prev_energy >= LOWER_LIMIT) {
                if (p._s1_abs_time - p._prev_t_us < ISO_PRE_US) pass = false;
            }
            if (p._next_energy >= LOWER_LIMIT) {
                if (p._next_t_us - p._s2_abs_time < ISO_POST_US) pass = false;
            }
            if (p._veto_extra > 0) pass = false;   // same fixed veto window as the clean branch

            if (pass) { t4Acci->Fill(); nAcciPass++; }
            printProgress("Step4 Accidental", i, n);
        }
    }

    if(t3Clean) t3Clean->ResetBranchAddresses();
    if(t3Acci)  t3Acci->ResetBranchAddresses();

    t4Clean->Write();
    t4Acci->Write();
    f4->Close();
    f3->Close();

    printf(" Clean Final Passed : %lld\n", nCleanPass);
    printf(" Acci Final Passed  : %lld\n", nAcciPass);
    prof.Stop("Step4", fileStep3.Data(), fileStep4.Data());
}

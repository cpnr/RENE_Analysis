#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <cmath>
#include "./essential/AnalysisCondition.h"

void CheckGain4240_4241() {
    const char* runs[] = {"004240", "004241"};
    for (auto r : runs) {
        TFile *f = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step1/parts/step1_Run%s_sub00050.root", r));
        if (!f || f->IsZombie()) { printf("%s: MISSING\n", r); continue; }
        TTree *t = (TTree*)f->Get("T_Event");
        EventID ch0, ch1;
        t->SetBranchAddress("ch0", &ch0);
        t->SetBranchAddress("ch1", &ch1);
        Long64_t n = t->GetEntries();
        double sumQ0 = 0, sumQ0sq = 0, sumPed0 = 0, maxQ0 = 0;
        Long64_t nq = 0;
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (ch0._is_muon || ch0._saturate) continue;
            if (ch0._qsum < -500) continue;
            sumQ0 += ch0._qsum; sumQ0sq += ch0._qsum * ch0._qsum; sumPed0 += ch0._pedestal;
            if (ch0._qsum > maxQ0) maxQ0 = ch0._qsum;
            nq++;
        }
        double mean = sumQ0 / nq, var = sumQ0sq / nq - mean * mean;
        printf("%s: n=%lld clean=%lld  qsum_mean=%.2f qsum_rms=%.2f qsum_max=%.2f  ped_mean=%.3f\n",
                r, n, nq, mean, sqrt(var), maxQ0, sumPed0 / nq);
        f->Close();
    }
}

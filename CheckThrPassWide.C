#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include <cstdio>
#include "./essential/AnalysisCondition.h"

void CheckThrPassWide(const char* run_str, int stride = 200, int maxSub = 13100) {
    double thr = LOWER_LIMIT;
    Long64_t totN = 0, totDrop = 0, totPass = 0, nSubOK = 0;
    double totDur = 0;
    for (int sid = 0; sid < maxSub; sid += stride) {
        TString path = Form("/scratch/junkyo/SampleFiles/Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
        if (gSystem->AccessPathName(path)) continue;
        TFile *f = TFile::Open(path);
        if (!f || f->IsZombie()) { if (f) f->Close(); continue; }
        TTree *t = (TTree*)f->Get("T_Event");
        if (!t) { f->Close(); continue; }
        Float_t q0 = 0, q1 = 0;
        t->SetBranchAddress("q0", &q0);
        t->SetBranchAddress("q1", &q1);
        Long64_t n = t->GetEntries();
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            totN++;
            if (q0 < 5.0 && q1 < 5.0) { totDrop++; continue; }
            if ((double)q0 + (double)q1 > thr) totPass++;
        }
        nSubOK++;
        f->Close();
    }
    printf("%s: sampled %lld subruns, n=%lld drop<5=%lld pass=%lld (%.1f%% of n)\n",
            run_str, nSubOK, totN, totDrop, totPass, 100.0 * totPass / totN);
}

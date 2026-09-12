#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include "./essential/AnalysisCondition.h"

void CheckThrPass() {
    double thr = LOWER_LIMIT;
    printf("LOWER_LIMIT (NPE) = %.2f  (%.2f MeV)\n", thr, thr / _NPE_MEV);
    const char* runs[] = {"004240", "004241"};
    for (auto r : runs) {
        TFile *f = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step2/parts/step2_Run%s_sub00050.root", r));
        if (!f || f->IsZombie()) { printf("%s: MISSING part\n", r); continue; }
        TTree *t = (TTree*)f->Get("T_Event");
        Float_t q0 = 0, q1 = 0;
        t->SetBranchAddress("q0", &q0);
        t->SetBranchAddress("q1", &q1);
        Long64_t n = t->GetEntries();
        Long64_t nDropBoth = 0, nPass = 0;
        double sumPe = 0;
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (q0 < 5.0 && q1 < 5.0) { nDropBoth++; continue; }
            double pe = (double)q0 + (double)q1;
            sumPe += pe;
            if (pe > thr) nPass++;
        }
        printf("%s: T_Event n=%lld  dropBoth<5NPE=%lld  pass(pe>thr)=%lld (%.1f%%)  mean_pe(all)=%.2f\n",
                r, n, nDropBoth, nPass, 100.0 * nPass / n, sumPe / n);
        f->Close();
    }
}

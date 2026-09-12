// VerifyVetoStructure.C
//   Cross-check the "veto window moved out of the filename and into the data"
//   change: for a subrun that still has BOTH on-disk layouts, the legacy file
//   (cut baked in at production time) and the new file (dt_mu stored, cut
//   applied at read time) must yield the SAME event count for the same window.
#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include "./essential/AnalysisCondition.h"

static Long64_t countNew(const char* path, double veto_us, double thr) {
    TFile *f = TFile::Open(path);
    if (!f || f->IsZombie()) { printf("  [MISSING] %s\n", path); return -1; }
    TTree *t = (TTree*)f->Get("T_Event");
    if (!t) { f->Close(); return -1; }
    Float_t q0 = 0, q1 = 0; Double_t dt_mu = -1;
    bool hasMu = (t->GetBranch("dt_mu") != nullptr);
    t->SetBranchAddress("q0", &q0);
    t->SetBranchAddress("q1", &q1);
    if (hasMu) t->SetBranchAddress("dt_mu", &dt_mu);
    Long64_t pass = 0;
    for (Long64_t i = 0; i < t->GetEntries(); ++i) {
        t->GetEntry(i);
        if (hasMu && veto_us >= 0 && dt_mu >= 0 && dt_mu < veto_us) continue;
        if (q0 < 5.0 && q1 < 5.0) continue;
        if ((double)q0 + (double)q1 > thr) pass++;
    }
    f->Close();
    return pass;
}

void VerifyVetoStructure(const char* run_str = "004237", int sid = 50) {
    double thr = LOWER_LIMIT;
    TString newP = Form("/scratch/junkyo/SampleFiles/Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
    TString oldP = Form("/scratch/junkyo/SampleFiles/Step2/parts/step2_Run%s_sub%05d_veto150.root", run_str, sid);

    printf("=== Run %s sub%05d  (thr = %.1f NPE = %.2f MeV) ===\n", run_str, sid, thr, thr / _NPE_MEV);

    // 1) does the new file actually carry dt_mu, and the legacy one not?
    for (auto p : {newP, oldP}) {
        TFile *f = TFile::Open(p);
        if (!f || f->IsZombie()) { printf("  %-70s MISSING\n", p.Data()); continue; }
        TTree *t = (TTree*)f->Get("T_Event");
        printf("  %-70s entries=%-10lld dt_mu=%s\n", p.Data(), t ? t->GetEntries() : -1,
                (t && t->GetBranch("dt_mu")) ? "YES" : "no");
        f->Close();
    }

    // 2) legacy (cut baked in) vs new (cut applied at read time, same window)
    Long64_t legacy = countNew(oldP, -1.0, thr);      // no cut here: already baked in
    Long64_t fresh  = countNew(newP, 150.0, thr);     // cut applied now from dt_mu
    printf("\n  legacy _veto150 file, no read-time cut : %lld\n", legacy);
    printf("  new file, dt_mu cut at 150us applied  : %lld\n", fresh);
    if (legacy > 0)
        printf("  --> difference: %lld  (%.3f%%)\n", fresh - legacy,
                100.0 * (fresh - legacy) / legacy);

    // 3) the window must actually be tunable now
    printf("\n  window scan on the new file:\n");
    for (double v : {-1.0, 0.0, 50.0, 150.0, 300.0, 1000.0})
        printf("    veto=%7.1f us -> %lld\n", v, countNew(newP, v, thr));
}

#include "./Essential/AnalysisCondition.h"
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TParameter.h"
#include <fstream>
#include <vector>
#include <string>

// Merge per-run step4 files of a run list into Step3/step4_Run<tag><chTag>.root: T_IBD and T_IBD_Acci concatenated, live_sec and veto_dead_sec summed.
// Usage: root -l -b -q 'MergeStep4.C("results/misc/AllRuns75_runlist.txt", "AllRuns75")'
void MergeStep4(const char* runlist, const char* tag, const char* chTag = "_nGd") {
    std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    TChain c("T_IBD"), a("T_IBD_Acci"), p("T_Paired"), pa("T_Paired_Acci"); double live = 0, dead = 0; int n = 0;
    for (int r : runs) { TString fn = Form("%sStep3/step4_Run%06d%s.root", SAMPLE_DIR, r, chTag); TFile f(fn); if (f.IsZombie()) { printf("missing %s\n", fn.Data()); continue; }
        live += ((TParameter<double>*)f.Get("live_sec"))->GetVal(); dead += ((TParameter<double>*)f.Get("veto_dead_sec"))->GetVal(); c.Add(fn); a.Add(fn); n++;
        TString f3 = Form("%sStep3/step3_Run%06d%s.root", SAMPLE_DIR, r, chTag); p.Add(f3); pa.Add(f3); }
    { TFile fo3(Form("%sStep3/step3_Run%s%s.root", SAMPLE_DIR, tag, chTag), "RECREATE"); TTree* tp = p.CloneTree(-1, "fast"); TTree* tpa = pa.CloneTree(-1, "fast"); Long64_t np = tp->GetEntries(); tp->Write(); tpa->Write(); fo3.Write(); fo3.Close(); printf("step3 %s: T_Paired %lld\n", tag, np); }   // all pairs before multiplicity, for DrawIBD
    TString out = Form("%sStep3/step4_Run%s%s.root", SAMPLE_DIR, tag, chTag); TFile fo(out, "RECREATE");
    TTree* tc = c.CloneTree(-1, "fast"); TTree* ta = a.CloneTree(-1, "fast"); Long64_t nc = tc->GetEntries(), na = ta->GetEntries(); tc->Write(); ta->Write();
    TParameter<double>("live_sec", live).Write(); TParameter<double>("veto_dead_sec", dead).Write(); fo.Write(); fo.Close();
    printf("%s: %d runs, cand %lld acci %lld, live %.2f d (dead %.0f s)\n", out.Data(), n, nc, na, live / 86400, dead);
}

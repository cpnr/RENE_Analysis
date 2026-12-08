#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TSystem.h"
#include <cstdio>
#include <cmath>
#include <map>
#include <string>
#include "../Essential/AnalysisCondition.h"

// Light regression checks (~30 s): step4 pair counts, accidental scale, net rate, Step2 PSD-variable sanity, pair-file consistency.
// Reference values in Checks/Baseline.txt (key value tolerance). Usage: root -l -b -q checks/Regress.C   -> PASS/FAIL per item, exit code 1 on FAIL.
static int nFail = 0;
static std::map<std::string, std::pair<double, double>> B;
static void chk(const char* key, double v) {
    if (!B.count(key)) { printf("  NEW   %-34s %14.6g (not in baseline)\n", key, v); return; }
    double ref = B[key].first, tol = B[key].second; bool ok = std::fabs(v - ref) <= tol;
    printf("  %s  %-34s %14.6g  ref %14.6g  tol %g\n", ok ? "PASS" : "FAIL", key, v, ref, tol); if (!ok) nFail++;
}
void Regress() {
    { FILE* f = fopen("Checks/Baseline.txt", "r"); char k[128]; double v, t; while (f && fscanf(f, "%127s %lf %lf", k, &v, &t) == 3) B[k] = {v, t}; if (f) fclose(f); }
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    printf("[1] selection constants\n"); chk("acci_scale", sc); chk("S2_E_MIN_MEV", S2_E_MIN_MEV); chk("S2_E_MAX_MEV", S2_E_MAX_MEV); chk("DT_MAX_US", DT_MAX_US); chk("ISO_POST_US", ISO_POST_US); chk("MUON_VETO_US", MUON_VETO_US);
    printf("[2] step4 run 4331 (nGd) and the 69-run sum\n");
    { TFile f(Form("%sStep3/step4_Run004331_nGd.root", SAMPLE_DIR)); if (!f.IsZombie()) { chk("r4331_cand", ((TTree*)f.Get("T_IBD"))->GetEntries()); chk("r4331_acci", ((TTree*)f.Get("T_IBD_Acci"))->GetEntries());
        TParameter<double>* l = (TParameter<double>*)f.Get("live_sec"); if (l) chk("r4331_live_h", l->GetVal() / 3600); } else printf("  SKIP  step4 4331 missing\n"); }
    { TFile f(Form("%sStep3/step4_RunAllRuns69_nGd.root", SAMPLE_DIR)); if (!f.IsZombie()) { double c = ((TTree*)f.Get("T_IBD"))->GetEntries(), a = ((TTree*)f.Get("T_IBD_Acci"))->GetEntries(); TParameter<double>* l = (TParameter<double>*)f.Get("live_sec"); TParameter<double>* d = (TParameter<double>*)f.Get("veto_dead_sec");
        chk("all69_cand", c); chk("all69_acci", a); chk("all69_net_per_day", (c - sc * a) / ((l->GetVal() - d->GetVal()) / 86400)); } else printf("  SKIP  AllRuns69 missing\n"); }
    { TFile f(Form("%sStep3/step4_RunAllRuns75_nGd.root", SAMPLE_DIR)); if (!f.IsZombie()) { double c = ((TTree*)f.Get("T_IBD"))->GetEntries(), a = ((TTree*)f.Get("T_IBD_Acci"))->GetEntries(); TParameter<double>* l = (TParameter<double>*)f.Get("live_sec"); TParameter<double>* d = (TParameter<double>*)f.Get("veto_dead_sec");
        chk("all75_cand", c); chk("all75_acci", a); chk("all75_net_per_day", (c - sc * a) / ((l->GetVal() - d->GetVal()) / 86400)); } else printf("  SKIP  AllRuns75 missing\n"); }
    printf("[3] Step2 PSD variables, run 4331 (first 1M events)\n");
    { TFile f(Form("%sStep2/step2_Run004331.root", SAMPLE_DIR)); TTree* t = f.IsZombie() ? nullptr : (TTree*)f.Get("T_Event");
      if (t) { Float_t q0, q1, a0, b0, a1, b1, p0; t->SetBranchStatus("*", 0); for (auto b : {"q0", "q1", "qtA0", "qtB0", "qtA1", "qtB1", "pkOff0"}) t->SetBranchStatus(b, 1);
        t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1); t->SetBranchAddress("pkOff0", &p0);
        long n = 0, neg = 0, order = 0, pk = 0; double sA = 0, sB = 0; long nf = 0; TH1D hp("hp", "", 100, -20, 80);
        for (Long64_t i = 0; i < std::min((Long64_t)1000000, t->GetEntries()); i++) { t->GetEntry(i); if (q0 <= 0 || q1 <= 0) continue; n++; if (a0 < 0 || a1 < 0) { neg++; continue; }
            if (b0 > a0 + 1e-3 || b1 > a1 + 1e-3) order++;   // 80 ns tail must not exceed the 40 ns tail
            double E = NpeToMeV(q0 + q1); if (E >= 1.2 && E < 4 && std::fabs((q1 - q0) / (q0 + q1)) < 0.2) { sA += a0 / q0; sB += a1 / q1; nf++; hp.Fill(p0); } }
        chk("s2_tail_negative_frac", (double)neg / n); chk("s2_tail_order_frac", (double)order / n); /* 80 ns tail > 40 ns tail only through negative samples (undershoot) */ chk("s2_f40A_mean_centre", sA / nf); chk("s2_f40B_mean_centre", sB / nf); double q = 0.5, med; hp.GetQuantiles(1, &med, &q); chk("s2_pkOff0_median", med); } else printf("  SKIP  step2 4331 missing\n"); }
    printf("[3b] Step2 short-window PSD (qtS/qsS, runs >= 4364), run 4364 (first 1M events) and its step4 counts\n");
    { TFile f(Form("%sStep2/step2_Run004364.root", SAMPLE_DIR)); TTree* t = f.IsZombie() ? nullptr : (TTree*)f.Get("T_Event");
      if (t && t->GetBranch("qtS0")) { Float_t q0, q1, s0, s1, t0, t1; t->SetBranchStatus("*", 0); for (auto b : {"q0", "q1", "qtS0", "qsS0", "qtS1", "qsS1"}) t->SetBranchStatus(b, 1);
        t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("qtS0", &t0); t->SetBranchAddress("qsS0", &s0); t->SetBranchAddress("qtS1", &t1); t->SetBranchAddress("qsS1", &s1);
        long n = 0, miss = 0, order = 0, nf = 0; double sf = 0, sr = 0;
        for (Long64_t i = 0; i < std::min((Long64_t)1000000, t->GetEntries()); i++) { t->GetEntry(i); if (q0 <= 0 || q1 <= 0) continue; n++; if (t0 <= -998 || t1 <= -998) { miss++; continue; }
            if (t0 > s0 + 1e-3 || t1 > s1 + 1e-3) order++;   // tail window lies inside the total window
            double E = NpeToMeV(q0 + q1); if (E >= 1.2 && E < 4 && std::fabs((q1 - q0) / (q0 + q1)) < 0.2 && s0 + s1 > 0) { sf += (t0 + t1) / (s0 + s1); sr += (s0 + s1) / (q0 + q1); nf++; } }
        chk("s2S_missing_frac", (double)miss / n); chk("s2S_order_frac", (double)order / n); chk("s2S_fshort_mean_centre", sf / nf); chk("s2S_short_over_total", sr / nf); } else printf("  SKIP  step2 4364 missing or without qtS0\n"); }
    { TFile f(Form("%sStep3/step4_Run004364_nGd.root", SAMPLE_DIR)); if (!f.IsZombie()) { chk("r4364_cand", ((TTree*)f.Get("T_IBD"))->GetEntries()); chk("r4364_acci", ((TTree*)f.Get("T_IBD_Acci"))->GetEntries()); } else printf("  SKIP  step4 4364 missing\n"); }
    printf("[4] PSD pair files\n");
    { TFile f("results/misc/psd/pairs_all.root"); if (!f.IsZombie()) { TTree* t = (TTree*)f.Get("T_Pairs"); chk("pairs_all_entries", t->GetEntries()); chk("pairs_all_cand", t->GetEntries("acci==0")); } else printf("  SKIP  pairs_all.root missing\n"); }
    { TFile f("results/misc/psd/pairs_methods.root"); if (!f.IsZombie()) { TTree* t = (TTree*)f.Get("T_PairsMethods"); chk("pairs_methods_entries", t->GetEntries()); chk("pairs_methods_ok_prompt", t->GetEntries("ok[0]==1")); chk("pairs_methods_sentinel_frac", (double)t->GetEntries("ours_B[0]==-9 && ok[0]==1") / t->GetEntries()); } else printf("  SKIP  pairs_methods.root missing\n"); }
    printf("[5] histogram-error recipe: net = cand - sc*acci must carry both errors (Sumw2 before Add)\n");
    { TH1D c("c", "", 1, 0, 1), a("a", "", 1, 0, 1); c.Sumw2(); a.Sumw2(); for (int i = 0; i < 100; i++) c.Fill(0.5); for (int i = 0; i < 50; i++) a.Fill(0.5); TH1D* n = (TH1D*)c.Clone(); n->Add(&a, -sc);
      chk("neterr_recipe", n->GetBinError(1) / std::sqrt(100 + sc * sc * 50)); }
    printf("%s (%d failures)\n", nFail ? "RESULT: FAIL" : "RESULT: PASS", nFail); if (nFail) gSystem->Exit(1);
}

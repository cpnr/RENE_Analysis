// IsolationEfficiency.C
// Isolation cut is NOT a live-time loss like muon veto -- the detector keeps
// recording. Instead, a genuine IBD pair gets thrown away whenever an
// UNRELATED background single (>= LOWER_LIMIT) happens to fall inside its
// ISO_PRE/ISO_POST window purely by chance. That's an efficiency loss, not
// dead time: the probability a genuine pair survives is the Poisson
// probability of zero such background singles landing in the combined
// (ISO_PRE_US + ISO_POST_US) window:
//
//   eps_iso = exp(-R_LL * (ISO_PRE_US + ISO_POST_US))
//
// where R_LL is the singles rate above LOWER_LIMIT (1.2 MeV) -- the same
// threshold the multiplicity cut itself uses to decide "is there a
// neighbor".
//
// Usage:  root -l -b -q 'IsolationEfficiency.C(4237, CH_NGD)'

#include <iostream>
#include <vector>
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static double getLiveTimeSec(const char* run_str) {
    TFile *f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str));
    if (!f1 || f1->IsZombie()) return -1;
    TTree *tL = (TTree*)f1->Get("T_LiveTime");
    if (!tL) { f1->Close(); return -1; }
    Double_t dur; tL->SetBranchAddress("duration_sec", &dur);
    double total = 0;
    for (Long64_t i = 0; i < tL->GetEntries(); i++) { tL->GetEntry(i); total += dur; }
    f1->Close();
    return total;
}

void IsolationEfficiency(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    if      (channel == CH_NH)  SetChannel(CH_NH);
    else if (channel == CH_NGD) SetChannel(CH_NGD);
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << "\n"; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "IsoEff Singles");
    delete t;

    // R_LL: rate of singles above LOWER_LIMIT (1.2 MeV) -- the exact
    // threshold used by the multiplicity cut (passMult) to decide whether a
    // neighboring event counts.
    Long64_t nLL = 0;
    for (const auto& e : ev) if (e._pe_sum >= LOWER_LIMIT) nLL++;

    double Tlive = getLiveTimeSec(run_str);
    if (Tlive <= 0) { std::cout << "[ERROR] live time unavailable\n"; return; }
    double R_LL = nLL / Tlive;

    double winSec = (ISO_PRE_US + ISO_POST_US) * 1e-6;
    double eps_iso = std::exp(-R_LL * winSec);

    printf("\n=====================================================\n");
    printf("  Isolation Efficiency  |  Run %s  %s\n", run_str, chTag.Data());
    printf("-----------------------------------------------------\n");
    printf("  N_LL (>= 1.2 MeV)  : %lld\n", nLL);
    printf("  T_live             : %.1f s\n", Tlive);
    printf("  R_LL               : %.3f Hz\n", R_LL);
    printf("  ISO_PRE + ISO_POST : %.0f + %.0f = %.0f us\n", ISO_PRE_US, ISO_POST_US, ISO_PRE_US + ISO_POST_US);
    printf("  eps_iso (survival) : %.4f  (%.2f%% loss)\n", eps_iso, 100.0 * (1.0 - eps_iso));
    printf("=====================================================\n\n");
}

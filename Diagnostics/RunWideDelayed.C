// Re-pair a run with the n-Gd delayed (S2) window widened to 1.2-10 MeV,
// instead of the production cut (4-10 MeV used by RunBothChannels.C for the
// real 4237-4240 analysis). Output goes to a SEPARATE "_nGdWide" tag so it
// never overwrites the production step3/step4_Run<run>_nGd.root files.
//
// Why this exists: SourceMinusBkg.C's delayed-spectrum plot draws whatever
// energy range you give it, but T_IBD only ever CONTAINS pairs whose S2 energy
// already passed the production window at pairing time -- so widening the
// plot's x-axis alone reveals nothing outside [4,10] MeV, since nothing was
// ever paired there. This macro actually re-runs the pairing with the wider
// window so events in [1.2,4) MeV exist to plot.
//
// n-H is left untouched -- its physical window (2.15-3.01 MeV, from the AmBe
// fit) already sits well inside any wider draw range, so nothing is missing
// there and re-pairing it would just duplicate RunBothChannels' existing
// output under a different name.
//
// Usage:  root -l -b -q 'RunWideDelayed.C+(4221)'
//         root -l -b -q 'RunWideDelayed.C+(4084)'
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
#include "../RunBothChannels.C"   // reuses PairAndSelect (delayed-first, one prompt per delayed)

void RunWideDelayed(int run, double veto_cut_us = 150.0) {
    StepProfiler prof; prof.Start();
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString dir = SAMPLE_DIR;
    gSystem->mkdir(Form("%sStep3/", dir.Data()), true);

    TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
    if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing for Run " << run_str << std::endl; return; }

    SetChannel(CH_NGD);
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    // Widen AFTER computing thr off the production window, then re-derive:
    // the singles loader threshold has to be low enough to admit 1.2 MeV
    // delayed candidates too, or they get cut before pairing ever sees them.
    S2_E_MIN_MEV = 1.2; S2_E_MAX_MEV = 10.0;
    S2_MIN_NPE = S2_E_MIN_MEV * _NPE_MEV;
    S2_MAX_NPE = S2_E_MAX_MEV * _NPE_MEV;
    thr = std::min(thr, S2_MIN_NPE);

    std::vector<S1S2_Candidate> all_events = LoadCleanSingles(tIn, thr, "Load Step2 (wide)");
    delete tIn;
    std::sort(all_events.begin(), all_events.end());
    std::cout << "\n[INFO] Loaded " << all_events.size() << " singles." << std::endl;

    TString tag = "_nGdWide";
    printf("\n=====================================================\n");
    printf("  Channel %s  |  Run %s\n", tag.Data(), run_str);
    printf("    S2 %.2f-%.2f MeV | DT [%.0f,%.0f] acci@%.0f | ISO %.0f/%.0f\n",
            S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, DT_ACCI_US,
            ISO_PRE_US, ISO_POST_US);
    printf("=====================================================\n");
    PairAndSelect(all_events, run_str, tag, veto_cut_us);

    prof.Stop("RunWideDelayed", run_str, "Step3/4 _nGdWide");
}

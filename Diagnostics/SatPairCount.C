// SatPairCount.C  --  fast-neutron estimate via the saturation tag.
//   The current pipeline drops _saturate events in Step2, so a fast-neutron
//   proton-recoil prompt above ~10 MeV never reaches pairing. Here we go back
//   to the Step1 parts, KEEP the saturated singles, and count coincidences
//   whose PROMPT is a saturated event and whose DELAYED is a normal n-Gd
//   capture (6-10 MeV). Energy of a saturated event is meaningless, so this
//   is a pure counting estimate.
//
//   Usage:  root -l -b -q 'SatPairCount.C+(4237)'
#include "TFile.h"
#include "TChain.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include <vector>
#include <algorithm>
#include <cstdio>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

struct Ev { double t; double pe; bool mu; bool sat; double dtmu; };

void SatPairCount(int run) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    double thr = LOWER_LIMIT;
    double veto = 150.0;

    TChain ch("T_Event");
    TString dir = SAMPLE_DIR "Step1/parts";
    TString pref = Form("step1_Run%s_sub", rs);
    int nf = 0;
    { TSystemDirectory d("d", dir); TList* fs = d.GetListOfFiles();
      if (fs) { TIter nx(fs); TSystemFile* sf;
        while ((sf = (TSystemFile*)nx())) { TString nm = sf->GetName();
          if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) {
            ch.Add(Form("%s/%s", dir.Data(), nm.Data())); nf++; } } } }
    if (nf == 0) { printf("[%d] no Step1 parts\n", run); return; }

    EventID c0, c1;
    ch.SetBranchAddress("ch0", &c0);
    ch.SetBranchAddress("ch1", &c1);

    std::vector<Ev> ev; ev.reserve(ch.GetEntries());
    Long64_t n = ch.GetEntries();
    for (Long64_t i = 0; i < n; ++i) {
        ch.GetEntry(i);
        if (c0._is_muon || c1._is_muon) continue;         // drop muons
        double pe = c0._qsum + c1._qsum;
        bool sat = c0._saturate || c1._saturate;
        // keep: saturated (any pe) OR normal above the 5-NPE-both / thr prefilter
        if (!sat) { if (c0._qsum < 5.0 && c1._qsum < 5.0) continue; if (pe <= thr) continue; }
        ev.push_back({ c0._timestamp * DAQ_NS_TO_US, pe, false, sat, c0._dt });
        
    }
    std::sort(ev.begin(), ev.end(), [](const Ev& a, const Ev& b){ return a.t < b.t; });
    Long64_t nEv = ev.size();
    printf("[%d] singles(incl. saturated, no muon) = %lld\n", run, nEv);

    auto isS2 = [](const Ev& e){ return !e.sat && e.pe >= S2_MIN_NPE && e.pe <= S2_MAX_NPE; };

    // count coincidence pairs: delayed = normal nGd; prompt = nearest preceding
    //   (a) saturated  (b) normal-in-S1-window   -- both with muon veto + a
    //   light isolation (nothing else >=thr strictly between prompt & delayed).
    // real multiplicity: reject the pair if ANY other event >= thr (or
    // saturated) lies in [prompt - ISO_PRE, delayed + ISO_POST], excluding the
    // prompt and delayed themselves.
    auto scan = [&](double lo, double hi, long& nSat, long& nNorm) {
        nSat = nNorm = 0;
        for (Long64_t i2 = 0; i2 < nEv; ++i2) {
            const Ev& s2 = ev[i2];
            if (!isS2(s2)) continue;
            if (s2.dtmu >= 0 && s2.dtmu < veto) continue;
            for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
                double dt = s2.t - ev[i1].t;
                if (dt > hi) break;
                if (dt < lo) continue;
                const Ev& s1 = ev[i1];
                if (s1.dtmu >= 0 && s1.dtmu < veto) break;
                bool s1sat  = s1.sat;
                bool s1norm = !s1.sat && s1.pe >= S1_MIN_NPE && s1.pe <= S1_MAX_NPE;
                if (!s1sat && !s1norm) continue;
                // multiplicity window [s1.t - ISO_PRE, s2.t + ISO_POST]
                double loW = s1.t - ISO_PRE_US, hiW = s2.t + ISO_POST_US;
                bool clean = true;
                for (Long64_t k = i1 - 1; k >= 0; --k) {
                    if (ev[k].t < loW) break;
                    if ((ev[k].pe >= thr) || ev[k].sat) { clean = false; break; }
                }
                for (Long64_t k = i2 + 1; k < nEv && clean; ++k) {
                    if (ev[k].t > hiW) break;
                    if (k == i2) continue;
                    if ((ev[k].pe >= thr) || ev[k].sat) { clean = false; break; }
                }
                // also nothing strictly between s1 and s2
                for (Long64_t k = i1 + 1; k < i2 && clean; ++k)
                    if ((ev[k].pe >= thr) || ev[k].sat) { clean = false; break; }
                if (clean) { if (s1sat) nSat++; else nNorm++; }
                break;
            }
        }
    };

    long onSat, onNorm, acSat, acNorm;
    scan(DT_MIN_US, DT_MAX_US, onSat, onNorm);
    scan(DT_ACCI_US, DT_ACCI_US + (DT_MAX_US - DT_MIN_US), acSat, acNorm);
    double aS = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;

    printf("[%d] on-time : sat-prompt=%ld  norm-prompt=%ld\n", run, onSat, onNorm);
    printf("[%d] acci    : sat-prompt=%ld  norm-prompt=%ld\n", run, acSat, acNorm);
    printf("[%d] NET     : sat-prompt=%.1f  norm-prompt=%.1f   ratio sat/norm = %.4f\n",
           run, onSat - aS * acSat, onNorm - aS * acNorm,
           (onNorm - aS * acNorm) > 0 ? (onSat - aS * acSat) / (onNorm - aS * acNorm) : 0.0);
}

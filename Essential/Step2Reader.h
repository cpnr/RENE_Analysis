#ifndef STEP2_READER_H
#define STEP2_READER_H

#include <vector>
#include <iostream>
#include "TTree.h"
#include "TChain.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TFile.h"
#include <algorithm>
#include "AnalysisCondition.h"
#include "StepProfiler.h"

// veto_cut_us only affects the FILENAME for the legacy on-disk layout,
// where Step2 already had the muon-veto cut baked in at production time
// (step2_Run<run>_sub<sid>_veto<v>.root). The current Step2 no longer bakes
// a veto window into the file at all -- it stores dt_mu per event instead
// and lets LoadCleanSingles() apply whatever window the caller wants at
// read time (step2_Run<run>_sub<sid>.root, no veto tag). So this function
// tries the new untagged layout first, and only falls back to the old
// veto-tagged layout for runs that haven't been reprocessed yet.
//
// A plain TChain::Add("*_sub*.root") glob would match BOTH layouts at once
// if a run's parts/ directory still has leftover "_vetoNNN" files from
// before it was reprocessed (TChain has no glob-exclude syntax) -- silently
// double-counting every subrun that has both. So the new-layout branch lists
// the directory itself and keeps only names WITHOUT "_veto" in them.
inline TChain* OpenStep2Clean(const char* run_str, double veto_cut_us,
        const char* dir = SAMPLE_DIR "Step2") {
    TChain* ch = new TChain("T_Event");
    TString partsDir = Form("%s/parts", dir);
    TString pref = Form("step2_Run%s_sub", run_str);
    int n = 0;
    {
        TSystemDirectory d("d", partsDir);
        TList* files = d.GetListOfFiles();
        if (files) {
            TIter next(files); TSystemFile* sf;
            while ((sf = (TSystemFile*)next())) {
                TString nm = sf->GetName();
                if (sf->IsDirectory() || !nm.BeginsWith(pref) || !nm.EndsWith(".root")) continue;
                if (nm.Contains("_veto")) continue;   // stale legacy part -- skip
                if (ch->Add(Form("%s/%s", partsDir.Data(), nm.Data()))) n++;
            }
        }
    }
    // TChain::Add() on a name WITHOUT a wildcard returns 1 even when the file
    // does not exist -- it just queues the name. Using its return value as
    // "did I find anything?" therefore swallows the legacy fallback below and
    // hands back an empty chain (silently zero events). So check on disk.
    if (n == 0) {
        TString single = Form("%s/step2_Run%s.root", dir, run_str);
        if (!gSystem->AccessPathName(single)) n = ch->Add(single);
    }
    if (n == 0) {
        // Legacy layout: veto cut already applied at production time.
        delete ch;
        ch = new TChain("T_Event");
        TString legacyParts = Form("%s/parts/step2_Run%s_sub*_veto%.0f.root",
                dir, run_str, veto_cut_us);
        n = ch->Add(legacyParts);
        if (n == 0) {
            TString legacySingle = Form("%s/step2_Run%s_veto%.0f.root", dir, run_str, veto_cut_us);
            if (!gSystem->AccessPathName(legacySingle)) n = ch->Add(legacySingle);
        }
    }
    if (n == 0)
        std::cerr << "[ERROR] OpenStep2Clean: no Step2 data found for run "
                  << run_str << " under " << dir << std::endl;
    return ch;
}

// ---------------------------------------------------------------------------
// Load clean singles from a Step2 "T_Event" / "Clean Event Data" tree into a
// vector<S1S2_Candidate>, handling on-disk formats transparently:
//
//   slim+dt_mu (current Step2) : evt_id, sub_id, t_us, q0, q1, dt_mu
//                                 -- muon veto NOT yet applied; this function
//                                 applies it here using veto_cut_us, so the
//                                 window can change without re-running Step2.
//   slim (legacy)               : evt_id, sub_id, t_us, q0, q1
//                                 -- veto cut already applied at production
//                                 time (see the file's _veto<v> tag); no
//                                 further cut needed here regardless of the
//                                 veto_cut_us the caller passes.
//   full (older legacy)         : EventID branches ch0, ch1, also pre-cut.
//
// The energy prefilter reproduces the original Step3 logic exactly:
//   - drop events with both channels < 5 NPE
//   - keep events with (q0+q1) > thr
// so results are identical across all three formats.
//
// veto_cut_us < 0 means "don't apply a muon-veto cut here" -- used for
// diagnostics that want the raw dt_mu-tagged sample, or when reading a
// legacy pre-cut file where the cut is already baked in.
// ---------------------------------------------------------------------------
inline std::vector<S1S2_Candidate> LoadCleanSingles(TTree* t, double thr,
        const char* label = "Load Step2", double veto_cut_us = -1.0) {
    std::vector<S1S2_Candidate> out;
    if (!t) return out;
    Long64_t n = t->GetEntries();
    out.reserve(n);

    const bool slim  = (t->GetBranch("q0") != nullptr);
    const bool hasMu = (t->GetBranch("dt_mu") != nullptr);

    if (slim) {
        Int_t evt_id = 0, sub_id = 0; Double_t t_us = 0, dt_mu = -1; Float_t q0 = 0, q1 = 0;
        t->SetBranchAddress("evt_id", &evt_id);
        t->SetBranchAddress("sub_id", &sub_id);
        t->SetBranchAddress("t_us",   &t_us);
        t->SetBranchAddress("q0",     &q0);
        t->SetBranchAddress("q1",     &q1);
        if (hasMu) t->SetBranchAddress("dt_mu", &dt_mu);
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (hasMu && veto_cut_us >= 0 && dt_mu >= 0 && dt_mu < veto_cut_us) continue;
            if (q0 < 5.0 && q1 < 5.0) continue;
            // Step1 output produced before the pulse-search fix can carry a
            // small NEGATIVE charge on one channel (its search locked on early
            // noise and integrated past the real pulse; ch1, ~0.6% of singles).
            // A negative charge is unphysical and was being added into the sum.
            // Clamp it to zero: the true charge of that channel is small
            // (~150 NPE), so zero is far closer than the stored value, and the
            // event stays in the sample instead of biasing the 6-10 MeV band
            // by the ~5% it holds there. Reprocessing Step1 removes the need.
            double pe = (double)std::max(0.0f, q0) + (double)std::max(0.0f, q1);
            if (pe > thr) out.push_back({evt_id, sub_id, t_us, pe});
            printProgress(label, i, n);
        }
    } else {
        EventID ch0, ch1;
        t->SetBranchAddress("ch0", &ch0);
        t->SetBranchAddress("ch1", &ch1);
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (ch0._qsum < 5.0 && ch1._qsum < 5.0) continue;
            double pe = ch0._qsum + ch1._qsum;
            if (pe > thr) out.push_back({ch0._event_num, ch0._subrun_id,
                    ch0._timestamp * DAQ_NS_TO_US, pe});
            printProgress(label, i, n);
        }
    }
    return out;
}

inline double MuonVetoDeadSec(const char* run_str, double veto_cut_us, double* liveSec = nullptr,
        const char* dir = SAMPLE_DIR "Step2") {
    TChain ch("T_MuonTime");
    TString partsDir = Form("%s/parts", dir);
    TString pref = Form("step2_Run%s_sub", run_str);
    TSystemDirectory d("d", partsDir);
    TList* files = d.GetListOfFiles();
    if (files) {
        TIter next(files); TSystemFile* sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (sf->IsDirectory() || !nm.BeginsWith(pref) || !nm.EndsWith(".root") || nm.Contains("_veto")) continue;
            ch.Add(Form("%s/%s", partsDir.Data(), nm.Data()));
        }
    }
    if (liveSec) {
        *liveSec = 0;
        TFile* f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str), "READ");
        TTree* tl = (f1 && !f1->IsZombie()) ? (TTree*)f1->Get("T_LiveTime") : nullptr;
        if (tl) {
            Double_t dur = 0; tl->SetBranchAddress("duration_sec", &dur);
            for (Long64_t i = 0; i < tl->GetEntries(); ++i) { tl->GetEntry(i); if (dur > 0) *liveSec += dur; }
        }
        if (f1) f1->Close();
    }
    if (ch.GetNtrees() == 0 || !ch.GetBranch("t_us")) return -1.0;
    Double_t t = 0; ch.SetBranchStatus("*", 0); ch.SetBranchStatus("t_us", 1); ch.SetBranchAddress("t_us", &t);
    std::vector<double> ts; ts.reserve(ch.GetEntries());
    for (Long64_t i = 0; i < ch.GetEntries(); ++i) { ch.GetEntry(i); ts.push_back(t); }
    std::sort(ts.begin(), ts.end());
    double dead = 0, curEnd = -1e300;
    for (double x : ts) {
        double e = x + veto_cut_us;
        if (x >= curEnd) dead += veto_cut_us;
        else if (e > curEnd) dead += e - curEnd;
        curEnd = std::max(curEnd, e);
    }
    return dead * 1e-6;
}

#endif

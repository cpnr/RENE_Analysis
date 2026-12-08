// MuonRateExact.C
// Exact (non-sampled) muon tagging rate: scans the FULL Step1 chain
// (all subrun parts, no stride) and counts ch0._is_muon, divided by the
// full run's live time from the merged step1_Run<run>.root T_LiveTime.
//
// Usage:  root -l -b -q 'MuonRateExact.C+(4237)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

void MuonRateExact(int run) {
    char run_str[100]; sprintf(run_str, "%06d", run);

    // ---- live time from merged Step1 file ----
    TFile *f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str));
    if (!f1 || f1->IsZombie()) { std::cout << "[ERROR] merged step1 missing for Run " << run_str << "\n"; return; }
    TTree *tL = (TTree*)f1->Get("T_LiveTime");
    Double_t dur; tL->SetBranchAddress("duration_sec", &dur);
    double Tlive = 0;
    for (Long64_t i = 0; i < tL->GetEntries(); i++) { tL->GetEntry(i); Tlive += dur; }
    Long64_t nSub = tL->GetEntries();
    f1->Close();
    std::cout << "[INFO] Run " << run_str << ": " << nSub << " subruns, T_live = " << Tlive << " s\n";

    // ---- full Step1 parts chain, ALL files (no stride) ----
    TString partDir = Form(SAMPLE_DIR "Step1/parts");
    TSystemDirectory d("d", partDir);
    TList *files = d.GetListOfFiles();
    std::vector<TString> parts;
    TString pref = Form("step1_Run%s_sub", run_str);
    if (files) {
        TIter next(files); TSystemFile *sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) parts.push_back(nm);
        }
    }
    std::sort(parts.begin(), parts.end());
    std::cout << "[INFO] " << parts.size() << " Step1 part files found.\n";

    TChain *t1 = new TChain("T_Event");
    for (auto& p : parts) t1->Add(partDir + "/" + p);

    EventID ch0, ch1;
    t1->SetBranchAddress("ch0", &ch0);
    t1->SetBranchAddress("ch1", &ch1);
    Long64_t n = t1->GetEntries();
    std::cout << "[INFO] Scanning " << n << " Step1 events (full, no stride)...\n";

    Long64_t nMuon = 0;
    for (Long64_t i = 0; i < n; i++) {
        t1->GetEntry(i);
        if (ch0._is_muon) nMuon++;
        if ((i & 0xFFFFFF) == 0) printProgress(Form("MuonRateExact %s", run_str), i, n);
    }
    delete t1;

    double Rmu = nMuon / Tlive;

    std::cout << "\n==========================================================\n";
    std::cout << "  MuonRateExact  Run " << run_str << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  N_muon (exact, full scan) : %lld\n", nMuon);
    std::cout << Form("  T_live                     : %.1f s (%.2f h)\n", Tlive, Tlive/3600.0);
    std::cout << Form("  R_muon                     : %.3f Hz\n", Rmu);
    std::cout << "==========================================================\n\n";
}

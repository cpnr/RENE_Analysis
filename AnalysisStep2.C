#include <iostream>
#include <vector>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TFileMerger.h"

#include "./essential/AnalysisCondition.h"
#include "./essential/StepProfiler.h"

static bool step2PartDone(const TString& fname) {
    if (gSystem->AccessPathName(fname)) return false;
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) { if (f) f->Close(); return false; }
    TTree* t = (TTree*)f->Get("T_Event");
    bool ok = (t != nullptr)
        && (f->Get("T_Saturated") != nullptr)
        && (t->GetBranch("qtA0") != nullptr);
    f->Close();
    return ok;
}

struct Step2Counts { Long64_t in, passed, muon, nearMu, sat; };

static bool processStep2Part(const TString& inPart, const TString& outPart, Step2Counts& tot) {
    TFile* fIn = TFile::Open(inPart);
    if (!fIn || fIn->IsZombie()) { if (fIn) fIn->Close(); return false; }
    TTree* tIn = (TTree*)fIn->Get("T_Event");
    if (!tIn) { fIn->Close(); return false; }

    EventID ch0, ch1;
    tIn->SetBranchAddress("ch0", &ch0);
    tIn->SetBranchAddress("ch1", &ch1);

    Double_t i_qtA0 = -999, i_qtB0 = -999, i_qtA1 = -999, i_qtB1 = -999;
    Double_t i_pk0 = -999, i_pk1 = -999;
    const bool hasPSD = (tIn->GetBranch("qtA0") != nullptr);
    if (hasPSD) {
        tIn->SetBranchAddress("qtA0", &i_qtA0);
        tIn->SetBranchAddress("qtB0", &i_qtB0);
        tIn->SetBranchAddress("qtA1", &i_qtA1);
        tIn->SetBranchAddress("qtB1", &i_qtB1);
        tIn->SetBranchAddress("pkOff0", &i_pk0);
        tIn->SetBranchAddress("pkOff1", &i_pk1);
    }

    TFile* fOut = new TFile(outPart, "RECREATE");
    TTree* tClean = new TTree("T_Event", "Clean Event Data (muon veto NOT applied -- see dt_mu)");
    Int_t s_evt = 0, s_sub = 0; Double_t s_t = 0, s_dtmu = -1; Float_t s_q0 = 0, s_q1 = 0;
    tClean->Branch("evt_id", &s_evt);
    tClean->Branch("sub_id", &s_sub);
    tClean->Branch("t_us",   &s_t);
    tClean->Branch("q0",     &s_q0);
    tClean->Branch("q1",     &s_q1);
    tClean->Branch("dt_mu",  &s_dtmu);   // us since previous muon trigger; -1 if none this subrun
    Float_t s_qtA0 = -999, s_qtB0 = -999, s_qtA1 = -999, s_qtB1 = -999;
    Float_t s_pk0 = -999, s_pk1 = -999;
    tClean->Branch("qtA0",   &s_qtA0);
    tClean->Branch("qtB0",   &s_qtB0);
    tClean->Branch("qtA1",   &s_qtA1);
    tClean->Branch("qtB1",   &s_qtB1);
    tClean->Branch("pkOff0", &s_pk0);
    tClean->Branch("pkOff1", &s_pk1);
    TTree* tMuon = tIn->CloneTree(0); tMuon->SetName("T_Muon"); tMuon->SetTitle("Muon Veto (SADC) Events");
    TTree* tSat = tIn->CloneTree(0); tSat->SetName("T_Saturated");
    tSat->SetTitle("FADC-saturated events (charge clipped, excluded from analysis)");

    Long64_t n = tIn->GetEntries();
    Long64_t partNearMu = 0;
    for (Long64_t i = 0; i < n; ++i) {
        tIn->GetEntry(i); tot.in++;
        if (ch0._is_muon)                   { tMuon->Fill(); tot.muon++; continue; }
        if (ch0._saturate || ch1._saturate) { tSat->Fill();  tot.sat++;  continue; }
        s_evt  = ch0._event_num; s_sub = ch0._subrun_id;
        s_t    = ch0._timestamp * DAQ_NS_TO_US;
        s_q0   = ch0._qsum; s_q1 = ch1._qsum;
        s_dtmu = ch0._dt;   // as computed in Step1; -1 = no preceding muon
        s_qtA0 = (Float_t)i_qtA0; s_qtB0 = (Float_t)i_qtB0;
        s_qtA1 = (Float_t)i_qtA1; s_qtB1 = (Float_t)i_qtB1;
        s_pk0  = (Float_t)i_pk0;  s_pk1  = (Float_t)i_pk1;
        if (s_dtmu >= 0 && s_dtmu < 150.0) { tot.nearMu++; partNearMu++; }
        tClean->Fill(); tot.passed++;
    }

    TTree* tCnt = new TTree("T_Counts", "Per-subrun Step2 category counts");
    Long64_t c_in = n, c_clean = 0, c_muon = 0, c_nearMu = partNearMu, c_sat = 0;
    c_clean  = tClean->GetEntries();
    c_muon   = tMuon->GetEntries();
    c_sat    = tSat->GetEntries();
    tCnt->Branch("n_in",       &c_in);
    tCnt->Branch("n_clean",    &c_clean);
    tCnt->Branch("n_muon",     &c_muon);
    tCnt->Branch("n_nearmu",   &c_nearMu);   // clean events with dt_mu < 150us (informational)
    tCnt->Branch("n_sat",      &c_sat);
    tCnt->Fill();

    fOut->cd(); tClean->Write(); tMuon->Write(); tSat->Write(); tCnt->Write();
    fOut->Close(); fIn->Close();
    return true;
}

void AnalysisStep2(int run,
        int    startSubrun = 0,
        int    endSubrun   = 60000,
        double veto_cut_us = 150.0) {
    if (veto_cut_us != 150.0)
        std::cout << "[NOTE] veto_cut_us=" << veto_cut_us << " ignored: Step2 no longer "
            "bakes in a veto window (dt_mu is stored per event; apply the cut "
            "at read time via LoadCleanSingles's veto_cut_us instead)." << std::endl;
    StepProfiler prof; prof.Start();
    char run_str[100]; sprintf(run_str, "%06d", run);

    TString inDir  = SAMPLE_DIR "Step1/parts/";
    TString outDir = SAMPLE_DIR "Step2/parts/";
    gSystem->mkdir(outDir, kTRUE);

    // ---- collect subrun IDs from existing Step1 parts ----
    TString pref = Form("step1_Run%s_sub", run_str);
    std::vector<int> sids;
    TSystemDirectory d("d", inDir);
    TList* files = d.GetListOfFiles();
    if (files) {
        TIter next(files); TSystemFile* sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) {
                TString num = nm(pref.Length(), 5);   // 5-digit subrun id
                sids.push_back(num.Atoi());
            }
        }
    }
    std::sort(sids.begin(), sids.end());

    std::vector<int> todo;
    Long64_t nDone = 0;
    for (int sid : sids) {
        if (sid < startSubrun || sid > endSubrun) continue;
        TString outPart = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
        if (step2PartDone(outPart)) { nDone++; continue; }
        todo.push_back(sid);
    }

    std::cout << "====== AnalysisStep2 (resumable) : Run " << run << " ======" << std::endl;
    std::cout << "[INFO] Muon veto NOT applied here -- dt_mu stored per event, "
        "cut applied at read time (see essential/Step2Reader.h)." << std::endl;
    std::cout << "[INFO] Step1 parts: " << sids.size()
        << "  | already done: " << nDone
        << "  | to process: " << todo.size() << std::endl;

    Step2Counts tot{0,0,0,0,0};
    Long64_t k = 0;
    for (int sid : todo) {
        TString inPart  = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, sid);
        TString outPart = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
        if (!processStep2Part(inPart, outPart, tot))
            std::cerr << "\n[WARN] subrun " << sid << " could not be processed." << std::endl;
        printProgress("Step2 subruns", k++, (Long64_t)todo.size());
    }
    if (!todo.empty()) printf("\n");

    std::cout << "\n=======================================================" << std::endl;
    std::cout << " AnalysisStep2 Result (this run; new subruns only)" << std::endl;
    std::cout << "-------------------------------------------------------" << std::endl;
    if (tot.in > 0) {
        printf(" Input        : %lld\n", tot.in);
        printf(" Muon (saved) : %lld  (%.1f%%)\n", tot.muon,   100.0 * tot.muon   / tot.in);
        printf(" Saturated    : %lld  (%.1f%%)\n", tot.sat,    100.0 * tot.sat    / tot.in);
        printf(" Passed(clean): %lld  (%.1f%%)\n", tot.passed, 100.0 * tot.passed / tot.in);
        printf("   of which dt_mu<150us: %lld  (%.1f%% of clean, informational only)\n",
                tot.nearMu, tot.passed > 0 ? 100.0 * tot.nearMu / tot.passed : 0.0);
    } else {
        std::cout << " (nothing new to process; all parts already done)" << std::endl;
    }
    std::cout << "-------------------------------------------------------" << std::endl;
    std::cout << " Output    : " << outDir << "step2_Run" << run_str << "_sub*.root" << std::endl;
    std::cout << "=======================================================" << std::endl;

    TString mergedName = Form("%sStep2/step2_Run%s.root", SAMPLE_DIR, run_str);
    std::cout << "\n[MERGE] hadd -> " << mergedName << std::endl;
    {
        TFileMerger fm(kFALSE);
        fm.SetFastMethod(kTRUE);
        if (!fm.OutputFile(mergedName, "RECREATE")) {
            std::cerr << "[WARN] could not open merged output file; skipping merge." << std::endl;
        } else {
            Long64_t nMerged = 0;
            for (int sid : sids) {
                TString part = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
                if (fm.AddFile(part)) nMerged++;
            }
            if (nMerged > 0 && fm.Merge()) {
                std::cout << "[MERGE] merged " << nMerged << " / " << sids.size() << " parts." << std::endl;
            } else {
                std::cerr << "[WARN] merge failed or nothing to merge." << std::endl;
            }
        }
    }

    prof.Stop("Step2", inDir.Data(), outDir.Data());
}

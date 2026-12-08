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

#include "./Essential/AnalysisCondition.h"
#include "./Essential/StepProfiler.h"

static bool step2PartDone(const TString& fname) {
    if (gSystem->AccessPathName(fname)) return false;
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) { if (f) f->Close(); return false; }
    TTree* t = (TTree*)f->Get("T_Event");
    bool ok = (t != nullptr)
        && (f->Get("T_Saturated") != nullptr)
        && (t->GetBranch("qtA0") != nullptr)
        && (f->Get("T_MuonTime") != nullptr);
    TTree* c = (TTree*)f->Get("T_Counts");
    ok = ok && c && c->GetBranch("n_flasher");   // flasher-aware dt_mu (2026-10-08)
    f->Close();
    return ok;
}

struct Step2Counts { Long64_t in, passed, muon, nearMu, sat, noF, flasher; };

// last muon time [us] in an existing flasher-aware Step2 part, searching back from sid; -1e30 if none
static double seedLastMuon(const char* run_str, int sid) {
    for (int s = sid; s >= 0 && s > sid - 30; --s) {
        TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d.root", run_str, s);
        if (!step2PartDone(fn)) return -1e30;
        TFile f(fn); TTree* t = (TTree*)f.Get("T_MuonTime"); Double_t tu = 0; t->SetBranchAddress("t_us", &tu);
        double last = -1e30; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); last = std::max(last, tu); }
        if (last > -1e29) return last;
    }
    return -1e30;
}

static bool processStep2Part(const TString& inPart, const TString& outPart, Step2Counts& tot, double& lastMu) {
    TFile* fIn = TFile::Open(inPart);
    if (!fIn || fIn->IsZombie()) { if (fIn) fIn->Close(); return false; }
    TTree* tIn = (TTree*)fIn->Get("T_Event");
    if (!tIn || !tIn->GetBranch("mu_type")) { fIn->Close(); return false; }

    EventID ch0, ch1;
    tIn->SetBranchAddress("ch0", &ch0);
    tIn->SetBranchAddress("ch1", &ch1);
    Int_t i_muType = 0, i_mask = 0;
    tIn->SetBranchAddress("mu_type", &i_muType);
    tIn->SetBranchAddress("veto_panel_mask", &i_mask);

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
    Double_t i_qtS0 = -999, i_qsS0 = -999, i_qtS1 = -999, i_qsS1 = -999;   // short-window PSD, absent in parts made before 2026-10-09
    const bool hasPSDS = (tIn->GetBranch("qtS0") != nullptr);
    if (hasPSDS) {
        tIn->SetBranchAddress("qtS0", &i_qtS0); tIn->SetBranchAddress("qsS0", &i_qsS0);
        tIn->SetBranchAddress("qtS1", &i_qtS1); tIn->SetBranchAddress("qsS1", &i_qsS1);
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
    Float_t s_qtS0 = -999, s_qsS0 = -999, s_qtS1 = -999, s_qsS1 = -999;
    tClean->Branch("qtS0", &s_qtS0);   // short-window PSD: tail +40..+120 ns / total -12..+120 ns about the CFD point, NPE
    tClean->Branch("qsS0", &s_qsS0);
    tClean->Branch("qtS1", &s_qtS1);
    tClean->Branch("qsS1", &s_qsS1);
    TTree* tMuon = tIn->CloneTree(0); tMuon->SetName("T_Muon"); tMuon->SetTitle("Muon Veto (SADC) Events");
    TTree* tSat = tIn->CloneTree(0); tSat->SetName("T_Saturated");
    tSat->SetTitle("FADC-saturated events (charge clipped, excluded from analysis)");
    TTree* tMuT = new TTree("T_MuonTime", "Tagged muons (1 SADC muon, 2 saturated FADC); PMT B flashers not included");
    Double_t m_t = 0; Int_t m_type = 0;
    tMuT->Branch("t_us", &m_t);
    tMuT->Branch("type", &m_type);

    Long64_t n = tIn->GetEntries();
    Long64_t partNearMu = 0, partFlasher = 0;
    for (Long64_t i = 0; i < n; ++i) {
        tIn->GetEntry(i); tot.in++;
        // PMT B flasher: B-only saturation, E < 6 MeV, no VETO panel -> dropped as this event only, no veto start
        bool flasher = (i_muType == 2) && ch1._saturate && !ch0._saturate && i_mask == 0
            && NpeToMeV(std::max(0.0, ch0._qsum) + std::max(0.0, ch1._qsum)) < FLASHER_E_MAX_MEV;
        double tNow = ch0._timestamp * DAQ_NS_TO_US;
        if (i_muType && !flasher) { m_t = tNow; m_type = i_muType; tMuT->Fill(); lastMu = tNow; }
        if (flasher) { tot.flasher++; partFlasher++; }
        if (ch0._is_muon)                   { tMuon->Fill(); tot.muon++; continue; }
        if (ch0._saturate || ch1._saturate) { tSat->Fill();  tot.sat++;  continue; }
        if (ch0._qsum <= 0 && ch1._qsum <= 0) { tot.noF++; continue; }
        s_evt  = ch0._event_num; s_sub = ch0._subrun_id;
        s_t    = ch0._timestamp * DAQ_NS_TO_US;
        s_q0   = std::max(0.0, ch0._qsum);
        s_q1   = std::max(0.0, ch1._qsum);
        s_dtmu = (lastMu > -1e29) ? tNow - lastMu : -1.0;   // since last muon, flashers excluded; -1 = none
        s_qtA0 = (Float_t)i_qtA0; s_qtB0 = (Float_t)i_qtB0;
        s_qtA1 = (Float_t)i_qtA1; s_qtB1 = (Float_t)i_qtB1;
        s_pk0  = (Float_t)i_pk0;  s_pk1  = (Float_t)i_pk1;
        s_qtS0 = (Float_t)i_qtS0; s_qsS0 = (Float_t)i_qsS0; s_qtS1 = (Float_t)i_qtS1; s_qsS1 = (Float_t)i_qsS1;
        if (s_dtmu >= 0 && s_dtmu < MUON_VETO_US) { tot.nearMu++; partNearMu++; }
        tClean->Fill(); tot.passed++;
    }

    TTree* tCnt = new TTree("T_Counts", "Per-subrun Step2 category counts");
    Long64_t c_in = n, c_clean = 0, c_muon = 0, c_nearMu = partNearMu, c_sat = 0, c_flasher = partFlasher;
    c_clean  = tClean->GetEntries();
    c_muon   = tMuon->GetEntries();
    c_sat    = tSat->GetEntries();
    tCnt->Branch("n_in",       &c_in);
    tCnt->Branch("n_clean",    &c_clean);
    tCnt->Branch("n_muon",     &c_muon);
    tCnt->Branch("n_nearmu",   &c_nearMu);
    tCnt->Branch("n_sat",      &c_sat);
    tCnt->Branch("n_flasher",  &c_flasher);
    tCnt->Fill();

    fOut->cd(); tClean->Write(); tMuon->Write(); tSat->Write(); tMuT->Write(); tCnt->Write();
    fOut->Close(); fIn->Close();
    return true;
}

void AnalysisStep2(int run,
        int    startSubrun = 0,
        int    endSubrun   = 60000,
        double veto_cut_us = MUON_VETO_US) {
    if (veto_cut_us != MUON_VETO_US)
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
        "cut applied at read time (see Essential/Step2Reader.h)." << std::endl;
    std::cout << "[INFO] Step1 parts: " << sids.size()
        << "  | already done: " << nDone
        << "  | to process: " << todo.size() << std::endl;

    Step2Counts tot{0,0,0,0,0,0,0};
    Long64_t k = 0; int prevSid = -2; double lastMu = -1e30;
    for (int sid : todo) {
        if (sid != prevSid + 1) lastMu = (sid > 0) ? seedLastMuon(run_str, sid - 1) : -1e30;   // carry across subruns
        prevSid = sid;
        TString inPart  = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, sid);
        TString outPart = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d.root", run_str, sid);
        if (!processStep2Part(inPart, outPart, tot, lastMu))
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
        printf("   of which flasher (no veto): %lld\n", tot.flasher);
        printf(" SADC-only    : %lld  (%.1f%%)\n", tot.noF,    100.0 * tot.noF    / tot.in);
        printf(" Passed(clean): %lld  (%.1f%%)\n", tot.passed, 100.0 * tot.passed / tot.in);
        printf("   of which dt_mu<%.0fus: %lld  (%.1f%% of clean)\n", MUON_VETO_US,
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

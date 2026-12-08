#include <TROOT.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TH1.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>

#include "src/helper_functions.cc"
#include "src/Format.cc"

void prod_NormalRun_v4(int run) { 
    std::cout << "============================================================\n";
    std::cout << "Analysis Code (Tree Only - No Waveforms) Author: Junkyo\n";
    std::cout << "============================================================\n";

    // --- [1] FILE & CHAIN SETUP ---
    bool DEBUG_MODE = true;
    char run_str[1000]; sprintf(run_str, "%06d", run);

    TString dirPath = Form("Data/Raw/%s/PRD", run_str);
    TSystemDirectory dir("prddir", dirPath);
    TList* files = dir.GetListOfFiles();
    std::vector<TString> prdFiles;
    if (files) {
        TSystemFile* sf;
        TIter next(files);
        while ((sf = (TSystemFile*)next())) {
            TString name = sf->GetName();
            if (!sf->IsDirectory() && name.BeginsWith(Form("PRD_%s.", run_str)) && name.EndsWith(".root")) {
                prdFiles.push_back(name);
            }
        }
    }
    std::sort(prdFiles.begin(), prdFiles.end());

    int NumberOfReadTree = 10000; 
    int nFiles = prdFiles.size();
    int startIndex_file = std::max(0, nFiles - NumberOfReadTree);

    TChain* chain = new TChain("Event");
    for (int i = startIndex_file; i < nFiles; ++i) {
        chain->Add(dirPath + "/" + prdFiles[i]);
    }
    if (chain->GetEntries() == 0) { std::cout << "Error: No Entries!" << std::endl; return; }
    
    setbranch(chain);
    int NEntry = chain->GetEntries();
    chain->GetEntry(0);
    const int TimeWindow = Fndp[0];
    
    double Gain = 0.7;
    std::ifstream rfile("run.dat");
    int dRun; double dGain;
    if(rfile.is_open()){ while(rfile>>dRun>>dGain){ if(dRun==run){ Gain=dGain; break; } } rfile.close(); }
    const double ConvertChargeToNPE = 1.6 * Gain;

    // --- [2] OUTPUT & TREE SETUP ---
    std::string fOutName = Form("./Data/Qsum_run_%s_v4.root", run_str);
    TFile *fOut = new TFile(fOutName.c_str(), "RECREATE");
    TTree *tree = new TTree("T_RunInfo", "Run Information");

    int TotalEntry = NEntry;
    double LiveTime = 0.0;
    double dt_muon = -1.0;
    bool isSaturated = false;
    double TotQsum = 0.0;
    double TotADC = 0.0;

    constexpr int FADC_UsedNCH = 2;
    constexpr int SADC_UsedNCH = 30;
    std::vector<int> FADC_CH = {0, 1};

    double tr_ped[2], tr_max[2], tr_time[2], tr_qsum[2], tr_adc[2];

    tree->Branch("TotalEntry", &TotalEntry, "TotalEntry/I");
    tree->Branch("LiveTime", &LiveTime, "LiveTime/D");
    tree->Branch("dt_muon", &dt_muon, "dt_muon/D");
    tree->Branch("isSaturated", &isSaturated, "isSaturated/O");
    tree->Branch("TotQsum", &TotQsum, "TotQsum/D");
    tree->Branch("TotADC", &TotADC, "TotADC/D");

    for(int ich : FADC_CH) {
        tree->Branch(Form("ped_ch%d", ich), &tr_ped[ich], Form("ped_ch%d/D", ich));
        tree->Branch(Form("max_ch%d", ich), &tr_max[ich], Form("max_ch%d/D", ich));
        tree->Branch(Form("time_ch%d", ich), &tr_time[ich], Form("time_ch%d/D", ich));
        tree->Branch(Form("qsum_ch%d", ich), &tr_qsum[ich], Form("qsum_ch%d/D", ich));
        tree->Branch(Form("adc_ch%d", ich), &tr_adc[ich], Form("adc_ch%d/D", ich));
    }

    // --- [Waveform Setup Removed] ---

    // --- [4] EVENT LOOP ---
    double MuonTime = -9999999.0;
    double prev_tcbtrgTime = 0;
    int tcbtrgCycle = 0;
    const double TimeConst = 4294967296.0; // 2^32

    for (int iEntry = 0; iEntry < NEntry; iEntry++){
        if (DEBUG_MODE && (iEntry % 10000 == 0)) // 로그 출력 빈도 조절 (5000 -> 10000)
            std::cout << Form("[Progress] %.1f %% \r", (double)iEntry/NEntry*100.0) << std::flush;

        initializing();
        chain->GetEntry(iEntry);

        // Time & Veto Logic
        tcbtrgTime = tcbtrgTime + TimeConst * tcbtrgCycle;
        if( tcbtrgTime < prev_tcbtrgTime ){ tcbtrgTime += TimeConst; tcbtrgCycle++; }
        prev_tcbtrgTime = tcbtrgTime;
        LiveTime = tcbtrgTime * 1e-9;

        if (MuonTime > 0) dt_muon = (tcbtrgTime - MuonTime) / 1000.0; 
        else dt_muon = -1.0;

        // Check SADC Veto
        int coincidence = 0;
        for(int i=0; i<SADC_UsedNCH; ++i) if(Sbit[i]) coincidence++; 
        bool hasVETO = false;

        std::vector<int> s_cnt(15, 0);
        for(int i = 0; i < 30; ++i) if(Sbit[i]) s_cnt[i/2]++;
        for(int c : s_cnt) if(c==2) { hasVETO=true; break; }
        if(hasVETO) MuonTime = tcbtrgTime;

        // Calculation Loop
        isSaturated = false;
        double temp_TotQ = 0, temp_TotADC = 0;

        for (int ich : FADC_CH) {
            tr_ped[ich] = -999; tr_max[ich] = -999; 
            tr_time[ich] = -999; tr_qsum[ich] = -999; tr_adc[ich] = -999;

            if (Fbit[ich] == 0 || !FFwaveform[ich]) continue;

            double ped = GetPed(FFwaveform[ich]);
            double thr = static_cast<double>(Fthr[ich]);
            auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ich], 0, TimeWindow, ped, thr);

            if (thrTime >= 0) {
                int sIdx = thrTime - 10;
                int eIdx = thrTime + 240;
                auto [maxVal, maxT] = GetMax(FFwaveform[ich], sIdx, eIdx, ped);
                double integral = GetQsum(FFwaveform[ich], sIdx, eIdx, ped);
                double charge = (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE);
                double npe = charge / ConvertChargeToNPE;

                if(GetSaturation(FFwaveform[ich])) isSaturated = true;

                tr_ped[ich] = ped;
                tr_max[ich] = maxVal;
                tr_time[ich] = thrTime;
                tr_adc[ich] = integral;
                tr_qsum[ich] = npe;

                temp_TotQ += npe;
                temp_TotADC += integral;
            }
        }
        TotQsum = temp_TotQ;
        TotADC = temp_TotADC;
        tree->Fill(); 

        // --- [Waveform Accumulation Loop Removed] ---
    } // End Event Loop

    // --- [5] FINALIZE ---
    fOut->cd();
    tree->Write();
    // --- [Waveform Write Removed] ---
    
    fOut->Close();
    std::cout << "\n[DONE] Processed " << NEntry << " events." << std::endl;
}

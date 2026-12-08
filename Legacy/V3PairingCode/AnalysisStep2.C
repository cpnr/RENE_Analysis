#include <iostream>
#include <vector>
#include <string>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"

struct EventID {
    int    _event_num;
    int    _subrun_id;
    double _dt_muon;        
    bool   _saturate;       

    double _pedestal;
    double _ped_dev;   
    double _ped_slope; 
    double _ped_range; 

    double _time;
    double _qsum;
    double _adc;
    double _max;
};

// =============================================================
// [Main] Analysis Step 2: Event Filtering (Cuts)
// =============================================================
void AnalysisStep2(int run, int startSubrun=0, int endSubrun=1e4, double veto_cut_us = 150.0) {

	char run_str[100]; sprintf(run_str, "%06d", run);

	TString inFileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step1/step1_Run%s.root", run_str);

	TString outFileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);

	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) {
		std::cerr << "[ERROR] Cannot open input file: " << inFileName << std::endl;
		return;
	}
	std::cout << "============ Analysis Step 2 : Event Filtering ============" << std::endl;
	std::cout << "[INPUT] " << inFileName << std::endl;

	TTree *tIn = (TTree*)fIn->Get("T_Event");
	if (!tIn) {
		std::cerr << "[ERROR] TTree 'T_Event' not found in input file!" << std::endl;
		return;
	}

	EventID ch0, ch1;
	tIn->SetBranchAddress("ch0", &ch0);
	tIn->SetBranchAddress("ch1", &ch1);

	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *tOut = tIn->CloneTree(0); 
	tOut->SetTitle("Clean Event Data (Veto & Saturation Applied)");

	Long64_t nEntries = tIn->GetEntries();
	Long64_t nPassed = 0;
	Long64_t nVetoed = 0;
	Long64_t nSaturated = 0;

	std::cout << "[INFO] Processing " << nEntries << " events..." << std::endl;
	std::cout << "[CUT INFO] Veto Window: " << veto_cut_us << " us" << std::endl;

	for (Long64_t i = 0; i < nEntries; i++) {
		tIn->GetEntry(i);
		if (i % 100000 == 0) printf("Filtering... %.1f %% \r", (double)i / nEntries * 100.0);

		if (ch0._saturate || ch1._saturate) {
			nSaturated++;
			continue; 
		}

		if (ch0._dt_muon >= 0 && ch0._dt_muon < veto_cut_us) {
			nVetoed++;
			continue;
		}

		tOut->Fill();
		nPassed++;
	}

	tOut->AutoSave(); 
	fOut->Close();
	fIn->Close();

	std::cout << "\n=========================================================" << std::endl;
	std::cout << " [RESULT] Step 2 Filtering Complete." << std::endl;
	std::cout << " ---------------------------------------------------------" << std::endl;
	std::cout << " Input Events : " << nEntries << std::endl;
	std::cout << " Saturated    : " << nSaturated << " (" << (double)nSaturated/nEntries*100.0 << "%)" << std::endl;
	std::cout << " Vetoed       : " << nVetoed    << " (" << (double)nVetoed/nEntries*100.0 << "%)" << std::endl;
	std::cout << " Passed       : " << nPassed    << " (" << (double)nPassed/nEntries*100.0 << "%)" << std::endl;
	std::cout << " ---------------------------------------------------------" << std::endl;
	std::cout << " Output File  : " << outFileName << std::endl;
	std::cout << "=========================================================" << std::endl;
}

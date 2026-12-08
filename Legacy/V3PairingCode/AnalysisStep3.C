#include <iostream>
#include <vector>
#include <algorithm> 
#include <cmath>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"

// Pairing results 
struct PairedEvent {
	int    _event_num;   
	int    _subrun_id;
	double _time_diff;   
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

struct SimpleEvent {
	int event_num;
	int subrun_id;
	double time_us;
	double qsum;

	bool operator<(const SimpleEvent& other) const {
		return time_us < other.time_us;
	}
};

struct EventID {
	Int_t    _event_num;
	Int_t    _subrun_id;
	Double_t _dt_muon;
	Bool_t   _saturate;

	Double_t _pedestal;
	Double_t _ped_dev;    // [NEW] Deviation
	Double_t _ped_slope;  // [NEW] Slope
	Double_t _ped_range;  // [NEW] Range (Max-Min)

	Double_t _time;
	Double_t _qsum;
	Double_t _adc;
	Double_t _max;
};
void AnalysisStep3(int run, int startSubrun=0, int endSubrun=99999, double veto_cut_us = 150.0) {

	char run_str[100]; sprintf(run_str, "%06d", run);

	// =========================================================
	// [설정] Cut Parameter (Unit: NPE)
	// =========================================================
	// Step 1에서 계산된 NPE 값 기준
	double PROMPT_MIN_NPE  = 50;   
	double DELAYED_MIN_NPE = 50;   

	double DT_MIN_US = 1;    
	double DT_MAX_US = 500.0;  
	// =========================================================

	TString dir = "/users/cpnr/ojk/analysis/PairingCode/SampleFiles/";
	TString inFileName = Form("%sStep2/step2_Run%s_veto%.0f.root", dir.Data(), run_str, veto_cut_us);

	TString outDir = Form("%sStep3/", dir.Data());
	gSystem->mkdir(outDir, true);
	TString outFileName = Form("%sstep3_Run%s.root", outDir.Data(), run_str);

	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) { std::cerr << "[ERROR] File Open Failed: " << inFileName << std::endl; return; }

	TTree *tIn = (TTree*)fIn->Get("Clean Event Data (Veto & Saturation Applied)");
	if (!tIn) tIn = (TTree*)fIn->Get("T_Event");

	EventID ch0, ch1;
	tIn->SetBranchStatus("*", 0);       
	tIn->SetBranchStatus("ch0", 1);     
	tIn->SetBranchStatus("ch1", 1);     

	tIn->SetBranchAddress("ch0", &ch0);
	tIn->SetBranchAddress("ch1", &ch1);

	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *tOut = new TTree("T_Paired", "Paired Candidates");
	PairedEvent pairEvt;
	tOut->Branch("pair", &pairEvt, "_event_num/I:_subrun_id/I:_time_diff/D:_prompt_qsum/D:_delayed_qsum/D:_tot_qsum/D");

	std::vector<SimpleEvent> all_events;
	Long64_t nEntries = tIn->GetEntries();

	all_events.reserve(nEntries);

	std::cout << "[INFO] Loading " << nEntries << " events from " << inFileName << std::endl;
	for(Long64_t i=0; i<nEntries; ++i) {
		tIn->GetEntry(i);

		if (ch0._qsum < 5.0 && ch1._qsum < 5.0) continue; 

		SimpleEvent e;
		e.event_num = ch0._event_num;
		e.subrun_id = ch0._subrun_id;
		e.time_us   = ch0._time * 0.002; 
		e.qsum      = ch0._qsum + ch1._qsum; 

		if (e.qsum > PROMPT_MIN_NPE) all_events.push_back(e);
	}

	std::cout << "[INFO] Sorting " << all_events.size() << " candidates..." << std::endl;
	std::sort(all_events.begin(), all_events.end());

	Long64_t nPaired = 0;
	std::cout << "[INFO] Pairing Start..." << std::endl;
	size_t nTotal = all_events.size(); // 전체 이벤트 수

	for (size_t i = 0; i < all_events.size(); ++i) {
		const auto& prompt = all_events[i];

		if (i % 1000 == 0) {
			double percent = (double)i / nTotal * 100.0;
			std::cout << Form("[Running] %.2f %% (%lu / %lu) | Found Pairs: %lld \r", percent, i, nTotal, nPaired);
			std::cout.flush();
		}

		if (prompt.qsum < PROMPT_MIN_NPE) continue;

		SimpleEvent target; 
		target.time_us = prompt.time_us + DT_MIN_US;

		auto it = std::lower_bound(all_events.begin(), all_events.end(), target);

		for (; it != all_events.end(); ++it) {
			const auto& delayed = *it;
			double dt = delayed.time_us - prompt.time_us;

			if (dt > DT_MAX_US) break; 
			if (prompt.event_num == delayed.event_num) continue;
			if (delayed.qsum < DELAYED_MIN_NPE) continue;

			pairEvt._event_num   = prompt.event_num;
			pairEvt._subrun_id   = prompt.subrun_id;
			pairEvt._time_diff   = dt;
			pairEvt._prompt_qsum = prompt.qsum;
			pairEvt._delayed_qsum= delayed.qsum;
			pairEvt._tot_qsum    = prompt.qsum + delayed.qsum;

			tOut->Fill();
			nPaired++;
		}
	}

	tOut->Write();
	fOut->Close();
	fIn->Close();

	std::cout << "[RESULT] Pairs Found: " << nPaired << std::endl;
	std::cout << " -> Output: " << outFileName << std::endl;
}

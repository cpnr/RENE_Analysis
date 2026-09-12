#include <iostream>
#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "./src/AnalysisCondition.h"

void AnalysisStep3(int run, int startSubrun=0, int endSubrun=1e4, double veto_cut_us = 150.0) {
	char run_str[100]; sprintf(run_str, "%06d", run);

	TString dir = "/scratch/junkyo/SampleFiles/";
	TString inFileName = Form("%sStep2/step2_Run%s_veto%.0f.root", dir.Data(), run_str, veto_cut_us);
	TString outDir = Form("%sStep3/", dir.Data());
	gSystem->mkdir(outDir, true);
	TString outFileName = Form("%sstep3_Run%s.root", outDir.Data(), run_str);

	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) return;

	TTree *tIn = (TTree*)fIn->Get("Clean Event Data"); 
	if (!tIn) tIn = (TTree*)fIn->Get("T_Event");

	EventID ch0, ch1;
	tIn->SetBranchStatus("*", 0);       
	tIn->SetBranchStatus("ch0", 1);     
	tIn->SetBranchStatus("ch1", 1);     
	tIn->SetBranchAddress("ch0", &ch0);
	tIn->SetBranchAddress("ch1", &ch1);

	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *tOut = new TTree("T_Paired", "Paired Candidates");

	IBD_Pair pairEvt;

	tOut->Branch("pair", &pairEvt, "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:_total_energy/D:_s1_abs_time/D:_s2_abs_time/D");

	std::vector<S1S2_Candidate> all_events;
	Long64_t nEntries = tIn->GetEntries();
	all_events.reserve(nEntries);

	for(Long64_t i=0; i<nEntries; ++i) {
		tIn->GetEntry(i);
		if (i % 1000 == 0) { std::cout << Form("Filtering... %.1f %% \r", (double)i / nEntries * 100.0); std::cout.flush(); }

		//if (ch0._qsum < 5.0 && ch1._qsum < 5.0) continue; 

		S1S2_Candidate e;
		e._evt_id = ch0._event_num;
		e._sub_id = ch0._subrun_id;
		e._t_us   = ch0._timestamp * DAQ_NS_TO_US; // ns -> us 
		e._pe_sum = ch0._qsum + ch1._qsum;

		double min_threshold = std::min(S1_MIN_NPE, S2_MIN_NPE);
		if (e._pe_sum > min_threshold) all_events.push_back(e);
	}
	std::sort(all_events.begin(), all_events.end());

	Long64_t nPaired = 0;
	for (size_t i = 0; i < all_events.size(); ++i) {
		const auto& s1 = all_events[i];
		if (s1._pe_sum < S1_MIN_NPE || s1._pe_sum > S1_MAX_NPE) continue;

		for (size_t j = i + 1; j < all_events.size(); ++j) {
			const auto& s2 = all_events[j];
			double dt = s2._t_us - s1._t_us;

			if (dt < DT_MIN_US) continue;
			if (dt > DT_MAX_US) break; 
			if (s1._evt_id == s2._evt_id) continue;
			if (s2._pe_sum < S2_MIN_NPE || s2._pe_sum > S2_MAX_NPE) continue;

			pairEvt._s1_evt_num   = s1._evt_id;
			pairEvt._s1_subrun    = s1._sub_id;
			pairEvt._dt_coinc     = dt;
			pairEvt._s1_energy    = s1._pe_sum;
			pairEvt._s2_energy    = s2._pe_sum;
			pairEvt._total_energy = s1._pe_sum + s2._pe_sum;

			pairEvt._s1_abs_time  = s1._t_us;
			pairEvt._s2_abs_time  = s2._t_us;

			tOut->Fill();
			nPaired++;
		}
	}
	tOut->Write(); 
	fOut->Close(); 
	fIn->Close();
	std::cout << "[RESULT] Pairs Found: " << nPaired << std::endl;
}

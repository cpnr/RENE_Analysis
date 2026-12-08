#include "../Essential/PathCondition.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath> 
#include <map> 

#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>

#include "../analysis/src/HelperFunctions.cc"
#include "../analysis/src/Format.cc" 

struct EventID {
	int     _event_num;
	int     _subrun_id;

	double _dt;
	bool   _saturate;
	bool   _is_muon;

	double _pedestal;
	double _ped_dev;
	double _ped_slope;
	double _ped_range;

	double _timestamp; // DAQ time
	double _time;
	double _qsum;
	double _adc;
	double _max;
};

void SimpleRate(int run, int startSubrun = 0, int endSubrun = 99999) {

	char run_str[100]; sprintf(run_str, "%06d", run);
	int NEvent[endSubrun];
	
	double Gain = 0.7;
	//	std::ifstream rfile("run.dat");
	//	int dRun; double dGain;
	//	if(rfile.is_open()){ while(rfile>>dRun>>dGain){ if(dRun==run){ Gain=dGain; break; } } rfile.close(); }

	const double ChargeToNPE = 1.6 * Gain; 
	//const double TimeConst = 4294967296.0; // 2^32

	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
	std::cout << "============ Analysis Step 1 : Run " << run << " ============\n";
	TSystemDirectory dir("prddir", dirPath);
	TList *files = dir.GetListOfFiles();
	std::vector<TString> prdFiles;

	if (files) {
		TSystemFile *sf;
		TIter next(files);
		while ((sf = (TSystemFile*)next())) {
			TString name = sf->GetName();
			if (!sf->IsDirectory() && name.BeginsWith(Form("PRD_%s.", run_str)) && name.EndsWith(".root")) {
				prdFiles.push_back(name);
			}
		}
	}
	std::sort(prdFiles.begin(), prdFiles.end());

	if (prdFiles.empty()) {
		std::cerr << "[ERROR] No PRD files found in " << dirPath << std::endl;
		return;
	}

	TChain *chain = new TChain("Event");
	int filesAdded = 0;
	for (int i = 0; i < (int)prdFiles.size(); ++i) {
		if (i >= startSubrun && i <= endSubrun) {
			chain->Add(dirPath + "/" + prdFiles[i]);
			filesAdded++;
		}
	}

	if (filesAdded == 0) {
		std::cerr << "[ERROR] No files selected in the range [" << startSubrun << ", " << endSubrun << "]" << std::endl;
		return;
	}
	std::cout << "[INFO] Processing " << filesAdded << " files." << std::endl;

	chain->SetBranchStatus("*", 0);
	chain->SetBranchStatus("F_Triggered", 1);
	chain->SetBranchStatus("S_Triggered", 1);
	chain->SetBranchStatus("F_Waveform_*", 1);
	chain->SetBranchStatus("TCBTRGTime", 1);
	chain->SetBranchStatus("F_THR", 1);
	chain->SetBranchStatus("F_NDP", 1);

	setbranch(chain); 

	chain->GetEntry(0);
	const int TimeWindow = Fndp[0]; 
	//std::cout << "[INFO] Time Window determined as: " << TimeWindow << " samples" << std::endl;

	TString outFileName = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *outTree = new TTree("T_Event", "Step1 Data");

	EventID ch0, ch1;
	TString branchDef = "_event_num/I:_subrun_id/I:_dt/D:_saturate/O:_pedestal/D:_ped_dev/D:_ped_slope/D:_ped_range/D:_timestamp/D:_time/D:_qsum/D:_adc/D:_max/D";
	outTree->Branch("ch0", &ch0, branchDef);
	outTree->Branch("ch1", &ch1, branchDef);

	double MuonTime = -9999999.0;

	double prev_tcbtrgTime = 0.0; 
	int tcbtrgCycle = 0;          
	double current_time_global = 0.0; 
	const double TCB_OVERFLOW = 4294967296.0; 

	std::map<int, double> subrun_startMap;
	std::map<int, double> subrun_endMap;
	std::map<int, long> subrun_NEvent; 

	Long64_t NEntry = chain->GetEntries();
	std::cout << "[INFO] Total Events to Process: " << NEntry << std::endl;

	long n_total_veto = 0;

	// --- Event Loop ---
	for (Long64_t iEntry = 0; iEntry < NEntry; iEntry++) {

		if (iEntry % 1000 == 0) printf("[Progress] %.1f %% \r", (double)iEntry/NEntry*100.0);

		initializing(); 
		chain->GetEntry(iEntry);

		int currentSubrunID = startSubrun + chain->GetTreeNumber();

		double current_time_global = tcbtrgTime; 

		if (subrun_startMap.find(currentSubrunID) == subrun_startMap.end()) {
			subrun_startMap[currentSubrunID] = current_time_global;
		}
		subrun_endMap[currentSubrunID] = current_time_global;

		subrun_NEvent[currentSubrunID]++;

		/*{{{
		   if (iEntry == 0) {
		   prev_tcbtrgTime = tcbtrgTime; 
		   } else if (tcbtrgTime < prev_tcbtrgTime) {
		   tcbtrgCycle++; 
		   }

		   current_time_global = tcbtrgTime + ((double)tcbtrgCycle * TCB_OVERFLOW);

		   prev_tcbtrgTime = tcbtrgTime;

		   if (subrun_startMap.find(currentSubrunID) == subrun_startMap.end()) {
		   subrun_startMap[currentSubrunID] = current_time_global;
		   }
		   subrun_endMap[currentSubrunID] = current_time_global;
		   subrun_NEvent[currentSubrunID]++; 
		   */


		/*
		   if(iEntry == 0) TimeConst -= current_time_global;
		   if (current_time_global < prev_tcbtrgTime) {
		   TimeConst += prev_tcbtrgTime;
		   }

		   prev_tcbtrgTime = current_time_global;
		   current_time_global = tcbtrgTime + TimeConst;
		   */
		//subrun_endMap[currentSubrunID] = current_time_global;
		//NEvent[currentSubrunID]++;

		/*
		// --- Time Calculation ---
		if (current_time_global < prev_tcbtrgTime) {
		current_time_global += TimeConst;
		tcbtrgCycle++;
		//		std::cout << current_time_global << "  " << tcbtrgCycle << std::endl;
		}
		current_time_global = tcbtrgTime + TimeConst * tcbtrgCycle;
		prev_tcbtrgTime = current_time_global;
		*/
		//	std::cout << current_time_global << std::endl;
/*}}}*/

		// --- Veto Check ---
		bool isVeto = false;
		std::vector<int> s_cnt(15, 0);
		for(int i=0; i<30; ++i) if(Sbit[i]) s_cnt[i/2]++;
		for(int c : s_cnt) if(c==2) { isVeto=true; break; }
		if (isVeto) {
			n_total_veto++;
		}

		// --- Muon Time ---
		double dt = -1.0;
		if (MuonTime > 0) {
			dt = (current_time_global - MuonTime) / 1000.0; // us
		}
		if (isVeto) MuonTime = current_time_global;

		// --- Event process and save ---
		auto ProcessChannel = [&](int ch, EventID &evt) {
			evt._event_num = iEntry;
			evt._subrun_id = currentSubrunID;
			evt._dt   = dt;
			evt._saturate  = false;
			evt._timestamp = current_time_global; 
			evt._is_muon = isVeto;

			evt._pedestal  = -999; evt._ped_dev   = 0;
			evt._ped_slope = 0;    evt._ped_range = 0;
			evt._time      = -999; evt._qsum      = -999;
			evt._adc       = -999; evt._max       = -999;

			if (Fbit[ch] == 0 || !FFwaveform[ch]) return;

			double sum = 0, sum_sq = 0;
			double sumX = 0, sumY = 0, sumXY = 0, sumX2 = 0;
			double minVal = 99999, maxVal = -99999;

			int n_ped = PEDESTAL_RANGE;  // helper_functions.hh --> 70 ADC Sample (2 ns / sample)
			if (n_ped > (int)FFwaveform[ch]->size()) n_ped = FFwaveform[ch]->size();

			for(int k=0; k<n_ped; ++k) {
				double adc = FFwaveform[ch]->at(k);
				sum += adc;
				sum_sq += adc * adc;

				sumX += k;
				sumY += adc;
				sumXY += k * adc;
				sumX2 += k * k;

				if(adc < minVal) minVal = adc;
				if(adc > maxVal) maxVal = adc;
			}

			double mean = (n_ped > 0) ? sum / n_ped : 0;
			double variance = (n_ped > 0) ? (sum_sq / n_ped) - (mean * mean) : 0;
			double std_dev = (variance > 0) ? sqrt(variance) : 0;

			double denom = (n_ped * sumX2 - sumX * sumX);
			double slope = (denom != 0) ? (n_ped * sumXY - sumX * sumY) / denom : 0;

			evt._pedestal  = mean;
			evt._ped_dev   = std_dev;
			evt._ped_slope = slope;
			evt._ped_range = (maxVal - minVal);

			double ped = mean; 

			auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ch], 0, TimeWindow, ped, Fthr[ch]);

			if (thrTime >= 0) {

				int sIdx = std::max(0, (int)thrTime - 10);
				int eIdx = std::min((int)FFwaveform[ch]->size(), (int)thrTime + 240);
				auto [maxValSig, maxT] = GetMax(FFwaveform[ch], sIdx, eIdx, ped);
				double integral = GetQsum(FFwaveform[ch], sIdx, eIdx, ped);
				double charge_pC = (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE);
				double npe = charge_pC / ChargeToNPE;

				evt._max  = maxValSig;
				evt._time = thrTime;
				evt._adc  = integral;
				evt._qsum = npe;

				//		if(iEntry % 100 == 0) std::cout << "#: " << iEntry << "  CH: " << ch << "integral " << integral << " npe: " << npe << std::endl;
				// Saturation Check (GetSaturation from helper)
				if (GetSaturation(FFwaveform[ch])) evt._saturate = true;
			}
		};

		ProcessChannel(0, ch0);
		ProcessChannel(1, ch1);

		outTree->Fill();

	} // End Event Loop

	fOut->cd();
	outTree->Write();

	TTree *tLive = new TTree("T_LiveTime", "Live Time per Subrun");
	Int_t    lt_subrunID;
	Double_t lt_startTime;
	Double_t lt_endTime;
	Double_t lt_duration; // sec

	tLive->Branch("subrun_id", &lt_subrunID);
	tLive->Branch("start_time", &lt_startTime);
	tLive->Branch("end_time", &lt_endTime);
	tLive->Branch("duration_sec", &lt_duration);

	std::cout << "\n=======================================" << std::endl;
	std::cout << " [Info] LiveTime Summary (per Subrun)" << std::endl;

	double total_sum = 0.0;
	long total_events_processed = 0; 

	for (auto const& [subID, startT] : subrun_startMap) {
		lt_subrunID = subID;
		lt_startTime = startT;
		lt_endTime = subrun_endMap[subID];

		lt_duration = (lt_endTime - lt_startTime) * 1.0e-9; 

		long evts = subrun_NEvent[subID]; 

		double sub_rate = (lt_duration > 0) ? (double)(evts - 1) / lt_duration : 0.0;

		total_sum += lt_duration;
		total_events_processed += evts;

		tLive->Fill();
		printf(" Subrun %d : %8.2f sec | Events: %6ld | Rate: %6.2f Hz\n", lt_subrunID, lt_duration, evts, sub_rate);
	}

	double total_raw_rate = (total_sum > 0) ? (double)(total_events_processed - subrun_startMap.size()) / total_sum : 0.0;
	double veto_rate = (total_sum > 0) ? (double)n_total_veto / total_sum : 0.0;

	printf("---------------------------------------\n");
	printf(" TOTAL LiveTime   : %.2f sec (%.2f min)\n", total_sum, total_sum/60.0);
	printf(" TOTAL Raw Events : %ld\n", total_events_processed);
	printf(" TOTAL Raw Rate   : %.2f Hz\n", total_raw_rate);
	printf(" TOTAL Veto Counts: %ld\n", n_total_veto);
	printf(" TOTAL Veto Rate  : %.2f Hz\n", veto_rate);
	std::cout << "=======================================" << std::endl;

	tLive->Write();
	fOut->Close();
}

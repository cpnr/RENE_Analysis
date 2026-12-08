#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath> // sqrt 사용을 위해 추가
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>
#include "/users/cpnr/ojk/analysis/src/helper_functions.cc"
#include "/users/cpnr/ojk/analysis/src/Format.cc"

const std::string RUN_DAT_PATH = "/users/cpnr/ojk/analysis/run.dat"; 

struct EventID {
	int    _event_num;      
	int    _subrun_id;      

	double _dt_muon;       
	bool   _saturate;      

	double _pedestal;
	double _ped_dev;    // [NEW] 표준편차 (Noise RMS)
	double _ped_slope;  // [NEW] 기울기 (Pile-up 확인용)
	double _ped_range;  // [NEW] Max-Min (튀는 값 확인용)

	double _time;           
	double _qsum;           
	double _adc;            
	double _max;            
};

double GetGainFromRunDat(int targetRun) {
	std::ifstream file(RUN_DAT_PATH); 
	if (!file.is_open()) {
		std::cerr << "[WARNING] cannot open " << RUN_DAT_PATH << ". Using default gain 0.7" << std::endl;
		return 0.7;
	}

	int run; 
	double gain;
	while (file >> run >> gain) {
		if (run == targetRun) {
			std::cout << "[INFO] Found Gain for Run " << run << " : " << gain << std::endl;
			return gain;
		}
	}
	std::cout << "[WARNING] Run " << targetRun << " not found in run.dat. Using default 0.7" << std::endl;
	return 0.7;
}

void AnalysisStep1(int run, int startSubrun = 0, int endSubrun = 99999) {

	char run_str[100]; sprintf(run_str, "%06d", run);

	double Gain = GetGainFromRunDat(run); 
	const double ChargeToNPE = 1.6 * Gain; 
	const double TimeConst = 4294967296.0; // 2^32

	TString dirPath = Form("/store/cpnr-data/RENE/Data/Data/RAW/%s/PRD", run_str);
	std::cout << "============ Analysis Step 1 : Run " << run << " ============\n";
	std::cout << "[INFO] Target Subruns: " << startSubrun << " to " << endSubrun << std::endl;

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
	std::cout << "[INFO] Time Window determined as: " << TimeWindow << " samples" << std::endl;

	// [5] Output Setup
	TString outFileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step1/step1_Run%s.root", run_str);
	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *outTree = new TTree("T_Event", "Step1 Data");

	EventID ch0, ch1;

	// [수정 2] Branch 정의 업데이트 (새로운 변수 추가)
	// 순서 중요: 구조체 정의 순서와 일치해야 함
	// _pedestal 뒤에 _ped_dev, _ped_slope, _ped_range 추가
	TString branchDef = "_event_num/I:_subrun_id/I:_dt_muon/D:_saturate/O:_pedestal/D:_ped_dev/D:_ped_slope/D:_ped_range/D:_time/D:_qsum/D:_adc/D:_max/D";

	outTree->Branch("ch0", &ch0, branchDef);
	outTree->Branch("ch1", &ch1, branchDef);

	// [4] Variable Buffer
	double MuonTime = -9999999.0;
	double prev_tcbtrgTime = 0;
	int tcbtrgCycle = 0;
	double current_time_global = 0;

	Long64_t NEntry = chain->GetEntries();
	std::cout << "[INFO] Total Events to Process: " << NEntry << std::endl;

	// [5] Event Loop
	for (Long64_t iEntry = 0; iEntry < NEntry; iEntry++) {

		if (iEntry % 10000 == 0) printf("[Progress] %.1f %% \r", (double)iEntry/NEntry*100.0);

		initializing(); 
		chain->GetEntry(iEntry); 

		int currentSubrunID = startSubrun + chain->GetTreeNumber();

		current_time_global = tcbtrgTime + TimeConst * tcbtrgCycle;
		if (current_time_global < prev_tcbtrgTime) {
			current_time_global += TimeConst;
			tcbtrgCycle++;
		}
		prev_tcbtrgTime = current_time_global;

		bool isVeto = false;
		std::vector<int> s_cnt(15, 0);
		for(int i=0; i<30; ++i) if(Sbit[i]) s_cnt[i/2]++;
		for(int c : s_cnt) if(c==2) { isVeto=true; break; }

		double dt_muon = -1.0;
		if (MuonTime > 0) dt_muon = (current_time_global - MuonTime) / 1000.0; // us
		if (isVeto) MuonTime = current_time_global;

		auto ProcessChannel = [&](int ch, EventID &evt) {
			evt._event_num = iEntry;
			evt._subrun_id = currentSubrunID;
			evt._dt_muon   = dt_muon;
			evt._saturate  = false; 
			evt._pedestal  = -999;
			evt._ped_dev   = 0;    // 초기화
			evt._ped_slope = 0;    // 초기화
			evt._ped_range = 0;    // 초기화
			evt._time      = -999;
			evt._qsum      = -999;
			evt._adc       = -999;
			evt._max       = -999;

			if (Fbit[ch] == 0 || !FFwaveform[ch]) return;

			// Signal Processing
			// [수정 3] Pedestal 상세 계산 (Loop)
			double sum = 0, sum_sq = 0;
			double sumX = 0, sumY = 0, sumXY = 0, sumX2 = 0;
			double minVal = 99999, maxVal = -99999;

			// Fndp[0](TimeWindow) 만큼 루프를 돌며 계산
			int n_ped = TimeWindow; 
			if (n_ped > (int)FFwaveform[ch]->size()) n_ped = FFwaveform[ch]->size();

			for(int k=0; k<n_ped; ++k) {
				double adc = FFwaveform[ch]->at(k);
				sum += adc;
				sum_sq += adc * adc;

				// For Slope (Linear Regression)
				sumX += k;
				sumY += adc;
				sumXY += k * adc;
				sumX2 += k * k;

				// For Range
				if(adc < minVal) minVal = adc;
				if(adc > maxVal) maxVal = adc;
			}

			double mean = (n_ped > 0) ? sum / n_ped : 0;
			double variance = (n_ped > 0) ? (sum_sq / n_ped) - (mean * mean) : 0;
			double std_dev = (variance > 0) ? sqrt(variance) : 0;

			// Slope Formula: (N*SumXY - SumX*SumY) / (N*SumX2 - SumX*SumX)
			double denom = (n_ped * sumX2 - sumX * sumX);
			double slope = (denom != 0) ? (n_ped * sumXY - sumX * sumY) / denom : 0;

			// 결과 저장
			evt._pedestal  = mean;
			evt._ped_dev   = std_dev;
			evt._ped_slope = slope;
			evt._ped_range = (maxVal - minVal);

			double ped = mean; // 이후 계산에 사용

			auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ch], 0, TimeWindow, ped, Fthr[ch]);

			if (thrTime >= 0) {
				int sIdx = std::max(0, (int)thrTime - 10);
				int eIdx = std::min(TimeWindow, (int)thrTime + 240);

				auto [maxValSig, maxT] = GetMax(FFwaveform[ch], sIdx, eIdx, ped);
				double integral = GetQsum(FFwaveform[ch], sIdx, eIdx, ped);

				double charge_pC = (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE);
				double npe = charge_pC / ChargeToNPE;

				evt._max  = maxValSig;
				evt._time = thrTime; 
				evt._adc  = integral;
				evt._qsum = npe;

				if (GetSaturation(FFwaveform[ch])) evt._saturate = true;
			}
		};

		ProcessChannel(0, ch0);
		ProcessChannel(1, ch1);

		outTree->Fill();

	} // End Event Loop

	fOut->cd();
	outTree->Write();
	fOut->Close();

	std::cout << "\n[DONE] Analysis Step 1 Complete." << std::endl;
	std::cout << " -> Output: " << outFileName << std::endl;
}

#include <iostream>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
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

struct SimpleSingle {
	int event_num;
	double time_us;
};

struct PairedEvent {
	int    _event_num;
	int    _subrun_id;
	double _time_diff;
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

void AnalysisStep4(int run, int startSubrun = 0, int endSubrun = 99999, double veto_cut_us = 150.0) {
	char run_str[100]; sprintf(run_str, "%06d", run);

	double ISO_PRE_US  = 30.0;  
	double ISO_POST_US = 150.0; 
	double NOISE_THR_NPE = 10.0; 


	TString dir = "/users/cpnr/ojk/analysis/PairingCode/SampleFiles/";

	TString fileStep2 = Form("%sStep2/step2_Run%s_veto%.0f.root", dir.Data(), run_str, veto_cut_us);
	TString fileStep3 = Form("%sStep3/step3_Run%s.root", dir.Data(), run_str);
	TString fileStep4 = Form("%sStep3/step4_Run%s.root", dir.Data(), run_str);

	// =========================================================
	// [1] Step 2 로드 (전체 타임라인 확보)
	// =========================================================
	std::cout << "[INFO] Loading Singles from Step 2 (" << fileStep2 << ")..." << std::endl;
	TFile *f2 = TFile::Open(fileStep2);
	if (!f2 || f2->IsZombie()) { std::cerr << "[ERROR] Cannot open Step 2 file" << std::endl; return; }

	TTree *t2 = (TTree*)f2->Get("Clean Event Data (Veto & Saturation Applied)");
	if (!t2) t2 = (TTree*)f2->Get("T_Event");

	EventID ch0, ch1;
	t2->SetBranchStatus("*", 0);
	t2->SetBranchStatus("ch0", 1);
	t2->SetBranchStatus("ch1", 1);
	t2->SetBranchAddress("ch0", &ch0);
	t2->SetBranchAddress("ch1", &ch1);

	std::vector<SimpleSingle> timeline;
	std::map<int, double> id_map; 

	Long64_t n2 = t2->GetEntries();
	timeline.reserve(n2);

	std::cout << "[INFO] Loading " << n2 << " events from Step 2..." << std::endl;

	for(Long64_t i=0; i<n2; ++i) {

		// [추가된 진행률 표시] 10만 개마다 갱신
		if (i % 100000 == 0) {
			double percent = (double)i / n2 * 100.0;
			printf("[Progress] Loading Timeline... %.1f %% \r", percent);
			fflush(stdout);
		}

		t2->GetEntry(i);
		double total_qsum = ch0._qsum + ch1._qsum;

		if (total_qsum > NOISE_THR_NPE) {
			SimpleSingle s;
			s.event_num = ch0._event_num;
			s.time_us   = ch0._time * 0.002; 

			timeline.push_back(s);
			id_map[ch0._event_num] = s.time_us;
		}
	}
	std::cout << std::endl; // 루프 끝난 후 줄바꿈

	// 시간순 정렬
	std::cout << "[INFO] Sorting timeline..." << std::endl;

	// 시간순 정렬
	std::sort(timeline.begin(), timeline.end(), [](const SimpleSingle& a, const SimpleSingle& b) {
			return a.time_us < b.time_us;
			});
	std::cout << " -> Loaded " << timeline.size() << " singles for isolation check." << std::endl;

	// =========================================================
	// [2] Step 3 로드 (Pairing 후보)
	// =========================================================
	std::cout << "[INFO] Loading Candidates from Step 3 (" << fileStep3 << ")..." << std::endl;
	TFile *f3 = TFile::Open(fileStep3);
	if (!f3 || f3->IsZombie()) { std::cerr << "[ERROR] Cannot open Step 3 file" << std::endl; return; }
	TTree *t3 = (TTree*)f3->Get("T_Paired");

	PairedEvent p;
	t3->SetBranchAddress("pair", &p);

	// =========================================================
	// [3] Step 4 출력 생성
	// =========================================================
	TFile *f4 = new TFile(fileStep4, "RECREATE");
	TTree *t4 = new TTree("T_IBD", "Final IBD Candidates (Multiplicity Cut)");
	t4->Branch("pair", &p, "_event_num/I:_subrun_id/I:_time_diff/D:_prompt_qsum/D:_delayed_qsum/D:_tot_qsum/D");

	// =========================================================
	// [4] Multiplicity / Isolation Cut Loop
	// =========================================================
	Long64_t n3 = t3->GetEntries();
	Long64_t nPassed = 0;
	std::cout << "[INFO] Checking " << n3 << " candidates..." << std::endl;

	for(Long64_t i=0; i<n3; ++i) {
		t3->GetEntry(i);
		if (i % 100000 == 0) printf("Processing... %.1f %% \r", (double)i/n3*100.0);

		if (id_map.find(p._event_num) == id_map.end()) continue; 

		double t_prompt  = id_map[p._event_num];
		double t_delayed = t_prompt + p._time_diff;

		double t_check_start = t_prompt - ISO_PRE_US;
		double t_check_end   = t_delayed + ISO_POST_US;

		auto it = std::lower_bound(timeline.begin(), timeline.end(), t_check_start, 
				[](const SimpleSingle& s, double val) { return s.time_us < val; });

		bool is_clean = true;

		for (; it != timeline.end(); ++it) {
			double t = it->time_us;
			if (t > t_check_end) break; 

			if (std::abs(t - t_prompt) < 0.001) continue;
			if (std::abs(t - t_delayed) < 0.001) continue;

			is_clean = false;
			break; 
		}

		if (is_clean) {
			t4->Fill();
			nPassed++;
		}
	}

	t4->Write();
	f4->Close();
	f2->Close();
	f3->Close();

	std::cout << "\n========================================" << std::endl;
	std::cout << " [Step 4 Result]" << std::endl;
	std::cout << " Input Candidates : " << n3 << std::endl;
	std::cout << " Final Candidates : " << nPassed << " (" << (double)nPassed/n3*100.0 << "%)" << std::endl;
	std::cout << " Saved to: " << fileStep4 << std::endl;
	std::cout << "========================================" << std::endl;
}

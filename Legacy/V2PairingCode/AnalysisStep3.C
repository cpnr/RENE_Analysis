#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm> 

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"

struct PairedEvent {
	int    _event_num;
	int    _subrun_id;
	double _time_diff;
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

// 메모리 로드용 (정렬 가능하도록 < 연산자 추가)
struct SimpleEvent {
	int event_num;
	int subrun_id;
	double time_us;
	double qsum;

	// 시간순 정렬을 위한 오버로딩
	bool operator<(const SimpleEvent& other) const {
		return time_us < other.time_us;
	}
};

void AnalysisStep3(int run, int startSubrun, int endSubrun) {

	char run_str[100]; sprintf(run_str, "%06d", run);

	// ====== [긴급 진단용 설정: 아주 느슨하게] ======
	double PROMPT_MIN = 50.0;   // 1 MeV(560) -> 50 NPE로 대폭 하향
	double DELAYED_MIN = 50.0;  // 4 MeV(2240) -> 50 NPE로 대폭 하향

	double DT_MIN = 0.5;   // us
	double DT_MAX = 200.0; // us (윈도우도 200us로 넓게)
			       // ============================================

	TString inFileName = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step2/Clean_Run%s_Sub%d_%d_Veto%.0f.root", run_str, startSubrun, endSubrun, 150.0);
	TString outDir = "/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step3/";
	gSystem->mkdir(outDir, true);
	TString outFileName = Form("%sPaired_Run%s_Sub%d_%d.root", outDir.Data(), run_str, startSubrun, endSubrun);

	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) { std::cerr << "File Error: " << inFileName << std::endl; return; }

	TTree *tIn = (TTree*)fIn->Get("Clean Event Data (Veto & Saturation Applied)");
	if (!tIn) tIn = (TTree*)fIn->Get("T_Event");

	// 데이터 읽기 변수
	struct {
		int _event_num; int _subrun_id; double _dt_muon; bool _saturate;
		double _pedestal; double _time; double _qsum; double _adc; double _max;
	} ch0, ch1;

	tIn->SetBranchAddress("ch0", &ch0);
	tIn->SetBranchAddress("ch1", &ch1);

	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *tOut = new TTree("T_Paired", "Debug Pairs");
	PairedEvent pairEvt;
	tOut->Branch("pair", &pairEvt, "_event_num/I:_subrun_id/I:_time_diff/D:_prompt_qsum/D:_delayed_qsum/D:_tot_qsum/D");

	// --- [1] 데이터 로드 ---
	std::vector<SimpleEvent> all_events;
	Long64_t nEntries = tIn->GetEntries();

	std::cout << "[INFO] Loading " << nEntries << " events..." << std::endl;
	for(Long64_t i=0; i<nEntries; ++i) {
		tIn->GetEntry(i);
		if (ch0._qsum < 10.0 && ch1._qsum < 10.0) continue; // 최소한의 노이즈 컷

		SimpleEvent e;
		e.event_num = ch0._event_num;
		e.subrun_id = ch0._subrun_id;
		e.time_us = ch0._time * 0.004; // 4ns -> us
		e.qsum = ch0._qsum + ch1._qsum;

		// 일단 모든 이벤트를 다 넣음 (Prompt/Delayed 구분 없이)
		if (e.qsum > PROMPT_MIN) all_events.push_back(e);
	}

	// *** 핵심: 시간순 정렬 (이게 안 되어 있으면 Fast Pairing 실패함) ***
	std::cout << "[INFO] Sorting " << all_events.size() << " events by time..." << std::endl;
	std::sort(all_events.begin(), all_events.end());

	// --- [2] Pairing ---
	Long64_t nPaired = 0;
	std::cout << "[INFO] Pairing..." << std::endl;

	for (size_t i = 0; i < all_events.size(); ++i) {
		const auto& prompt = all_events[i];

		// Prompt 조건 (여기선 거의 다 통과)
		if (prompt.qsum < PROMPT_MIN) continue;

		// 이진 탐색으로 윈도우 시작점 찾기
		SimpleEvent target; 
		target.time_us = prompt.time_us + DT_MIN;

		auto it = std::lower_bound(all_events.begin(), all_events.end(), target);

		for (; it != all_events.end(); ++it) {
			const auto& delayed = *it;
			double dt = delayed.time_us - prompt.time_us;

			if (dt > DT_MAX) break; // 200us 넘어가면 끝

			// 자기 자신 제외
			if (prompt.event_num == delayed.event_num) continue;

			// Delayed 조건 (여기선 거의 다 통과)
			if (delayed.qsum < DELAYED_MIN) continue;

			// 저장
			pairEvt._event_num = prompt.event_num;
			pairEvt._subrun_id = prompt.subrun_id;
			pairEvt._time_diff = dt;
			pairEvt._prompt_qsum = prompt.qsum;
			pairEvt._delayed_qsum = delayed.qsum;
			pairEvt._tot_qsum = prompt.qsum + delayed.qsum;

			tOut->Fill();
			nPaired++;

			// i = std::distance(all_events.begin(), it); // 중복 방지 (선택)
			break; 
		}
	}

	tOut->Write();
	fOut->Close();
	fIn->Close();

	std::cout << "[RESULT] Debug Pairs Found: " << nPaired << std::endl;
	std::cout << " -> If this is 0, check your Step 2 Clean Data content." << std::endl;
}

#include <iostream>
#include <vector>
#include <map>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"

// Step 3 입력/출력 구조체
struct PairedEvent {
	int    _event_num;
	int    _subrun_id;
	double _time_diff;
	double _prompt_qsum;
	double _delayed_qsum;
	double _tot_qsum;
};

// Step 2 데이터 읽기용
struct EventID {
	int    _event_num;
	double _time; // Raw time (sample)
	double _qsum;
};

void AnalysisStep4(int run, int startSubrun, int endSubrun) {
	char run_str[100]; sprintf(run_str, "%06d", run);

	// --- 설정 ---
	double ISO_PRE_US  = 30.0;  // Prompt 전 30us
	double ISO_POST_US = 150.0; // Delayed 후 150us
	double NOISE_THR   = 10.0;  // 이보다 큰 신호는 모두 간섭으로 간주
				    // ------------

				    // 파일 경로
	TString dir = "/users/cpnr/ojk/analysis/PairingCode/SampleFiles/";
	TString fileStep2 = Form("%sStep2/Clean_Run%s_Sub%d_%d_Veto150.root", dir.Data(), run_str, startSubrun, endSubrun);
	TString fileStep3 = Form("%sStep3/Paired_Run%s_Sub%d_%d.root", dir.Data(), run_str, startSubrun, endSubrun);
	TString fileStep4 = Form("%sStep3/Paired_Run%s_Sub%d_%d_Final.root", dir.Data(), run_str, startSubrun, endSubrun);

	// [1] Step 2 로드 (전체 타임라인 확보)
	std::cout << "[INFO] Loading Full Timeline from Step 2..." << std::endl;
	TFile *f2 = TFile::Open(fileStep2);
	if (!f2 || f2->IsZombie()) { std::cerr << "Step 2 File Error!" << std::endl; return; }
	TTree *t2 = (TTree*)f2->Get("Clean Event Data (Veto & Saturation Applied)");
	if (!t2) t2 = (TTree*)f2->Get("T_Event");

	EventID ch0; 
	t2->SetBranchAddress("ch0", &ch0); // Ch0 시간만 써도 충분 (동시신호이므로)

	// 빠른 검색을 위해 시간 정보만 벡터에 저장
	std::vector<double> all_times;
	std::map<int, double> id_to_time; // EventID -> Time 매핑

	Long64_t n2 = t2->GetEntries();
	for(Long64_t i=0; i<n2; ++i) {
		t2->GetEntry(i);
		// Multiplicity Check 대상이 될 최소한의 신호
		if (ch0._qsum > NOISE_THR) {
			double t_us = ch0._time * 0.004; // sample -> us
			all_times.push_back(t_us);
			id_to_time[ch0._event_num] = t_us;
		}
	}
	// 시간순 정렬 (이미 되어있겠지만 확인사살)
	std::sort(all_times.begin(), all_times.end());
	std::cout << " -> Loaded " << all_times.size() << " events for isolation check." << std::endl;

	// [2] Step 3 로드 (후보군)
	TFile *f3 = TFile::Open(fileStep3);
	if (!f3 || f3->IsZombie()) { std::cerr << "Step 3 File Error!" << std::endl; return; }
	TTree *t3 = (TTree*)f3->Get("T_Paired");
	PairedEvent p;
	t3->SetBranchAddress("pair", &p);

	// [3] Step 4 출력 생성
	TFile *f4 = new TFile(fileStep4, "RECREATE");
	TTree *t4 = new TTree("T_Paired", "Final IBD Candidates (Step 4)");
	t4->Branch("pair", &p, "_event_num/I:_subrun_id/I:_time_diff/D:_prompt_qsum/D:_delayed_qsum/D:_tot_qsum/D");

	// [4] Multiplicity Cut Loop
	Long64_t n3 = t3->GetEntries();
	Long64_t nPassed = 0;
	std::cout << "[INFO] Applying Multiplicity Cut on " << n3 << " candidates..." << std::endl;

	for(Long64_t i=0; i<n3; ++i) {
		t3->GetEntry(i);

		// Prompt 시간 복원
		if (id_to_time.find(p._event_num) == id_to_time.end()) continue; // 매칭 실패시 스킵
		double t_prompt = id_to_time[p._event_num];
		double t_delayed = t_prompt + p._time_diff;

		// --- Isolation Check ---
		// 검사 구간: [t_prompt - 30us] ~ [t_delayed + 150us]
		double t_check_start = t_prompt - ISO_PRE_US;
		double t_check_end   = t_delayed + ISO_POST_US;

		// 이진 탐색으로 시작점 찾기
		auto it = std::lower_bound(all_times.begin(), all_times.end(), t_check_start);

		bool is_clean = true;
		for (; it != all_times.end(); ++it) {
			double t = *it;
			if (t > t_check_end) break; // 검사 구간 끝

			// 내 자신(Prompt)과 짝궁(Delayed)은 제외
			// double 비교이므로 작은 오차(epsilon) 허용
			if (std::abs(t - t_prompt) < 0.001) continue;
			if (std::abs(t - t_delayed) < 0.001) continue;

			// 그 외에 무엇인가 발견됨 -> Isolation 실패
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

	std::cout << "========================================" << std::endl;
	std::cout << " [Step 4 Result]" << std::endl;
	std::cout << " Input Candidates : " << n3 << std::endl;
	std::cout << " Final Candidates : " << nPassed << " (" << (double)nPassed/n3*100.0 << "%)" << std::endl;
	std::cout << " Saved to: " << fileStep4 << std::endl;
	std::cout << "========================================" << std::endl;
}

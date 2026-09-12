#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "./src/AnalysisCondition.h"

void AnalysisStep4(int run, int startSubrun = 0, int endSubrun = 99999, double veto_cut_us = 150.0) {
	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dir = "/scratch/junkyo/SampleFiles/";

	TString fileStep2 = Form("%sStep2/step2_Run%s_veto%.0f.root", dir.Data(), run_str, veto_cut_us);
	TString fileStep3 = Form("%sStep3/step3_Run%s.root", dir.Data(), run_str);
	TString fileStep4 = Form("%sStep3/step4_Run%s.root", dir.Data(), run_str);

	TFile *f2 = TFile::Open(fileStep2);
	if (!f2 || f2->IsZombie()) return;
	TTree *t2 = (TTree*)f2->Get("Clean Event Data");
	if (!t2) t2 = (TTree*)f2->Get("T_Event");

	EventID ch0, ch1;
	t2->SetBranchStatus("*", 0);
	t2->SetBranchStatus("ch0", 1);
	t2->SetBranchStatus("ch1", 1);
	t2->SetBranchAddress("ch0", &ch0);
	t2->SetBranchAddress("ch1", &ch1);

	// ---------------------------------------------------------------------
	// [변경점 1] pairing_step2 는 timeline(=시간순 이벤트 큐)에 들어가는 시점에
	//            에너지 컷을 걸지 않는다. (모든 이벤트가 큐에 들어가고,
	//            판정 시점에서 charge_train.at(0/3) < single_lowerlimit 으로
	//            "노이즈성이라 무시"할지를 결정함.)
	//            기존 코드는 NOISE_THR_NPE 컷으로 timeline 진입 자체를 걸러서
	//            pairing_step2 와 다른 결과를 냈음 -> 컷 제거, pe_sum 만 저장.
	// ---------------------------------------------------------------------
	std::vector<CompactTimeline> timeline;
	Long64_t n2 = t2->GetEntries();
	timeline.reserve(n2);

	for (Long64_t i = 0; i < n2; ++i) {
		t2->GetEntry(i);
		if (i % 1000 == 0) { std::cout << Form("Building timeline... %.1f %% \r", (double)i / n2 * 100.0); std::cout.flush(); }

		CompactTimeline s;
		s._evt_id = ch0._event_num;
		s._t_us   = ch0._timestamp * DAQ_NS_TO_US; // ns -> us
		s._pe_sum = ch0._qsum + ch1._qsum;
		timeline.push_back(s);
	}
	std::cout << std::endl;

	std::sort(timeline.begin(), timeline.end());

	TFile *f3 = TFile::Open(fileStep3);
	if (!f3 || f3->IsZombie()) return;
	TTree *t3 = (TTree*)f3->Get("T_Paired");

	IBD_Pair p;
	t3->SetBranchAddress("pair", &p);

	TFile *f4 = new TFile(fileStep4, "RECREATE");
	TTree *t4 = new TTree("T_IBD", "Final IBD Candidates (Multiplicity Cut)");
	t4->Branch("pair", &p, "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:_total_energy/D:_s1_abs_time/D:_s2_abs_time/D");

	Long64_t n3 = t3->GetEntries();
	Long64_t nPassed = 0;
	Long64_t nRejectedBefore = 0;
	Long64_t nRejectedAfter  = 0;

	for (Long64_t i = 0; i < n3; ++i) {
		t3->GetEntry(i);
		if (i % 1000 == 0) { std::cout << Form("Filtering... %.1f %% \r", (double)i / n3 * 100.0); std::cout.flush(); }

		double t_s1 = p._s1_abs_time;
		double t_s2 = p._s2_abs_time;

		// -------------------------------------------------------------
		// [변경점 2] pairing_step2 의 슬라이딩 윈도우(time_train.at(0..3))를
		//            그대로 옮긴 것: s1 의 "직전" 이벤트 1개, s2 의 "직후"
		//            이벤트 1개만 확인한다. (구간 전체를 스캔하지 않음)
		// -------------------------------------------------------------

		// s1 직전 이벤트 찾기: t_us < t_s1 인 마지막 원소
		auto itS1 = std::lower_bound(timeline.begin(), timeline.end(), t_s1,
				[](const CompactTimeline& s, double val) { return s._t_us < val; });
		// itS1 은 t_s1 이상인 첫 원소를 가리킴 -> s1 자기 자신일 가능성이 높음.
		// s1 자기 자신(및 동일 시각 이벤트)을 건너뛰고 그 이전 원소를 직전 이벤트로 사용.
		auto prevIt = itS1;
		bool hasPrev = false;
		while (prevIt != timeline.begin()) {
			--prevIt;
			if (std::abs(prevIt->_t_us - t_s1) < 0.001) continue; // s1 자신과 같은 시각이면 더 앞으로
			hasPrev = true;
			break;
		}

		// s2 직후 이벤트 찾기: t_us > t_s2 인 첫 원소
		auto itS2 = std::lower_bound(timeline.begin(), timeline.end(), t_s2,
				[](const CompactTimeline& s, double val) { return s._t_us < val; });
		auto nextIt = itS2;
		// itS2 가 s2 자기 자신(또는 그 이전, 동일 시각)을 가리킬 수 있으므로 건너뜀
		while (nextIt != timeline.end() && std::abs(nextIt->_t_us - t_s2) < 0.001) ++nextIt;
		bool hasNext = (nextIt != timeline.end());

		// -------------------------------------------------------------
		// [변경점 3] pairing_step2 의 if / else-if 분기 그대로 구현.
		//   - 직전/직후 이벤트가 SINGLE_LOWERLIMIT_NPE 미만(노이즈성)이면
		//     multiplicity 위반으로 보지 않음 (면제).
		//   - 그렇지 않고 시간차가 cut 보다 작으면 위반.
		// -------------------------------------------------------------
		bool flag_multiplicity_before = false;
		if (hasPrev) {
			double mult_timediff_before = t_s1 - prevIt->_t_us;
			if (prevIt->_pe_sum < SINGLE_LOWERLIMIT_NPE) {
				flag_multiplicity_before = false; // 노이즈성 -> 무시
			} else if (mult_timediff_before < MULT_CUT_BEFORE_US) {
				flag_multiplicity_before = true;
			}
		}

		bool flag_multiplicity_after = false;
		if (hasNext) {
			double mult_timediff_after = nextIt->_t_us - t_s2;
			if (nextIt->_pe_sum < SINGLE_LOWERLIMIT_NPE) {
				flag_multiplicity_after = false; // 노이즈성 -> 무시
			} else if (mult_timediff_after < MULT_CUT_AFTER_US) {
				flag_multiplicity_after = true;
			}
		}

		if (flag_multiplicity_before) nRejectedBefore++;
		if (flag_multiplicity_after)  nRejectedAfter++;

		bool is_clean = !(flag_multiplicity_before || flag_multiplicity_after);

		if (is_clean) {
			t4->Fill();
			nPassed++;
		}
	}
	std::cout << std::endl;

	t4->Write(); f4->Close(); f2->Close(); f3->Close();

	std::cout << "=========================================================" << std::endl;
	std::cout << " [Step 4 Multiplicity Result] (pairing_step2 호환 알고리즘)" << std::endl;
	std::cout << " ---------------------------------------------------------" << std::endl;
	std::cout << " Total Pairs        : " << n3 << std::endl;
	std::cout << " Rejected (Before)  : " << nRejectedBefore << std::endl;
	std::cout << " Rejected (After)   : " << nRejectedAfter  << std::endl;
	std::cout << " Passed             : " << nPassed << " / " << n3 << std::endl;
	std::cout << "=========================================================" << std::endl;
}

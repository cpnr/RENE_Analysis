#include "../Essential/PathCondition.h"
#include <iostream>
#include <vector>
#include <string>
#include <map> 
#include <numeric>
#include <fstream> 

#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>
#include <TString.h>

void LiveTime(int run, int startSubrun = 0, int endSubrun = 6e4) {
	gErrorIgnoreLevel = kError;

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
	
	std::cout << "============ LiveTime Calculation Method Comparison : Run " << run << " ============\n";
	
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
		std::cerr << "[ERROR] No files selected." << std::endl;
		return;
	}
	std::cout << "[INFO] Selected " << filesAdded << " files." << std::endl;

	// 고속 스캔을 위해 TCBTRGTime 브랜치만 활성화
	chain->SetBranchStatus("*", 0);
	chain->SetBranchStatus("TCBTRGTime", 1);

	double tcbtrgTime = 0.0;
	chain->SetBranchAddress("TCBTRGTime", &tcbtrgTime);

	// 결과 보관용 ROOT 파일 및 독립 대조군 외부 TXT 파일 오픈
	TString outRootName = Form(SAMPLE_DIR "Step1/comparison_Run%s.root", run_str);
	TFile *fOut = new TFile(outRootName, "RECREATE");
	
	TString outTxtName = Form(SAMPLE_DIR "Step1/comparison_Run%s.txt", run_str);
	std::ofstream txtFile(outTxtName.Data());
	if (!txtFile.is_open()) {
		std::cerr << "[ERROR] Cannot create output text file." << std::endl;
		return;
	}

	// 1) [유저님 방식용 데이터 버퍼 변수]
	double user_prev_tcbtrgTime = 0.0;
	double user_TimeConst = 0;
	std::map<int, double> user_startMap;
	std::map<int, double> user_endMap;
	std::map<int, long long> user_NEvent;

	// 2) [새로운 방식용 데이터 버퍼 변수]
	double new_prev_tcbtrgTime = 0.0;
	double new_TimeConst = 0;
	int software_subrun_id = startSubrun;
	std::map<int, double> new_startMap;
	std::map<int, double> new_endMap;
	std::map<int, long long> new_NEvent;

	Long64_t NEntry = chain->GetEntries();
	std::cout << "[INFO] Total Events to Process: " << NEntry << std::endl;

	// --- 두 방법론을 한 루프 안에서 동시에 연산하는 핵심 스캔 파트 ---
	for (Long64_t iEntry = 0; iEntry < NEntry; iEntry++) {
		if (iEntry % 1000 == 0) {
			printf("[Progress] %.1f %% \r", (double)iEntry/NEntry*100.0);
			fflush(stdout);
		}

		chain->GetEntry(iEntry);

		// ==========================================
		// 방법 A. 유저님의 기존 방식 (File Index 기반)
		// ==========================================
		int userSubrunID = startSubrun + chain->GetTreeNumber(); // GetTreeNumber 사용
		
		if (iEntry == 0) {
			user_prev_tcbtrgTime = tcbtrgTime;
		}
		if (tcbtrgTime < user_prev_tcbtrgTime) {
			user_TimeConst += user_prev_tcbtrgTime;
		}
		double user_global_time = tcbtrgTime + user_TimeConst;
		user_prev_tcbtrgTime = tcbtrgTime;

		if (user_startMap.find(userSubrunID) == user_startMap.end()) {
			user_startMap[userSubrunID] = user_global_time;
		}
		user_endMap[userSubrunID] = user_global_time;
		user_NEvent[userSubrunID]++;


		// ==========================================
		// 방법 B. 새로운 방식 (Software 역전 추적 기반)
		// ==========================================
		if (iEntry == 0) {
			new_prev_tcbtrgTime = tcbtrgTime;
		}
		if (tcbtrgTime < new_prev_tcbtrgTime) {
			new_TimeConst += new_prev_tcbtrgTime;
			software_subrun_id++; // 하드웨어/프로그램 전환 포착 시 변수 직접 가산
		}
		double new_global_time = tcbtrgTime + new_TimeConst;
		new_prev_tcbtrgTime = tcbtrgTime;

		int newSubrunID = software_subrun_id;

		if (new_startMap.find(newSubrunID) == new_startMap.end()) {
			new_startMap[newSubrunID] = new_global_time;
		}
		new_endMap[newSubrunID] = new_global_time;
		new_NEvent[newSubrunID]++;
	}
	std::cout << "\n[INFO] Simultaneous scan complete. Generating comparison tables..." << std::endl;

	const double ns_to_sec = 1.0e-9;

	// --- 텍스트 파일 헤더 작성 ---
	txtFile << "# Run Number: " << run << "\n";
	txtFile << "========================================================================================\n";
	txtFile << " METHOD A: User's Original Method (Tree Number Base)\n";
	txtFile << "========================================================================================\n";
	txtFile << "SubrunID\tEvents\tStartTime(s)\tEndTime(s)\tLiveTime(s)\tRate(Hz)\n";

	// --- [터미널 및 TXT 출력] 방법 A 결과 테이블 ---
	std::cout << "\n=====================================================================================" << std::endl;
	std::cout << " [METHOD A] User's Original Method Table (Tree Number Base)" << std::endl;
	std::cout << "=====================================================================================" << std::endl;
	std::cout << " SubrunID   Events       Start Time (s)       End Time (s)    LiveTime (s)   Rate (Hz)" << std::endl;
	std::cout << "=====================================================================================" << std::endl;

	double total_user_time = 0.0;
	long long total_user_events = 0;
	for (auto const& pair : user_startMap) {
		int id = pair.first;
		double t0 = pair.second * ns_to_sec;
		double t1 = user_endMap[id] * ns_to_sec;
		double dt = t1 - t0;
		long long ev = user_NEvent[id];
		double rate = (dt > 0) ? (double)(ev - 1) / dt : 0.0;
		total_user_time += dt;
		total_user_events += ev;

		std::cout << Form("  %7d  %7lld  %18.3f %18.3f  %14.3f  %10.2f", id, ev, t0, t1, dt, rate) << std::endl;
		txtFile << Form("%d\t%lld\t%.3f\t%.3f\t%.3f\t%.2f\n", id, ev, t0, t1, dt, rate);
	}
	std::cout << "-------------------------------------------------------------------------------------" << std::endl;
	printf(" METHOD A TOTAL -> LiveTime: %.2f s | Events: %lld | Raw Rate: %.2f Hz\n", 
			total_user_time, total_user_events, (total_user_time > 0 ? (double)total_user_events / total_user_time : 0.0));
	std::cout << "=====================================================================================\n" << std::endl;


	txtFile << "\n========================================================================================\n";
	txtFile << " METHOD B: New Method (Software Subrun Tracking Base)\n";
	txtFile << "========================================================================================\n";
	txtFile << "SubrunID\tEvents\tStartTime(s)\tEndTime(s)\tLiveTime(s)\tRate(Hz)\n";

	// --- [터미널 및 TXT 출력] 방법 B 결과 테이블 ---
	std::cout << "=====================================================================================" << std::endl;
	std::cout << " [METHOD B] New Method Table (Software Tracking Base)" << std::endl;
	std::cout << "=====================================================================================" << std::endl;
	std::cout << " SubrunID   Events       Start Time (s)       End Time (s)    LiveTime (s)   Rate (Hz)" << std::endl;
	std::cout << "=====================================================================================" << std::endl;

	double total_new_time = 0.0;
	long long total_new_events = 0;
	for (auto const& pair : new_startMap) {
		int id = pair.first;
		double t0 = pair.second * ns_to_sec;
		double t1 = new_endMap[id] * ns_to_sec;
		double dt = t1 - t0;
		long long ev = new_NEvent[id];
		double rate = (dt > 0) ? (double)(ev - 1) / dt : 0.0;
		total_new_time += dt;
		total_new_events += ev;

		std::cout << Form("  %7d  %7lld  %18.3f %18.3f  %14.3f  %10.2f", id, ev, t0, t1, dt, rate) << std::endl;
		txtFile << Form("%d\t%lld\t%.3f\t%.3f\t%.3f\t%.2f\n", id, ev, t0, t1, dt, rate);
	}
	std::cout << "-------------------------------------------------------------------------------------" << std::endl;
	printf(" METHOD B TOTAL -> LiveTime: %.2f s | Events: %lld | Raw Rate: %.2f Hz\n", 
			total_new_time, total_new_events, (total_new_time > 0 ? (double)total_new_events / total_new_time : 0.0));
	std::cout << "=====================================================================================" << std::endl;

	// 최종 파일 닫기 및 메모리 정리
	txtFile.close();
	fOut->Close();
	delete chain;

	std::cout << "\n[SUCCESS] Comparison text log generated at: " << outTxtName.Data() << std::endl;
}

#include "../Essential/PathCondition.h"
#include <iostream>
#include <map>
#include <vector>
#include <algorithm>
#include <TChain.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>

void CheckLiveTime(int run, int startSubrun = 0, int endSubrun = 99999) {
    char run_str[100]; 
    sprintf(run_str, "%06d", run);

    TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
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

    // 4. 엄청난 속도를 위해 "오직 시간(TCBTRGTime)" 데이터만 읽도록 설정!
    chain->SetBranchStatus("*", 0);
    chain->SetBranchStatus("TCBTRGTime", 1);

    double tcbtrgTime;
    chain->SetBranchAddress("TCBTRGTime", &tcbtrgTime);

    // 5. 분석 변수 준비
    std::map<int, double> sub_start;
    std::map<int, double> sub_end;
    std::map<int, long>   sub_count;

    Long64_t nEntries = chain->GetEntries();
    std::cout << "\n==========================================================" << std::endl;
    std::cout << "[INFO] Target Run : " << run << " (Subruns: " << startSubrun << " ~ " << endSubrun << ")" << std::endl;
    std::cout << "[INFO] Loaded Files : " << filesAdded << " files" << std::endl;
    std::cout << "[INFO] Total Events : " << nEntries << std::endl;
    std::cout << "==========================================================\n" << std::endl;

    // 6. 이벤트 루프 
    for (Long64_t i = 0; i < nEntries; i++) {
        chain->GetEntry(i);
        
        // 파일의 체인 인덱스를 바탕으로 서브런 ID 역산
        int subID = startSubrun + chain->GetTreeNumber(); 
        
        if (sub_start.find(subID) == sub_start.end()) {
            sub_start[subID] = tcbtrgTime; // 첫 시간 기록
        }
        
        sub_end[subID] = tcbtrgTime; // 마지막 시간 계속 덮어쓰기
        sub_count[subID]++;
        
        if (i % 500000 == 0) {
            printf(" Reading... %.1f %%\r", (double)i/nEntries*100.0);
            fflush(stdout);
        }
    }
    std::cout << " Reading... 100.0 % \n" << std::endl;

    // 7. 결과 출력
    std::cout << "==========================================================" << std::endl;
    std::cout << " Run  | Subrun |  LiveTime [sec] |  Events  |   Rate [Hz] " << std::endl;
    std::cout << "----------------------------------------------------------" << std::endl;

    double total_livetime = 0;
    long   total_events = 0;

    for (auto const& [id, startT] : sub_start) {
        double endT = sub_end[id];
        long nEvt = sub_count[id];

        double duration = (endT - startT) * 1.0e-9; 
        double rate = (duration > 0) ? (double)(nEvt - 1) / duration : 0;

        printf("%5d | %6d | %15.2f | %8ld | %10.2f\n", run, id, duration, nEvt, rate);

        total_livetime += duration;
        total_events += nEvt;
    }

    double avg_rate = (total_livetime > 0) ? (double)(total_events - sub_start.size()) / total_livetime : 0;
    
    std::cout << "----------------------------------------------------------" << std::endl;
    printf("TOTAL SUMMARY | %15.2f | %8ld | %10.2f (Avg)\n", total_livetime, total_events, avg_rate);
    std::cout << "==========================================================\n" << std::endl;
}

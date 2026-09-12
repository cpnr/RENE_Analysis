#include <TChain.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <iostream>

void HardwareHealthCheck(int runNumber) {
    TString runStr = Form("%06d", runNumber);
    TString dirPath = Form("/scratch/RAW/%s/", runStr.Data());
    TChain *chain = new TChain("AbsEvent");

    // 모든 서브런 파일 추가
    chain->Add(dirPath + "SADC_" + runStr + ".root.*");
    chain->SetMakeClass(1); // 딕셔너리 오류 방지

    if (chain->GetEntries() == 0) {
        std::cout << "[ERROR] No data found in " << dirPath << std::endl;
        return;
    }

    // 변수 선언
    Int_t fColl_;
    UShort_t fID[1024], fNHit, fTrgType;
    UInt_t fADC[1024];

    chain->SetBranchAddress("fTrgType", &fTrgType);
    chain->SetBranchAddress("fNHit", &fNHit);
    chain->SetBranchAddress("fColl", &fColl_);
    chain->SetBranchAddress("fColl.fID", fID);
    chain->SetBranchAddress("fColl.fADC", fADC);

    // 진단용 히스토그램
    TH1D *hOcc = new TH1D("hOcc", Form("PMT Connectivity Check (Run %d);PMT ID;Counts", runNumber), 32, -0.5, 31.5);
    TH2D *hADCAll = new TH2D("hADCAll", "Pedestal & Signal Distribution;PMT ID;ADC", 32, -0.5, 31.5, 200, 0, 4000);
    TH1D *hMulti = new TH1D("hMulti", "Event Multiplicity Distribution;fNHit;Entries", 33, -0.5, 32.5);

    Long64_t nEntries = chain->GetEntries();
    std::cout << "[INFO] Analyzing " << nEntries << " entries including Pedestals..." << std::endl;

    for (Long64_t i = 0; i < nEntries; ++i) {
        chain->GetEntry(i);
        hMulti->Fill(fNHit); // Multiplicity 분포 확인

        for (int j = 0; j < fColl_; ++j) {
            if (fID[j] < 32) {
                hOcc->Fill(fID[j]);
                hADCAll->Fill(fID[j], fADC[j]);
            }
        }
    }

    // 시각화
    gStyle->SetOptStat(0);
    TCanvas *cHealth = new TCanvas("cHealth", "Hardware Health Report", 1800, 1000);
    cHealth->Divide(2, 2);

    // 1. Occupancy: 케이블이 물리적으로 꽂혀 있는지 확인
    cHealth->cd(1); gPad->SetGridy(); hOcc->SetFillColor(kAzure-9); hOcc->Draw("HIST TEXT0");
    
    // 2. Multiplicity: 현재 런의 트리거 임계값(MTHRSM)과 비교
    cHealth->cd(2); gPad->SetLogy(); hMulti->Draw("HIST");
    
    // 3. ADC Summary: 페데스탈(노이즈) 레벨이 균일한지 확인
    cHealth->cd(3); gPad->SetLogz(); hADCAll->Draw("COLZ");
    
    // 4. PMT 7 상세 확인 (페데스탈 피크 확인)
    cHealth->cd(4); gPad->SetLogy();
    TH1D *hADC7 = hADCAll->ProjectionY("hADC7", 8, 8); 
    hADC7->SetTitle("PMT 7: Pedestal & Signal Check");
    hADC7->SetLineColor(kRed);
    hADC7->Draw("HIST");

    cHealth->SaveAs(Form("Health_Check_Run%s.png", runStr.Data()));
}

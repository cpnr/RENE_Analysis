#include <TChain.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TSystem.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <map>
#include <vector>

void DiagnoseRAW(int runNumber) {
	TString runStr = Form("%06d", runNumber);
	TString configPath = Form("/scratch/CONFIG/%s.config", runStr.Data());
	TString dirPath = Form("/scratch/RAW/%s/", runStr.Data());

	std::map<int, int> cid_to_pid;
	std::ifstream configFile(configPath.Data());
	if (!configFile.is_open()) {
		std::cout << "[ERROR] Config file not found: " << configPath << std::endl;
		return;
	}

	std::string line;
	std::vector<int> cids, pids;
	bool inSADCT = false;
	while (std::getline(configFile, line)) {
		if (line.find("SADCT") != std::string::npos) inSADCT = true;
		if (line.find("END") != std::string::npos) inSADCT = false;
		if (inSADCT) {
			std::stringstream ss(line);
			std::string key; ss >> key;
			if (key == "CID") { int v; while(ss >> v) cids.push_back(v); }
			if (key == "PID") { int v; while(ss >> v) pids.push_back(v); }
		}
	}
	for (size_t i = 0; i < cids.size() && i < pids.size(); ++i) cid_to_pid[cids[i]] = pids[i];
	std::cout << "[INFO] Loaded mapping for " << cid_to_pid.size() << " PMTs." << std::endl;

	TChain *chain = new TChain("AbsEvent");
	chain->Add(dirPath + "SADC_" + runStr + ".root.*");
	chain->SetMakeClass(1);

	Int_t fColl_;
	UShort_t fTrgType, fNHit;
	UShort_t fID[1024]; 
	UInt_t fADC[1024];

	chain->SetBranchAddress("fTrgType", &fTrgType);
	chain->SetBranchAddress("fNHit", &fNHit);
	chain->SetBranchAddress("fColl", &fColl_);
	chain->SetBranchAddress("fColl.fID", fID);
	chain->SetBranchAddress("fColl.fADC", fADC);

	// 3. 히스토그램 정의 (PID 기준)
	TH1D *hOcc = new TH1D("hOcc", Form("PMT Occupancy (Run %d);PID;Counts", runNumber), 50, -0.5, 49.5);
	TH2D *hCoin = new TH2D("hCoin", "Coincidence Matrix (PID vs PID);PID;PID", 50, -0.5, 49.5, 50, -0.5, 49.5);

	std::map<int, TH1D*> hADCs;
	for(auto const& [cid, pid] : cid_to_pid) {
		hADCs[pid] = new TH1D(Form("hADC_PID%d", pid), Form("PMT %d ADC;ADC;Entries", pid), 200, 0, 4000);
	}

	Long64_t nEntries = chain->GetEntries();
	for (Long64_t i = 0; i < nEntries; ++i) {
		chain->GetEntry(i);
		if (fTrgType == 0 && fNHit == 0) continue; // 물리/유의미한 신호만 필터

		for (int j = 0; j < fColl_; ++j) {
			int cid = fID[j];
			if (cid_to_pid.find(cid) == cid_to_pid.end()) continue;
			int pid = cid_to_pid[cid]; // CID를 PID로 변환

			hOcc->Fill(pid);
			hADCs[pid]->Fill(fADC[j]);

			for (int k = j; k < fColl_; ++k) {
				int cid2 = fID[k];
				if (cid_to_pid.find(cid2) == cid_to_pid.end()) continue;
				int pid2 = cid_to_pid[cid2];
				hCoin->Fill(pid, pid2);
				if (pid != pid2) hCoin->Fill(pid2, pid);
			}
		}
	}

	// 5. 시각화 (6x6 그리드)
	gStyle->SetOptStat(0);
	TCanvas *cSummary = new TCanvas("cSummary", "PID Summary Diagnosis", 1200, 600);
	cSummary->Divide(2, 1);
	cSummary->cd(1); gPad->SetGridy(); hOcc->SetFillColor(kAzure-9); hOcc->Draw("HIST TEXT0");
	cSummary->cd(2); gPad->SetLogz(); hCoin->Draw("COLZ");

	TCanvas *cGrid = new TCanvas("cGrid", "ADC Spectra by PID", 2400, 1800);
	cGrid->Divide(6, 6);
	int pidx = 1;
	for(auto const& [pid, hist] : hADCs) {
		cGrid->cd(pidx++); gPad->SetLogy(); hist->Draw("HIST");
	}

	cSummary->SaveAs(Form("Summary_Run%s_PID.png", runStr.Data()));
	cGrid->SaveAs(Form("ADC_Grid_Run%s_PID.png", runStr.Data()));
}

#include "../Essential/PathCondition.h"
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath>

#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TString.h>

void AccumulateWaveform(int run, int startSubrun = 0, int endSubrun = 99999) {
	gStyle->SetOptStat(0);
	gStyle->SetNumberContours(99);
	gStyle->SetPalette(kTemperatureMap);
	gStyle->SetFrameLineWidth(2); 

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);

	std::cout << "[INFO] Scanning RAW PRD Directory: " << dirPath << std::endl;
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
		std::cerr << "[ERROR] No RAW PRD files recovered from target path." << std::endl;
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

	static const int nchFADC = 2;
	static const int SADC_UsedNCH = 30;
	unsigned short Fthr[nchFADC];
	int            Fbit[nchFADC];          
	int            Sbit[SADC_UsedNCH];     
	int            Fndp[nchFADC];
	unsigned short Fpedestal[nchFADC];     
	std::vector<unsigned short>* FFwaveform[nchFADC] = {nullptr, nullptr};

	chain->SetBranchStatus("*", 0);
	chain->SetBranchStatus("F_Triggered", 1);
	chain->SetBranchStatus("S_Triggered", 1);
	chain->SetBranchStatus("F_Waveform_*", 1);
	chain->SetBranchStatus("F_THR", 1);
	chain->SetBranchStatus("F_NDP", 1);
	chain->SetBranchStatus("F_Pedestal", 1);

	chain->SetBranchAddress("F_THR", Fthr);
	chain->SetBranchAddress("F_Triggered", Fbit);
	chain->SetBranchAddress("S_Triggered", Sbit);
	chain->SetBranchAddress("F_Pedestal", Fpedestal);
	chain->SetBranchAddress("F_NDP", Fndp);
	for(int ich=0; ich<nchFADC; ich++){
		FFwaveform[ich] = new std::vector<unsigned short>;
		chain->SetBranchAddress(Form("F_Waveform_%d", ich), &FFwaveform[ich]);
	}

	chain->GetEntry(0);
	int TimeWindow = Fndp[0];
	if (TimeWindow <= 0) TimeWindow = 1000; 

	TH2D* h_acc[2];
	h_acc[0] = new TH2D("h_acc_0", Form("Run %d PMT A (Ch0);Sample(2ns/Sample);ADC Counts",run), TimeWindow, 0, TimeWindow, 1000, 0, 4096);
	h_acc[1] = new TH2D("h_acc_1", Form("Run %d PMT B (Ch1);Sample(2ns/Sample);ADC Counts",run), TimeWindow, 0, TimeWindow, 1000, 0, 4096);

	Long64_t nEntries = chain->GetEntries();
	std::cout << "[INFO] Total RAW entries available: " << nEntries << ". Commencing density accumulation loop." << std::endl;

	Long64_t max_process = std::min(nEntries, (Long64_t)250000);

	for (Long64_t iEntry = 0; iEntry < max_process; iEntry++) {
		chain->GetEntry(iEntry);
		if (iEntry % 1000 == 0) std::cout << Form(" Process: %.1f %% \r", (double)iEntry/max_process*100.0); 
		std::cout.flush();

		if (Fbit[0] == 1 && Fbit[1] == 1) {
			bool hasVETO = false;
			for (int sadc_ch = 0; sadc_ch < SADC_UsedNCH; sadc_ch++) {
				if (Sbit[sadc_ch] == 1) { hasVETO = true; break; }
			}
			if (hasVETO) continue; 

			for (int ich = 0; ich < nchFADC; ich++) {
				bool saturation = false;
				int waveSize = FFwaveform[ich]->size();
				int nPoints = std::min(Fndp[ich], waveSize);

				for (int idx = 0; idx < nPoints; idx++) {
					if (FFwaveform[ich]->at(idx) == 4096) { saturation = true; break; }
				}
				if (saturation) continue; 

				for (int i = 0; i < nPoints; i++) {
					h_acc[ich]->Fill(i + 1, FFwaveform[ich]->at(i));
				}
			}
		}
	}

	TCanvas *cAcc = new TCanvas("cAcc", "Waveform Persistence Plot", 1600, 1000);
	cAcc->Divide(1, 2);

	for(int ich=0; ich<2; ++ich) {
		cAcc->cd(ich+1);
		gPad->SetLogz();
		gPad->SetRightMargin(0.12);
		//gPad->SetGridx(); gPad->SetGridy();

		double maxBinY = h_acc[ich]->GetYaxis()->GetBinCenter(h_acc[ich]->GetMaximumBin());
		h_acc[ich]->GetYaxis()->SetRangeUser(maxBinY - 50, maxBinY + 150);

		h_acc[ich]->Draw("COLZ");
	}

	TString outImgName = Form("./SampleFiles/Results_Step2/Accumulated_Waveforms_Run%s.pdf", run_str);
	cAcc->SaveAs(outImgName);
	std::cout << "[OUTPUT] Persistence png chart successfully saved to: " << outImgName << std::endl;

	for(int ich=0; ich<nchFADC; ich++) delete FFwaveform[ich];
	delete chain;
}

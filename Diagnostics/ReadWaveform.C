#include "../Essential/PathCondition.h"
#include "../analysis/src/HelperFunctions.cc"

void textsize(TH1D* hist){
	gPad->SetLeftMargin(0.12);
	gPad->SetRightMargin(0.05);
	gPad->SetBottomMargin(0.12);
	hist->GetXaxis()->SetLabelSize(0.05);
	hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05);
	hist->GetYaxis()->SetTitleSize(0.05);
	hist->GetXaxis()->SetTitleOffset(1.0);
	hist->GetYaxis()->SetTitleOffset(1.0);
}

void ReadWaveform(int run) {
	gStyle->SetTitleFont(22,"");
	gStyle->SetTitleSize(0.06);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetOptStat(0); 

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);

	std::cout << "[INFO] Searching files in: " << dirPath << std::endl;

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
		std::cerr << "[ERROR] No PRD files found!" << std::endl;
		return;
	}

	TChain *chain = new TChain("Event");
	for (const auto& file : prdFiles) {
		chain->Add(dirPath + "/" + file);
	}
	long long NEntry = chain->GetEntries();
	std::cout << "[INFO] Total Events: " << NEntry << std::endl;

	const int nChannels = 2; // Ch0, Ch1
	std::vector<unsigned short> *waveforms[nChannels] = {nullptr, nullptr};
	int Fbit[30]; 
	unsigned short Fthr[30]; 

	chain->SetBranchStatus("*", 0);
	chain->SetBranchStatus("F_Waveform_0", 1); chain->SetBranchAddress("F_Waveform_0", &waveforms[0]);
	chain->SetBranchStatus("F_Waveform_1", 1); chain->SetBranchAddress("F_Waveform_1", &waveforms[1]);
	chain->SetBranchStatus("F_Triggered", 1);  chain->SetBranchAddress("F_Triggered", Fbit);
	chain->SetBranchStatus("F_THR", 1);        chain->SetBranchAddress("F_THR", Fthr);

	TCanvas *c1 = new TCanvas("c1", Form("Run %d Waveform Viewer", run), 1200, 800);
	c1->Divide(1, 2); 

	std::vector<TH1D*> hists(nChannels, nullptr);
	for(int i=0; i<nChannels; ++i) {
		hists[i] = new TH1D(Form("hCh%d", i), "", 1000, 0, 1000); 
		hists[i]->SetLineColor(kBlack);
		hists[i]->SetLineWidth(1);
	}

	// 6. 인터랙티브 루프
	long long entry = 0;
	std::string inputStr;

	while (entry < NEntry && entry >= 0) {
		chain->GetEntry(entry);

		for (int i = 0; i < nChannels; ++i) {
			c1->cd(i + 1);
			gPad->SetGrid();

			if (waveforms[i] && !waveforms[i]->empty()) {
				int nSamples = waveforms[i]->size();

				hists[i]->Reset();
				hists[i]->SetBins(nSamples, 0, nSamples);
				hists[i]->SetTitle(Form("Run %d | Event %lld | Channel %d;Sample (2ns);ADC", run, entry, i));
				textsize(hists[i]);

				for (int s = 0; s < nSamples; ++s) {
					hists[i]->SetBinContent(s + 1, waveforms[i]->at(s));
				}

				double maxVal = hists[i]->GetMaximum();
				double minVal = hists[i]->GetMinimum();
				//hists[i]->GetYaxis()->SetRangeUser(std::max(0.0, minVal - 50), maxVal + 50);

				hists[i]->Draw("HIST");
				
				double Pedestal = GetPed(waveforms[i], 0, PEDESTAL_RANGE);

				double thr = (double)Fthr[i];
				//std::cout << "Fthr[i]: " << Fthr[i] << std::endl;
				TLine *line = new TLine(0, Pedestal+thr, nSamples, Pedestal+thr);
				line->SetLineColor(kRed);
				line->SetLineStyle(2);
				line->Draw();

				TLatex lat; 
				lat.SetNDC(); 
				lat.SetTextSize(0.06);
				if (Fbit[i] == 1) {
					lat.SetTextColor(kRed);
					lat.DrawLatex(0.75, 0.8, "Triggered");
				} else {
					lat.SetTextColor(kBlue);
					lat.DrawLatex(0.75, 0.8, "No Trig");
				}

			} else {
				gPad->Clear();
				TLatex lat; lat.SetNDC(); lat.DrawLatex(0.3, 0.5, "Empty Waveform");
			}
		}

		c1->Update();

		std::cout << "\n[Entry " << entry << " / " << NEntry-1 << "] ";
		std::cout << "Enter: Next, 'b': Back, Number: Jump, 'q': Quit > ";
		std::getline(std::cin, inputStr);

		if (inputStr == "q" || inputStr == "Q") break;
		else if (inputStr == "b" || inputStr == "B") entry--;
		else if (inputStr.empty()) entry++; 
		else {
			try {
				long long target = std::stoll(inputStr);
				if (target >= 0 && target < NEntry) entry = target;
				else std::cout << "[WARNING] Out of range!" << std::endl;
			} catch (...) {
				entry++; 
			}
		}
	}

	delete c1;
}

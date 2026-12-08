#include "../Essential/PathCondition.h"
#include "VetoStructure.h" 
#include "../analysis/src/Format.cc"
#include "../analysis/src/HelperFunctions.cc"
void SetupHistogramStyles(TH1 *hist, const char* title, const char* xtitle, const char* ytitle) {/*{{{*/
	gPad->SetLeftMargin(0.15);
	gPad->SetBottomMargin(0.1);
	hist->SetTitle(title);
	hist->GetXaxis()->SetTitle(xtitle);
	hist->GetYaxis()->SetTitle(ytitle);
	hist->GetXaxis()->SetLabelFont(132);
	hist->GetYaxis()->SetLabelFont(132);
	hist->GetXaxis()->SetTitleFont(132);
	hist->GetYaxis()->SetTitleFont(132);
	hist->GetXaxis()->SetTitleSize(0.04);
	hist->GetYaxis()->SetTitleSize(0.04);
	hist->GetXaxis()->SetLabelSize(0.04);
	hist->GetYaxis()->SetLabelSize(0.04);
	hist->GetXaxis()->SetTitleOffset(1.2);
	hist->GetYaxis()->SetTitleOffset(1.2);
}/*}}}*/
void VetoStep1(int run, int startSubrun = 0, int endSubrun = 99999) {

	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.05);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.05, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gErrorIgnoreLevel = kError;
	gStyle->SetFrameLineWidth(2);
	gStyle->SetOptStat(1111);

	char run_str[100]; sprintf(run_str, "%06d", run);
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
		std::cerr << "[ERROR] No files selected in range!" << std::endl;
		return;
	}
	std::cout << "[INFO] Successfully loaded " << filesAdded << " subrun files." << std::endl;

	setbranch(chain);

	unsigned short S_THR[32]; 
	chain->SetBranchAddress("S_THR", S_THR); 
	chain->GetEntry(0);

	std::vector<double> actual_thresholds(SADC_UsedNCH);
	for (int i = 0; i < SADC_UsedNCH; ++i) {
		actual_thresholds[i] = (double)S_THR[i]; 
	}

	TString fOutName = Form(SAMPLE_DIR "Result_VETO1/VETO_analysis_run_%s.root", run_str);
	TFile *fOut = new TFile(fOutName, "RECREATE");

	TTree *outTree = new TTree("T_Event", "Standardized SADC Veto Data");

	VetoEventID ch0, ch1; 
	TString branchDef = "_event_num/I:_subrun_id/I:_timestamp/D:_is_muon/O:_veto_multiplicity/I:_fired_panel_id/I:_total_sadc_charge/D";
	outTree->Branch("ch0", &ch0, branchDef);
	outTree->Branch("ch1", &ch1, branchDef);

	TH1D *h_veto_dt_panels[15];
	TH1D *h_sadc_panels[15];
	for (int i = 0; i < 15; ++i) {
		h_veto_dt_panels[i] = new TH1D(Form("h_veto_dt_panel_%d", i), "Panel #Delta t;#Delta t [ns];Entries", 1000, 0, 5e10);
		h_sadc_panels[i]    = new TH1D(Form("h_sadc_panel_%d", i), "Panel SADC Charge;SADC Charge;Entries", 1000, 0, 100000);
	}

	TH1D *h_sadc_pmts[30];
	TH1D *h_pmt_dt[30];
	for (int i = 0; i < 30; ++i) {
		h_sadc_pmts[i] = new TH1D(Form("h_sadc_pmt_%d", i), "PMT SADC Charge;Charge;Entries", 500, 0, 50000);
		h_pmt_dt[i]    = new TH1D(Form("h_pmt_dt_%d", i), "PMT #Delta t;#Delta t [ns];Entries", 1000, 0, 5e10);
	}

	TH1D *h_total_sbit_sum = new TH1D("h_total_sbit_sum", "Total Sbit Sum per Event;Sum of Sbit;Counts", 19, -0.5, 18.5);

	std::vector<TH1D*> h_sadc_at_sbit0;
	std::vector<TH1D*> h_speaktime_at_sbit0;
	std::vector<TH2D*> h_sadc_at_sbit0_2D;

	for (int i=0; i < SADC_UsedNCH; ++i) {
		int pmtID = Spid[i]; 
		double thr = actual_thresholds[i]; 
		h_sadc_at_sbit0.push_back(new TH1D(Form("h_sadc_at_sbit0_pmt_%d", i), Form("PMT %d Energy at Sbit=0;SADC Charge;Entries", pmtID), 100, 0, 1000));
		h_speaktime_at_sbit0.push_back(new TH1D(Form("h_speaktime_at_sbit0_pmt_%d", i), Form("PMT %d Timing at Sbit=0;SpeakTime [counts];Entries", pmtID), 1000, 0, 1000));
		h_sadc_at_sbit0.back()->SetUniqueID((UInt_t)thr);
		h_sadc_at_sbit0_2D.push_back(new TH2D(Form("h_sadc_at_sbit0_2D_pmt_%d", i), Form("PMT %d Energy vs Multiplicity (Sbit=0);Charge;Sbit Sum", pmtID), 100, 0, 1000, 19, -0.5, 18.5));
	}

	int pToYBin[9] = {4, 5, 6, 7, 9, 8, 3, 2, 1};
	TH1D *h_missing_panels = new TH1D("h_missing_panels", "Missing Events by Layer;Layer;Counts", 9, 0.5, 9.5);
	TH2D *h_pmt_dropout_cause = new TH2D("h_pmt_dropout_cause", "Analysis;Entries;Layer", 3, -0.5, 2.5, 9, 0.5, 9.5);
	h_pmt_dropout_cause->GetXaxis()->SetBinLabel(1, "Left Miss");
	h_pmt_dropout_cause->GetXaxis()->SetBinLabel(2, "Both Miss");
	h_pmt_dropout_cause->GetXaxis()->SetBinLabel(3, "Right Miss");

	const char* layer_labels[9] = {"L9 (19-08)", "L8 (07-10)", "L7 (12-22)", "L6 (27-38)", "L5 (24-09)", "L4 (30-15)", "L3 (05-04)", "L2 (03-01)", "L1 (18-02)"};
	for (int i = 1; i <= 9; ++i) {
		h_pmt_dropout_cause->GetYaxis()->SetBinLabel(i, layer_labels[i-1]);
		h_missing_panels->GetXaxis()->SetBinLabel(i, layer_labels[i-1]); 
	}

	TH1D *h_veto_rates = new TH1D("h_veto_rates", "", NUM_PANELS, 0.5, NUM_PANELS + 0.5);
	TH2D *h_coincidence = new TH2D("h_coincidence", "", NUM_PANELS, 0.5, NUM_PANELS + 0.5, NUM_PANELS, 0.5, NUM_PANELS + 0.5);

	double prev_tcbtrgTime = 0.0; 
	int tcbtrgCycle = 0;          
	double current_time_global = 0.0; 
	double TimeConst = 0;

	std::map<int, double> subrun_startMap;
	std::map<int, double> subrun_endMap;
	std::vector<double> MuonTime_pmts(30, 0.0);
	std::vector<double> MuonTime_panels(15, 0.0);
	std::vector<long long> veto_counts(15, 0);

	Long64_t NEntry = chain->GetEntries();

	for (Long64_t iEntry = 0; iEntry < NEntry; iEntry++) {
		if (iEntry % 1000 == 0) std::cout << Form("Processing VETO Data... %.1f %% \r", (double)iEntry/NEntry*100.0);
		std::cout.flush();


		chain->GetEntry(iEntry);
		int currentSubrunID = startSubrun + chain->GetTreeNumber();

		if(iEntry == 0) TimeConst -= current_time_global;
		if(tcbtrgTime < prev_tcbtrgTime){
			TimeConst += prev_tcbtrgTime;
			tcbtrgCycle++;
		}
		prev_tcbtrgTime = tcbtrgTime;
		current_time_global = tcbtrgTime + TimeConst;

		if (subrun_startMap.find(currentSubrunID) == subrun_startMap.end()) {
			subrun_startMap[currentSubrunID] = current_time_global;
		}
		subrun_endMap[currentSubrunID] = current_time_global;

		int fired_pmt_count = 0;
		double total_event_sadc_sum = 0.0;
		int last_fired_panel_id = -1;

		for (int ichS = 0; ichS < 30; ichS++) {
			if (Sbit[ichS] == 1) {
				fired_pmt_count++;
				total_event_sadc_sum += Sadc[ichS]; 
				h_sadc_pmts[ichS]->Fill(Sadc[ichS]);

				if (MuonTime_pmts[ichS] > 0) {
					h_pmt_dt[ichS]->Fill(current_time_global - MuonTime_pmts[ichS]);
				}
				MuonTime_pmts[ichS] = current_time_global;
			} else if(Sbit[ichS] == 0) {
				h_sadc_at_sbit0[ichS]->Fill(Sadc[ichS]);
				h_sadc_at_sbit0_2D[ichS]->Fill(Sadc[ichS], fired_pmt_count);
				h_speaktime_at_sbit0[ichS]->Fill(SpeakTime[ichS]);
			}
		}	
		h_total_sbit_sum->Fill(fired_pmt_count); 

		// 2) 15panel coincidence
		std::vector<int> fired_panels;
		for (int iPanel = 0; iPanel < 15; iPanel++) {
			int pmt_left  = 2 * iPanel;
			int pmt_right = 2 * iPanel + 1;

			// Left PMT && Right PMT -> real muon?
			if (Sbit[pmt_left] == 1 && Sbit[pmt_right] == 1) {
				fired_panels.push_back(iPanel);
				veto_counts[iPanel]++;
				last_fired_panel_id = iPanel + 1; 

				if (MuonTime_panels[iPanel] > 0) {
					h_veto_dt_panels[iPanel]->Fill(current_time_global - MuonTime_panels[iPanel]);
				}
				MuonTime_panels[iPanel] = current_time_global;

				double panel_adc_sum = Sadc[pmt_left] + Sadc[pmt_right];
				h_sadc_panels[iPanel]->Fill(panel_adc_sum); 
			}
		}

		if (fired_panels.size() > 1) {
			for (size_t i = 0; i < fired_panels.size(); ++i) {
				for (size_t j = i; j < fired_panels.size(); ++j) {
					h_coincidence->Fill(fired_panels[i] + 1, fired_panels[j] + 1);
					if (i != j) h_coincidence->Fill(fired_panels[j] + 1, fired_panels[i] + 1);
				}
			}
		}

		for (int p = 0; p < 9; ++p) { 
			if (std::find(fired_panels.begin(), fired_panels.end(), p) == fired_panels.end()) {
				double yPos = (double)pToYBin[p]; 
				h_missing_panels->Fill(yPos); 
				bool left_ok  = (Sbit[2*p] == 1);
				bool right_ok = (Sbit[2*p + 1] == 1);

				if (!left_ok && right_ok)       h_pmt_dropout_cause->Fill(0.0, yPos); 
				else if (!left_ok && !right_ok) h_pmt_dropout_cause->Fill(1.0, yPos); 
				else if (left_ok && !right_ok)  h_pmt_dropout_cause->Fill(2.0, yPos);
			}
		}

		ch0._event_num         = iEntry;
		ch0._subrun_id         = currentSubrunID;
		ch0._timestamp        = current_time_global;
		ch0._is_muon          = (last_fired_panel_id > 0); 
		ch0._veto_multiplicity = fired_pmt_count;
		ch0._fired_panel_id   = last_fired_panel_id;
		ch0._total_sadc_charge = total_event_sadc_sum;

		ch1._event_num         = iEntry;
		ch1._subrun_id         = currentSubrunID;
		ch1._timestamp        = current_time_global;
		ch1._is_muon          = (last_fired_panel_id > 0);
		ch1._veto_multiplicity = fired_pmt_count;
		ch1._fired_panel_id   = last_fired_panel_id;
		ch1._total_sadc_charge = total_event_sadc_sum;

		outTree->Fill(); 
	} 
	std::cout << std::endl;

	double total_live_time_sec = 0;
	for (auto const& [subID, startT] : subrun_startMap) total_live_time_sec += (subrun_endMap[subID] - startT) * 1.0e-9;
	if (total_live_time_sec > 0) {
		for (int i = 0; i < 15; ++i) {
			h_veto_rates->SetBinContent(i + 1, (double)veto_counts[i] / total_live_time_sec);
			h_veto_rates->SetBinError(i + 1, sqrt(veto_counts[i]) / total_live_time_sec);
		}
	}

	TTree *tLive = new TTree("T_LiveTime", "Live Time per Subrun");
	Int_t    lt_subrunID;
	Double_t lt_startTime;
	Double_t lt_endTime;
	Double_t lt_duration; 

	tLive->Branch("subrun_id", &lt_subrunID);
	tLive->Branch("start_time", &lt_startTime);
	tLive->Branch("end_time", &lt_endTime);
	tLive->Branch("duration_sec", &lt_duration);

	for (auto const& [subID, startT] : subrun_startMap) {
		lt_subrunID  = subID;
		lt_startTime = startT;
		lt_endTime   = subrun_endMap[subID];
		lt_duration  = (lt_endTime - lt_startTime) * 1.0e-9; 
		tLive->Fill();
	}

	fOut->cd();
	outTree->Write();
	tLive->Write();

	for (int i = 0; i < 15; ++i) { h_veto_dt_panels[i]->Write(); h_sadc_panels[i]->Write(); }
	for (int i = 0; i < 30; ++i) { h_sadc_pmts[i]->Write(); h_pmt_dt[i]->Write(); }
	h_pmt_dropout_cause->Write(); 
	h_missing_panels->Write();
	h_veto_rates->Write();
	h_coincidence->Write();
	h_total_sbit_sum->Write();
	for (int i=0; i<30; ++i) {
		h_sadc_at_sbit0[i]->Write();
		h_speaktime_at_sbit0[i]->Write();
		h_sadc_at_sbit0_2D[i]->Write();
	}
	fOut->Close();
	std::cout << "[SUCCESS] Cleaned Veto Step 1 ROOT File Generated seamlessly." << std::endl;
}

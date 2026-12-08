#include <TROOT.h>/*{{{*/
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#include <TLine.h>
#include <TStyle.h>
#include <TError.h>
#include <TString.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TMath.h>
#include <TDatime.h>
#include <ctime>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <string>

#include "src/helper_functions.cc"
#include "src/Format.cc"/*}}}*/
/*
// --- CONSTANTS --- {{{
constexpr double DT_NS = 2.0;
constexpr double DYNAMIC_RANGE = 2500.0;
constexpr double RESOLUTION = 4096.0;
constexpr double IMPEDANCE = 50.0;

constexpr int PEDESTAL_RANGE = 70;
constexpr int COOLDOWN_SAMPLES = 100;
constexpr int MIN_DT = 50;
constexpr int MAX_DT = 100;
constexpr double THRESHOLD_OFFSET = 300.0;
// --- END CONSTANTS --- }}}
*/
/*
// --- BRANCH SETUP --- {{{
void setbranch(TTree* t) {
	t->SetBranchAddress("TrgNum", &trgNumber);
	t->SetBranchAddress("EventType", &eventType);
	t->SetBranchAddress("TCBTRGTime", &tcbtrgTime);

	int nchFADCi = -99;
	t->SetBranchAddress("nCH_FADC", &nchFADCi);
	t->SetBranchAddress("F_PmtID", &Fpid);
	t->SetBranchAddress("F_THR", &Fthr);
	t->SetBranchAddress("F_Triggered", &Fbit);
	t->SetBranchAddress("F_WaveStartTime", &FstartTime);
	t->SetBranchAddress("F_Pedestal", &Fpedestal);
	t->SetBranchAddress("F_NDP", &Fndp);
	for (int ich = 0; ich < nchFADC; ich++) {
		if (FFwaveform[ich] == nullptr) {
			FFwaveform[ich] = new std::vector<unsigned short>;
		}
		t->SetBranchAddress(Form("F_Waveform_%d", ich), &FFwaveform[ich]);
	}

	int nchSADCi = -99;
	t->SetBranchAddress("nCH_SADC", &nchSADCi);
	t->SetBranchAddress("S_PmtID", &Spid);
	t->SetBranchAddress("S_THR", &Sthr);
	t->SetBranchAddress("S_Triggered", &Sbit);
	t->SetBranchAddress("S_WaveStartTime", &SstartTime);
	t->SetBranchAddress("S_PeakTime", &SpeakTime);
	t->SetBranchAddress("S_ADC", &Sadc);
}
// --- END BRANCH SETUP --- }}}

// --- ANALYSIS FUNCTIONS --- {{{
double GetPed(const std::vector<unsigned short>* wave) {
	if (!wave || wave->empty()) return 0.0;
	int range = std::min(PEDESTAL_RANGE, static_cast<int>(wave->size()));
	if (range == 0) return 0.0;
	double sum = 0.0;
	for (int i = 0; i < range; ++i) sum += wave->at(i);
	return sum / range;
}

bool GetSaturation(const std::vector<unsigned short>* wave) {
	if (!wave || wave->empty()) return false;
	for (const auto& adc : *wave) {
		if (adc >= RESOLUTION - 1) { // 4095 or 4096
			return true;
		}
	}
	return false;
}

double GetQsum(const std::vector<unsigned short>* wave, int start, int end, double pedestal) {
	if (!wave || wave->empty()) return 0.0;
	start = std::max(0, start);
	end = std::min(end, static_cast<int>(wave->size()));
	double integral = 0.0;
	for (int i = start; i < end; ++i) {
		double signal = wave->at(i) - pedestal;
		integral += signal;
	}
	return integral;
}

std::pair<double, int> GetMax(const std::vector<unsigned short>* wave, int start, int end, double pedestal) {
	if (!wave || wave->empty()) return { -1e9, start };
	start = std::max(0, start);
	end = std::min(end, static_cast<int>(wave->size()));
	double bestSignal = -1e9;
	int bestIndex = start;
	for (int i = start; i < end; ++i) {
		double signal = wave->at(i) - pedestal;
		if (signal > bestSignal) {
			bestSignal = signal;
			bestIndex = i;
		}
	}
	return { bestSignal, bestIndex };
}

std::pair<double, int> GetBinAbove(const std::vector<unsigned short>* wave, int startIndex, int endIndex, double pedestal, double threshold) {
	if (!wave || wave->empty()) return { -1.0, -1 };
	endIndex = std::min(endIndex, static_cast<int>(wave->size()));
	for (int i = startIndex; i < endIndex; ++i) {
		double signal = wave->at(i) - pedestal) : (pedestal - wave->at(i));
		if (signal > threshold) {
			return { static_cast<double>(wave->at(i)), i };
		}
	}
	return { -1.0, -1 };
}

bool GetNoiseCut(const std::vector<unsigned short>* wave, double pedestal, double threshold) {
	if (!wave || wave->empty()) return false;
	int nPeaks = 0;
	bool overThr = false;
	double thr = pedestal + threshold + THRESHOLD_OFFSET;
	int lastPeakIndex = -COOLDOWN_SAMPLES;
	bool firstPeakDetected = false;
	for (size_t i = 0; i < wave->size(); i++) {
		if (wave->at(i) > thr && !overThr) {
			int dt = (int)i - lastPeakIndex;
			if (firstPeakDetected) break;
			if (dt >= MIN_DT && dt <= MAX_DT) {
				nPeaks++;
				lastPeakIndex = i;
				firstPeakDetected = true;
			}
			overThr = true;
		} else if (wave->at(i) <= thr) {
			overThr = false;
		}
	}
	return nPeaks > 1;
}
// --- END ANALYSIS FUNCTIONS --- }}}
*/

//////////////////////////////////////////////////////////
//                         MAIN                         //
//////////////////////////////////////////////////////////
void prod_NormalRun_v3(int run) { // 
	std::cout << "====================================================\n";
	std::cout << "              Analysis Code (2025/08/26)            \n";
	std::cout << "====================================================\n";

	// --- SETUP --- {{{
	bool DEBUG_MODE = true;
	char run_str[1000];
	sprintf(run_str, "%06d", run);

	TString dirPath = Form("/store/cpnr-data/RENE/Data/Data/RAW/%s/PRD", run_str);

	TSystemDirectory dir("prddir", dirPath);
	TList* files = dir.GetListOfFiles();
	std::vector<TString> prdFiles;
	if (files) {
		TSystemFile* sf;
		TIter next(files);
		while ((sf = (TSystemFile*)next())) {
			TString name = sf->GetName();
			if (!sf->IsDirectory()	&& name.BeginsWith(Form("PRD_%s.", run_str))
					&& name.EndsWith(".root"))
			{
				prdFiles.push_back(name);
			}
		}
	}

	std::sort(prdFiles.begin(), prdFiles.end());

	int NumberOfReadTree = 10000;

	int nFiles = prdFiles.size();
	int startIndex_file = std::max(0, nFiles - NumberOfReadTree);
	int MaxRead = std::min(nFiles,NumberOfReadTree);

	std::cout << "[INFO] Total Tree : " << nFiles << std::endl;
	std::cout << "[INFO] Read Tree : " << MaxRead << std::endl;

	TChain* chain = new TChain("Event");
	for (int i = startIndex_file; i < nFiles; ++i) {
		TString fullpath = dirPath + "/" + prdFiles[i];
		chain->Add(fullpath);
	}

	if (chain->GetEntries() == 0) {
		std::cerr << "Error: No ROOT files found or TChain is empty for run " << run_str << std::endl;
		return;
	}

	setbranch(chain);
	int NEntry = chain->GetEntries();
	int scale = 1;
	chain->GetEntry(0);
	const int TimeWindow = Fndp[0];

	chain->GetEntry(0); double StartRunTime = tcbtrgTime;
	chain->GetEntry(NEntry-1); double EndRunTime = tcbtrgTime;
	double LiveTime_Total = (EndRunTime - StartRunTime) / 1e9;

	int nSubRuns = chain->GetNtrees();
	int targetSubrunIdx = (nSubRuns > NumberOfReadTree ? nSubRuns - NumberOfReadTree : 0);
	Long64_t startEntry = 0;
	for (Long64_t i = 0; i < NEntry; ++i) {
		Int_t treeIdx = chain->LoadTree(i);
		if (treeIdx == targetSubrunIdx) {
			startEntry = i;
			break;
		}
	}

	constexpr int FADC_UsedNCH = 2;
	constexpr int SADC_UsedNCH = 30;
	std::vector<int> FADC_CH;
	FADC_CH.reserve(FADC_UsedNCH);
	for (int ich = 0; ich < FADC_UsedNCH; ich++) FADC_CH.push_back(ich);

	double Gain = 0.7; // Default gain
	std::ifstream file("run.dat");
	int dat_Run; double dat_Gain;
	if(file.is_open()) {
		while (file >> dat_Run >> dat_Gain) {
			if (dat_Run == run) {
				Gain = dat_Gain;
				break;
			}
		}
		file.close();
	} else {
		std::cerr << "Warning: Could not open run.dat. Using default gain." << std::endl;
	}
	const double ConvertChargeToNPE = 1.6 * Gain;

	std::cout << "[INFO] Run Number: " << run << std::endl;
	std::cout << "[INFO] Entry: " << NEntry <<" (scale: " << scale << ", " << NEntry / scale << ")" << std::endl;
	std::cout << "[INFO] Time Window: " << TimeWindow * DT_NS << " ns (" << TimeWindow << " samples)" << std::endl;
	std::cout << "[INFO] Gain: " << Gain << "E+07" << std::endl;

	std::string fOutName = Form("/users/cpnr/ojk/analysis/Data/Qsum_run_%s.root", run_str);
	TFile *fOut = new TFile(fOutName.c_str(), "RECREATE");
	std::cout << "[INFO] Output file: " << fOutName << std::endl;
	std::cout << "====================================================\n";
	// --- END SETUP --- }}}

	// --- TTREE & HISTOGRAMS SETUP --- {{{
	TTree *tree = new TTree("T_RunInfo", "Run Information");
	int TotalEntry = (NEntry - startEntry) / scale;
	double LiveTime = 0.0;
	double FThr = 0.0;
	double Rate = 0.0;
	double cut_after_Rate = 0.0;
	int trigger_CH0 = 0;
	int trigger_CH1 = 0;
	int trigger_Total = 0;
	int count_after_veto = 0;
	int count_after_saturation = 0;
	double Rate_veto_cut = 0.0;
	double Rate_saturation_cut = 0.0;
	double Rate_saturation_cut_from_total = 0.0;

	tree->Branch("TotalEntry", &TotalEntry, "TotalEntry/I");
	tree->Branch("scale", &scale, "scale/I");
	tree->Branch("LiveTime", &LiveTime, "LiveTime/D");
	tree->Branch("FThr", &FThr, "FThr/D");
	tree->Branch("Rate", &Rate, "Rate/D");
	tree->Branch("cut_after_Rate", &cut_after_Rate, "cut_after_Rate/D");
	tree->Branch("trigger_CH0", &trigger_CH0, "trigger_CH0/I");
	tree->Branch("trigger_CH1", &trigger_CH1, "trigger_CH1/I");
	tree->Branch("trigger_Total", &trigger_Total, "trigger_Total/I");
	tree->Branch("count_after_veto", &count_after_veto, "count_after_veto/I");
	tree->Branch("count_after_saturation", &count_after_saturation, "count_after_saturation/I");
	tree->Branch("Rate_veto_cut", &Rate_veto_cut, "Rate_veto_cut/D");
	tree->Branch("Rate_saturation_cut", &Rate_saturation_cut, "Rate_saturation_cut/D");

	// Histograms
	std::vector<std::vector<double>> avgWave(FADC_UsedNCH, std::vector<double>(TimeWindow, 0.0));
	std::vector<int> countAvg(FADC_UsedNCH, 0);

	std::vector<TH1D*> FADC_HPed(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HPedDev(FADC_UsedNCH,nullptr);
	std::vector<TH2D*> FADC_HPed_vs_Dev(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HPed_ES(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HPedDev_ES(FADC_UsedNCH,nullptr);
	std::vector<TH2D*> FADC_HPed_vs_Dev_ES(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HWave(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HMax(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HTime(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HQsum(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_Hadc(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HMax_All(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HTime_All(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_HQsum_All(FADC_UsedNCH,nullptr);
	std::vector<TH1D*> FADC_Hadc_All(FADC_UsedNCH,nullptr);

	TH1D *FADC_TotHQsum = new TH1D("FADC_TotHQsum", Form("%s - Charge", run_str), 550, -50, 20000);
	TH1D *FADC_TotHadc = new TH1D("FADC_TotHadc", Form("%s - ADC", run_str), 550, -5100, 1000000);
	TH1D *FADC_TotHQsum_All = new TH1D("FADC_TotHQsum_All", Form("%s - Charge", run_str), 550, -50, 20000);
	TH1D *FADC_TotHadc_All = new TH1D("FADC_TotHadc_All", Form("%s - ADC", run_str), 550, -500, 1000000);

	for (int ich: FADC_CH) {
		std::string pmtName = (ich == 0) ? "PMT A" : "PMT B";
		FADC_HPed[ich] = new TH1D(Form("FADC_HPed_ch%d", ich),
				Form("%s, %s - Pedestal", pmtName.c_str(), run_str), 500, 0, 2000);
		FADC_HPedDev[ich] = new TH1D(Form("FADC_HPedDev_ch%d", ich), 
				Form("%s, %s - Ped deviation", pmtName.c_str(), run_str), 300, -200, 1000);
		FADC_HPed_vs_Dev[ich] = new TH2D(Form("FADC_HPed_vs_Dev_ch%d", ich), 
				Form("%s, %s - Ped deviation 2D", pmtName.c_str(), run_str), 500, 0, 2000, 300, -200, 1000 );
		FADC_HPed_ES[ich] = new TH1D(Form("FADC_HPed_ES_ch%d", ich),
				Form("%s, %s - Pedestal", pmtName.c_str(), run_str), 500, 0, 2000);
		FADC_HPedDev_ES[ich] = new TH1D(Form("FADC_HPedDev_ES_ch%d", ich), 
				Form("%s, %s - Ped deviation", pmtName.c_str(), run_str), 300, -200, 1000);
		FADC_HPed_vs_Dev_ES[ich] = new TH2D(Form("FADC_HPed_vs_Dev_ES_ch%d", ich), 
				Form("%s, %s - Ped deviation 2D", pmtName.c_str(), run_str), 500, 0, 2000, 300, -200, 1000 );
		FADC_HWave[ich] = new TH1D(Form("FADC_HWave_ch%d", ich),
				Form("%s, %s - Average Waveform", pmtName.c_str(), run_str), TimeWindow, 0, TimeWindow);
		FADC_HMax[ich] = new TH1D(Form("FADC_HMax_ch%d", ich),
				Form("%s, %s - Pulse", pmtName.c_str(), run_str), 4096, 0, 4096);
		FADC_HTime[ich] = new TH1D(Form("FADC_HTime_ch%d", ich),
				Form("%s, %s - Time", pmtName.c_str(), run_str), TimeWindow, 0, TimeWindow);
		FADC_HQsum[ich] = new TH1D(Form("FADC_HQsum_ch%d", ich),
				Form("%s, %s - Charge", pmtName.c_str(), run_str), 5050, -50, 5000);
		FADC_Hadc[ich] = new TH1D(Form("FADC_Hadc_ch%d", ich),
				Form("%s, %s - ADC", pmtName.c_str(), run_str), 250500, -500, 250000);
		FADC_HMax_All[ich] = new TH1D(Form("FADC_HMax_All_ch%d", ich),
				Form("%s, %s - Pulse", pmtName.c_str(), run_str), 4096, 0, 4096);
		FADC_HTime_All[ich] = new TH1D(Form("FADC_HTime_All_ch%d", ich),
				Form("%s, %s - Time", pmtName.c_str(), run_str), TimeWindow, 0, TimeWindow);
		FADC_HQsum_All[ich] = new TH1D(Form("FADC_HQsum_All_ch%d", ich),
				Form("%s, %s - Charge", pmtName.c_str(), run_str), 10050, -50, 10000);
		FADC_Hadc_All[ich] = new TH1D(Form("FADC_Hadc_All_ch%d", ich),
				Form("%s, %s - ADC", pmtName.c_str(), run_str), 500500, -500, 500000);
	}
	// --- END TTREE & HISTOGRAMS SETUP --- }}}


	// --- PARAMETER INITIALIZE for LOOP --- 
	double MuonTimingCut = 150.0;
	double MuonTime = 0.0;
	double usec_to_ns = 1e3;
	// --- END PARAMETER INITIALIZE for LOOP ---

	// ************************************************************
	// ******************** SINGLE EVENT LOOP *********************
	// ************************************************************
	for (int iEntry = 0; iEntry < NEntry; iEntry++){
		//for (int iEntry = startEntry; iEntry < NEntry; ++iEntry) {

		if (DEBUG_MODE == true && (iEntry > startEntry) && ((iEntry - startEntry) % 1000) == 0) {
			double percent = ((iEntry - startEntry) * 100.0) / (NEntry - startEntry);
			std::cout << Form("\033[01;32m[Progress] %.2f %% (%lld/%lld)\033[0m\r", percent, iEntry - startEntry, NEntry - startEntry);
			std::cout.flush();
		}

		initializing();
		chain->GetEntry(iEntry);

		tcbtrgTime = tcbtrgTime + TimeConst * tcbtrgCycle;
		if( tcbtrgTime < prev_tcbtrgTime ){
			tcbtrgTime = tcbtrgTime + TimeConst;
			tcbtrgCycle++;
		}
		prev_tcbtrgTime = tcbtrgTime;
		LiveTime = tcbtrgTime * 1e-9;
		if (iEntry == NEntry - 1) std::cout << std::fixed << "\n[INFO] Analysis LiveTime: " << LiveTime;

		// --- VETO TAGGING LOGIC ---
		bool isVetoedEvent = false;
		if (MuonTime > 0 && (tcbtrgTime - MuonTime <= MuonTimingCut * usec_to_ns)) {
			isVetoedEvent = true;
		}

		bool hasVETO = false;
		std::vector<int> SADC_Count(SADC_UsedNCH / 2, 0);
		for (int ichS = 0; ichS < SADC_UsedNCH; ichS++) {
			if (Sbit[ichS] == 1) {
				SADC_Count[ichS / 2]++;
			}
		}
		for (int count : SADC_Count) {
			if (count == 2) {
				hasVETO = true;
				break;
			}
		}
		if (hasVETO) {
			MuonTime = tcbtrgTime;
			isVetoedEvent = true;
		}
		// --- END VETO TAGGING ---

		// --- FADC CHANNEL LOOP (SINGLE PASS) ---
		double totQsum_All = 0, totADC_All = 0;
		double totQsum_ES = 0, totADC_ES = 0;
		bool isSaturated_event = false;

		for (int ich : FADC_CH) {
			if (Fbit[ich] == 0 || !FFwaveform[ich]) continue;

			double pedestal = GetPed(FFwaveform[ich]);
			double threshold = static_cast<double>(Fthr[ich]);
			auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ich], 0, TimeWindow, pedestal, threshold);

			if (thrTime < 0) continue;

			int startIndex = thrTime - 10;
			int endIndex = thrTime + 240;

			auto [maxADC, maxTime] = GetMax(FFwaveform[ich], startIndex, endIndex, pedestal);
			double integral = GetQsum(FFwaveform[ich], startIndex, endIndex, pedestal);
			double charge = (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE);
			double eachQsum = charge / ConvertChargeToNPE;

			bool isSaturated_channel = GetSaturation(FFwaveform[ich]);
			if (isSaturated_channel) isSaturated_event = true;
			bool hasNoise = GetNoiseCut(FFwaveform[ich], Fpedestal[ich], Fthr[ich]);

			bool isCleanChannel = !isVetoedEvent && !isSaturated_channel;// && !hasNoise;

			FADC_HPed[ich]->Fill(pedestal);
			FADC_HMax_All[ich]->Fill(maxADC);
			FADC_HTime_All[ich]->Fill(thrTime);
			if (eachQsum > 0) FADC_HQsum_All[ich]->Fill(eachQsum);
			if (integral > 0) FADC_Hadc_All[ich]->Fill(integral);
			totQsum_All += eachQsum;
			totADC_All += integral;

			if (isCleanChannel) {
				FADC_HPed_ES[ich]->Fill(pedestal);
				FADC_HMax[ich]->Fill(maxADC);
				FADC_HTime[ich]->Fill(thrTime);
				if (eachQsum > 0) FADC_HQsum[ich]->Fill(eachQsum);
				if (integral > 0) FADC_Hadc[ich]->Fill(integral);

				totQsum_ES += eachQsum;
				totADC_ES += integral;

				for (int i = 0; i < TimeWindow; i++) avgWave[ich][i] += FFwaveform[ich]->at(i);
				countAvg[ich]++;
			}
		} // --- END FADC CHANNEL LOOP ---

		if (isVetoedEvent) {
			count_after_veto++;
		}
		if (isSaturated_event) {
			count_after_saturation++;
		}

		if (!isVetoedEvent && !isSaturated_event) {
			bool trig_ch0 = (Fbit[0] == 1);
			bool trig_ch1 = (Fbit[1] == 1);
			if(trig_ch0) trigger_CH0++;
			if(trig_ch1) trigger_CH1++;
			if(trig_ch0 && trig_ch1) trigger_Total++;
		}

		if (totQsum_All > 0) FADC_TotHQsum_All->Fill(totQsum_All);
		if (totADC_All > 0) FADC_TotHadc_All->Fill(totADC_All);
		if (totQsum_ES > 0) FADC_TotHQsum->Fill(totQsum_ES);
		if (totADC_ES > 0) FADC_TotHadc->Fill(totADC_ES);

	} // ******************* END OF EVENT LOOP ********************
	  // --- POST-PROCESSING & DRAWING --- 

	double analyzed_entries = NEntry - startEntry;
	if (analyzed_entries > 0) {
		double passed_veto_cut = analyzed_entries - count_after_veto;
		Rate_veto_cut = (double)count_after_veto / analyzed_entries * 100.0;
		// Saturation cut ==> after VETO cut 
		Rate_saturation_cut = (passed_veto_cut > 0) ? (double)count_after_saturation / passed_veto_cut * 100.0 : 0.0;
		Rate_saturation_cut_from_total = (analyzed_entries > 0) ? (double)count_after_saturation / analyzed_entries * 100.0 : 0.0;

		Rate = analyzed_entries / LiveTime;
		cut_after_Rate = (double)trigger_Total / LiveTime;  // Final rate , all events cut 
		double reduction_rate_percent = (Rate > 0) ? ((Rate - cut_after_Rate) / Rate) * 100.0 : 0.0;
		double final_survival_rate_percent = (double)trigger_Total / analyzed_entries * 100.0;

		std::cout << "---------------------------- RESULT ------------------------------" << std::endl;
		std::cout << Form(" 1. Total Analyzed Events       : %.0f", analyzed_entries) << std::endl;
		std::cout << "------------------------------------------------------------------" << std::endl;
		std::cout << Form(" [-] VETO Cut Applied           : %d events cut (%.2f %%)", count_after_veto, Rate_veto_cut) << std::endl;
		std::cout << Form(" ==> Survived VETO Cut          : %.0f events", passed_veto_cut) << std::endl;
		std::cout << "------------------------------------------------------------------" << std::endl;
		std::cout << Form(" [-] Saturation Cut Applied     : %d events cut (%.2f %% of survivors)", count_after_saturation, Rate_saturation_cut) << std::endl;
		std::cout << Form("     (vs. Total Analyzed)      : %.2f %%", Rate_saturation_cut_from_total) << std::endl;
		std::cout << Form("     (vs. VETO Survivors)      : %.2f %%", Rate_saturation_cut) << std::endl;
		std::cout << "------------------------------------------------------------------" << std::endl;
		std::cout << Form(" ==>  Final Clean Coincidence    : %d events", trigger_Total) << std::endl;
		std::cout << Form("     (Final Survival Rate        : %.2f %%)", final_survival_rate_percent) << std::endl;
		std::cout << "------------------------------------------------------------------" << std::endl;
		std::cout << Form(" All Event Rate               : %.2f [Hz]", Rate) << std::endl;
		std::cout << Form(" Final Clean Event Rate       : %.2f [Hz]", cut_after_Rate) << std::endl;
		std::cout << Form(" (Reduction Rate              : %.2f %%)", reduction_rate_percent) << std::endl; 
		std::cout << Form(" LiveTime for Analysis        : %.2f [s]", LiveTime) << std::endl;
		std::cout << Form(" LiveTime for Total Run       : %.2f [s]", LiveTime_Total) << std::endl;
		std::cout << "------------------------------------------------------------------" << std::endl;
	}

	tree->Fill(); 

	for (int ich : FADC_CH) {/*{{{*/
		if (countAvg[ich] > 0) {
			for (size_t i = 0; i < avgWave[ich].size(); i++) {
				avgWave[ich][i] /= countAvg[ich];
			}
		}
	}

	for (int ich : FADC_CH) {
		if (FADC_HPed[ich]->GetEntries() > 0) {
			double meanPedestal = FADC_HPed[ich]->GetMean();
			for (int i = 1; i <= FADC_HPed[ich]->GetNbinsX(); ++i) {
				double binCenter = FADC_HPed[ich]->GetXaxis()->GetBinCenter(i);
				double binContent = FADC_HPed[ich]->GetBinContent(i);
				if (binContent > 0) {
					double deviation = binCenter - meanPedestal;
					FADC_HPedDev[ich]->Fill(deviation, binContent);
					FADC_HPed_vs_Dev[ich]->Fill(binCenter, deviation, binContent);
				}
			}
		}
		if (FADC_HPed_ES[ich]->GetEntries() > 0) {
			double meanPedestal_ES = FADC_HPed_ES[ich]->GetMean();
			for (int i = 1; i <= FADC_HPed_ES[ich]->GetNbinsX(); ++i) {
				double binCenter_ES = FADC_HPed_ES[ich]->GetXaxis()->GetBinCenter(i);
				double binContent_ES = FADC_HPed_ES[ich]->GetBinContent(i);
				if (binContent_ES > 0) {
					double deviation_ES = binCenter_ES - meanPedestal_ES;
					FADC_HPedDev_ES[ich]->Fill(deviation_ES, binContent_ES);
					FADC_HPed_vs_Dev_ES[ich]->Fill(binCenter_ES, deviation_ES, binContent_ES);
				}
			}
		}
	}
	/*}}}*/
	gStyle->SetStatFont(132);
	gStyle->SetStatFontSize(0.03);
	gStyle->SetTitleFont(132, "T");
	gStyle->SetTitleSize(0.05, "T");

	// Canvas 0
	TCanvas *FADC_Canvas0 = new TCanvas( "FADC_c0", Form( "PedInform FADC Run: %s", run_str ), 1600, 1200 );
	FADC_Canvas0->Divide( 3, FADC_CH.size() );

	for ( size_t idx = 0; idx < FADC_CH.size(); ++idx ) {
		int ich = FADC_CH[idx];
		int padIndex = 3 * idx + 1;

		if (FADC_HPed[ich]->GetEntries() == 0) continue;
		if (FADC_HPed_ES[ich]->GetEntries() == 0) continue;

		double meanPedestal = FADC_HPed[ich]->GetMean();
		double meanPedestal_ES = FADC_HPed_ES[ich]->GetMean();

		FADC_Canvas0->cd(padIndex);
		gPad->SetLeftMargin(0.15);
		gPad->SetLogy();

		hist_label_format(FADC_HPed[ich]);
		FADC_HPed[ich]->Draw("HIST");

		FADC_HPed_ES[ich]->SetLineColor(kRed);
		FADC_HPed_ES[ich]->SetFillColor(kRed);
		FADC_HPed_ES[ich]->SetFillStyle(3004);
		FADC_HPed_ES[ich]->Draw("HIST same");

		TLegend *leg = new TLegend(0.6, 0.7, 0.9, 0.9);
		leg->SetFillStyle(0);
		leg->SetBorderSize(0);
		leg->SetTextFont(132);
		leg->SetTextSize(0.04);
		leg->AddEntry(FADC_HPed[ich], Form("Total (Mean: %.2f)", meanPedestal), "l");
		leg->AddEntry(FADC_HPed_ES[ich], Form("Selected (Mean: %.2f)", meanPedestal_ES), "lf");
		leg->Draw("same");

		FADC_Canvas0->cd(padIndex+1);
		gPad->SetLeftMargin(0.15);
		gPad->SetLogy();

		hist_label_format(FADC_HPedDev[ich]);

		FADC_HPedDev[ich]->Draw("HIST");

		FADC_HPedDev_ES[ich]->SetLineColor(kRed);
		FADC_HPedDev_ES[ich]->SetFillColor(kRed);
		FADC_HPedDev_ES[ich]->SetFillStyle(3004);
		FADC_HPedDev_ES[ich]->Draw("HIST same");

		TLegend *leg_dev = new TLegend(0.7, 0.7, 0.9, 0.9);
		leg_dev->SetFillStyle(0);
		leg_dev->SetBorderSize(0);
		leg_dev->SetTextFont(132);
		leg_dev->SetTextSize(0.04);
		leg_dev->AddEntry(FADC_HPedDev[ich], "Total", "l");
		leg_dev->AddEntry(FADC_HPedDev_ES[ich], "Selected", "lf");
		leg_dev->Draw("same");

		FADC_Canvas0->cd(padIndex+2);
		gPad->SetLogz();
		gPad->SetLeftMargin(0.15);
		hist2d_label_format(FADC_HPed_vs_Dev[ich]);
		FADC_HPed_vs_Dev[ich]->GetXaxis()->SetRangeUser(100,500);
		FADC_HPed_vs_Dev[ich]->GetYaxis()->SetRangeUser(-50,50);
		FADC_HPed_vs_Dev[ich]->Draw("COLZ");

		FADC_HPed_vs_Dev_ES[ich]->SetMarkerColor(kRed);
		FADC_HPed_vs_Dev_ES[ich]->SetMarkerStyle(20);
		FADC_HPed_vs_Dev_ES[ich]->SetMarkerSize(0.3);
		FADC_HPed_vs_Dev_ES[ich]->Draw("CONTZ same");
	}

	// Canvas 1
	TCanvas *FADC_Canvas1 = new TCanvas("FADC_c1", Form("Each PMT FADC Run: %s", run_str), 2400, 1200);
	FADC_Canvas1->Divide( 5, FADC_CH.size() );

	for (size_t idx = 0; idx < FADC_CH.size(); ++idx) {
		int ich = FADC_CH[idx];
		int padIndex = 5 * idx + 1;

		FADC_Canvas1->cd(padIndex);
		if (countAvg[ich] > 0) {
			for (int i = 0; i < TimeWindow; i++) FADC_HWave[ich]->SetBinContent(i + 1, avgWave[ich][i]);
			FADC_HWave[ich]->Draw("HIST");
		}
		gStyle->SetOptStat(0);
		gPad->SetGrid();
		hist_label_format(FADC_HWave[ich]);

		FADC_Canvas1->cd(padIndex+1);
		gPad->SetLogy();
		hist_label_format(FADC_HMax_All[ich]);
		FADC_HMax_All[ich]->Draw("HIST");

		FADC_HMax[ich]->SetLineColor(kRed);
		FADC_HMax[ich]->Draw("HIST same");

		FADC_Canvas1->cd(padIndex + 2);
		gStyle->SetOptStat("emrou");
		hist_label_format(FADC_HTime_All[ich]);
		FADC_HTime_All[ich]->Draw("HIST");

		FADC_HTime[ich]->SetLineColor(kRed);
		FADC_HTime[ich]->Draw("HIST same");

		FADC_Canvas1->cd(padIndex + 3);
		gStyle->SetOptStat("emrou");
		hist_label_format(FADC_Hadc_All[ich]);
		FADC_Hadc_All[ich]->Draw("HIST");

		FADC_Hadc[ich]->SetLineColor(kRed);
		FADC_Hadc[ich]->Draw("HIST same");

		FADC_Canvas1->cd(padIndex + 4);
		gStyle->SetOptStat("emrou");
		hist_label_format(FADC_HQsum_All[ich]);
		FADC_HQsum_All[ich]->Draw("HIST");

		FADC_HQsum[ich]->SetLineColor(kRed);
		FADC_HQsum[ich]->Draw("HIST same");
	}

	// Canvas 2
	TCanvas *FADC_Canvas2 = new TCanvas("FADC_c2", Form("TotalInform FADC Run: %s", run_str), 1600, 1200);
	FADC_Canvas2->Divide(2, 1);

	FADC_Canvas2->cd(1);
	gStyle->SetOptStat("emrou");
	hist_label_format(FADC_TotHadc_All);
	FADC_TotHadc_All->Draw("HIST");

	FADC_TotHadc->SetLineColor(kRed);
	FADC_TotHadc->Draw("HIST same");

	FADC_Canvas2->cd(2);
	gStyle->SetOptStat("emrou");
	hist_label_format(FADC_TotHQsum_All);
	FADC_TotHQsum_All->Draw("HIST");

	FADC_TotHQsum->SetLineColor(kRed);
	FADC_TotHQsum->Draw("HIST same");

	auto writeIfNotNull = [](auto* obj) { if (obj) obj->Write(); };

	fOut->cd();
	tree->Write();

	for (auto* hist : FADC_HPed)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HPedDev)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HPed_vs_Dev)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HPed_ES)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HPedDev_ES)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HPed_vs_Dev_ES) 
		writeIfNotNull(hist);
	for (auto* hist : FADC_HWave)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HMax_All)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HTime_All)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HQsum_All)
		writeIfNotNull(hist);
	for (auto* hist : FADC_Hadc_All)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HMax)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HTime)
		writeIfNotNull(hist);
	for (auto* hist : FADC_HQsum)
		writeIfNotNull(hist);
	for (auto* hist : FADC_Hadc)
		writeIfNotNull(hist);

	FADC_TotHQsum->Write();
	FADC_TotHadc->Write();
	FADC_TotHQsum_All->Write();
	FADC_TotHadc_All->Write();

	FADC_Canvas0->Write();
	FADC_Canvas1->Write();
	FADC_Canvas2->Write();

	FADC_Canvas0->SaveAs(Form("/users/cpnr/ojk/analysis/image/FADC0_Ped%s.png", run_str));
	FADC_Canvas1->SaveAs(Form("/users/cpnr/ojk/analysis/image/FADC1_Qsum%s.png", run_str));
	FADC_Canvas2->SaveAs(Form("/users/cpnr/ojk/analysis/image/FADC2_TotQsum%s.png", run_str));
	// --- END POST-PROCESSING & DRAWING ---

	fOut->Close();
	std::cout << "\n--------------- ANALYSIS END ---------------" << std::endl;
	}

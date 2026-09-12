#include "TMath.h"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#include "variables_for_production.hh"
#pragma GCC diagnostic pop

// --- CONSTANTS --- 
constexpr double DT_NS = 2.0;
constexpr double DYNAMIC_RANGE = 2500.0;
constexpr double RESOLUTION = 4096.0;
constexpr double IMPEDANCE = 50.0;

constexpr int PEDESTAL_RANGE = 100;
constexpr int COOLDOWN_SAMPLES = 100;
constexpr int MIN_DT = 50;
constexpr int MAX_DT = 100;
constexpr double THRESHOLD_OFFSET = 300.0;

constexpr int SADC_UsedNCH = 30;
constexpr int NUM_PANELS = SADC_UsedNCH / 2;
// --- END CONSTANTS --- 

struct PedStats {
	double mean;
	double std_dev;
	double slope;
	double range;
};

// --- BRANCH SETUP --- 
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
// --- END BRANCH SETUP --- 

// --- ANALYSIS FUNCTIONS --- 

double GetPed(const std::vector<unsigned short>* wave, int start = 0, int end = PEDESTAL_RANGE) {
	int startIdx = start;
	int range = std::min(end, static_cast<int>(wave->size()));

	if (range <= startIdx) return 0.0; 

	double sum = 0.0;
	for (int i = startIdx; i < range; ++i) {
		sum += wave->at(i);
	}

	int nSamples = range - startIdx;
	return sum / static_cast<double>(nSamples);
}

double GetPedStdDev(const std::vector<unsigned short>* wave) {
	int startIdx = 30;
	int endIdx = std::min(PEDESTAL_RANGE, static_cast<int>(wave->size()));

	if (endIdx <= startIdx) return 0.0;

	return TMath::StdDev(wave->begin() + startIdx, wave->begin() + endIdx);
}

bool GetSaturation(const std::vector<unsigned short>* wave) {
	constexpr double RESOLUTION = 4096.0;
	if (!wave || wave->empty()) return false;
	for (const auto& adc : *wave) {
		if (adc >= RESOLUTION - 1) return true;
	}
	return false;
}

double GetQsum(const std::vector<unsigned short>* wave, int start, int end, double pedestal) {
	if (!wave || wave->empty()) return 0.0;
	start = std::max(0, start);
	end = std::min(end, static_cast<int>(wave->size()));

	double integral = 0.0;

	for (int i = start; i < end; ++i) {
		integral += wave->at(i) - pedestal;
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
		double signal = wave->at(i) - pedestal;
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
// --- END ANALYSIS FUNCTIONS ---

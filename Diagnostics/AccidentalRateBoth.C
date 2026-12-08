// AccidentalRateBoth.C
// Same rate-product accidental estimate as AccidentalRate.C, but loads
// Step2 ONCE and computes both channels (n-Gd, n-H) from the same
// in-memory singles list -- avoids reading the same tens-of-millions of
// events from disk twice (see AccidentalRate.C for the single-channel,
// slower version).
//
// Usage:  root -l -b -q 'AccidentalRateBoth.C+(4221)'

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include <iostream>
#include <vector>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static double getLiveTimeSec(const char* run_str) {
	TString f1name = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
	TFile *f1 = TFile::Open(f1name);
	if (!f1 || f1->IsZombie()) { std::cout << "[WARN] step1 missing\n"; return -1; }
	TTree *tL = (TTree*)f1->Get("T_LiveTime");
	if (!tL) { f1->Close(); return -1; }
	Double_t dur; tL->SetBranchAddress("duration_sec", &dur);
	double total = 0;
	for (Long64_t i = 0; i < tL->GetEntries(); i++) { tL->GetEntry(i); total += dur; }
	f1->Close();
	return total;
}

static void reportChannel(Channel ch, const std::vector<S1S2_Candidate>& singles,
        const char* run_str, double Tlive, TString dir) {
	SetChannel(ch);
	TString tag = ChannelTag(ch);

	Long64_t nP = 0, nD = 0;
	for (const auto& e : singles) {
		double pe = e._pe_sum;
		if (pe >= S1_MIN_NPE && pe <= S1_MAX_NPE) nP++;
		if (pe >= S2_MIN_NPE && pe <= S2_MAX_NPE) nD++;
	}

	double dT_win_sec = (DT_MAX_US - DT_MIN_US) * 1e-6;
	double Rp = nP / Tlive, Rd = nD / Tlive;
	double Nacc_pred = Rp * Rd * dT_win_sec * Tlive;

	Long64_t nAcc_off = -1, nClean = -1;
	TString f4name = Form("%sStep3/step4_Run%s%s.root", dir.Data(), run_str, tag.Data());
	TFile *f4 = TFile::Open(f4name);
	if (f4 && !f4->IsZombie()) {
		TTree *tA = (TTree*)f4->Get("T_IBD_Acci");
		TTree *tC = (TTree*)f4->Get("T_IBD");
		if (tA) nAcc_off = tA->GetEntries();
		if (tC) nClean   = tC->GetEntries();
		f4->Close();
	}

	std::cout << "\n=====================================================\n";
	std::cout << "  Accidental Rate (rate-product)  |  Run " << run_str << "  " << tag.Data() << "\n";
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  S1 window        : %.2f - %.2f MeV\n", S1_E_MIN_MEV, S1_E_MAX_MEV);
	std::cout << Form("  S2 window        : %.2f - %.2f MeV\n", S2_E_MIN_MEV, S2_E_MAX_MEV);
	std::cout << Form("  Coincidence dT   : %.0f us\n", DT_MAX_US - DT_MIN_US);
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  N_prompt singles : %lld   (R_p = %.3f Hz)\n", nP, Rp);
	std::cout << Form("  N_delayed singles: %lld   (R_d = %.3f Hz)\n", nD, Rd);
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  N_acc (predicted) : %.1f\n", Nacc_pred);
	if (nAcc_off >= 0)
		std::cout << Form("  N_acc (off-window): %lld\n", nAcc_off);
	if (nAcc_off > 0)
		std::cout << Form("  ratio pred/off    : %.2f\n", Nacc_pred / nAcc_off);
	if (nClean >= 0)
		std::cout << Form("  N_clean (T_IBD)   : %lld   -> acc/clean(pred) = %.4f\n",
		                  nClean, nClean > 0 ? Nacc_pred / nClean : 0.0);
	std::cout << "=====================================================\n\n";
}

void AccidentalRateBoth(int run, double veto_cut_us = 150.0) {
	StepProfiler prof; prof.Start();
	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dir = SAMPLE_DIR;

	TChain *t2 = OpenStep2Clean(run_str, veto_cut_us);
	if (!t2 || t2->GetEntries() == 0) { std::cout << "[ERROR] step2 events missing for Run " << run_str << "\n"; return; }

	SetChannel(CH_NH);  double thrNH = std::min(S1_MIN_NPE, S2_MIN_NPE);
	SetChannel(CH_NGD); double thrGd = std::min(S1_MIN_NPE, S2_MIN_NPE);
	double thr = std::min(thrNH, thrGd);

	std::vector<S1S2_Candidate> singles = LoadCleanSingles(t2, thr, "AcciRateBoth Singles");
	delete t2;
	std::cout << "[INFO] Loaded " << singles.size() << " singles (read once)." << std::endl;

	double Tlive = getLiveTimeSec(run_str);
	if (Tlive <= 0) { std::cout << "[ERROR] live time unavailable\n"; return; }

	reportChannel(CH_NGD, singles, run_str, Tlive, dir);
	reportChannel(CH_NH,  singles, run_str, Tlive, dir);

	prof.Stop("AccidentalRateBoth", "", "");
}

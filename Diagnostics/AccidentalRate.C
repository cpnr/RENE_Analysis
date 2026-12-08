// AccidentalRate.C
// Rate-product (random coincidence) estimate of the accidental background,
// independent of the off-window pairing method.
//
//   N_acc = R_prompt * R_delayed * dT_window * T_live
//         = N_prompt * N_delayed * dT_window / T_live
//
//   R_prompt  : singles rate passing the S1 energy window
//   R_delayed : singles rate passing the S2 energy window
//   dT_window : coincidence window width (DT_MAX - DT_MIN), in seconds
//   T_live    : live time (sec), from Step1 T_LiveTime
//
// Compares this with the off-window estimate stored in Step4 (T_IBD_Acci).

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include <iostream>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"
#include <vector>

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

void AccidentalRate(int run, TString tag = "", double veto_cut_us = 150.0) {
	// tag: "", "_nGd", or "_nH" -> matches RunBothChannels output + switches cut globals
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dir = SAMPLE_DIR;

	// --- 1. Singles counts from Step2 (post-veto, same sample used for pairing) ---
	TChain *t2 = OpenStep2Clean(run_str, veto_cut_us);
	if (!t2 || t2->GetEntries() == 0) { std::cout << "[ERROR] step2 events missing for Run " << run_str << "\n"; return; }

	// Load clean singles (auto-detects slim vs. legacy-full Step2).
	double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
	std::vector<S1S2_Candidate> singles = LoadCleanSingles(t2, thr, "AcciRate Singles");
	delete t2;

	Long64_t nP = 0, nD = 0;          // singles passing S1 / S2 energy windows
	for (const auto& e : singles) {
		double pe = e._pe_sum;
		if (pe >= S1_MIN_NPE && pe <= S1_MAX_NPE) nP++;
		if (pe >= S2_MIN_NPE && pe <= S2_MAX_NPE) nD++;
	}

	// --- 2. Live time ---
	double Tlive = getLiveTimeSec(run_str);
	if (Tlive <= 0) { std::cout << "[ERROR] live time unavailable\n"; return; }

	// --- 3. Rate-product accidental ---
	double dT_win_sec = (DT_MAX_US - DT_MIN_US) * 1e-6;   // coincidence width
	double Rp = nP / Tlive;          // Hz
	double Rd = nD / Tlive;          // Hz
	double Nacc_pred = Rp * Rd * dT_win_sec * Tlive;       // = nP*nD*dT/Tlive

	// --- 4. Off-window estimate from Step4 (for comparison) ---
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
	std::cout << "  Accidental Rate (rate-product)  |  Run " << run_str << "\n";
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  Live time        : %.1f s  (%.2f h)\n", Tlive, Tlive/3600.0);
	std::cout << Form("  S1 window        : %.1f - %.1f MeV\n", S1_E_MIN_MEV, S1_E_MAX_MEV);
	std::cout << Form("  S2 window        : %.1f - %.1f MeV\n", S2_E_MIN_MEV, S2_E_MAX_MEV);
	std::cout << Form("  Coincidence dT   : %.0f us\n", DT_MAX_US - DT_MIN_US);
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  N_prompt singles : %lld   (R_p = %.3f Hz)\n", nP, Rp);
	std::cout << Form("  N_delayed singles: %lld   (R_d = %.3f Hz)\n", nD, Rd);
	std::cout << "-----------------------------------------------------\n";
	std::cout << Form("  N_acc (predicted): %.1f\n", Nacc_pred);
	if (nAcc_off >= 0)
		std::cout << Form("  N_acc (off-window): %lld\n", nAcc_off);
	if (nAcc_off > 0)
		std::cout << Form("  ratio pred/off   : %.2f\n", Nacc_pred / nAcc_off);
	if (nClean >= 0)
		std::cout << Form("  N_clean (T_IBD)  : %lld   -> acc/clean(pred) = %.4f\n",
		                  nClean, nClean > 0 ? Nacc_pred / nClean : 0.0);
	std::cout << "=====================================================\n\n";
}

// MuonEnergyCheck.C
// Standalone diagnostic (NOT part of the production pipeline): checks whether
// RENO's muon-energy-estimation method ("deposit energy reconstructed from
// Qtot using a fixed p.e./MeV conversion factor, saturating near ~1.7 GeV,
// 70 MeV minimum identified deposit") can be reproduced with our data.
//
// RENO context (paper excerpt): Eu = Qtot / (250 p.e./MeV), measurable up to
// ~1.7 GeV (DAQ saturation), 70 MeV minimum, muon rate 117.5 Hz (near) /
// 13.1 Hz (far).
//
// What we actually have: AnalysisStep2.C's T_Muon tree holds the FULL
// EventID (ch0/ch1) for every trigger tagged by the SADC panel-coincidence
// muon veto (isMuonVeto() in AnalysisStep1.C) -- i.e. the muon's OWN pulse in
// the two FADC (20") target channels, not a downstream event. ch{0,1}._qsum
// is already in NPE (photoelectrons): AnalysisStep1.C's processChannel()
// integrates the waveform, converts ADC*sample integral -> charge_pC, then
// divides by CHARGE_TO_NPE (=1.6*0.7 pC/NPE) to get _qsum. So "Qtot" here is
// simply ch0._qsum + ch1._qsum, and dividing by a p.e./MeV factor gives MeV
// directly -- same unit chain RENO's 250 p.e./MeV implies.
//
// Critical caveat this macro exists to check: our existing _NPE_MEV=508.818
// conversion (Essential/AnalysisCondition.h) was calibrated from AMBIENT
// GAMMA sources (Zn65/Co60/n-Gd/n-H captures, all sub-10 MeV, non-saturating,
// well-contained point-like energy deposits -- see EnergyConversion2.C). A
// through-going cosmic muon deposits energy along an extended TRACK, at rates
// per unit length very different from a gamma's local energy deposition, and
// -- more importantly -- the FADC has a hard dynamic-range ceiling
// (GetSaturation() / the _saturate flag; see SaturationCheck.C, which found
// where the saturated fraction of ALL raw events first exceeds 10%/50%).
// Applying either 508.818 NPE/MeV or a borrowed 250 p.e./MeV to a qsum that
// is itself clipped by saturation would silently produce numbers that look
// like an energy but are actually just "however much charge fit in the ADC
// window before it clipped" -- i.e. a lower bound, not a measurement. This
// macro reports the saturated fraction FIRST and refuses to dress up the
// resulting "energy" distribution as physical above that point.
//
// Usage:  root -l -b -q 'MuonEnergyCheck.C+(4237, 0, 50)'   // subruns [start,end]
#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TString.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"
#include "../Essential/StepProfiler.h"

// RENO reference numbers, from the paper excerpt this macro is checking
// against (250 p.e./MeV conversion; DAQ saturates ~1.7 GeV; min identified
// deposit 70 MeV; near/far muon rates 117.5 Hz / 13.1 Hz).
static const double RENO_PE_PER_MEV   = 250.0;
static const double RENO_SAT_MEV      = 1700.0;
static const double RENO_MIN_MEV      = 70.0;
static const double RENO_RATE_NEAR_HZ = 117.5;
static const double RENO_RATE_FAR_HZ  = 13.1;

void MuonEnergyCheck(int run, int startSubrun = 0, int endSubrun = 50, double veto_cut_us = 150.0) {
	gStyle->SetOptStat(1111);
	char run_str[16]; sprintf(run_str, "%06d", run);

	// ---- gather T_Muon across the requested Step2 parts ----
	TChain *tMu = new TChain("T_Muon");
	int nPartsAdded = 0;
	for (int sid = startSubrun; sid <= endSubrun; sid++) {
		TString part = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d_veto%.0f.root",
		                     run_str, sid, veto_cut_us);
		if (gSystem->AccessPathName(part)) continue;   // file doesn't exist -- skip
		if (tMu->Add(part, 0) > 0) nPartsAdded++;
	}
	if (nPartsAdded == 0) {
		std::cerr << "[ERROR] no Step2 parts found for Run " << run_str
		          << " subruns [" << startSubrun << "," << endSubrun << "]. "
		          << "Has AnalysisStep2.C been run for this range?" << std::endl;
		return;
	}
	Long64_t n = tMu->GetEntries();
	std::cout << "[INFO] T_Muon entries loaded from " << nPartsAdded << " Step2 parts: " << n << std::endl;
	if (n == 0) { std::cerr << "[ERROR] T_Muon is empty." << std::endl; return; }

	EventID ch0, ch1;
	tMu->SetBranchAddress("ch0", &ch0);
	tMu->SetBranchAddress("ch1", &ch1);

	TH1D *hQtot   = new TH1D("hQtot", Form("Run %s  Muon Qtot (T_Muon);Qtot [NPE];Muons / bin", run_str), 200, 0, 400000);
	TH1D *hEnpe   = new TH1D("hEnpe", Form("Run %s  Muon deposit energy (Qtot/%.3f NPE/MeV);Energy [MeV];Muons / bin",
	                          run_str, _NPE_MEV), 200, 0, 800);
	TH1D *hEreno  = new TH1D("hEreno", Form("Run %s  Muon deposit energy (Qtot/%.0f pe/MeV, RENO-style);Energy [MeV];Muons / bin",
	                          run_str, RENO_PE_PER_MEV), 200, 0, 1700);

	Long64_t nSat = 0, nBothZero = 0, nOneZero = 0;
	double sumQ = 0, sumQ2 = 0, minQ = 1e18, maxQ = -1e18;
	Long64_t nUsed = 0;

	for (Long64_t i = 0; i < n; i++) {
		tMu->GetEntry(i);
		bool sat = ch0._saturate || ch1._saturate;
		if (sat) nSat++;

		// _qsum defaults to -999 if that channel never crossed threshold
		// (e.g. a muon that only clips one FADC channel's geometric
		// acceptance). Treat a missing channel as 0 contribution rather than
		// dropping the event outright, but track how often it happens.
		double q0 = (ch0._qsum > -900) ? ch0._qsum : 0.0;
		double q1 = (ch1._qsum > -900) ? ch1._qsum : 0.0;
		if (ch0._qsum <= -900 && ch1._qsum <= -900) { nBothZero++; continue; }
		if (ch0._qsum <= -900 || ch1._qsum <= -900) nOneZero++;

		double qtot = q0 + q1;
		hQtot->Fill(qtot);
		hEnpe->Fill(qtot / _NPE_MEV);
		hEreno->Fill(qtot / RENO_PE_PER_MEV);

		sumQ += qtot; sumQ2 += qtot * qtot;
		if (qtot < minQ) minQ = qtot;
		if (qtot > maxQ) maxQ = qtot;
		nUsed++;
	}

	double meanQ = (nUsed > 0) ? sumQ / nUsed : 0;
	double rmsQ  = (nUsed > 0) ? sqrt(std::max(0.0, sumQ2 / nUsed - meanQ * meanQ)) : 0;
	double satFrac = (n > 0) ? 100.0 * nSat / n : 0;

	// ---- livetime for the same subrun range, from Step1 T_LiveTime (same
	// pattern as TrigRateCheck.C / RateMonitor.C) ----
	TFile fL(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str));
	double livetime = 0;
	if (!fL.IsZombie()) {
		TTree *tL = (TTree*)fL.Get("T_LiveTime");
		if (tL) {
			int sid; Double_t dur;
			tL->SetBranchAddress("subrun_id", &sid);
			tL->SetBranchAddress("duration_sec", &dur);
			for (Long64_t i = 0; i < tL->GetEntries(); i++) {
				tL->GetEntry(i);
				if (sid >= startSubrun && sid <= endSubrun) livetime += dur;
			}
		}
	} else {
		std::cerr << "[WARN] could not open Step1/step1_Run" << run_str << ".root for livetime." << std::endl;
	}

	double muonRate = (livetime > 0) ? n / livetime : -1;

	// ============================== REPORT ==============================
	std::cout << "\n==========================================================\n";
	std::cout << "  MuonEnergyCheck  Run " << run_str << "  subruns [" << startSubrun << "," << endSubrun << "]\n";
	std::cout << "----------------------------------------------------------\n";
	std::cout << "  T_Muon entries (SADC panel-coincidence tagged) : " << n << "\n";
	std::cout << "  Livetime (subrun range)                        : " << livetime << " s\n";
	if (livetime > 0)
		std::cout << "  Muon rate                                      : " << muonRate << " Hz\n";
	else
		std::cout << "  Muon rate                                      : N/A (no livetime found)\n";
	std::cout << "  -- compare to RENO paper --\n";
	std::cout << "     RENO near-detector muon rate : " << RENO_RATE_NEAR_HZ << " Hz\n";
	std::cout << "     RENO far-detector  muon rate : " << RENO_RATE_FAR_HZ  << " Hz\n";
	std::cout << "     (near/far identity of THIS detector not assumed -- numeric comparison only)\n";
	std::cout << "----------------------------------------------------------\n";
	std::cout << "  Qtot (target FADC ch0+ch1), NPE units:\n";
	std::cout << "     used events (>=1 channel triggered) : " << nUsed << "\n";
	std::cout << "     both-channel-empty (dropped)         : " << nBothZero << "\n";
	std::cout << "     one-channel-empty (kept, half Qtot)  : " << nOneZero << "\n";
	std::cout << "     mean Qtot   : " << meanQ << " NPE\n";
	std::cout << "     RMS  Qtot   : " << rmsQ  << " NPE\n";
	std::cout << "     min/max Qtot: " << minQ  << " / " << maxQ << " NPE\n";
	std::cout << "----------------------------------------------------------\n";
	std::cout << "  Saturation (_saturate flag, either FADC channel):\n";
	std::cout << "     saturated muon events : " << nSat << " / " << n
	           << "  (" << satFrac << "%)\n";
	std::cout << "----------------------------------------------------------\n";
	if (satFrac > 20.0) {
		std::cout << "  [FINDING] Saturated fraction is LARGE (" << satFrac << "%).\n";
		std::cout << "  A fixed p.e./MeV -> energy conversion is NOT meaningful for the\n";
		std::cout << "  saturated subset: Qtot there is whatever charge fit inside the FADC\n";
		std::cout << "  dynamic range before clipping, not the true deposit. ANY 'energy'\n";
		std::cout << "  number quoted below for this run should be read as a LOWER BOUND on\n";
		std::cout << "  true deposit energy, not a measurement, for the saturated fraction.\n";
	} else if (satFrac > 2.0) {
		std::cout << "  [FINDING] Saturated fraction is moderate (" << satFrac << "%).\n";
		std::cout << "  Qtot-based energy is usable for the non-saturated majority, but the\n";
		std::cout << "  high-energy tail (most through-going / long-track muons) is clipped\n";
		std::cout << "  and any tail feature above the saturation point is an artifact.\n";
	} else {
		std::cout << "  [FINDING] Saturated fraction is small (" << satFrac << "%).\n";
		std::cout << "  Qtot-based energy is plausible across most of the sample, still worth\n";
		std::cout << "  cross-checking the high tail explicitly (see SaturationCheck.C).\n";
	}
	std::cout << "----------------------------------------------------------\n";
	std::cout << "  Two conversions applied to the SAME qsum, for comparison only:\n";
	std::cout << "    (a) existing _NPE_MEV = " << _NPE_MEV
	           << " NPE/MeV  (calibrated on sub-10 MeV AMBIENT GAMMAS,\n";
	std::cout << "        EnergyConversion2.C -- extrapolating this ~50-80x past its\n";
	std::cout << "        calibration range to muon-scale deposits is NOT validated)\n";
	std::cout << "        -> mean muon 'energy' = " << (meanQ / _NPE_MEV) << " MeV\n";
	std::cout << "    (b) RENO's " << RENO_PE_PER_MEV << " p.e./MeV (borrowed factor, different detector/PMTs,\n";
	std::cout << "        NOT independently calibrated for our geometry -- illustrative only)\n";
	std::cout << "        -> mean muon 'energy' = " << (meanQ / RENO_PE_PER_MEV) << " MeV\n";
	std::cout << "  RENO reference points: min identified deposit " << RENO_MIN_MEV
	           << " MeV, DAQ saturation ~" << RENO_SAT_MEV << " MeV.\n";
	std::cout << "==========================================================\n\n";

	TCanvas *c = new TCanvas("cMu", "MuonEnergyCheck", 1200, 500);
	c->Divide(2, 1);
	c->cd(1); hQtot->Draw("HIST");
	c->cd(2); hEnpe->SetLineColor(kBlue+1); hEnpe->Draw("HIST");
	          hEreno->SetLineColor(kRed+1); hEreno->Draw("HIST SAME");
	TString outPdf = Form(RESULT_DIR "MuonEnergyCheck_Run%s.pdf", run_str);
	c->SaveAs(outPdf);
	std::cout << "[OUTPUT] " << outPdf << std::endl;
}

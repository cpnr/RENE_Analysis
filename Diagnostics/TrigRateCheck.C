// Quick standalone check (not part of the production pipeline): verifies a
// proposed definition of Target/VETO/Both trigger rate directly from raw PRD,
// for a small subrun range of one run. Not resumable, not optimized -- just
// meant to sanity-check numbers before wiring counters into AnalysisStep1.C.
//
// Definition under test:
//   Target  = F_Triggered[ch]!=0 for either FADC channel (0 or 1)   -- 20" main PMTs
//   VETO    = isMuonVeto(Sbit) -- SADC panel coincidence (same as Step1's muon veto)
//   Both    = Target AND VETO on the same TCB entry
//
// Usage: root -l -b -q 'TrigRateCheck.C+(4237, 0, 50)'   // subruns [start,end]
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <vector>
#include <algorithm>
#include <iostream>
#include "../Essential/PathCondition.h"
#include "../Essential/VariablesForProduction.hh"
#include "../Essential/HelperFunctions.cc"

static bool isMuonVetoLocal(const int* Sbit) {
	for (int panel = 0; panel < 15; panel++) {
		if (Sbit[2 * panel] && Sbit[2 * panel + 1]) return true;
	}
	return false;
}

void TrigRateCheck(int run, int startSubrun = 0, int endSubrun = 20) {
	char run_str[16]; sprintf(run_str, "%06d", run);

	// ---- collect PRD file list, same convention as AnalysisStep1.C ----
	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
	TSystemDirectory sysDir("prddir", dirPath);
	TList *fileList = sysDir.GetListOfFiles();
	std::vector<TString> prdFiles;
	if (fileList) {
		TSystemFile *sf; TIter next(fileList);
		while ((sf = (TSystemFile*)next())) {
			TString name = sf->GetName();
			if (!sf->IsDirectory() && name.BeginsWith(Form("PRD_%s.", run_str)) && name.EndsWith(".root"))
				prdFiles.push_back(name);
		}
	}
	std::sort(prdFiles.begin(), prdFiles.end());
	if (prdFiles.empty()) { std::cerr << "[ERROR] no PRD files in " << dirPath << std::endl; return; }

	Long64_t nTarget = 0, nVeto = 0, nBoth = 0, nEntries = 0;

	for (int sid = startSubrun; sid <= endSubrun && sid < (int)prdFiles.size(); sid++) {
		TChain chain("Event");
		chain.Add(dirPath + "/" + prdFiles[sid]);
		chain.SetBranchStatus("*", 0);
		chain.SetBranchStatus("F_Triggered", 1);
		chain.SetBranchStatus("S_Triggered", 1);
		setbranch(&chain);

		Long64_t n = chain.GetEntries();
		for (Long64_t i = 0; i < n; i++) {
			chain.GetEntry(i);
			bool target = (Fbit[0] != 0 || Fbit[1] != 0);
			bool veto   = isMuonVetoLocal(Sbit);
			if (target) nTarget++;
			if (veto)   nVeto++;
			if (target && veto) nBoth++;
			nEntries++;
		}
		printf("[sub%05d] entries=%lld  cumTarget=%lld cumVeto=%lld cumBoth=%lld\n",
		       sid, n, nTarget, nVeto, nBoth);
	}

	// ---- livetime for the same subrun range, from Step1's T_LiveTime ----
	TFile fL(Form("%sStep1/step1_Run%s.root", SAMPLE_DIR, run_str));
	double livetime = 0;
	if (!fL.IsZombie()) {
		TTree *tL = (TTree*)fL.Get("T_LiveTime");
		int sid; Double_t dur;
		tL->SetBranchAddress("subrun_id", &sid);
		tL->SetBranchAddress("duration_sec", &dur);
		for (Long64_t i = 0; i < tL->GetEntries(); i++) {
			tL->GetEntry(i);
			if (sid >= startSubrun && sid <= endSubrun) livetime += dur;
		}
	}

	printf("\n===== Run %d  subruns [%d,%d] =====\n", run, startSubrun, endSubrun);
	printf("total TCB entries : %lld\n", nEntries);
	printf("livetime          : %.3f s\n", livetime);
	if (livetime > 0) {
		printf("Target rate       : %.4f Hz  (n=%lld)\n", nTarget / livetime, nTarget);
		printf("VETO rate         : %.4f Hz  (n=%lld)\n", nVeto / livetime, nVeto);
		printf("Both rate         : %.4f Hz  (n=%lld)\n", nBoth / livetime, nBoth);
	}
}

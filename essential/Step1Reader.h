#ifndef STEP1_READER_H
#define STEP1_READER_H

#include "TChain.h"
#include "TFile.h"
#include "TString.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include <iostream>
#include <vector>
#include <algorithm>
#include "AnalysisCondition.h"   // SAMPLE_DIR

// ---------------------------------------------------------------------------
// Open the Step1 event stream as a TChain, transparently handling two layouts:
//
//   merged  : step1_Run<run>.root contains a full "T_Event" tree   (legacy)
//   light   : step1_Run<run>.root has only T_LiveTime; events live in
//             parts/step1_Run<run>_sub*.root                        (optimized)
//
// Either way the caller gets one TChain("T_Event") with ch0/ch1 branches.
// This lets us SKIP the heavy ~10 GB T_Event merge in Step1 (finalizeMerge)
// while keeping every downstream reader working unchanged.
//
// Caller owns the returned TChain (delete when done).
// ---------------------------------------------------------------------------
inline TChain* OpenStep1Events(const char* run_str,
                               const char* dir = SAMPLE_DIR "Step1") {
	TChain* ch = new TChain("T_Event");

	TString merged = Form("%s/step1_Run%s.root", dir, run_str);
	bool hasMergedEvents = false;
	{
		TFile* f = TFile::Open(merged);
		if (f && !f->IsZombie() && f->Get("T_Event")) hasMergedEvents = true;
		if (f) f->Close();
	}

	if (hasMergedEvents) {
		ch->Add(merged);
	} else {
		TString parts = Form("%s/parts/step1_Run%s_sub*.root", dir, run_str);
		int n = ch->Add(parts);   
		if (n == 0)
			std::cerr << "[Step1Reader] No events found (merged or parts) for Run "
			          << run_str << std::endl;
	}
	return ch;
}

inline TChain* OpenStep1EventsSampled(const char* run_str, int subrunStride = 10,
                                      const char* dir = SAMPLE_DIR "Step1") {
	if (subrunStride <= 1) return OpenStep1Events(run_str, dir);

	TString merged = Form("%s/step1_Run%s.root", dir, run_str);
	{
		TFile* f = TFile::Open(merged);
		bool hasMergedEvents = (f && !f->IsZombie() && f->Get("T_Event"));
		if (f) f->Close();
		if (hasMergedEvents) {
			std::cout << "[Step1Reader] Run " << run_str
			          << " only has a merged T_Event (no parts) -- sampling not possible, using full chain." << std::endl;
			TChain* ch = new TChain("T_Event");
			ch->Add(merged);
			return ch;
		}
	}

	TString partDir = Form("%s/parts", dir);
	TSystemDirectory d("d", partDir);
	TList* files = d.GetListOfFiles();
	std::vector<TString> parts;
	TString pref = Form("step1_Run%s_sub", run_str);
	if (files) {
		TIter next(files); TSystemFile* sf;
		while ((sf = (TSystemFile*)next())) {
			TString nm = sf->GetName();
			if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) parts.push_back(nm);
		}
	}
	std::sort(parts.begin(), parts.end());

	TChain* ch = new TChain("T_Event");
	int nAdded = 0;
	for (size_t k = 0; k < parts.size(); k += subrunStride) { ch->Add(partDir + "/" + parts[k]); nAdded++; }
	std::cout << "[Step1Reader] Run " << run_str << ": sampling " << nAdded << " / " << parts.size()
	          << " Step1 subrun files (stride=" << subrunStride << ")" << std::endl;
	return ch;
}

#endif

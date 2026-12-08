#include "../Essential/PathCondition.h"
// Per-subrun FADC/SADC trigger counts, without redoing Step1's waveform work.
//
// Step1 parts for runs 4237-4240 predate the n_target/n_both counters, and its
// skip logic only checks that a part file exists -- so a rerun re-skips them and
// never fills those branches. Recomputing them through Step1 would redo pedestal
// fitting and charge integration for 45k subruns (days). These counts only need
// the trigger bits, so reading F_Triggered/S_Triggered with every waveform
// branch disabled gets the same numbers ~100x faster (~0.4 s/subrun).
#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TString.h>
#include <cstdio>
#include <map>

struct TrigRow { Long64_t nEvt, nTarget, nVeto, nBoth, nTargetHW, nVetoHW, nBothHW; };

void TrigCounts(int run, int firstSub = 0, int lastSub = -1) {
	char run_str[16]; sprintf(run_str, "%06d", run);
	TString dir = Form(RAW_DIR "%s/PRD", run_str);

	if (lastSub < 0) {
		void *d = gSystem->OpenDirectory(dir);
		if (!d) { printf("[ERROR] cannot open %s\n", dir.Data()); return; }
		int n = 0;
		while (const char *e = gSystem->GetDirEntry(d)) if (TString(e).BeginsWith("PRD_")) n++;
		gSystem->FreeDirectory(d);
		lastSub = n - 1;
	}

	TString outName = Form(SAMPLE_DIR "Monitor/trig_Run%s.root", run_str);

	// Resume support: load whatever was already scanned (e.g. before a crash
	// or reboot) so this run can be re-invoked freely without redoing work.
	// Older output files predate the *_hw columns (EventType-based, the real
	// TCB hardware trigger decision, as opposed to n_target/n_veto/n_both
	// which are a same-panel/OR software proxy computed from F_/S_Triggered).
	// Only reuse a row if it already has the hw columns -- otherwise recompute.
	std::map<int, TrigRow> done;
	if (!gSystem->AccessPathName(outName)) {
		TFile *fPrev = TFile::Open(outName, "READ");
		if (fPrev && !fPrev->IsZombie()) {
			TTree *tPrev = (TTree*)fPrev->Get("T_Trig");
			if (tPrev && tPrev->GetBranch("n_veto_hw")) {
				Int_t p_sub; Long64_t p_nEvt, p_nTarget, p_nVeto, p_nBoth, p_nTargetHW, p_nVetoHW, p_nBothHW;
				tPrev->SetBranchAddress("subrun_id",   &p_sub);
				tPrev->SetBranchAddress("n_events",    &p_nEvt);
				tPrev->SetBranchAddress("n_target",    &p_nTarget);
				tPrev->SetBranchAddress("n_veto",      &p_nVeto);
				tPrev->SetBranchAddress("n_both",      &p_nBoth);
				tPrev->SetBranchAddress("n_target_hw", &p_nTargetHW);
				tPrev->SetBranchAddress("n_veto_hw",   &p_nVetoHW);
				tPrev->SetBranchAddress("n_both_hw",   &p_nBothHW);
				for (Long64_t i = 0; i < tPrev->GetEntries(); ++i) {
					tPrev->GetEntry(i);
					done[p_sub] = {p_nEvt, p_nTarget, p_nVeto, p_nBoth, p_nTargetHW, p_nVetoHW, p_nBothHW};
				}
			}
		}
		if (fPrev) fPrev->Close();
	}
	printf("[Run %s] resuming: %zu subruns already done (with hw columns), will reuse them\n", run_str, done.size());

	TFile fOut(outName, "RECREATE");
	TTree tOut("T_Trig", "per-subrun trigger counts");
	Int_t o_sub; Long64_t o_nEvt, o_nTarget, o_nVeto, o_nBoth, o_nTargetHW, o_nVetoHW, o_nBothHW;
	tOut.Branch("subrun_id",   &o_sub);
	tOut.Branch("n_events",    &o_nEvt);
	tOut.Branch("n_target",    &o_nTarget);
	tOut.Branch("n_veto",      &o_nVeto);
	tOut.Branch("n_both",      &o_nBoth);
	tOut.Branch("n_target_hw", &o_nTargetHW);
	tOut.Branch("n_veto_hw",   &o_nVetoHW);
	tOut.Branch("n_both_hw",   &o_nBothHW);

	int Fbit[4], Sbit[30], eventType;
	for (int s = firstSub; s <= lastSub; ++s) {
		auto it = done.find(s);
		if (it != done.end()) {
			o_sub = s; o_nEvt = it->second.nEvt; o_nTarget = it->second.nTarget;
			o_nVeto = it->second.nVeto; o_nBoth = it->second.nBoth;
			o_nTargetHW = it->second.nTargetHW; o_nVetoHW = it->second.nVetoHW; o_nBothHW = it->second.nBothHW;
			tOut.Fill();
			continue;
		}

		TString f = Form("%s/PRD_%s.%05d.root", dir.Data(), run_str, s);
		if (gSystem->AccessPathName(f)) continue;

		TChain ch("Event");
		ch.Add(f);
		ch.SetBranchStatus("*", 0);
		ch.SetBranchStatus("F_Triggered", 1);
		ch.SetBranchStatus("S_Triggered", 1);
		ch.SetBranchStatus("EventType",   1);
		ch.SetBranchAddress("F_Triggered", &Fbit);
		ch.SetBranchAddress("S_Triggered", &Sbit);
		ch.SetBranchAddress("EventType",   &eventType);

		o_sub = s; o_nEvt = ch.GetEntries();
		o_nTarget = o_nVeto = o_nBoth = 0;
		o_nTargetHW = o_nVetoHW = o_nBothHW = 0;
		for (Long64_t i = 0; i < o_nEvt; ++i) {
			ch.GetEntry(i);
			bool isTarget = Fbit[0] || Fbit[1];
			bool isVeto = false;
			for (int p = 0; p < 15; ++p) if (Sbit[2*p] && Sbit[2*p+1]) { isVeto = true; break; }
			if (isTarget) o_nTarget++;
			if (isVeto)   o_nVeto++;
			if (isTarget && isVeto) o_nBoth++;

			// EventType is the raw TCB hardware trigger classification
			// (1=FADC condition fired, 2=SADC condition fired, 3=both) --
			// not derived, just the firmware's own decision for this event.
			bool isTargetHW = (eventType == 1 || eventType == 3);
			bool isVetoHW   = (eventType == 2 || eventType == 3);
			if (isTargetHW) o_nTargetHW++;
			if (isVetoHW)   o_nVetoHW++;
			if (isTargetHW && isVetoHW) o_nBothHW++;
		}
		tOut.Fill();
		if (s % 500 == 0) { printf("[Run %s] sub%05d  nEvt=%lld nTarget=%lld nVeto=%lld nBoth=%lld  "
		                            "nTargetHW=%lld nVetoHW=%lld nBothHW=%lld\n",
		                            run_str, s, o_nEvt, o_nTarget, o_nVeto, o_nBoth,
		                            o_nTargetHW, o_nVetoHW, o_nBothHW); fflush(stdout); }
		// Checkpoint periodically so a crash/session teardown does not lose
		// everything scanned so far -- this job runs for hours unattended.
		if (s % 500 == 0) tOut.AutoSave("SaveSelf");
	}

	fOut.cd(); tOut.Write(); fOut.Close();
	printf("[DONE] Run %s -> %s (%lld subruns)\n", run_str, outName.Data(), tOut.GetEntries());
}

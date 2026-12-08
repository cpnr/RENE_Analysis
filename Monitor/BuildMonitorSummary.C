//root -l -b -q 'Monitor/BuildMonitorSummary.C+(4237)'
//root -l -b -q 'Monitor/BuildMonitorSummary.C+(4237,4240)'  
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TString.h>
#include <vector>
#include <map>
#include <array>
#include <algorithm>
#include <cstdio>
#include "../Essential/PathCondition.h"

static double GetSubrunEpoch(const char* run_str, int subrunId) {
	TString path = Form("%s/FADC_%s.root.%05d", RawRunDir(run_str).Data(), run_str, subrunId);
	Long64_t size; Long_t id, flags, modtime;
	if (gSystem->GetPathInfo(path, &id, &size, &flags, &modtime) != 0) return -1;
	return (double)modtime;
}

struct MonRow {
	Int_t    sid;
	Double_t start_ns, dur_s, epoch;
	Long64_t nEv, nVt, nTg, nBo;
	Long64_t nVtHW, nTgHW, nBoHW;     // EventType-based (real TCB hardware trigger), vs nVt/nTg/nBo which are the same-panel/OR software proxy
	Long64_t nClean, nMuon, nAfterMu;
};

static bool BuildOne(int run, double veto_cut_us = 150.0) {
	char run_str[16]; sprintf(run_str, "%06d", run);
	TString outName = Form("%sMonitor/monitor_Run%s.root", SAMPLE_DIR, run_str);

	std::map<int, MonRow> cache;
	if (!gSystem->AccessPathName(outName)) {
		TFile *fPrev = TFile::Open(outName, "READ");
		if (fPrev && !fPrev->IsZombie()) {
			TTree *tP = (TTree*)fPrev->Get("T_Monitor");
			if (tP && tP->GetBranch("start_ns")) {
				MonRow r;
				bool haveHW = tP->GetBranch("n_veto_hw");
				r.nVtHW = r.nTgHW = r.nBoHW = -1;
				tP->SetBranchAddress("subrun_id",    &r.sid);
				tP->SetBranchAddress("start_ns",     &r.start_ns);
				tP->SetBranchAddress("duration_sec", &r.dur_s);
				tP->SetBranchAddress("epoch",        &r.epoch);
				tP->SetBranchAddress("n_events",     &r.nEv);
				tP->SetBranchAddress("n_veto",       &r.nVt);
				tP->SetBranchAddress("n_target",     &r.nTg);
				tP->SetBranchAddress("n_both",       &r.nBo);
				tP->SetBranchAddress("n_clean",      &r.nClean);
				tP->SetBranchAddress("n_muon",       &r.nMuon);
				tP->SetBranchAddress("n_aftermu",    &r.nAfterMu);
				if (haveHW) {
					tP->SetBranchAddress("n_veto_hw",   &r.nVtHW);
					tP->SetBranchAddress("n_target_hw", &r.nTgHW);
					tP->SetBranchAddress("n_both_hw",   &r.nBoHW);
				}
				for (Long64_t i = 0; i < tP->GetEntries(); ++i) {
					tP->GetEntry(i);
					if (r.nClean >= 0 && r.epoch > 0) cache[r.sid] = r;
				}
			}
		}
		if (fPrev) fPrev->Close();
	}

	TFile *fL = TFile::Open(Form("%sStep1/step1_Run%s.root", SAMPLE_DIR, run_str));
	if (!fL || fL->IsZombie()) {
		printf("[SKIP] Run %s: no merged Step1 file\n", run_str);
		if (fL) fL->Close();
		return false;
	}
	TTree *tL = (TTree*)fL->Get("T_LiveTime");
	if (!tL) { printf("[SKIP] Run %s: no T_LiveTime\n", run_str); fL->Close(); return false; }

	Int_t sid; Double_t st, en, dur;
	Long64_t nEv = -1, nVt = -1, nTg = -1, nBo = -1;
	tL->SetBranchAddress("subrun_id",    &sid);
	tL->SetBranchAddress("start_time",   &st);
	tL->SetBranchAddress("end_time",     &en);
	tL->SetBranchAddress("duration_sec", &dur);
	if (tL->GetBranch("n_events")) tL->SetBranchAddress("n_events", &nEv);
	if (tL->GetBranch("n_veto"))   tL->SetBranchAddress("n_veto",   &nVt);
	if (tL->GetBranch("n_target")) tL->SetBranchAddress("n_target", &nTg);
	if (tL->GetBranch("n_both"))   tL->SetBranchAddress("n_both",   &nBo);

	std::vector<MonRow> rows;
	rows.reserve(tL->GetEntries());
	for (Long64_t i = 0; i < tL->GetEntries(); ++i) {
		tL->GetEntry(i);
		rows.push_back({sid, st, dur, -1, nEv, nVt, nTg, nBo, -1, -1, -1, -1, -1, -1});
	}
	fL->Close();

		TString trigName = Form("%sMonitor/trig_Run%s.root", SAMPLE_DIR, run_str);
	if (!gSystem->AccessPathName(trigName)) {
		TFile *fT = TFile::Open(trigName, "READ");
		if (fT && !fT->IsZombie()) {
			TTree *tT = (TTree*)fT->Get("T_Trig");
			if (tT) {
				bool haveHW = tT->GetBranch("n_veto_hw");
				Int_t t_sid; Long64_t t_nEv, t_nTg, t_nVt, t_nBo;
				Long64_t t_nTgHW = -1, t_nVtHW = -1, t_nBoHW = -1;
				tT->SetBranchAddress("subrun_id", &t_sid);
				tT->SetBranchAddress("n_events",  &t_nEv);
				tT->SetBranchAddress("n_target",  &t_nTg);
				tT->SetBranchAddress("n_veto",    &t_nVt);
				tT->SetBranchAddress("n_both",    &t_nBo);
				if (haveHW) {
					tT->SetBranchAddress("n_target_hw", &t_nTgHW);
					tT->SetBranchAddress("n_veto_hw",   &t_nVtHW);
					tT->SetBranchAddress("n_both_hw",   &t_nBoHW);
				}
				std::map<int, std::array<Long64_t,7>> trig;
				for (Long64_t i = 0; i < tT->GetEntries(); ++i) {
					tT->GetEntry(i);
					trig[t_sid] = {t_nEv, t_nVt, t_nTg, t_nBo, t_nVtHW, t_nTgHW, t_nBoHW};
				}
				int nFilled = 0, nFilledHW = 0;
				for (auto &r : rows) {
					auto it = trig.find(r.sid);
					if (it == trig.end()) continue;
					// Treat 0 as missing, not as a real measurement: older Step1
					// parts that predate these counters write 0 rather than -1,
					// and a subrun with genuinely zero target/both events does
					// not exist in practice (nTarget ~ 190 Hz x 60 s). Using
					// ">= 0" here silently skipped the TrigCounts backfill for
					// every such subrun, leaving the summary all-zero.
					if (!(r.nVt > 0 && r.nTg > 0 && r.nBo > 0)) {
						r.nEv = it->second[0]; r.nVt = it->second[1];
						r.nTg = it->second[2]; r.nBo = it->second[3];
						nFilled++;
					}
					if (haveHW && r.nVtHW < 0) {
						r.nVtHW = it->second[4]; r.nTgHW = it->second[5]; r.nBoHW = it->second[6];
						nFilledHW++;
					}
				}
				if (nFilled > 0) printf("[INFO] Run %s: backfilled n_target/n_both for %d subruns from %s\n",
				                         run_str, nFilled, trigName.Data());
				if (nFilledHW > 0) printf("[INFO] Run %s: filled n_*_hw (real HW trigger) for %d subruns from %s\n",
				                           run_str, nFilledHW, trigName.Data());
			}
		}
		if (fT) fT->Close();
	}

	std::sort(rows.begin(), rows.end(), [](const MonRow&a, const MonRow&b){ return a.sid < b.sid; });

	int nReused = 0, nScanned = 0, nStep2Missing = 0;
	for (size_t i = 0; i < rows.size(); ++i) {
		auto it = cache.find(rows[i].sid);
		if (it != cache.end()) {
			rows[i].epoch    = it->second.epoch;
			rows[i].nClean   = it->second.nClean;
			rows[i].nMuon    = it->second.nMuon;
			rows[i].nAfterMu = it->second.nAfterMu;
			nReused++;
			continue;
		}

		rows[i].epoch = GetSubrunEpoch(run_str, rows[i].sid);

		// Current Step2 parts are untagged (step2_Run<run>_sub<sub>.root) -- the
		// muon-veto window lives in a per-event dt_mu column now, not the file
		// name. Older runs (<=4240) may still have the legacy _veto150 tag, so
		// try the untagged name first and fall back to the tagged one.
		TString partUntagged = Form("%sStep2/parts/step2_Run%s_sub%05d.root",
		                            SAMPLE_DIR, run_str, rows[i].sid);
		TString partLegacy   = Form("%sStep2/parts/step2_Run%s_sub%05d_veto%.0f.root",
		                            SAMPLE_DIR, run_str, rows[i].sid, veto_cut_us);
		TString partName = gSystem->AccessPathName(partUntagged) ? partLegacy : partUntagged;
		TFile *fP = TFile::Open(partName);
		if (fP && !fP->IsZombie()) {
			TTree *tC = (TTree*)fP->Get("T_Counts");
			if (tC) {
				Long64_t c_clean = 0, c_muon = 0, c_after = 0;
				tC->SetBranchAddress("n_clean",   &c_clean);
				tC->SetBranchAddress("n_muon",    &c_muon);
				tC->SetBranchAddress("n_aftermu", &c_after);
				tC->GetEntry(0);
				rows[i].nClean = c_clean; rows[i].nMuon = c_muon; rows[i].nAfterMu = c_after;
			} else {
				TTree *tE = (TTree*)fP->Get("T_Event");
				TTree *tM = (TTree*)fP->Get("T_Muon");
				TTree *tA = (TTree*)fP->Get("T_AfterMuon");
				if (tE) rows[i].nClean   = tE->GetEntries();
				if (tM) rows[i].nMuon    = tM->GetEntries();
				if (tA) rows[i].nAfterMu = tA->GetEntries();
			}
			fP->Close();
		} else {
			nStep2Missing++;   // rescanned next time
		}
		nScanned++;
		if (nScanned % 2000 == 0) printf("  [%s] scanned %d new ...\n", run_str, nScanned);
	}

	// ---- 4) write ----
	gSystem->mkdir(SAMPLE_DIR "Monitor", kTRUE);
	TFile *fO = new TFile(outName, "RECREATE");
	TTree *tO = new TTree("T_Monitor", "Per-subrun monitoring summary");

	Int_t    o_sid;
	Double_t o_start, o_epoch, o_dur, o_gap;
	Long64_t o_nEv, o_nVt, o_nTg, o_nBo, o_nVtHW, o_nTgHW, o_nBoHW, o_nClean, o_nMuon, o_nAfterMu;
	tO->Branch("subrun_id",    &o_sid);
	tO->Branch("start_ns",     &o_start);
	tO->Branch("epoch",        &o_epoch);   // Unix seconds, from raw FADC mtime
	tO->Branch("duration_sec", &o_dur);
	tO->Branch("gap_sec",      &o_gap);     // start[i+1]-start[i]; -1 on the last subrun
	tO->Branch("n_events",     &o_nEv);
	tO->Branch("n_veto",       &o_nVt);
	tO->Branch("n_target",     &o_nTg);
	tO->Branch("n_both",       &o_nBo);
	tO->Branch("n_veto_hw",    &o_nVtHW);   // EventType==2||3: real TCB SADC hardware trigger (>=2/30 any panel)
	tO->Branch("n_target_hw",  &o_nTgHW);   // EventType==1||3
	tO->Branch("n_both_hw",    &o_nBoHW);   // EventType==3
	tO->Branch("n_clean",      &o_nClean);
	tO->Branch("n_muon",       &o_nMuon);
	tO->Branch("n_aftermu",    &o_nAfterMu);

	double sumLive = 0;
	for (size_t i = 0; i < rows.size(); ++i) {
		o_sid   = rows[i].sid;
		o_start = rows[i].start_ns;
		o_epoch = rows[i].epoch;
		o_dur   = rows[i].dur_s;
		o_gap   = (i + 1 < rows.size())
		          ? (rows[i + 1].start_ns - rows[i].start_ns) * 1e-9
		          : -1.0;
		o_nEv = rows[i].nEv; o_nVt = rows[i].nVt; o_nTg = rows[i].nTg; o_nBo = rows[i].nBo;
		o_nVtHW = rows[i].nVtHW; o_nTgHW = rows[i].nTgHW; o_nBoHW = rows[i].nBoHW;
		o_nClean = rows[i].nClean; o_nMuon = rows[i].nMuon; o_nAfterMu = rows[i].nAfterMu;
		sumLive += rows[i].dur_s;
		tO->Fill();
	}
	tO->Write();
	fO->Close();

	printf("[BUILT] %s\n"
	       "        subruns=%zu  reused=%d  newly scanned=%d  Step2 still missing=%d  livetime=%.3f d\n",
	       outName.Data(), rows.size(), nReused, nScanned, nStep2Missing, sumLive / 86400.0);
	return true;
}

void BuildMonitorSummary(int runFirst, int runLast = -1, double veto_cut_us = 150.0) {
	if (runLast < 0) runLast = runFirst;
	for (int r = runFirst; r <= runLast; ++r) BuildOne(r, veto_cut_us);
}

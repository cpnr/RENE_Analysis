#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "../../Essential/AnalysisCondition.h"
#include "../../Essential/StepProfiler.h"
#include "../../Essential/Step2Reader.h"

void AnalysisStep3_v2(int run, int startSubrun=0, int endSubrun=99999, double veto_cut_us=150.0, TString tag="") {
	StepProfiler prof; prof.Start();
	char run_str[100]; sprintf(run_str, "%06d", run);
	TString dir = SAMPLE_DIR;

	TString outFileName = Form("%sStep3/step3_Run%s%s.root", dir.Data(), run_str, tag.Data());
	gSystem->mkdir(Form("%sStep3/", dir.Data()), true);

	TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
	if (!tIn || tIn->GetEntries() == 0) {
		std::cerr << "[ERROR] No Step2 events for Run " << run_str << std::endl;
		return;
	}

	double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
	std::vector<S1S2_Candidate> all_events = LoadCleanSingles(tIn, thr, "Step3 Loading");
	delete tIn;
	std::sort(all_events.begin(), all_events.end());

	TFile *fOut = new TFile(outFileName, "RECREATE");
	TTree *tClean = new TTree("T_Paired", "Clean Pairs");
	TTree *tAcci  = new TTree("T_Paired_Acci", "Accidental Pairs");

	IBD_Pair p;
	TString leaf = "_s1_evt_num/I:_s1_subrun/I:_dt_coinc/D:_s1_energy/D:_s2_energy/D:_total_energy/D:_s1_abs_time/D:_s2_abs_time/D:_prev_t_us/D:_prev_energy/D:_next_t_us/D:_next_energy/D:_veto_extra/D";
	tClean->Branch("pair", &p, leaf);
	tAcci->Branch("pair", &p, leaf);

	// Occupancy of the fixed veto window [S1, S1+DT_MAX_US]; see IBD_Pair
	// (_veto_extra) for why the window is anchored on S1 with a fixed length
	// instead of spanning S1->S2.
	auto windowEnd = [&](Long64_t i1) {
		Long64_t w = i1;
		double tLimit = all_events[i1]._t_us + DT_MAX_US;
		while (w + 1 < (Long64_t)all_events.size() && all_events[w + 1]._t_us <= tLimit) ++w;
		return w;
	};

	auto fillPair = [&](IBD_Pair& q, const S1S2_Candidate& s1, const S1S2_Candidate& s2,
	                    const S1S2_Candidate& prev, const S1S2_Candidate& next, double vetoExtra) {
		q._s1_evt_num   = s1._evt_id;
		q._s1_subrun    = s1._sub_id;
		q._dt_coinc     = s2._t_us - s1._t_us;
		q._s1_energy    = s1._pe_sum;
		q._s2_energy    = s2._pe_sum;
		q._total_energy = s1._pe_sum + s2._pe_sum;
		q._s1_abs_time  = s1._t_us;
		q._s2_abs_time  = s2._t_us;
		q._prev_t_us    = prev._t_us;
		q._prev_energy  = prev._pe_sum;
		q._next_t_us    = next._t_us;
		q._next_energy  = next._pe_sum;
		q._veto_extra   = vetoExtra;
	};
	auto isS1 = [](const S1S2_Candidate& e) { return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
	auto isS2 = [](const S1S2_Candidate& e) { return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };

	Long64_t nClean = 0, nAcci = 0;
	std::cout << "[INFO] Loaded " << all_events.size() << " singles. Searching for pairs..." << std::endl;

	{
			Long64_t nEv = (Long64_t)all_events.size();
		for (Long64_t i = 0; i < nEv; ++i) {
			if ((i & 0xFFFF) == 0) printProgress("Step3 Signal Pairing (all-candidates)", i, nEv);
			const auto& s1 = all_events[i];
			if (!isS1(s1)) continue;
			const Long64_t wEnd = windowEnd(i);
			for (Long64_t jx = i + 1; jx < nEv; ++jx) {
				double dt = all_events[jx]._t_us - s1._t_us;
				if (dt > DT_MAX_US) break;
				if (dt < DT_MIN_US) continue;
				const auto& s2 = all_events[jx];
				if (!isS2(s2)) continue;
				const auto& prev = (i > 0) ? all_events[i - 1] : s1;
				const auto& next = (jx + 1 < nEv) ? all_events[jx + 1] : s2;
				double vetoExtra = (double)(wEnd - i) - ((jx <= wEnd) ? 1.0 : 0.0);
				fillPair(p, s1, s2, prev, next, vetoExtra);
				tClean->Fill(); nClean++;
			}
		}
	}

	{
		double accLo = DT_ACCI_US, accHi = DT_ACCI_US + DT_MAX_US;
		size_t nEv = all_events.size();
		for (size_t i = 1; i < nEv; ++i) {
			if ((i & 0xFFFF) == 0) printProgress("Step3 Accidental (all-pairs)", (Long64_t)i, (Long64_t)nEv);
			const auto& s1 = all_events[i];
			if (!isS1(s1)) continue;
			const Long64_t wEnd = windowEnd((Long64_t)i);
			for (size_t jx = i + 1; jx < nEv; ++jx) {
				double dt = all_events[jx]._t_us - s1._t_us;
				if (dt > accHi) break;
				if (dt < accLo) continue;
				const auto& s2 = all_events[jx];
				if (!isS2(s2)) continue;
				const auto& prev = all_events[i - 1];
				const auto& next = (jx + 1 < nEv) ? all_events[jx + 1] : s2;
				double vetoExtra = (double)(wEnd - (Long64_t)i) - (((Long64_t)jx <= wEnd) ? 1.0 : 0.0);
				fillPair(p, s1, s2, prev, next, vetoExtra);
				tAcci->Fill(); nAcci++;
			}
		}
	}

	tClean->Write();
	tAcci->Write();
	fOut->Close();

	printf(" Clean Pairs Found      : %lld\n", nClean);
	printf(" Accidental Pairs Found : %lld\n", nAcci);
	prof.Stop("Step3", "Step2 (parts)", outFileName.Data());
}

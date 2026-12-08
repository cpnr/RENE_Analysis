// Usage:  root -l -b -q 'ScanCuts.C(4221, CH_NGD)'
//         root -l -b -q 'ScanCuts.C(4237, CH_NH)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

struct ScanCount { Long64_t nClean, nAcci, nClean4, nAcci4; };

// Pair + multiplicity using the CURRENTLY active globals; counts only.
static ScanCount pairCount(const std::vector<S1S2_Candidate>& ev) {
	Long64_t nClean = 0, nAcci = 0, nClean4 = 0, nAcci4 = 0;
	for (size_t i = 1; i + 2 < ev.size(); ) {
		const auto& prev = ev[i-1];
		const auto& s1   = ev[i];
		const auto& s2   = ev[i+1];
		const auto& next = ev[i+2];

		bool is_clean = false, is_acci = false;
		if (s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE &&
		    s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE) {
			double dt = s2._t_us - s1._t_us;
			if      (dt >= DT_MIN_US  && dt <= DT_MAX_US)              is_clean = true;
			else if (dt >= DT_ACCI_US && dt <= DT_ACCI_US + DT_MAX_US) is_acci  = true;
		}

		if (is_clean || is_acci) {
			if (is_clean) nClean++;
			if (is_acci)  nAcci++;

			// multiplicity (same logic as RunBothChannels)
			bool pass = true;
			double dt = s2._t_us - s1._t_us;
			if (is_clean && dt > DT_MAX_US) pass = false;
			if (pass && prev._pe_sum >= LOWER_LIMIT &&
			    s1._t_us - prev._t_us < ISO_PRE_US)  pass = false;
			if (pass && next._pe_sum >= LOWER_LIMIT &&
			    next._t_us - s2._t_us < ISO_POST_US) pass = false;
			if (pass) { if (is_clean) nClean4++; if (is_acci) nAcci4++; }

			i += 3;
		} else {
			i += 1;
		}
	}
	return { nClean, nAcci, nClean4, nAcci4 };
}

void ScanCuts(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
	std::vector<double> dtAcciList = { 500, 1000, 2000, 3000 };   // accidental offset [us]
	std::vector<double> isoPreList = { 100, 200, 400, 600 };      // ISO_PRE  [us]
	std::vector<double> isoPostList = { 200, 400, 600, 1000 };    // ISO_POST [us]

	char run_str[100]; sprintf(run_str, "%06d", run);
	SetChannel((Channel)channel);
	TString chTag = ChannelTag((Channel)channel);

	TChain *t = OpenStep2Clean(run_str, veto_cut_us);
	if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing for Run " << run_str << std::endl; return; }
	double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
	std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
	delete t;
	std::sort(ev.begin(), ev.end());
	std::cout << "\n[INFO] Loaded " << ev.size() << " singles for Run " << run_str
	          << "  channel " << chTag << " (read once)\n" << std::endl;

	printf("  base cuts: S1[%.2f,%.2f] S2[%.2f,%.2f] DT[%.0f,%.0f]\n\n",
	       S1_E_MIN_MEV, S1_E_MAX_MEV, S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US);
	printf("  %8s %8s %9s | %10s %10s %12s %10s %12s\n",
	       "DT_ACCI", "ISO_PRE", "ISO_POST",
	       "Clean(3)", "Clean(fin)", "Mult.Rej", "Mult.Rej%", "Acci/Clean");
	printf("  -------------------------------------------------------------------------------------------\n");

	for (double dtA : dtAcciList)
	for (double iPre : isoPreList)
	for (double iPost : isoPostList) {
		DT_ACCI_US  = dtA;
		ISO_PRE_US  = iPre;
		ISO_POST_US = iPost;
		ScanCount c = pairCount(ev);
		Long64_t multRej = c.nClean - c.nClean4;                       
		double   multPct = c.nClean > 0 ? 100.0 * multRej / c.nClean : 0.0;
		double   accClean = c.nClean4 > 0 ? (double)c.nAcci4 / c.nClean4 : 0.0;
		printf("  %8.0f %8.0f %9.0f | %10lld %10lld %12lld %9.1f%% %12.4f\n",
		       dtA, iPre, iPost, c.nClean, c.nClean4, multRej, multPct, accClean);
	}
	printf("\n[DONE] scan complete (Step2 read once).\n");
}

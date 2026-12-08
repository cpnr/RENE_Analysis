// Head-to-head comparison of the OLD pairing algorithm (Pairing_v1_202502_upload)
// against the current one, on identical input singles and identical cut values,
// so the only thing that differs is the pairing logic itself.
//
// Running the v1 package verbatim was not practical: its step0 re-reads raw PRD
// through /home/frontend/DAQ/... headers into its own $RENEPAIRSAMPDATA tree
// format, which for 4237-4240 means reprocessing ~43k subruns from scratch, and
// it would also fold in unrelated differences (fixed [100,480] charge-integration
// window vs our threshold-relative one). Reimplementing v1's step2 pairing on our
// Step2 singles isolates the algorithm, which is the actual question.
//
// THE ALGORITHMIC DIFFERENCE
//
//   v1  : keeps a 4-deep sliding deque of CONSECUTIVE singles and only ever tests
//         train[1] as S1 against train[2] as S2. S1 and S2 must be adjacent in
//         the stream -- if any single lands between them, that pair is never
//         formed. On a match it pops 3 entries, consuming the pair.
//         Multiplicity looks at train[0] (before S1) and train[3], and measures
//         the "after" gap from S1, not from S2.
//
//   ours: delayed-first. For each S2 candidate it walks BACK to the nearest S1
//         inside the coincidence window, so intervening singles do not kill the
//         pair -- they are counted in _veto_extra and rejected by multiplicity
//         instead. Isolation is measured from S1 (before) and from S2 (after).
//
// Usage:  root -l -b -q 'CompareV1Pairing.C+(4237, CH_NGD)'
//         root -l -b -q 'CompareV1Pairing.C+(4237, CH_NH)'
//         root -l -b -q 'CompareV1Pairing.C+(4237, CH_NGD, true)'  // + v1's own cuts
#include <iostream>
#include <vector>
#include <deque>
#include <algorithm>
#include "TChain.h"
#include "TString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

struct PairCounts { long coinc = 0, coincMult = 0, acci = 0, acciMult = 0; };

// ---------------------------------------------------------------- v1 algorithm
// Faithful port of Pairing_v1_202502_upload/Code/pairing_step2.C's train logic.
static PairCounts RunV1(const std::vector<S1S2_Candidate>& ev,
                        double s1Lo, double s1Hi, double s2Lo, double s2Hi,
                        double singleLo, double coinLo, double coinHi, double coinAcci,
                        double multBefore, double multAfter) {
	PairCounts c;
	std::deque<double> tT, tQ;   // time [us], charge [NPE]

	for (size_t i = 0; i < ev.size(); ++i) {
		if (tT.size() < 4) { tT.push_back(ev[i]._t_us); tQ.push_back(ev[i]._pe_sum); continue; }

		auto pop1 = [&]{ tT.pop_front(); tQ.pop_front(); };

		// Energy cut on S1 = train[1], S2 = train[2]
		if (tQ[1] < s1Lo || tQ[1] > s1Hi) { pop1(); goto refill; }
		if (tQ[2] < s2Lo || tQ[2] > s2Hi) { pop1(); goto refill; }

		{
			// Multiplicity. Note v1 measures the "after" gap from S1 (train[1]),
			// not from S2 -- kept as-is so this really is v1's behaviour.
			bool multBeforeFlag = (tQ[0] >= singleLo) && ((tT[1] - tT[0]) < multBefore);
			bool multAfterFlag  = (tQ[3] >= singleLo) && ((tT[3] - tT[1]) < multAfter);

			double dt = tT[2] - tT[1];
			bool isCoinc = (dt > coinLo && dt < coinHi);
			bool isAcci  = (!isCoinc && dt > coinAcci);

			if (multBeforeFlag || multAfterFlag) {
				// v1 drops the event entirely here (clear_train once) and never
				// counts it, so the multiplicity-failed pairs are invisible in
				// its output; count them anyway for the comparison.
				if (isCoinc) c.coinc++;
				else if (isAcci) c.acci++;
				pop1(); goto refill;
			}

			if (isCoinc)      { c.coinc++; c.coincMult++; pop1(); pop1(); pop1(); }
			else if (isAcci)  { c.acci++;  c.acciMult++;  pop1(); pop1(); pop1(); }
			else              { pop1(); }
		}
	refill:
		tT.push_back(ev[i]._t_us); tQ.push_back(ev[i]._pe_sum);
	}
	return c;
}

// -------------------------------------------------------------- our algorithm
// Same delayed-first / nearest-preceding-prompt rule as RunBothChannels.C.
static PairCounts RunOurs(const std::vector<S1S2_Candidate>& ev,
                          double s1Lo, double s1Hi, double s2Lo, double s2Hi,
                          double singleLo, double coinLo, double coinHi, double coinAcci,
                          double isoPre, double isoPost) {
	PairCounts c;
	Long64_t n = (Long64_t)ev.size();

	auto windowEnd = [&](Long64_t i) {
		double tLimit = ev[i]._t_us + coinHi;
		Long64_t w = i;
		while (w + 1 < n && ev[w + 1]._t_us <= tLimit) ++w;
		return w;
	};

	auto scan = [&](double lo, double hi, long& nAll, long& nMult) {
		for (Long64_t i2 = 0; i2 < n; ++i2) {
			const auto& s2 = ev[i2];
			if (s2._pe_sum < s2Lo || s2._pe_sum > s2Hi) continue;
			for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
				double dt = s2._t_us - ev[i1]._t_us;
				if (dt > hi) break;
				if (dt < lo) continue;
				const auto& s1 = ev[i1];
				if (s1._pe_sum < s1Lo || s1._pe_sum > s1Hi) continue;
				nAll++;
				Long64_t wEnd = windowEnd(i1);
				double vetoExtra = (double)(wEnd - i1) - ((i2 <= wEnd) ? 1.0 : 0.0);
				const auto& prev = (i1 > 0) ? ev[i1 - 1] : s1;
				const auto& next = (i2 + 1 < n) ? ev[i2 + 1] : s2;
				bool pass = true;
				if (prev._pe_sum >= singleLo && (s1._t_us - prev._t_us) < isoPre)  pass = false;
				if (next._pe_sum >= singleLo && (next._t_us - s2._t_us) < isoPost) pass = false;
				if (vetoExtra > 0) pass = false;
				if (pass) nMult++;
				break;
			}
		}
	};

	scan(coinLo, coinHi, c.coinc, c.coincMult);
	scan(coinAcci, coinAcci + coinHi, c.acci, c.acciMult);
	return c;
}

void CompareV1Pairing(int run, int channel = CH_NGD, bool useV1Cuts = false, double veto_cut_us = 150.0) {
	SetChannel((Channel)channel);
	TString tag = ChannelTag((Channel)channel);
	char run_str[64]; sprintf(run_str, "%06d", run);

	// Cut set. Ours comes from AnalysisCondition.h; v1's from its cut_conditions.h
	// (whose "MeV" helpers are really NPE -- ADC*convertADCtoQ/(1.6*gain), the
	// same expression as our CHARGE_TO_NPE -- so the numbers are directly
	// comparable to our *_NPE constants without any rescaling).
	double s1Lo, s1Hi, s2Lo, s2Hi, singleLo, coinLo, coinHi, coinAcci, isoPre, isoPost;
	if (useV1Cuts) {
		s1Lo = 600;  s1Hi = 6000;  s2Lo = 3800; s2Hi = 6000;
		singleLo = 300;
		coinLo = 1.0; coinHi = 200.0; coinAcci = 1000.0;
		isoPre = 100.0; isoPost = 300.0;
	} else {
		s1Lo = S1_MIN_NPE; s1Hi = S1_MAX_NPE; s2Lo = S2_MIN_NPE; s2Hi = S2_MAX_NPE;
		singleLo = LOWER_LIMIT;
		coinLo = DT_MIN_US; coinHi = DT_MAX_US; coinAcci = DT_ACCI_US;
		isoPre = ISO_PRE_US; isoPost = ISO_POST_US;
	}

	// Load singles below both algorithms' thresholds so neither is starved.
	TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
	if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
	double thr = std::min({s1Lo, s2Lo, singleLo});
	std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, thr, "Load Step2");
	delete tIn;
	std::sort(ev.begin(), ev.end());

	printf("\n==========================================================\n");
	printf("  Run %s  |  channel %s  |  cuts = %s\n", run_str, tag.Data(), useV1Cuts ? "v1" : "ours");
	printf("  S1 [%.0f,%.0f] NPE   S2 [%.0f,%.0f] NPE   single>=%.0f\n", s1Lo, s1Hi, s2Lo, s2Hi, singleLo);
	printf("  coinc [%.0f,%.0f] us   acci@%.0f   iso %.0f/%.0f us\n", coinLo, coinHi, coinAcci, isoPre, isoPost);
	printf("  singles loaded: %zu  (thr %.0f NPE)\n", ev.size(), thr);
	printf("==========================================================\n");

	PairCounts v1 = RunV1(ev, s1Lo, s1Hi, s2Lo, s2Hi, singleLo, coinLo, coinHi, coinAcci, isoPre, isoPost);
	PairCounts ou = RunOurs(ev, s1Lo, s1Hi, s2Lo, s2Hi, singleLo, coinLo, coinHi, coinAcci, isoPre, isoPost);

	printf("\n  %-28s %12s %12s %10s\n", "quantity", "v1 (train)", "ours", "ours/v1");
	auto row = [&](const char* what, long a, long b) {
		printf("  %-28s %12ld %12ld %10s\n", what, a, b,
		       a > 0 ? Form("%.2fx", (double)b / a) : "-");
	};
	row("coincidence pairs",        v1.coinc,     ou.coinc);
	row("  after multiplicity",     v1.coincMult, ou.coincMult);
	row("accidental pairs",         v1.acci,      ou.acci);
	row("  after multiplicity",     v1.acciMult,  ou.acciMult);
	if (v1.coincMult > 0 && ou.coincMult > 0)
		printf("\n  acci/signal after mult :  v1 %.4f   ours %.4f\n",
		       (double)v1.acciMult / v1.coincMult, (double)ou.acciMult / ou.coincMult);
	printf("\n");
}

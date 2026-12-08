// Which fit range actually describes the AmBe capture peak?
//
// BkgSubtraction2.C fits [mu-1.2sigma, mu+2.4sigma], a convention tuned for
// background-subtracted source peaks. The AmBe capture peaks sit on a sloping
// continuum with a long low-side tail, so that asymmetric window drags the
// Gaussian wide. Scan several (lo,hi) choices and compare chi2/ndf.
//
// Each candidate range is fitted ITERATIVELY: refit with the range recomputed
// from the latest mu/sigma until it stops moving, so the answer does not depend
// on the seed from the pre-fit.
//
// Usage:  root -l -b -q 'ScanFitRange.C+'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TMath.h>
#include <cstdio>
#include "../Essential/PathCondition.h"

static void ScanOne(const char* tag, const char* name,
                    double hLo, double hHi, double pLo, double pHi) {
	TFile fW(Form("%sStep3/step4wide_Run004221_%s.root", SAMPLE_DIR, tag));
	TTree *tW = (TTree*)fW.Get("T_IBD");
	if (!tW) { printf("[ERROR] no tree %s\n", tag); return; }

	TH1D *h = new TH1D(Form("h_%s", tag), "", 500, hLo, hHi);
	tW->Draw(Form("pair._s2_energy>>h_%s", tag), "", "goff");
	h->SetDirectory(nullptr);

	TF1 pre("pre", "gaus", pLo, pHi);
	h->Fit(&pre, "RQ0N");
	double m0 = pre.GetParameter(1), s0 = pre.GetParameter(2);

	printf("\n=== %s ===   (pre-fit: mu=%.1f sigma=%.1f)\n", name, m0, s0);
	printf("  %-16s %10s %10s %10s %12s\n", "range", "mu", "sigma", "R(%)", "chi2/ndf");

	struct RangeDef { double lo, hi; };
	RangeDef ranges[] = {
		{1.2, 2.4},   // current BkgSubtraction2 convention
		{1.5, 1.5}, {1.2, 1.2}, {1.0, 1.0},
		{0.8, 0.8}, {0.7, 0.7}, {0.5, 0.5},
		{1.0, 1.5}, {0.8, 1.2},
	};

	for (auto r : ranges) {
		double m = m0, s = s0;
		double chi2 = 0; int ndf = 0;
		for (int it = 0; it < 12; ++it) {       // iterate the range to convergence
			TF1 f("f", "gaus", m - r.lo * s, m + r.hi * s);
			f.SetParameters(h->GetMaximum(), m, s);
			if ((int)h->Fit(&f, "RQ0N") != 0) break;
			double mNew = f.GetParameter(1), sNew = f.GetParameter(2);
			chi2 = f.GetChisquare(); ndf = f.GetNDF();
			bool done = (TMath::Abs(mNew - m) < 1e-3 * TMath::Abs(m)) &&
			            (TMath::Abs(sNew - s) < 1e-3 * TMath::Abs(s));
			m = mNew; s = sNew;
			if (done) break;
		}
		printf("  -%.1f/+%.1f sigma   %10.2f %10.2f %10.3f %12.1f\n",
		       r.lo, r.hi, m, s, s / m * 100.0, ndf > 0 ? chi2 / ndf : -1);
	}
	delete h;
}

void ScanFitRange() {
	ScanOne("nH",  "n-H (2.223 MeV)", 700, 1950, 1100, 1600);
	ScanOne("nGd", "n-Gd (~8 MeV)",  3200, 5600, 3900, 4900);
}

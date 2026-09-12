// What happens to the NPE calibration fit if Na22(1.277 MeV single gamma) is
// added as a 5th point alongside Zn65/n-H/Co60/n-Gd? Standalone test -- does
// not touch EnergyConversion2.C. Uses the same Center(Z=5mm) + MC-correction
// convention, with the Na22(1.277) MC factors that were already sitting
// commented-out in EnergyConversion2.C's arrays.
#include <TF1.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <cstdio>

void TestAddNa22Sum() {
	const int n4 = 4, n5 = 5;
	const char* names5[n5] = { "Zn65", "Na22(1.277)", "n-H", "Co60", "n-Gd" };
	double energy5[n5]   = { 1.1116, 1.277, 2.223, 2.506, 8.000 };
	double npe5[n5]       = { 622.80, 725.2,  1341.53, 1459.09, 4563.70 };
	double err_spat5[n5]  = { 4.80,   15.35,  14.76,   12.18,   22.91  };
	double err_meas5[n5]  = { 1.11,   0.689,  0.83,    0.26,    2.04   };
	double mc_c1_5[n5] = { 0.9995, 1.007,  0.9993, 1.0549, 1.0604 };
	double mc_c2_5[n5] = { 0.9220, 0.9267, 0.9578, 0.9632, 0.9915 };
	double mc_c3_5[n5] = { 1.0194, 1.0184, 1.0168, 1.0162, 1.0078 };
	double err_c1_5[n5] = { 0.0004, 0.001,  0.0008, 0.0003, 0.0004 };
	double err_c2_5[n5] = { 0.0003, 0.0004, 0.0003, 0.0002, 0.0002 };
	double err_c3_5[n5] = { 0.0006, 0.0005, 0.0004, 0.0003, 0.0003 };
	double zero5[n5] = {0,0,0,0,0};

	double npe_corr[n5], err_tot[n5], ly[n5], ly_err[n5];
	for (int i = 0; i < n5; ++i) {
		double f = mc_c1_5[i]*mc_c2_5[i]*mc_c3_5[i];
		npe_corr[i] = npe5[i]*f;
		double err_exp_sq = err_spat5[i]*err_spat5[i] + err_meas5[i]*err_meas5[i];
		double rel = err_exp_sq/(npe5[i]*npe5[i])
		           + TMath::Power(err_c1_5[i]/mc_c1_5[i],2)
		           + TMath::Power(err_c2_5[i]/mc_c2_5[i],2)
		           + TMath::Power(err_c3_5[i]/mc_c3_5[i],2);
		err_tot[i] = npe_corr[i]*TMath::Sqrt(rel);
		ly[i] = npe_corr[i]/energy5[i];
		ly_err[i] = err_tot[i]/energy5[i];
	}

	// --- baseline: 4 points (no Na22) ---
	double energy4[n4]={1.1116,2.223,2.506,8.000}, npe_c4[n4], err4[n4];
	int idx4[n4]={0,2,3,4};
	for(int k=0;k<n4;k++){ npe_c4[k]=npe_corr[idx4[k]]; err4[k]=err_tot[idx4[k]]; }
	double zero4[n4]={0,0,0,0};
	TGraphErrors g4(n4, energy4, npe_c4, zero4, err4);
	TF1 f4("f4","x*([0]*(1.0-[1]/(1.0-TMath::Exp(-[2]*x-[3]))))",0.8,8.5);
	f4.SetParameters(607,0.32); f4.FixParameter(2,1.375); f4.FixParameter(3,0.0101);
	f4.SetParLimits(0,400,900); f4.SetParLimits(1,0.0,0.99);
	g4.Fit(&f4,"RMBQ");
	double LY4 = f4.GetParameter(0)*(1.0-f4.GetParameter(1)/(1.0-TMath::Exp(-1.375-0.0101)));

	// --- test: 5 points (Na22 1.277 added) ---
	TGraphErrors g5(n5, energy5, npe_corr, zero5, err_tot);
	TF1 f5("f5","x*([0]*(1.0-[1]/(1.0-TMath::Exp(-[2]*x-[3]))))",0.8,8.5);
	f5.SetParameters(607,0.32); f5.FixParameter(2,1.375); f5.FixParameter(3,0.0101);
	f5.SetParLimits(0,400,900); f5.SetParLimits(1,0.0,0.99);
	g5.Fit(&f5,"RMBQ");
	double LY5 = f5.GetParameter(0)*(1.0-f5.GetParameter(1)/(1.0-TMath::Exp(-1.375-0.0101)));

	printf("\n=== Baseline (4 pts: Zn65,n-H,Co60,n-Gd) ===\n");
	printf("  p0=%.2f +- %.2f   p1=%.4f +- %.4f   chi2/ndf=%.3f/%d   LY(1MeV)=%.3f p.e./MeV\n",
	       f4.GetParameter(0), f4.GetParError(0), f4.GetParameter(1), f4.GetParError(1),
	       f4.GetChisquare(), f4.GetNDF(), LY4);

	printf("\n=== +Na22(1.277) (5 pts) ===\n");
	printf("  p0=%.2f +- %.2f   p1=%.4f +- %.4f   chi2/ndf=%.3f/%d   LY(1MeV)=%.3f p.e./MeV\n",
	       f5.GetParameter(0), f5.GetParError(0), f5.GetParameter(1), f5.GetParError(1),
	       f5.GetChisquare(), f5.GetNDF(), LY5);

	double pred = f5.Eval(1.277);
	double pull = (npe_corr[1]-pred)/err_tot[1];
	printf("\n  Na22(1.277) point: NPE_corr=%.2f+-%.2f  vs fit(5pt)=%.2f  ->  pull=%.2f sigma\n",
	       npe_corr[1], err_tot[1], pred, pull);
	printf("  LY difference: %.3f p.e./MeV (%.2f%%)\n", LY5-LY4, (LY5-LY4)/LY4*100);
}

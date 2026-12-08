#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TMath.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TArrow.h>
#include <TAxis.h>
#include <iostream>
#include "../Essential/PathCondition.h"   // RESULT_DIR

void CompareMeanVsCenter() {

	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz");
	gStyle->SetTitleFont(132, "t");
	gStyle->SetLabelFont(132, "xyz");
	gStyle->SetLegendFont(132);
	gStyle->SetStatFont(132);
	gStyle->SetOptStat(0);
	gStyle->SetOptFit(0);

	// ---------------------------------------------------------------
	// Calibration sources: Zn65, n-H, Co60, n-Gd (same as EnergyConversion2.C)
	// ---------------------------------------------------------------
	const int nPoints = 4;
	const char* sourceNames[nPoints] = { "^{65}Zn", "n-H", "^{60}Co", "n-Gd" };
	double energy[nPoints]   = { 1.1116, 2.223, 2.506, 8.000 };
	double zero_err[nPoints] = { 0.0, 0.0, 0.0, 0.0 };

	// Mean (Z-scan averaged), same values as EnergyConversion2.C
	double npe_mean[nPoints]      = { 622.53, 1338.40, 1454.75, 4558.53 };
	double err_mean[nPoints]      = { TMath::Sqrt(5.10*5.10+0.42*0.42),
	                                   TMath::Sqrt(14.40*14.40+0.62*0.62),
	                                   TMath::Sqrt(12.20*12.20+0.17*0.17),
	                                   TMath::Sqrt(22.47*22.47+0.81*0.81) };

	// Center (Z=5mm, single run: 3930, 3969, 3943, 3969) stat(+)sys combined in quadrature
	double npe_center[nPoints]    = { 622.80, 1341.53, 1459.09, 4563.70 };
	double err_center[nPoints]    = { TMath::Sqrt(0.1832*0.1832+1.098*1.098),
	                                   TMath::Sqrt(0.6538*0.6538+0.512*0.512),
	                                   TMath::Sqrt(0.0624*0.0624+0.257*0.257),
	                                   TMath::Sqrt(0.6165*0.6165+1.943*1.943) };

	// MC correction factors (same physical detector response, independent of mean/center choice)
	double mc_c1[nPoints] = { 0.9995, 0.9993, 1.0549, 1.0604 };
	double mc_c2[nPoints] = { 0.9220, 0.9578, 0.9632, 0.9915 };
	double mc_c3[nPoints] = { 1.0194, 1.0168, 1.0162, 1.0078 };

	double npe_mean_corr[nPoints], npe_center_corr[nPoints];
	double err_mean_corr[nPoints], err_center_corr[nPoints];
	for (int i = 0; i < nPoints; ++i) {
		double f = mc_c1[i] * mc_c2[i] * mc_c3[i];
		npe_mean_corr[i]   = npe_mean[i]   * f;
		npe_center_corr[i] = npe_center[i] * f;
		err_mean_corr[i]   = err_mean[i]   * f;
		err_center_corr[i] = err_center[i] * f;
	}

	TGraphErrors *gMean = new TGraphErrors(nPoints, energy, npe_mean_corr, zero_err, err_mean_corr);
	gMean->SetMarkerStyle(20); gMean->SetMarkerColor(kBlack); gMean->SetLineColor(kBlack); gMean->SetMarkerSize(1.3);

	TGraphErrors *gCenter = new TGraphErrors(nPoints, energy, npe_center_corr, zero_err, err_center_corr);
	gCenter->SetMarkerStyle(21); gCenter->SetMarkerColor(kRed); gCenter->SetLineColor(kRed); gCenter->SetMarkerSize(1.3);

	TF1 *funcMean = new TF1("funcMean", "x * ([0] * (1.0 - [1] / (1.0 - TMath::Exp(-1.375*x - 0.0101))))", 0.8, 8.5);
	funcMean->SetParameters(607, 0.32); funcMean->SetParLimits(0, 400, 900); funcMean->SetParLimits(1, 0.0, 0.99);
	funcMean->SetLineColor(kBlack); funcMean->SetLineWidth(2);
	gMean->Fit("funcMean", "RMBQ");

	TF1 *funcCenter = new TF1("funcCenter", "x * ([0] * (1.0 - [1] / (1.0 - TMath::Exp(-1.375*x - 0.0101))))", 0.8, 8.5);
	funcCenter->SetParameters(607, 0.32); funcCenter->SetParLimits(0, 400, 900); funcCenter->SetParLimits(1, 0.0, 0.99);
	funcCenter->SetLineColor(kRed); funcCenter->SetLineWidth(2); funcCenter->SetLineStyle(2);
	gCenter->Fit("funcCenter", "RMBQ");

	TCanvas *c1 = new TCanvas("c1", "Mean vs Center: NPE Calibration", 900, 700);
	c1->SetLeftMargin(0.13); c1->SetBottomMargin(0.13);
	gMean->SetTitle("NPE Calibration: Mean vs Center(Z=5mm);Energy (MeV);Q_{npe}");
	gMean->Draw("AP");
	gCenter->Draw("P same");

	for (int i = 0; i < nPoints; ++i) {
		TLatex *tex = new TLatex();
		tex->SetTextFont(132); tex->SetTextSize(0.03); tex->SetTextColor(kGray+2);
		tex->DrawLatex(energy[i] + 0.1, npe_mean_corr[i] + 40, sourceNames[i]);
	}

	TLegend *leg = new TLegend(0.15, 0.72, 0.45, 0.87);
	leg->AddEntry(gMean, "Mean", "lp");
	leg->AddEntry(gCenter, "Center", "lp");
	leg->SetBorderSize(0); leg->SetFillStyle(0);
	leg->Draw();

	c1->SaveAs(RESULT_DIR "Compare_NPE_MeanVsCenter.png");

	double p0_mean = funcMean->GetParameter(0), p1_mean = funcMean->GetParameter(1);
	double p0_c    = funcCenter->GetParameter(0), p1_c    = funcCenter->GetParameter(1);

	double LY1_mean = p0_mean * (1.0 - p1_mean / (1.0 - TMath::Exp(-1.375*1.0 - 0.0101)));
	double LY1_c    = p0_c    * (1.0 - p1_c    / (1.0 - TMath::Exp(-1.375*1.0 - 0.0101)));

	std::cout << "\n=== NPE Calibration: Mean vs Center ===" << std::endl;
	std::cout << "  Mean:   p0=" << p0_mean << "  p1=" << p1_mean << "  LY(1MeV)=" << LY1_mean << " p.e./MeV" << std::endl;
	std::cout << "  Center: p0=" << p0_c    << "  p1=" << p1_c    << "  LY(1MeV)=" << LY1_c    << " p.e./MeV" << std::endl;
	std::cout << "  Diff: " << (LY1_c - LY1_mean) << " p.e./MeV (" << (LY1_c-LY1_mean)/LY1_mean*100 << " %)" << std::endl;

	// ---------------------------------------------------------------
	// Resolution vs Energy: all 7 sources, Mean vs Center
	// ---------------------------------------------------------------
	const int nRes = 7;
	const char* resNames[nRes] = { "^{137}Cs", "^{65}Zn", "^{22}Na(1.277)", "^{22}Na(Sum)", "n-H", "^{60}Co", "n-Gd" };
	double res_energy[nRes]  = { 0.662, 1.1116, 1.277, 2.299, 2.223, 2.506, 8.000 };
	double res_zero[nRes]    = { 0,0,0,0,0,0,0 };

	double res_mean[nRes]        = { 8.147, 6.620, 8.998, 5.903, 9.024, 5.219, 4.668 };
	double res_mean_sem[nRes]    = { 0.094, 0.045, 0.340, 0.158, 0.189, 0.049, 0.118 }; // stat (SEM)
	double res_mean_spat[nRes]   = { 0.231, 0.135, 0.961, 0.447, 0.598, 0.156, 0.374 }; // spatial (stdev over Z)
	double res_mean_err[nRes];
	for (int i = 0; i < nRes; ++i)
		res_mean_err[i] = TMath::Sqrt(res_mean_sem[i]*res_mean_sem[i] + res_mean_spat[i]*res_mean_spat[i]);

	// Center (Z=5mm): Cs137@3917, Zn65@3930, Na22(1.27)@3981, Na22(Sum)@3981, n-H@3969, Co60@3943, n-Gd@3969
	// error = sqrt(fit_stat^2 + fit_sys^2 + spatial^2); spatial borrowed from the same source's Z-scan spread,
	// since that physical position-dependence still applies even to a single-point measurement.
	double res_center[nRes]     = { 7.976, 6.512, 8.238, 5.544, 9.669, 5.080, 4.306 };
	double res_center_err[nRes] = { 0.234, 0.138, 0.962, 0.447, 0.604, 0.156, 0.375 };

	TGraphErrors *gResMean = new TGraphErrors(nRes, res_energy, res_mean, res_zero, res_mean_err);
	gResMean->SetMarkerStyle(20); gResMean->SetMarkerColor(kBlack); gResMean->SetLineColor(kBlack); gResMean->SetMarkerSize(1.3);

	TGraphErrors *gResCenter = new TGraphErrors(nRes, res_energy, res_center, res_zero, res_center_err);
	gResCenter->SetMarkerStyle(21); gResCenter->SetMarkerColor(kRed); gResCenter->SetLineColor(kRed); gResCenter->SetMarkerSize(1.3);

	TF1 *funcResMean = new TF1("funcResMean", "[0]/TMath::Sqrt(x) + [1]", 0.5, 8.5);
	funcResMean->SetParameters(8,1); funcResMean->SetLineColor(kBlack); funcResMean->SetLineWidth(2);
	gResMean->Fit("funcResMean", "RMBQ");

	TF1 *funcResCenter = new TF1("funcResCenter", "[0]/TMath::Sqrt(x) + [1]", 0.5, 8.5);
	funcResCenter->SetParameters(8,1); funcResCenter->SetLineColor(kRed); funcResCenter->SetLineWidth(2); funcResCenter->SetLineStyle(2);
	gResCenter->Fit("funcResCenter", "RMBQ");

	TCanvas *c2 = new TCanvas("c2", "Mean vs Center: Resolution", 900, 700);
	c2->SetLeftMargin(0.13); c2->SetBottomMargin(0.13);
	gResMean->SetTitle("Energy Resolution: Mean vs Center(Z=5mm);Energy (MeV);Resolution (%)");
	gResMean->Draw("AP");
	gResCenter->Draw("P same");

	gResMean->GetYaxis()->SetRangeUser(3.5, 11.0);

	// per-point offsets (x, y), hand-tuned against the rendered plot to clear both the
	// data markers and neighboring labels (no arrows).
	double labelDx[nRes] = { -0.15, -0.35,  0.05,  0.25,  0.35,  0.35, -0.90 };
	double labelDy[nRes] = {  0.45, -0.55,  0.45,  0.35,  0.45, -0.60,  0.40 };
	for (int i = 0; i < nRes; ++i) {
		TLatex *tex = new TLatex();
		tex->SetTextFont(132); tex->SetTextSize(0.025); tex->SetTextColor(kBlack);
		tex->DrawLatex(res_energy[i] + labelDx[i], res_mean[i] + labelDy[i], resNames[i]);
	}

	TLegend *leg2 = new TLegend(0.55, 0.72, 0.85, 0.87);
	leg2->AddEntry(gResMean, "Mean", "lp");
	leg2->AddEntry(gResCenter, "Center", "lp");
	leg2->SetBorderSize(0); leg2->SetFillStyle(0);
	leg2->Draw();

	c2->SaveAs(RESULT_DIR "Compare_Resolution_MeanVsCenter.png");

	std::cout << "\n=== Resolution Fit: Mean vs Center ===" << std::endl;
	std::cout << "  Mean:   R(E) = " << funcResMean->GetParameter(0) << "/sqrt(E) + " << funcResMean->GetParameter(1)
	          << "   chi2/ndf = " << funcResMean->GetChisquare() << "/" << funcResMean->GetNDF() << std::endl;
	std::cout << "  Center: R(E) = " << funcResCenter->GetParameter(0) << "/sqrt(E) + " << funcResCenter->GetParameter(1)
	          << "   chi2/ndf = " << funcResCenter->GetChisquare() << "/" << funcResCenter->GetNDF() << std::endl;
}

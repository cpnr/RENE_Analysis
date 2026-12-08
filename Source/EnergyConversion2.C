#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TMath.h>
#include <TPad.h>
#include <TStyle.h>
#include <TH2F.h>
#include <TLine.h>
#include <TLatex.h>
#include <TPaveStats.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include "../Essential/PathCondition.h"   // RESULT_DIR

void DrawSourceLabels(const double* xData, const double* yData, const char* const* names, int n,
                       const double* dx, const double* dy, double textSize) {
	for (int i = 0; i < n; ++i) {
		TLatex *t = new TLatex();
		t->SetTextFont(132); t->SetTextSize(textSize); t->SetTextColor(kBlack);
		t->DrawLatex(xData[i] + dx[i], yData[i] + dy[i], names[i]);
	}
}

void EnergyConversion2() {

	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz");
	gStyle->SetTitleFont(132, "t"); 
	gStyle->SetLabelFont(132, "xyz");
	gStyle->SetLegendFont(132);
	gStyle->SetStatFont(132);

	gStyle->SetOptStat(0);
	gStyle->SetOptFit(1111);
	gStyle->SetFrameLineWidth(2);

	const int nPoints = 4;  // Zn65, n-H, Co60, n-Gd

	// calibration points: Source/CalibrationPoints.dat
	std::string srcName[nPoints]; const char* sourceNames[nPoints];
	double energy[nPoints] = {0}, zero_err[nPoints] = {0}, npe_tot[nPoints] = {0}, err_spat[nPoints] = {0}, err_meas[nPoints] = {0};
	double resolution[nPoints] = {0}, err_resolution[nPoints] = {0};
	{
		std::ifstream fin("Source/CalibrationPoints.dat"); std::string line; int k = 0;
		while (std::getline(fin, line) && k < nPoints) {
			if (line.empty() || line[0] == '#') continue;
			std::stringstream ss(line);
			ss >> srcName[k] >> energy[k] >> npe_tot[k] >> err_spat[k] >> err_meas[k] >> resolution[k] >> err_resolution[k]; k++;
		}
		if (k != nPoints) { std::cout << "[ERROR] Source/CalibrationPoints.dat needs " << nPoints << " points" << std::endl; return; }
		for (int i = 0; i < nPoints; ++i) sourceNames[i] = srcName[i].c_str();
	}

	double srcLabelDx1[nPoints] = {  0.15, -0.75, -0.15, -1.55 };
	double srcLabelDy1[nPoints] = { -230, -380,   650,   350  };
	double srcLabelDx2[nPoints] = {  0.20, -0.75, -0.25, -0.90 };
	double srcLabelDy2[nPoints] = { -12,    10,     16,   14  };

	const int nRes = 5;
	const char* resSourceNames[nRes] = { "^{137}Cs", "^{65}Zn", "^{22}Na", /*"n-H",*/ "^{60}Co", "^{252}Cf(n-Gd)" };
	double res_energy[nRes]     = { 0.662, 1.1116, 2.299, /*2.223,*/ 2.506, 8.000 };
	double res_zero_err[nRes]   = { 0.0,   0.0,    0.0,   /*0.0,*/   0.0,   0.0   };
	double res_resolution[nRes]     = { 7.976, 6.512, 5.544, /*9.669,*/ 5.080, 4.306 };
	double res_err_resolution[nRes] = { 0.234, 0.138, 0.447, /*0.604,*/ 0.156, 0.375 };
	double res_npe[nRes]            = { 352.4, 622.8, 1253.8, /*1341.5,*/ 1458.6, 4561.1 };

	// MC Correction Factors
	double mc_c1[nPoints]  = {/*1.0,*/ 0.9995, /*1.007,  1.0942,*/ 0.9993, 1.0549, 1.0604};
	double err_c1[nPoints] = {/*0.0,*/ 0.0004, /*0.001,  0.0006,*/ 0.0008, 0.0003, 0.0004};

	double mc_c2[nPoints]  = {/*1.0,*/ 0.9220, /*0.9267, 0.9598,*/ 0.9578, 0.9632, 0.9915};
	double err_c2[nPoints] = {/*0.0,*/ 0.0003, /*0.0004, 0.0003,*/ 0.0003, 0.0002, 0.0002};

	double mc_c3[nPoints]  = {/*1.0,*/ 1.0194, /*1.0184, 1.0167,*/ 1.0168, 1.0162, 1.0078};
	double err_c3[nPoints] = {/*0.0,*/ 0.0006, /*0.0005, 0.0004,*/ 0.0004, 0.0003, 0.0003};

	double npe_tot_corr[nPoints];
	double err_tot[nPoints];
	double ly_tot[nPoints];
	double ly_tot_err[nPoints];

	for(int i = 0; i < nPoints; ++i) {
		double err_exp_sq = TMath::Power(err_spat[i], 2) + TMath::Power(err_meas[i], 2);
		double total_mc_factor = mc_c1[i] * mc_c2[i] * mc_c3[i];
		npe_tot_corr[i] = npe_tot[i] * total_mc_factor;

		double rel_err_sq = err_exp_sq / TMath::Power(npe_tot[i], 2);
		if (mc_c1[i] > 0) rel_err_sq += TMath::Power(err_c1[i] / mc_c1[i], 2);
		if (mc_c2[i] > 0) rel_err_sq += TMath::Power(err_c2[i] / mc_c2[i], 2);
		if (mc_c3[i] > 0) rel_err_sq += TMath::Power(err_c3[i] / mc_c3[i], 2);

		err_tot[i] = npe_tot_corr[i] * TMath::Sqrt(rel_err_sq);
		ly_tot[i] = npe_tot_corr[i] / energy[i];
		ly_tot_err[i] = err_tot[i] / energy[i];
	}

	TGraphErrors *gNpe = new TGraphErrors(nPoints, energy, npe_tot_corr, zero_err, err_tot);
	gNpe->SetMarkerStyle(20); gNpe->SetMarkerColor(kBlack); gNpe->SetLineColor(kBlack); gNpe->SetMarkerSize(1.3);

	TGraphErrors *gLYTotal = new TGraphErrors(nPoints, energy, ly_tot, zero_err, ly_tot_err);
	gLYTotal->SetMarkerStyle(20); gLYTotal->SetMarkerColor(kBlack); gLYTotal->SetLineColor(kBlack); gLYTotal->SetMarkerSize(1.3);

	TCanvas *c1 = new TCanvas("c1", "Energy Calibration", 1600, 800);

	TPad *padLeft = new TPad("padLeft", "Total NPE Plot", 0.0, 0.0, 0.5, 1.0);
	padLeft->SetBottomMargin(0.12); padLeft->SetLeftMargin(0.15); padLeft->SetRightMargin(0.05); padLeft->Draw();

	TPad *padRightTop = new TPad("padRightTop", "Light Yield Plot", 0.5, 0.35, 1.0, 1.0);
	padRightTop->SetBottomMargin(0.0); padRightTop->SetLeftMargin(0.12); padRightTop->SetRightMargin(0.05); padRightTop->Draw();

	TPad *padRightBot = new TPad("padRightBot", "Residual Plot", 0.5, 0.0, 1.0, 0.35);
	padRightBot->SetTopMargin(0.0); padRightBot->SetBottomMargin(0.30); padRightBot->SetLeftMargin(0.12); padRightBot->SetRightMargin(0.05); padRightBot->Draw();

	// -------------------------------------------------------------------------
	// Left Pad: Total NPE Plot
	// -------------------------------------------------------------------------
	padLeft->cd();
	gNpe->SetTitle("Energy Calibration (MeV vs Total NPE);Energy (MeV);Q_{npe}");
	gNpe->Draw("AP"); 

	TF1 *funcNpe = new TF1("funcNpe", "x * ([0] * (1.0 - [1] / (1.0 - TMath::Exp(-[2]*x - [3]))))", 0.8, 8.5);
	funcNpe->SetParameter(0, 607);
	funcNpe->SetParameter(1, 0.32);
	funcNpe->FixParameter(2, 1.375);  
	funcNpe->FixParameter(3, 0.0101); 
	funcNpe->SetParLimits(0, 400, 1500);
	funcNpe->SetParLimits(1, 0.0, 0.99);
	funcNpe->SetParNames("p0", "p1", "p2", "p3");
	funcNpe->SetLineColor(kBlue); funcNpe->SetLineWidth(2);

	gNpe->Fit("funcNpe", "RMB");
	gNpe->Draw("P same");

	gPad->Update(); 
	TPaveStats *st = (TPaveStats*)gNpe->GetListOfFunctions()->FindObject("stats");
	if (st) {
		st->SetX1NDC(0.18); st->SetX2NDC(0.48); st->SetY1NDC(0.65); st->SetY2NDC(0.85);
		st->Draw();        
	}

	DrawSourceLabels(energy, npe_tot_corr, sourceNames, nPoints, srcLabelDx1, srcLabelDy1, 0.055);

	padRightTop->cd();
	gLYTotal->SetTitle("NPE to MeV;;Charge/Energy (p.e./MeV)");
	gLYTotal->GetYaxis()->SetTitleSize(0.06); gLYTotal->GetYaxis()->SetTitleOffset(0.9);
	gLYTotal->GetYaxis()->SetLabelSize(0.05); gLYTotal->GetXaxis()->SetLabelSize(0.0);
	gLYTotal->Draw("AP"); 

	gLYTotal->GetYaxis()->SetRangeUser(480, 640);
	gLYTotal->GetYaxis()->SetNdivisions(510); 
	gLYTotal->GetXaxis()->SetLimits(0, 8.5);

	double p0 = funcNpe->GetParameter(0);
	double p1 = funcNpe->GetParameter(1);
	double p2 = funcNpe->GetParameter(2);
	double p3 = funcNpe->GetParameter(3);

	TF1 *funcLY = new TF1("funcLY", "[0] * (1.0 - [1] / (1.0 - TMath::Exp(-[2]*x - [3])))", 0.4, 8.5);
	funcLY->SetParameters(p0, p1, p2, p3);
	funcLY->SetLineColor(kBlue); funcLY->SetLineWidth(2);
	funcLY->Draw("same");
	gLYTotal->Draw("P same"); 

	DrawSourceLabels(energy, ly_tot, sourceNames, nPoints, srcLabelDx2, srcLabelDy2, 0.06);

	padRightBot->cd();
	padRightBot->SetGridy();

	double res_val[nPoints], res_val_err[nPoints];
	for(int i = 0; i < nPoints; ++i) {
		double fit_val = funcLY->Eval(energy[i]);
		res_val[i] = (ly_tot[i] - fit_val) / fit_val * 100.0;
		res_val_err[i] = ly_tot_err[i] / fit_val * 100.0;
	}

	TGraphErrors *gRes = new TGraphErrors(nPoints, energy, res_val, zero_err, res_val_err);
	gRes->SetTitle(";;(data-fit)/fit (%)");
	gRes->SetMarkerStyle(20); gRes->SetMarkerColor(kBlack); gRes->SetLineColor(kBlack); gRes->SetMarkerSize(1.3);

	gRes->Draw("AP");
	gRes->GetXaxis()->SetLimits(0, 8.5);
	gRes->GetXaxis()->SetTitle("Energy (MeV)");
	gRes->GetXaxis()->SetTitleSize(0.12); gRes->GetXaxis()->SetLabelSize(0.10); gRes->GetXaxis()->SetTitleOffset(1.0);
	gRes->GetYaxis()->SetTitleSize(0.12); gRes->GetYaxis()->SetLabelSize(0.10); gRes->GetYaxis()->SetTitleOffset(0.45);
	gRes->GetYaxis()->SetNdivisions(505);

	TLine *lineZero = new TLine(0, 0, 8.5, 0);
	lineZero->SetLineColor(kRed); lineZero->SetLineStyle(2); lineZero->SetLineWidth(2);
	lineZero->Draw("same");
	gRes->Draw("P same");

	std::cout << "  [Result] Light Yield at 1 MeV: " << funcLY->Eval(1.0) << " p.e./MeV" << std::endl;
	c1->Update();
	c1->SaveAs(RESULT_DIR "Energy_Calibration.png");

	TString comboPdf = RESULT_DIR "EnergyConversion_Summary.pdf";

	TCanvas *cLin = new TCanvas("cLin", "Linearity", 900, 700);
	cLin->SetBottomMargin(0.12); cLin->SetLeftMargin(0.15); cLin->SetRightMargin(0.05);
	gNpe->SetTitle("Linearity: Q_{npe} vs Energy;Energy (MeV);Q_{npe}");
	gNpe->Draw("AP");
	DrawSourceLabels(energy, npe_tot_corr, sourceNames, nPoints, srcLabelDx1, srcLabelDy1, 0.055);
	cLin->Update();
	cLin->Print(comboPdf + "(");

	TCanvas *cConv = new TCanvas("cConv", "Conversion", 900, 700);
	TPad *pTop = new TPad("pTop", "", 0.0, 0.30, 1.0, 1.0);
	pTop->SetBottomMargin(0.02); pTop->SetLeftMargin(0.15); pTop->SetRightMargin(0.05); pTop->Draw();
	TPad *pBot = new TPad("pBot", "", 0.0, 0.0, 1.0, 0.30);
	pBot->SetTopMargin(0.02); pBot->SetBottomMargin(0.30); pBot->SetLeftMargin(0.15); pBot->SetRightMargin(0.05); pBot->Draw();

	pTop->cd();
	gLYTotal->SetTitle("Conversion: NPE to MeV;;Charge/Energy (p.e./MeV)");
	gLYTotal->GetYaxis()->SetTitleSize(0.06); gLYTotal->GetYaxis()->SetTitleOffset(1.0);
	gLYTotal->GetYaxis()->SetLabelSize(0.06); gLYTotal->GetXaxis()->SetLabelSize(0.00);
	gLYTotal->Draw("AP");
	gLYTotal->GetYaxis()->SetRangeUser(480, 640);
	gLYTotal->GetXaxis()->SetLimits(0, 8.5);
	funcLY->Draw("same");
	gLYTotal->Draw("P same");
	DrawSourceLabels(energy, ly_tot, sourceNames, nPoints, srcLabelDx2, srcLabelDy2, 0.06);

	TPaveText *statConv = new TPaveText(0.55, 0.15, 0.93, 0.42, "NDC");
	statConv->SetTextFont(132); statConv->SetTextSize(0.040); statConv->SetTextAlign(12);
	statConv->SetFillColor(0); statConv->SetBorderSize(3);
	statConv->AddText(Form("#chi^{2} / ndf = %.3f / %d", funcNpe->GetChisquare(), funcNpe->GetNDF()));
	statConv->AddText(Form("p0 = %.2f #pm %.2f", funcNpe->GetParameter(0), funcNpe->GetParError(0)));
	statConv->AddText(Form("p1 = %.4f #pm %.4f", funcNpe->GetParameter(1), funcNpe->GetParError(1)));
	statConv->AddText(Form("p2 = %.4f", funcNpe->GetParameter(2)));
	statConv->AddText(Form("p3 = %.4f", funcNpe->GetParameter(3)));
	statConv->Draw();

	pBot->cd(); pBot->SetGridy();
	gRes->GetXaxis()->SetTitleSize(0.13); gRes->GetXaxis()->SetLabelSize(0.13);
	gRes->GetYaxis()->SetTitleSize(0.13); gRes->GetYaxis()->SetLabelSize(0.13); gRes->GetYaxis()->SetTitleOffset(0.4);
	gRes->Draw("AP"); lineZero->Draw("same"); gRes->Draw("P same");
	cConv->Update();
	cConv->Print(comboPdf);

	TGraphErrors *gRes2 = new TGraphErrors(nRes, res_energy, res_resolution, res_zero_err, res_err_resolution);
	gRes2->SetMarkerStyle(20); gRes2->SetMarkerColor(kBlack); gRes2->SetLineColor(kBlack); gRes2->SetMarkerSize(1.3);
	gRes2->SetTitle("Energy Resolution vs Energy;True Energy (MeV);Resolution (%)");

	TCanvas *c2 = new TCanvas("c2", "Energy Resolution", 900, 700);
	c2->SetLeftMargin(0.13); c2->SetBottomMargin(0.13);
	gRes2->Draw("AP");
	gRes2->GetYaxis()->SetRangeUser(3.5, 11.0);
    gRes2->GetXaxis()->SetTitleSize(0.06);
    gRes2->GetYaxis()->SetTitleSize(0.06);
    gRes2->GetXaxis()->SetLabelSize(0.06);
    gRes2->GetYaxis()->SetLabelSize(0.06);
    gRes2->GetYaxis()->SetTitleOffset(0.7);

	TF1 *funcRes = new TF1("funcRes", "[0]/TMath::Sqrt(x) + [1]", 0.5, 8.5);
	funcRes->SetParameters(8, 1);
	gRes2->Fit("funcRes", "RMB");
	funcRes->SetLineColor(kBlue); funcRes->SetLineWidth(2);
	gRes2->Draw("P same");

	gPad->Update();
	TPaveStats *stRes = (TPaveStats*)gRes2->GetListOfFunctions()->FindObject("stats");
	if (stRes) {
		stRes->SetX1NDC(0.60); stRes->SetX2NDC(0.88); stRes->SetY1NDC(0.68); stRes->SetY2NDC(0.88);
		stRes->Draw();
	}

	double resLabelDx[nRes] = { 0.12 , 0.12,  0.05,  0.15, -1.85 };
	double resLabelDy[nRes] = { 0.40, 0.40,  1.00, -0.55,  0.40 };
	DrawSourceLabels(res_energy, res_resolution, resSourceNames, nRes, resLabelDx, resLabelDy, 0.05);

	double p0Res = funcRes->GetParameter(0), p1Res = funcRes->GetParameter(1);
	double resAt1MeV = funcRes->Eval(1.0), sigmaAt1MeV = resAt1MeV / 100.0 * 1.0 * 1000.0; // keV
//	TLatex *formulaRes = new TLatex();
//	formulaRes->SetNDC(); formulaRes->SetTextFont(132); formulaRes->SetTextSize(0.045); formulaRes->SetTextColor(kBlack);
//	formulaRes->DrawLatex(0.30, 0.45, Form("R(E) = %.3f / #sqrt{E} + %.3f", p0Res, p1Res));

	c2->Update();
	c2->SaveAs(RESULT_DIR "Energy_Resolution.png");

	// Page 3 of the combo PDF (Linearity, Conversion already printed above).
	TCanvas *cResPage = new TCanvas("cResPage", "Resolution", 900, 700);
	cResPage->SetLeftMargin(0.13); cResPage->SetBottomMargin(0.13);
	gRes2->Draw("AP");
	gRes2->GetYaxis()->SetRangeUser(3.5, 11.0);
	funcRes->Draw("same"); gRes2->Draw("P same");
	DrawSourceLabels(res_energy, res_resolution, resSourceNames, nRes, resLabelDx, resLabelDy, 0.05);
	cResPage->Update();
	cResPage->Print(comboPdf + ")");
	std::cout << "\n  [OUTPUT] " << comboPdf << std::endl;

	TF1 *funcSigmaE = new TF1("funcSigmaE", "(funcRes)/100.0 * x", 0.5, 8.5);
	std::cout << "\n  [Resolution] R(E) = " << funcRes->GetParameter(0) << "/sqrt(E) + "
	          << funcRes->GetParameter(1) << "  (%)" << std::endl;
	std::cout << "  [Resolution] sigma_E(E) [MeV] at sample energies:" << std::endl;
	for (double E : {0.662, 1.1116, 1.277, 2.223, 2.299, 2.506, 8.0}) {
		std::cout << "    E = " << E << " MeV  ->  R = " << funcRes->Eval(E)
		          << " %,  sigma_E = " << funcSigmaE->Eval(E) << " MeV" << std::endl;
	}
}

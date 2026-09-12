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

void EnergyConversion() {

	gStyle->SetTextFont(132);
	gStyle->SetTitleFont(132, "xyz");
	gStyle->SetTitleFont(132, "t"); 
	gStyle->SetLabelFont(132, "xyz");
	gStyle->SetLegendFont(132);
	gStyle->SetStatFont(132);

	gStyle->SetOptStat(0);
	gStyle->SetOptFit(1111);
	gStyle->SetFrameLineWidth(2);

	const int nPoints = 7;

	const char* sourceNames[nPoints] = {
		"^{137}Cs", 
		"^{65}Zn", 
		"^{22}Na", 
		"^{22}Na(2#gamma)", 
		"n-H", 
		"^{60}Co", 
		"n-Gd"
	};

	// Cs137, Zn65, Na(r), Na22(2r), nH, Co60(2r), Cf252(nGd)
	double energy[nPoints]    = {0.662,  1.115,  1.275,   2.297,   2.223,   2.306,   8.000};
	double zero_err[nPoints]  = {0.0,    0.0,    0.0,     0.0,     0.0,     0.0,     0.0};
	double npe_tot[nPoints]   = {351.07, 622.53, 688.0,   1246.85, 1338.40, 1454.75, 4562.41};
	// 1) Spatial Error (Only Z-axis)
	double err_spat[nPoints]  = {3.14,   5.10,   15.35,   15.35,  14.40,  12.20,   22.47};
	// 2) Measured Error (Statistical Error) 
	double err_meas[nPoints]  = {0.87,   0.42,   0.62,    0.22,   0.62,   0.17,    0.81};

	double err_tot[nPoints];
	double ly_tot[nPoints];
	double ly_tot_err[nPoints];

	for(int i = 0; i < nPoints; ++i) {
		err_tot[i] = TMath::Sqrt(TMath::Power(err_spat[i], 2) + TMath::Power(err_meas[i], 2));
		ly_tot[i] = npe_tot[i] / energy[i];
		ly_tot_err[i] = err_tot[i] / energy[i];
	}

	TGraphErrors *gNpe = new TGraphErrors(nPoints, energy, npe_tot, zero_err, err_tot);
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

	padLeft->cd();
	gNpe->SetTitle("Energy Calibration (MeV vs Total NPE);Energy (MeV);Q_{npe}");
	gNpe->Draw("AP"); 

	TF1 *funcNpe = new TF1("funcNpe", "[0] * (1.0 - [1] / (1.0 - TMath::Exp(-[2]*x - [3])))", 0.4, 8.5);
	funcNpe->SetParameter(0, 700);
	funcNpe->SetParameter(1, 0.1281);
	funcNpe->SetParameter(2, 0.00196);
	funcNpe->SetParameter(3, 0.1368);
	funcNpe->SetParNames("p0", "p1", "p2", "p3");
	funcNpe->SetLineColor(kBlue); funcNpe->SetLineWidth(2);

	gNpe->Fit("funcNpe", "RM");
	gNpe->Draw("P same");

	gPad->Update(); 
	TPaveStats *st = (TPaveStats*)gNpe->GetListOfFunctions()->FindObject("stats");
	if (st) {
		st->SetX1NDC(0.18); st->SetX2NDC(0.48); st->SetY1NDC(0.65); st->SetY2NDC(0.85);
		st->Draw();        
	}

	padRightTop->cd();
	gLYTotal->SetTitle("NPE to MeV;;Q_{raw} / E_{true} (p.e./MeV)"); 
	gLYTotal->GetYaxis()->SetTitleSize(0.06); gLYTotal->GetYaxis()->SetTitleOffset(0.9);
	gLYTotal->GetYaxis()->SetLabelSize(0.05); gLYTotal->GetXaxis()->SetLabelSize(0.0);
	gLYTotal->Draw("AP"); 

	gLYTotal->GetYaxis()->SetRangeUser(450, 650); 
	gLYTotal->GetXaxis()->SetLimits(0, 8.5);

	double p0 = funcNpe->GetParameter(0);
	double p1 = funcNpe->GetParameter(1);
	double p2 = funcNpe->GetParameter(2);
	double p3 = funcNpe->GetParameter(3);

	std::string empirical = "Empirical Fit: f(E) = [ p_{0} #times (1 - #frac{p_{1}}{1 - e^{-p_{2}E - p_{3}}}) ] / E";

	TF1 *funcLY = new TF1("funcLY", "([0] * (1.0 - [1] / (1.0 - TMath::Exp(-[2]*x - [3])))) / x", 0.4, 8.5);
	funcLY->SetParameters(p0, p1, p2, p3);
	funcLY->SetLineColor(kBlue); funcLY->SetLineWidth(2);
	funcLY->Draw("same");
	gLYTotal->Draw("P same"); 

	for(int i = 0; i < nPoints; ++i) {
		TLatex *tex = new TLatex();
		tex->SetTextFont(132);
		tex->SetTextSize(0.045);

		double x_pos = energy[i];
		double y_pos = ly_tot[i];

		if (i == 0) { // Cs137
			tex->SetTextAlign(23); 
			tex->DrawLatex(x_pos+0.35, y_pos - 1, sourceNames[i]);
		}
		else if (i == 1) { // Zn65
			tex->SetTextAlign(23); 
			tex->DrawLatex(x_pos+0.35, y_pos - 1, sourceNames[i]);
		}
		else if (i == 2) { // Na22
			tex->SetTextAlign(23); 
			tex->DrawLatex(x_pos, y_pos - 10, sourceNames[i]);
		}
		else if (i == 3) { // n-H
			tex->SetTextAlign(21); 
			tex->DrawLatex(x_pos-0.35, y_pos-5, sourceNames[i]);
		}
		else if (i == 4) { // Co60
			tex->SetTextAlign(23); 
			tex->DrawLatex(x_pos+0.35, y_pos - 1, sourceNames[i]);
		}
		else if (i == 5) { // n-Gd
			tex->SetTextAlign(32); 
			tex->DrawLatex(x_pos - 0.15, y_pos + 15, sourceNames[i]);
		}
	}


	padRightBot->cd();
	padRightBot->SetGridy();

	double res_val[nPoints];
	for(int i = 0; i < nPoints; ++i) {
		double fit_val = funcLY->Eval(energy[i]);
		res_val[i] = ly_tot[i] - fit_val;
	}

	TGraphErrors *gRes = new TGraphErrors(nPoints, energy, res_val, zero_err, ly_tot_err);
	gRes->SetTitle(";;Data - Fit");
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
	c1->SaveAs("Energy_Calibration.png"); 
}

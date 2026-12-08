#include "../Essential/PathCondition.h"
#include "../Essential/Format.cc"
#include <iostream>
#include "TTree.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TCut.h"
#include "TStyle.h"
#include "TLegend.h"

void QualityCheck() {

	gStyle->SetOptStat(0);
	gStyle->SetPalette(57); 
	gStyle->SetTitleFont(22, "T");
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetLabelFont(132, "XYZ");
	gStyle->SetLabelSize(0.05);
	gStyle->SetTitleSize(0.05,"XYZ");

	TTree *t = new TTree("t", "Summary Data");
	// CSV RunID, Tot_B, Tot_1, Tot_5, Tot_10, Tot_30, Ch0_B, ...
	t->ReadFile("./SampleFiles/Calibration/summary_results.csv", 
			"run/I:t_b/D:t_1/D:t_5/D:t_10/D:t_30/D:c0_b/D:c0_1/D:c0_5/D:c0_10/D:c0_30/D:c1_b/D:c1_1/D:c1_5/D:c1_10/D:c1_30");

	TCut cutTotal = "t_b < -0.4";
	TCut cutCh0   = "c0_b < -0.4";
	TCut cutCh1   = "c1_b < -0.4";

	TCanvas *c1 = new TCanvas("c1", "Error Distribution Box Plot", 1200, 600);
	c1->Divide(3, 1);

	// =========================================================
	// [1] Total Mean 
	// =========================================================
	c1->cd(1);
	gPad->SetGridy();
	gPad->SetBottomMargin(0.2);	gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.15);

	TH2D *hTotal = new TH2D("hTotal", "Total - Mean Uncertainty Distribution;Sampling duration [min];Uncertainty [%]", 4, 0, 4, 500, 0, 0.15);
	hist2d_label_format(hTotal);
	hTotal->GetXaxis()->SetTitleSize(0.06);
	hTotal->GetYaxis()->SetTitleSize(0.06);
	hTotal->GetYaxis()->SetLabelSize(0.07);
	hTotal->GetXaxis()->SetLabelSize(0.07);
	hTotal->GetXaxis()->SetBinLabel(1, "1 min");
	hTotal->GetXaxis()->SetBinLabel(2, "5 min");
	hTotal->GetXaxis()->SetBinLabel(3, "10 min");
	hTotal->GetXaxis()->SetBinLabel(4, "30 min");
	hTotal->GetYaxis()->SetTitleOffset(1.6);

	t->Draw("t_1:0.5 >>+ hTotal", cutTotal, "goff");
	t->Draw("t_5:1.5 >>+ hTotal", cutTotal, "goff");
	t->Draw("t_10:2.5 >>+ hTotal", cutTotal, "goff");
	t->Draw("t_30:3.5 >>+ hTotal", cutTotal, "goff");

	//CANDLE(FillStyle) -> 10011 (Box width, No mean line, No mean err, Fill box, Show outliers)
	hTotal->Draw("CANDLE(11111)"); 
	//hTotal->Draw("VIOLIN"); 

	// =========================================================
	// [2] Ch0 Mean 
	// =========================================================
	c1->cd(2);
	gPad->SetGridy();

	gPad->SetBottomMargin(0.2);	gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.15);

	TH2D *hCh0 = new TH2D("hCh0", "Ch0 - Mean Uncertainty Distribution;Sampling duration [min];Uncertainty [%]", 4, 0, 4, 500, 0, 0.15);
	hist2d_label_format(hCh0);

	hCh0->GetXaxis()->SetTitleSize(0.06);
	hCh0->GetYaxis()->SetTitleSize(0.06);
	hCh0->GetYaxis()->SetLabelSize(0.07);
	hCh0->GetXaxis()->SetLabelSize(0.07);
	hCh0->GetXaxis()->SetBinLabel(1, "1 min");
	hCh0->GetXaxis()->SetBinLabel(2, "5 min");
	hCh0->GetXaxis()->SetBinLabel(3, "10 min");
	hCh0->GetXaxis()->SetBinLabel(4, "30 min");
	hCh0->GetYaxis()->SetTitleOffset(1.6);

	t->Draw("c0_1:0.5 >>+ hCh0", cutCh0, "goff");
	t->Draw("c0_5:1.5 >>+ hCh0", cutCh0, "goff");
	t->Draw("c0_10:2.5 >>+ hCh0", cutCh0, "goff");
	t->Draw("c0_30:3.5 >>+ hCh0", cutCh0, "goff");

	hCh0->Draw("CANDLE(11111)");
	//hCh0->Draw("VIOLIN");

	// =========================================================
	// [3] Ch1 Mean 
	// =========================================================
	c1->cd(3);
	gPad->SetGridy();
	
	gPad->SetBottomMargin(0.2);	gPad->SetLeftMargin(0.2); gPad->SetRightMargin(0.15);

	TH2D *hCh1 = new TH2D("hCh1", "Ch1 - Mean Uncertainty Distribution;Sampling duration [min];Uncertainty [%]", 4, 0, 4, 500, 0, 0.15);
	hist2d_label_format(hCh1);
	hCh1->GetXaxis()->SetTitleSize(0.06);
	hCh1->GetYaxis()->SetTitleSize(0.06);
	hCh1->GetYaxis()->SetLabelSize(0.07);
	hCh1->GetXaxis()->SetLabelSize(0.07);

	hCh1->GetXaxis()->SetBinLabel(1, "1 min");
	hCh1->GetXaxis()->SetBinLabel(2, "5 min");
	hCh1->GetXaxis()->SetBinLabel(3, "10 min");
	hCh1->GetXaxis()->SetBinLabel(4, "30 min");
	hCh1->GetYaxis()->SetTitleOffset(1.6);

	t->Draw("c1_1:0.5 >>+ hCh1", cutCh1, "goff");
	t->Draw("c1_5:1.5 >>+ hCh1", cutCh1, "goff");
	t->Draw("c1_10:2.5 >>+ hCh1", cutCh1, "goff");
	t->Draw("c1_30:3.5 >>+ hCh1", cutCh1, "goff");

	hCh1->Draw("CANDLE(11111)");

	c1->SaveAs(SAMPLE_DIR "Calibration/OptimalTime_BoxPlot.pdf");
}

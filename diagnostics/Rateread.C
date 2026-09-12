#include <iostream>
#include <vector>
#include <string>

#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLine.h"
#include "TAxis.h"
#include "TPad.h"
#include "TSystem.h"

#include "../analysis/src/Format.cc"

void Rateread(int run) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(1);
	gStyle->SetTitleFont(132, "XYZ"); 
	gStyle->SetTitleFont(22, "T");
	gStyle->SetLabelFont(132, "XYZ");

	char run_str[100]; 
	sprintf(run_str, "%06d", run);

	TString inFileName = Form("./SampleFiles/Results_Step2/Result_Run%s.root", run_str);
	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) { 
		std::cerr << "[ERROR] Cannot open file: " << inFileName << std::endl; 
		return; 
	}

	TTree *tSub = (TTree*)fIn->Get("T_Subrun");
	if (!tSub) { 
		std::cerr << "[ERROR] T_Subrun tree not found in file!" << std::endl; 
		fIn->Close();
		return; 
	}

	Int_t subrun_id;
	Double_t timestamp, rate, raw_rate;

	tSub->SetBranchAddress("subrun_id", &subrun_id);
	tSub->SetBranchAddress("timestamp", &timestamp);
	tSub->SetBranchAddress("rate", &rate);

	bool hasRawRate = false;
	if (tSub->GetBranch("raw_rate")) {
		tSub->SetBranchAddress("raw_rate", &raw_rate);
		hasRawRate = true;
	} else {
		raw_rate = 0;
		std::cout << "[WARNING] 'raw_rate' branch not found! Only Cut Rate will be drawn." << std::endl;
	}

	TGraph *gCutRate = new TGraph();
	TGraph *gRawRate = new TGraph();

	Long64_t nEntries = tSub->GetEntries();
	if (nEntries == 0) {
		std::cout << "[WARNING] No entries in T_Subrun." << std::endl;
		fIn->Close();
		return;
	}

	tSub->GetEntry(0);
	double startT = timestamp;

	double sumCutRate = 0;
	double sumRawRate = 0;
	int countCut = 0;
	int countRaw = 0;

	for (Long64_t i = 0; i < nEntries; ++i) {
		tSub->GetEntry(i);

		// 시간(분) 변환: timestamp는 나노초 단위
		double t_min = (timestamp - startT) * 1.0e-9 / 60.0;

		// Cut Rate 저장
		if (rate > 0) {
			gCutRate->SetPoint(countCut, t_min, rate);
			sumCutRate += rate;
			countCut++;
		}

		// Raw Rate 저장
		if (hasRawRate && raw_rate > 0) {
			gRawRate->SetPoint(countRaw, t_min, raw_rate);
			sumRawRate += raw_rate;
			countRaw++;
		}
	}
	double meanCutRate = (countCut > 0) ? sumCutRate / countCut : 0;
	double meanRawRate = (countRaw > 0) ? sumRawRate / countRaw : 0;

	TString title = Form("Run %d - Rate", run);
	TCanvas *c1 = new TCanvas("cRate", "Rate Trend", 1200, 800);
	c1->SetGrid();
	c1->SetLeftMargin(0.12);
	c1->SetRightMargin(0.05);
	c1->SetTopMargin(0.10);
	c1->SetBottomMargin(0.15);

	double txtSz = 0.05;

	if (hasRawRate && countRaw > 0) {
		gRawRate->SetTitle(title);
		gRawRate->GetYaxis()->SetTitle("Trigger Rate [Hz]");
		gRawRate->GetXaxis()->SetTitle("Time [min]");

		gRawRate->GetYaxis()->SetTitleSize(txtSz);
		gRawRate->GetYaxis()->SetLabelSize(txtSz);
		gRawRate->GetYaxis()->SetTitleOffset(1.1);

		gRawRate->GetXaxis()->SetTitleSize(txtSz);
		gRawRate->GetXaxis()->SetLabelSize(txtSz);

		gRawRate->SetMarkerStyle(24); 
		gRawRate->SetMarkerSize(1.2); 
		gRawRate->SetMarkerColor(kGray+2); 
		gRawRate->SetLineColor(kGray+2);

		double min_y = gCutRate->GetHistogram()->GetMinimum();
		double max_y = gRawRate->GetHistogram()->GetMaximum();
		gRawRate->GetYaxis()->SetRangeUser(min_y * 0.95, max_y * 1.05);

		gRawRate->Draw("APL");
	}

	if (countCut > 0) {
		if (!hasRawRate || countRaw == 0) {
			gCutRate->SetTitle(title);
			gCutRate->GetYaxis()->SetTitle("Trigger Rate [Hz]");
			gCutRate->GetXaxis()->SetTitle("Time [min]");

			gCutRate->GetYaxis()->SetTitleSize(txtSz);
			gCutRate->GetYaxis()->SetLabelSize(txtSz);
			gCutRate->GetYaxis()->SetTitleOffset(1.1);

			gCutRate->GetXaxis()->SetTitleSize(txtSz);
			gCutRate->GetXaxis()->SetLabelSize(txtSz);
			gCutRate->Draw("APL");
		} else {
			gCutRate->Draw("PL SAME");
		}

		gCutRate->SetMarkerStyle(20); 
		gCutRate->SetMarkerSize(1.2); 
		gCutRate->SetMarkerColor(kBlack); 
		gCutRate->SetLineColor(kBlack);
	}

	double x_min = (countRaw > 0) ? gRawRate->GetXaxis()->GetXmin() : gCutRate->GetXaxis()->GetXmin();
	double x_max = (countRaw > 0) ? gRawRate->GetXaxis()->GetXmax() : gCutRate->GetXaxis()->GetXmax();

	TLine *lineRaw = nullptr;
	TLine *lineCut = nullptr;

	if (hasRawRate && countRaw > 0) {
		lineRaw = new TLine(x_min, meanRawRate, x_max, meanRawRate);
		lineRaw->SetLineColor(kGray+2);
		lineRaw->SetLineStyle(7); // 점선
		lineRaw->SetLineWidth(2);
		lineRaw->Draw("SAME");
	}

	if (countCut > 0) {
		lineCut = new TLine(x_min, meanCutRate, x_max, meanCutRate);
		lineCut->SetLineColor(kRed);
		lineCut->SetLineStyle(2); // 점선
		lineCut->SetLineWidth(2);
		lineCut->Draw("SAME");
	}

		TLegend *leg = new TLegend(0.65, 0.70, 0.90, 0.88);
	leg->SetBorderSize(1); 
	leg->SetFillColor(kWhite); 
	leg->SetTextFont(132); 
	leg->SetTextSize(0.04);

	if (hasRawRate && countRaw > 0) {
		leg->AddEntry(gRawRate, Form("Raw Rate (Mean: %.1f Hz)", meanRawRate), "pl");
		leg->AddEntry(lineRaw, "Raw Rate Mean", "l");
	}
	if (countCut > 0) {
		leg->AddEntry(gCutRate, Form("Cut Rate (Mean: %.1f Hz)", meanCutRate), "pl");
		leg->AddEntry(lineCut, "Cut Rate Mean", "l");
	}
	leg->Draw();

	TString outDir = "./SampleFiles/Results_Step2/";
	gSystem->mkdir(outDir, kTRUE);

	TString outPdf = outDir + Form("RateTrend_Run%s.pdf", run_str);
	c1->Print(outPdf);

	fIn->Close();
}

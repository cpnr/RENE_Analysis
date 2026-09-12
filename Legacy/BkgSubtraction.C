#include <TFile.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>

void BkgSubtraction(int sourceRun, int bkgRun) {
	TString inputDir = "/scratch/junkyo/SampleFiles/Results_Step2/";
	
	TFile *fSrc = TFile::Open(inputDir + Form("Result_Run%06d.root", sourceRun), "READ");
	TFile *fBkg = TFile::Open(inputDir + Form("Result_Run%06d.root", bkgRun), "READ");
	if (!fSrc || !fBkg) {
		std::cerr << "[ERROR] Cannot open input ROOT files!" << std::endl;
		return;
	}

	TString cutHists[3] = {"Main_Q_ch0", "Main_Q_ch1", "hTotQ"};
	TString rawHists[3] = {"Main_Q_raw_ch0", "Main_Q_raw_ch1", "hTotQ_raw"};

	bool hasValidHist = false;
	for (int i = 0; i < 3; i++) {
		if (fSrc->Get(cutHists[i]) && fBkg->Get(cutHists[i])) hasValidHist = true;
		if (fSrc->Get(rawHists[i]) && fBkg->Get(rawHists[i])) hasValidHist = true;
	}

	if (!hasValidHist) {
		std::cerr << "[WARNING] No matching histograms found between Source and BKG files." << std::endl;
		return;
	}

	TFile *fOut = new TFile(inputDir + Form("Subtracted_Src%06d_Bkg%06d.root", sourceRun, bkgRun), "RECREATE");

	TString pdfFileName = inputDir + Form("Subtracted_Combined_Src%06d_Bkg%06d.pdf", sourceRun, bkgRun);

	TCanvas *cDummy = new TCanvas("cDummy", "Dummy", 1800, 500);
	cDummy->Print(pdfFileName + "["); 

	TCanvas *cRaw = new TCanvas("cRaw", "RAW Subtraction", 1800, 500); 
	cRaw->Divide(3, 1);
	bool hasRawData = false;
	double TempRange = 8000;

	for (int i = 0; i < 3; i++) {
		TH1D *hSrc = (TH1D*)fSrc->Get(rawHists[i]);
		TH1D *hBkg = (TH1D*)fBkg->Get(rawHists[i]);
		
		if (!hSrc || !hBkg) continue;
		hasRawData = true;

		cRaw->cd(i + 1);
		gPad->SetLeftMargin(0.15); 
		gPad->SetBottomMargin(0.15);
		gPad->SetRightMargin(0.10);
		gPad->SetTopMargin(0.12);

		TH1D *hSig = (TH1D*)hSrc->Clone(rawHists[i] + "_Subtracted");
		hSig->SetTitle(Form("%s (Raw Src - BKG);NPE;Rate [Hz/bin]", rawHists[i].Data()));
		hSig->Add(hBkg, -1.0);

		hSrc->SetLineColor(kBlack);   hSrc->SetLineWidth(1);
		hBkg->SetLineColor(kGray+2);  hBkg->SetLineWidth(1); hBkg->SetLineStyle(2);
		hSig->SetLineColor(kRed);     hSig->SetLineWidth(1);
		
		hSrc->GetXaxis()->SetTitleSize(0.05);  hSrc->GetXaxis()->SetLabelSize(0.04);
		hSrc->GetYaxis()->SetTitleSize(0.05);  hSrc->GetYaxis()->SetLabelSize(0.04);
		hSrc->GetYaxis()->SetTitleOffset(1.3);

		double srcMax = hSrc->GetMaximum();
		//hSrc->GetYaxis()->SetRangeUser(-0.05 * srcMax, srcMax * 1.2);
		hSrc->GetYaxis()->SetRangeUser(0, srcMax * 1.2);
		
		hSrc->GetXaxis()->SetRangeUser(0, TempRange);
		if(i==0||i==1) hSrc->GetXaxis()->SetRangeUser(0, TempRange/2);

		hSrc->Draw("HIST");
		hBkg->Draw("SAME HIST");
		hSig->Draw("SAME HIST E");

		TLegend *leg = new TLegend(0.48, 0.58, 0.88, 0.78);
		leg->SetTextFont(42); leg->SetTextSize(0.04); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hSrc, Form("Src (%d)", sourceRun), "l");
		leg->AddEntry(hBkg, Form("BKG (%d)", bkgRun), "l");
		leg->AddEntry(hSig, "Subtracted", "l");
		leg->Draw();

		fOut->cd();
		hSig->Write();
	}
	if (hasRawData) {
		cRaw->Print(pdfFileName);
	}
	delete cRaw;

	TCanvas *cCut = new TCanvas("cCut", "VETO Cut Subtraction", 1800, 500);
	cCut->Divide(3, 1);
	bool hasCutData = false;

	for (int i = 0; i < 3; i++) {
		TH1D *hSrc = (TH1D*)fSrc->Get(cutHists[i]);
		TH1D *hBkg = (TH1D*)fBkg->Get(cutHists[i]);
		
		if (!hSrc || !hBkg) continue;
		hasCutData = true;

		cCut->cd(i + 1);
		gPad->SetLeftMargin(0.15); 
		gPad->SetBottomMargin(0.15);
		gPad->SetRightMargin(0.10);
		gPad->SetTopMargin(0.12);

		TH1D *hSig = (TH1D*)hSrc->Clone(cutHists[i] + "_Subtracted");
		hSig->SetTitle(Form("%s (Source - BKG);NPE;Rate [Hz/bin]", cutHists[i].Data()));
		hSig->Add(hBkg, -1.0);

		hSrc->SetLineColor(kBlack);   hSrc->SetLineWidth(1);
		hBkg->SetLineColor(kGray+2);  hBkg->SetLineWidth(1); hBkg->SetLineStyle(2);
		hSig->SetLineColor(kRed);     hSig->SetLineWidth(1);
		
		hSrc->GetXaxis()->SetTitleSize(0.05);  hSrc->GetXaxis()->SetLabelSize(0.04);
		hSrc->GetYaxis()->SetTitleSize(0.05);  hSrc->GetYaxis()->SetLabelSize(0.04);
		hSrc->GetYaxis()->SetTitleOffset(1.3);

		double srcMax = hSrc->GetMaximum();
		//hSrc->GetYaxis()->SetRangeUser(-0.05 * srcMax, srcMax * 1.2);
		hSrc->GetYaxis()->SetRangeUser(0, srcMax * 1.2);
		hSrc->GetXaxis()->SetRangeUser(0, TempRange);
		if(i==0||i==1) hSrc->GetXaxis()->SetRangeUser(0, TempRange/2);
		hSrc->Draw("HIST");
		hBkg->Draw("SAME HIST");
		hSig->Draw("SAME HIST E");

		TLegend *leg = new TLegend(0.48, 0.58, 0.88, 0.78);
		leg->SetTextFont(42); leg->SetTextSize(0.04); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hSrc, Form("Src (%d)", sourceRun), "l");
		leg->AddEntry(hBkg, Form("BKG (%d)", bkgRun), "l");
		leg->AddEntry(hSig, "Subtracted", "l");
		leg->Draw();

		fOut->cd();
		hSig->Write();
	}
	if (hasCutData) {
		cCut->Print(pdfFileName);
	}
	delete cCut;

	cDummy->Print(pdfFileName + "]");
	delete cDummy;

	fOut->Write();
	fOut->Close();
	fSrc->Close();
	fBkg->Close();

	std::cout << "[SUCCESS] Combined PDF saved to: " << pdfFileName << std::endl;
}

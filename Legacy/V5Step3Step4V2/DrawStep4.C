#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TGaxis.h"
#include <iostream>
#include "../../Essential/AnalysisCondition.h" 


void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->SetTitleFont(132, "t"); hist->SetTitleSize(0.06, "t");
	hist->GetXaxis()->SetLabelSize(0.05); hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05); hist->GetYaxis()->SetTitleSize(0.05);
	hist->GetXaxis()->SetTitleFont(132);  hist->GetYaxis()->SetTitleFont(132);
	hist->GetXaxis()->SetLabelFont(132);  hist->GetYaxis()->SetLabelFont(132);
	hist->SetLineWidth(2);
	hist->SetStats(0);
}

void AddNpeSecondaryAxis(double xMaxMeV) {
	gPad->Update();
	double xmin = gPad->GetUxmin();
	double xmax = gPad->GetUxmax();
	double ymax = gPad->GetUymax();
	double ymin = gPad->GetUymin();

	double npeMax = xMaxMeV * _NPE_MEV;
	TGaxis *axis = new TGaxis(xmin, ymax, xmax, ymax, 0, npeMax, 510, "-S");
	axis->SetTitle("Charge [NPE]");
	axis->SetTitleFont(132); axis->SetLabelFont(132);
	axis->SetTitleSize(0.05); axis->SetLabelSize(0.05);
	axis->SetTitleOffset(0.9);
}

void DrawStep4(int run, TString tag = "") {
	// tag: "", "_nGd", or "_nH" -> matches RunBothChannels output + switches cut globals
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetPalette(kBird);

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fname = Form(SAMPLE_DIR "Step3/step4_Run%s%s.root", run_str, tag.Data());

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { 
		std::cout << "[ERROR] File not found: " << fname << std::endl; 
		std::cout << "Please run AnalysisStep4.C first." << std::endl;
		return; 
	}

	TTree *t = (TTree*)f->Get("T_IBD"); 
	if (!t) t = (TTree*)f->Get("T_Paired"); 

	IBD_Pair p;
	t->SetBranchAddress("pair", &p);

	double maxNpe = 7000.0;
	double xMaxMeV = maxNpe / _NPE_MEV;
	double binWidthMeV = 0.2;                        // 0.2 MeV/bin
	int    nBins = (int)(xMaxMeV / binWidthMeV);

	TString yTitle = Form("Entries / %.2f MeV", binWidthMeV);

	TH1D *hDt = new TH1D("hDt", "Time Interval (Final);Time [#mus];Entries", DT_MAX_US-DT_MIN_US, DT_MIN_US, DT_MAX_US);
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Energy (Final);Energy [MeV];" + yTitle, nBins, 0, xMaxMeV);
	TH1D *hDelay = new TH1D("hDelay", "Delayed Energy (Final);Energy [MeV];" + yTitle, nBins, 0, xMaxMeV);
	TH2D *h2D = new TH2D("h2D", "Delayed vs Prompt (Final);Prompt [MeV];Delayed [MeV]", 200, 0, xMaxMeV, 200, 0, xMaxMeV);

	simplestyle(hDt); simplestyle(hPrompt); simplestyle(hDelay);
	h2D->SetStats(0);
	h2D->GetXaxis()->SetLabelSize(0.05); h2D->GetYaxis()->SetLabelSize(0.05);
	h2D->GetXaxis()->SetTitleFont(132);  h2D->GetYaxis()->SetTitleFont(132);
	h2D->GetXaxis()->SetLabelFont(132);  h2D->GetYaxis()->SetLabelFont(132);

	Long64_t N = t->GetEntries();
	std::cout << "[INFO] Drawing " << N << " Final IBD candidates..." << std::endl;

	for(Long64_t i=0; i<N; i++){
		t->GetEntry(i);
		
		hDt->Fill(p._dt_coinc);
		hPrompt->Fill(p._s1_energy / _NPE_MEV); 
		hDelay->Fill(p._s2_energy / _NPE_MEV);  
		h2D->Fill(p._s1_energy / _NPE_MEV, p._s2_energy / _NPE_MEV);
	}

	TCanvas *c1 = new TCanvas("cFinal", "Final IBD Selection", 1200, 800);
	c1->Divide(2, 2);

	c1->cd(1); gPad->SetGrid(); gPad->SetTickx(1); 
	hDt->SetLineColor(kBlack); hDt->Draw("HIST");

	c1->cd(2); gPad->SetLogz(); gPad->SetRightMargin(0.12); gPad->SetGrid(); gPad->SetTickx(1);
	h2D->Draw("COLZ");

	TBox *box = new TBox(S1_MIN_NPE/_NPE_MEV, S2_MAX_NPE/_NPE_MEV, S1_MAX_NPE/_NPE_MEV, S2_MAX_NPE/_NPE_MEV); 
	box->SetFillStyle(0); box->SetLineColor(kRed); box->SetLineWidth(2); box->Draw();

	c1->cd(3); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTopMargin(0.12);
	hPrompt->SetLineColor(kBlue); hPrompt->Draw("HIST");
	TLatex lat; lat.SetNDC(); lat.SetTextColor(kBlue); lat.SetTextSize(0.05); lat.SetTextFont(132);
	lat.DrawLatex(0.5, 0.75, "Prompt (Clean AmBe)");

	c1->cd(4); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTopMargin(0.12);
	hDelay->SetLineColor(kRed); hDelay->Draw("HIST");
	lat.SetTextColor(kRed); lat.DrawLatex(0.5, 0.75, "Delayed (n-Gd)");

	c1->SaveAs(Form(RESULT_DIR "Step4_Final_Run%s%s.pdf", run_str, tag.Data()));
	std::cout << "[OUTPUT] Saved Step4_Final_Run" << run_str << tag.Data() << ".pdf" << std::endl;
}

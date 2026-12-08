#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TGaxis.h"
#include "TF1.h"
#include "TLegend.h"
#include "../../Essential/AnalysisCondition.h"
#include <iostream>

// Sum live time (sec) from Step1 T_LiveTime tree
static double getLiveTime(const char* run_str) {
	TString f1name = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
	TFile *f1 = TFile::Open(f1name);
	if (!f1 || f1->IsZombie()) { std::cout << "[WARN] step1 file missing; live time unknown." << std::endl; return -1; }
	TTree *tL = (TTree*)f1->Get("T_LiveTime");
	if (!tL) { f1->Close(); return -1; }
	Double_t dur; tL->SetBranchAddress("duration_sec", &dur);
	double total = 0;
	for (Long64_t i = 0; i < tL->GetEntries(); i++) { tL->GetEntry(i); total += dur; }
	f1->Close();
	return total;
}

void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->SetTitleFont(132, "t"); hist->SetTitleSize(0.05, "t");
	hist->GetXaxis()->SetLabelSize(0.045); hist->GetYaxis()->SetLabelSize(0.045);
	hist->GetXaxis()->SetTitleSize(0.045); hist->GetYaxis()->SetTitleSize(0.045);
	hist->GetXaxis()->SetTitleFont(132);  hist->GetYaxis()->SetTitleFont(132);
	hist->GetXaxis()->SetLabelFont(132);  hist->GetYaxis()->SetLabelFont(132);
	hist->SetLineWidth(2);
	hist->SetStats(0);
}

void DrawStep3(int run, TString tag = "") {
	// tag: "", "_nGd", or "_nH" -> matches RunBothChannels output + switches cut globals
	if      (tag == "_nH")  SetChannel(CH_NH);
	else if (tag == "_nGd") SetChannel(CH_NGD);

	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetPalette(kBird);

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fname = Form(SAMPLE_DIR "Step3/step3_Run%s%s.root", run_str, tag.Data());

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) { 
		std::cout << "[ERROR] File not found: " << fname << std::endl; 
		return; 
	}

	TTree *t = (TTree*)f->Get("T_Paired");
	
	IBD_Pair p;
	t->SetBranchAddress("pair", &p);

	TH1D *hDt     = new TH1D("hDt", "Time Interval;Neutron Capture Time [#mus];Events / 1#mus", DT_MAX_US-DT_MIN_US, DT_MIN_US, DT_MAX_US);
	TH1D *hPrompt = new TH1D("hPrompt", "Prompt Signal (Candidates);Energy [MeV];Events / 0.2 MeV", 65, 0, 13);
	TH1D *hDelay  = new TH1D("hDelay", "Delayed Signal (Candidates);Energy [MeV];Events / 0.2 MeV", 65, 0, 13);
	TH2D *h2D     = new TH2D("h2D", "Delayed vs Prompt;Prompt Energy [MeV];Delayed Enery [MeV]", 52, 0, 13, 500, 0, 13);

	simplestyle(hDt); simplestyle(hPrompt); simplestyle(hDelay);
	h2D->SetStats(0); 
	h2D->GetXaxis()->SetLabelSize(0.045); h2D->GetYaxis()->SetLabelSize(0.045);
	h2D->GetXaxis()->SetTitleFont(132);   h2D->GetYaxis()->SetTitleFont(132);
	h2D->GetXaxis()->SetLabelFont(132);   h2D->GetYaxis()->SetLabelFont(132);

	Long64_t N = t->GetEntries();
	std::cout << "[INFO] Drawing " << N << " paired candidates..." << std::endl;

	for(Long64_t i=0; i<N; i++){
		t->GetEntry(i);
		
		double prompt_MeV  = p._s1_energy / _NPE_MEV;
		double delayed_MeV = p._s2_energy / _NPE_MEV;

		hDt->Fill(p._dt_coinc);
		hPrompt->Fill(prompt_MeV);
		hDelay->Fill(delayed_MeV);
		h2D->Fill(prompt_MeV, delayed_MeV);
	}

	TCanvas *c1 = new TCanvas("cStep3", "Step 3 Pairing Result", 1200, 900);
	c1->Divide(2, 2);

	// 1. Time Interval (with capture-time fit)
	c1->cd(1);// gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
	gPad->SetLogy();
	hDt->SetLineColor(kBlack); hDt->Draw("HIST");

	// Channel-adaptive capture-time fit:
	//   n-H : slow tail single-exp  A_H*exp(-t/tau_H) + C   over [100, DT_MAX]
	//   n-Gd: thermalize+capture     A*(exp(-t/tau_c) - exp(-t/tau_th)) over full range
	bool isNH = (tag == "_nH");
	double tFitMin = isNH ? 100.0 : DT_MIN_US;   // n-H: skip n-Gd region
	TF1 *fDt = nullptr;
	if (isNH) {
		fDt = new TF1("fDt", "[0]*exp(-x/[1]) + [2]", tFitMin, DT_MAX_US);
		double amp0  = hDt->GetBinContent(hDt->FindBin(tFitMin));
		double flat0 = hDt->GetBinContent(hDt->GetNbinsX());   // tail ~ accidental level
		fDt->SetParameters(amp0, 200.0, flat0);
		fDt->SetParNames("A_H", "tau_H", "Accidental");
		fDt->SetParLimits(0, 0.0, amp0 * 5);
		fDt->SetParLimits(1, 80.0, 350.0);   // n-H capture time
		fDt->SetParLimits(2, 0.0, amp0);
	} else {
		fDt = new TF1("fDt", "[0]*(exp(-x/[1]) - exp(-x/[2]))", tFitMin, DT_MAX_US);
		double amp0 = hDt->GetMaximum() * 1.6;
		fDt->SetParameters(amp0, DT_MAX_US * 0.35, 5.0);
		fDt->SetParNames("Amplitude", "tau_c", "tau_th");
		fDt->SetParLimits(1, 5.0, DT_MAX_US * 1.5);   // capture time
		fDt->SetParLimits(2, 0.5, 50.0);              // thermalization
	}
	fDt->SetLineColor(kGreen+2); fDt->SetLineWidth(2);
	hDt->Fit(fDt, "RQ");
//	fDt->Draw("SAME");

	double tau_h   = fDt->GetParameter(1), tau_h_e  = fDt->GetParError(1);
	double dt_chi2 = fDt->GetChisquare();
	int    dt_ndf  = fDt->GetNDF();

	// IBD rate = N_candidate / live time
	double liveSec = getLiveTime(run_str);
	double rate_perday = (liveSec > 0) ? N / liveSec * 86400.0 : -1;

	TLegend *legDt = new TLegend(0.72, 0.70, 0.88, 0.88);
	legDt->SetTextFont(132); legDt->SetTextSize(0.042);
	legDt->SetBorderSize(0); legDt->SetFillStyle(0);
	legDt->AddEntry(hDt,  "Data", "l");
	//legDt->AddEntry(fDt,  Form("#tau_{H} = %.1f #pm %.1f #mus", tau_h, tau_h_e), "l");
    /*
	if (rate_perday > 0)
		legDt->AddEntry((TObject*)nullptr, Form("Rate = %.1f /day", rate_perday), "");
	legDt->Draw();
	printf("  [Step3 dT fit] %s = %.2f +/- %.2f us  (fit [%.0f,%.0f], chi2/ndf = %.1f/%d)\n",
	       isNH ? "tau_H" : "tau_c", tau_h, tau_h_e, tFitMin, DT_MAX_US, dt_chi2, dt_ndf);
	if (liveSec > 0)
		printf("  [IBD rate] N = %lld, LiveTime = %.1f s (%.2f h), Rate = %.2f /day\n",
		       N, liveSec, liveSec/3600.0, rate_perday);
*/
	auto AddNpeSecondaryAxis = [](double xMinMeV, double xMaxMeV, double yMax) {
		double npeMin = xMinMeV * _NPE_MEV;
		double npeMax = xMaxMeV * _NPE_MEV;
		
		TGaxis *axisNPE = new TGaxis(xMinMeV, yMax, xMaxMeV, yMax, npeMin, npeMax, 510, "-S");
		axisNPE->SetTitle("Charge [NPE]");
		axisNPE->SetTitleFont(132);
		axisNPE->SetLabelFont(132);
		axisNPE->SetTitleSize(0.045);
		axisNPE->SetLabelSize(0.045);
		axisNPE->SetTitleOffset(1.1);
		axisNPE->Draw();
	};

	// 2. Prompt Energy
	c1->cd(3);// gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
	hPrompt->SetLineColor(kBlue); hPrompt->Draw("HIST");
	c1->Update();
//	AddNpeSecondaryAxis(0, 13, gPad->GetUymax());

	// 3. Delayed Energy
	c1->cd(4);// gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
    if(isNH)	hDelay->GetXaxis()->SetRangeUser(1.5, 4);
    else hDelay->GetXaxis()->SetRangeUser(7, 12);
	hDelay->SetLineColor(kRed); hDelay->Draw("HIST");
	
	c1->Update();
//	AddNpeSecondaryAxis(0, 13, gPad->GetUymax());

	// 4. Delayed vs Prompt 2D Correlation 
	c1->cd(2);/* gPad->SetGrid();*/ gPad->SetTickx(1); gPad->SetTicky(1);
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
	gPad->SetRightMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetLogz();
	h2D->GetXaxis()->SetRangeUser(S1_E_MIN_MEV, S1_E_MAX_MEV);
	h2D->GetYaxis()->SetRangeUser(S2_E_MIN_MEV, S2_E_MAX_MEV);
	h2D->Draw("COLZ");
	c1->Update();
	
//	AddNpeSecondaryAxis(0, 13, gPad->GetUymax());

	TGaxis *axisNpeY = new TGaxis(gPad->GetUxmax(), 0, gPad->GetUxmax(), 13, 0, 13 * _NPE_MEV, 510, "+S");
	axisNpeY->SetTitle("Delayed Charge [NPE]");
	axisNpeY->SetTitleFont(132); axisNpeY->SetLabelFont(132);
	axisNpeY->SetTitleSize(0.045); axisNpeY->SetLabelSize(0.045);
//	axisNpeY->Draw();

	c1->SaveAs(Form(RESULT_DIR "Step3_Result_MeV_NPE_Run%s%s.pdf", run_str, tag.Data()));
	std::cout << "[OUTPUT] Saved Step3_Result_MeV_NPE_Run" << run_str << tag.Data() << ".pdf" << std::endl;
}

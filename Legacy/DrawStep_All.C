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
#include "./src/AnalysisCondition.h"
#include <iostream>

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

void DrawStep_All(int run) {
	gStyle->SetOptStat(0);
	gStyle->SetFrameLineWidth(2);
	gStyle->SetPalette(kBird);

	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fname = Form("/scratch/junkyo/SampleFiles/Step3/step4_Run%s.root", run_str);

	TFile *f = TFile::Open(fname);
	if (!f || f->IsZombie()) {
		std::cout << "[ERROR] File not found: " << fname << std::endl;
		return;
	}

	TTree *tClean = (TTree*)f->Get("T_IBD");
	TTree *tAcci  = (TTree*)f->Get("T_IBD_Acci");

	if (!tClean || !tAcci) {
		std::cout << "[ERROR] Trees are missing. Please run AnalysisStep4_v2.C first." << std::endl;
		return;
	}

	// ------------------------------------------------------------------------
	// 1. 히스토그램 정의
	// ------------------------------------------------------------------------
	double maxNpe = 7000.0;
	int nBins = (int)(maxNpe / 10.0);
	double xMaxMeV = maxNpe / _NPE_MEV;
	double binWidthMeV = 10.0 / _NPE_MEV;
	TString yTitle = Form("Entries / %.4f MeV", binWidthMeV);

	// On-Time 히스토그램
	TH1D *hDt_On     = new TH1D("hDt_On",     "Time Interval;#Deltat [#mus];Entries",    (int)(DT_MAX_US - DT_MIN_US), DT_MIN_US, DT_MAX_US);
	TH1D *hPrompt_On = new TH1D("hPrompt_On",  "Prompt Energy (S1);Energy [MeV];" + yTitle, nBins, 0, xMaxMeV);
	TH1D *hDelay_On  = new TH1D("hDelay_On",   "Delayed Energy (S2);Energy [MeV];" + yTitle, nBins, 0, xMaxMeV);

	// Accidental 히스토그램
	TH1D *hDt_Off     = new TH1D("hDt_Off",     "Time Interval (Acci);#Deltat [#mus];Entries",    (int)(DT_MAX_US - DT_MIN_US), DT_MIN_US, DT_MAX_US);
	TH1D *hPrompt_Off = new TH1D("hPrompt_Off",  "Prompt Energy (Acci);Energy [MeV];" + yTitle,  nBins, 0, xMaxMeV);
	TH1D *hDelay_Off  = new TH1D("hDelay_Off",   "Delayed Energy (Acci);Energy [MeV];" + yTitle, nBins, 0, xMaxMeV);

	// ------------------------------------------------------------------------
	// 2. On-Time 데이터 채우기
	// ------------------------------------------------------------------------
	IBD_Pair p;
	tClean->SetBranchAddress("pair", &p);
	Long64_t nClean = tClean->GetEntries();
	for (Long64_t i = 0; i < nClean; i++) {
		tClean->GetEntry(i);
		hDt_On->Fill(p._dt_coinc);
		hPrompt_On->Fill(p._s1_energy / _NPE_MEV);
		hDelay_On->Fill(p._s2_energy / _NPE_MEV);
	}

	// ------------------------------------------------------------------------
	// 3. Accidental 데이터 채우기 (시간 오프셋 보정으로 On-Time 구간에 맵핑)
	// ------------------------------------------------------------------------
	tAcci->SetBranchAddress("pair", &p);
	Long64_t nAcci = tAcci->GetEntries();
	for (Long64_t i = 0; i < nAcci; i++) {
		tAcci->GetEntry(i);
		// Off-Time 윈도우(DT_ACCI_US ~ DT_ACCI_US+DT_MAX_US)를 On-Time 구간으로 시프트
		double shifted_dt = p._dt_coinc - (DT_ACCI_US - DT_MIN_US);
		hDt_Off->Fill(shifted_dt);
		hPrompt_Off->Fill(p._s1_energy / _NPE_MEV);
		hDelay_Off->Fill(p._s2_energy / _NPE_MEV);
	}

	// ------------------------------------------------------------------------
	// 4. 스타일 설정
	// ------------------------------------------------------------------------
	simplestyle(hDt_On);     simplestyle(hPrompt_On);     simplestyle(hDelay_On);
	simplestyle(hDt_Off);    simplestyle(hPrompt_Off);    simplestyle(hDelay_Off);

	hDt_On->SetLineColor(kBlack);
	hDt_Off->SetLineColor(kGray+2);   hDt_Off->SetFillColor(kGray);   hDt_Off->SetFillStyle(3002);
	hPrompt_On->SetLineColor(kBlue);
	hPrompt_Off->SetLineColor(kOrange+1); hPrompt_Off->SetFillColor(kOrange); hPrompt_Off->SetFillStyle(3002);
	hDelay_On->SetLineColor(kRed);
	hDelay_Off->SetLineColor(kOrange+2);  hDelay_Off->SetFillColor(kOrange-3); hDelay_Off->SetFillStyle(3002);

	// ------------------------------------------------------------------------
	// 5. Canvas 1: On-Time vs Accidental Overlay (2x2, pad2 비워둠)
	// ------------------------------------------------------------------------
	TCanvas *cOverlay = new TCanvas("cOverlay", "On-Time vs Accidental Overlay", 1400, 1000);
	cOverlay->Divide(2, 2);

	// 5-1. Time Interval Overlay
	cOverlay->cd(1); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hDt_On->Draw("HIST");
	hDt_Off->Draw("HIST SAME");
	{
		TLegend *leg = new TLegend(0.55, 0.65, 0.88, 0.88);
		leg->SetTextFont(132); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hDt_On,  "On-Time",     "l");
		leg->AddEntry(hDt_Off, "Accidental",  "lf");
		leg->Draw();
	}

	// 5-2. Prompt Energy Overlay
	cOverlay->cd(2); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hPrompt_On->Draw("HIST");
	hPrompt_Off->Draw("HIST SAME");
	{
		TLegend *leg = new TLegend(0.55, 0.65, 0.88, 0.88);
		leg->SetTextFont(132); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hPrompt_On,  "On-Time",    "l");
		leg->AddEntry(hPrompt_Off, "Accidental", "lf");
		leg->Draw();
	}

	// 5-3. Delayed Energy Overlay
	cOverlay->cd(3); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hDelay_On->Draw("HIST");
	hDelay_Off->Draw("HIST SAME");
	{
		TLegend *leg = new TLegend(0.55, 0.65, 0.88, 0.88);
		leg->SetTextFont(132); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hDelay_On,  "On-Time",    "l");
		leg->AddEntry(hDelay_Off, "Accidental", "lf");
		leg->Draw();
	}

	// 5-4. 이벤트 통계 텍스트 (pad 4)
	cOverlay->cd(4);
	{
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.065);
		lat.DrawLatex(0.15, 0.82, Form("Run %s", run_str));
		lat.SetTextSize(0.055);
		lat.DrawLatex(0.15, 0.65, Form("On-Time Pairs  : %lld", nClean));
		lat.DrawLatex(0.15, 0.50, Form("Accidental Pairs: %lld", nAcci));
		lat.DrawLatex(0.15, 0.35, Form("Acci/Clean Ratio : %.3f", nClean > 0 ? (double)nAcci / nClean : 0.0));
	}

	cOverlay->SaveAs(Form("Overlay_Comparison_Run%s.png", run_str));

	// ------------------------------------------------------------------------
	// 6. 백그라운드 차감
	// ------------------------------------------------------------------------
	TH1D *hDt_Sub     = (TH1D*)hDt_On->Clone("hDt_Sub");
	TH1D *hPrompt_Sub = (TH1D*)hPrompt_On->Clone("hPrompt_Sub");
	TH1D *hDelay_Sub  = (TH1D*)hDelay_On->Clone("hDelay_Sub");

	hDt_Sub->Add(hDt_Off, -1.0);
	hPrompt_Sub->Add(hPrompt_Off, -1.0);
	hDelay_Sub->Add(hDelay_Off, -1.0);

	hDt_Sub->SetTitle("Pure Time Coincidence (Bkg Subtracted);#Deltat [#mus];Entries");
	hPrompt_Sub->SetTitle("Pure Prompt Energy (Bkg Subtracted);Energy [MeV];" + yTitle);
	hDelay_Sub->SetTitle("Pure Delayed Energy (Bkg Subtracted);Energy [MeV];" + yTitle);

	simplestyle(hDt_Sub); simplestyle(hPrompt_Sub); simplestyle(hDelay_Sub);
	hDt_Sub->SetLineColor(kBlack);
	hPrompt_Sub->SetLineColor(kBlue);
	hDelay_Sub->SetLineColor(kRed);

	// ------------------------------------------------------------------------
	// 7. 지수 감쇠 피팅: f(t) = A * exp(-t / tau)
	// ------------------------------------------------------------------------
	TF1 *fFit = new TF1("fFit", "[0]*exp(-x/[1])", DT_MIN_US, DT_MAX_US);
	fFit->SetParameters(hDt_Sub->GetMaximum(), 28.0); // 초기값: 타우 = 28 us (Gd 포획)
	fFit->SetParNames("Amplitude", "Capture Time (#tau)");
	fFit->SetLineColor(kRed+1); fFit->SetLineWidth(3);
	hDt_Sub->Fit(fFit, "R");

	double fit_tau     = fFit->GetParameter(1);
	double fit_tau_err = fFit->GetParError(1);
	double fit_chi2    = fFit->GetChisquare();
	int    fit_ndf     = fFit->GetNDF();

	// ------------------------------------------------------------------------
	// 8. Canvas 2: Background Subtracted Spectra (2x2)
	// ------------------------------------------------------------------------
	TCanvas *cSubtract = new TCanvas("cSubtract", "Background Subtracted Spectra", 1400, 1000);
	cSubtract->Divide(2, 2);

	// 8-1. Time Coincidence + 피팅
	cSubtract->cd(1); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
	hDt_Sub->Draw("E");
	fFit->Draw("SAME");
	{
		TLegend *leg = new TLegend(0.45, 0.65, 0.88, 0.88);
		leg->SetTextFont(132); leg->SetBorderSize(0); leg->SetFillStyle(0);
		leg->AddEntry(hDt_Sub, "Data (Bkg Subtracted)", "lpe");
		leg->AddEntry(fFit,    Form("#tau = %.2f #pm %.2f #mus", fit_tau, fit_tau_err), "l");
		leg->Draw();
	}

	// 8-2. 피팅 결과 요약 텍스트 (pad 2)
	cSubtract->cd(2);
	{
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132);
		lat.SetTextSize(0.07);
		lat.DrawLatex(0.12, 0.85, Form("Run %s", run_str));
		lat.SetTextSize(0.058);
		lat.DrawLatex(0.12, 0.72, "n-Gd Exponential Fit Result");
		lat.DrawLatex(0.12, 0.58, Form("#tau  = %.3f #pm %.3f #mus", fit_tau, fit_tau_err));
		lat.DrawLatex(0.12, 0.46, Form("#chi^{2}/NDF = %.1f / %d", fit_chi2, fit_ndf));
		lat.DrawLatex(0.12, 0.34, Form("On-Time Pairs  : %lld", nClean));
		lat.DrawLatex(0.12, 0.22, Form("Accidental Pairs: %lld", nAcci));
	}

	// 8-3. Delayed Energy 차감 스펙트럼
	cSubtract->cd(3); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTopMargin(0.12);
	hDelay_Sub->Draw("E");
	{
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132);
		lat.SetTextColor(kRed); lat.SetTextSize(0.05);
		lat.DrawLatex(0.55, 0.75, "Delayed (n-Gd)");
	}

	// 8-4. Prompt Energy 차감 스펙트럼
	cSubtract->cd(4); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTopMargin(0.12);
	hPrompt_Sub->Draw("E");
	{
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132);
		lat.SetTextColor(kBlue); lat.SetTextSize(0.05);
		lat.DrawLatex(0.55, 0.75, "Prompt (AmBe)");
	}

	cSubtract->SaveAs(Form("Subtract_Result_Run%s.png", run_str));

	// ------------------------------------------------------------------------
	// 9. 결과 출력
	// ------------------------------------------------------------------------
	std::cout << "\n==============================================" << std::endl;
	std::cout << " Run Number                  : " << run_str << std::endl;
	std::cout << " On-Time Pairs (Clean)       : " << nClean << " events" << std::endl;
	std::cout << " Off-Time Pairs (Accidental) : " << nAcci  << " events" << std::endl;
	std::cout << " Capture Time (tau)          : " << fit_tau << " +/- " << fit_tau_err << " us" << std::endl;
	std::cout << " chi2 / NDF                  : " << fit_chi2 << " / " << fit_ndf << std::endl;
	std::cout << "==============================================" << std::endl;
}

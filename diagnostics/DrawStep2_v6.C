// DrawStep2_v6.C
// Step1(raw) / Step2(clean) ROOT 파일을 읽어 채널별 진단 플롯, Qsum 스펙트럼 피팅,
// subrun 단위 프로파일, Q-ratio 등을 그리고 결과를 Results_Step2/Result_RunXXXXXX.root 에 저장.
//
// 입력  : Step1/step1_RunXXXXXX.root          (T_Event, T_LiveTime)
//         Step2/step2_RunXXXXXX_vetoNNN.root   (Clean Event Data)
// 출력  : Results_Step2/Step2_Summary_RunXXXXXX_vetoNNNus.pdf
//         Results_Step2/Step2_SubrunCheck_RunXXXXXX_vetoNNNus.pdf
//         Results_Step2/Result_RunXXXXXX.root  (T_MainRun, T_Subrun)
//
// 이 파일은 ROOT 인터프리터/ACLiC 양쪽에서 동작하도록 명시적 헤더를 포함한다.

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <numeric>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TSystem.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TVirtualPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TError.h"

#include "./essential/Format.cc"
#include "./essential/AnalysisCondition.h"

// =============================================================
// [1] 상수 / 히스토그램 범위 설정
// =============================================================
static const int FADC_NCH = 2;

double PedStart = 0;
double PedEnd   = 300;
double PedBin   = 150;
double QEnd     = 8000;
double QStart   = 0;
double QBin     = 800;

// =============================================================
// [2] 피팅에 쓰는 함수 모양
// =============================================================

// Crystal Ball: par[0]=Constant, par[1]=Mean, par[2]=Sigma, par[3]=Alpha, par[4]=N
Double_t CrystalBallFunction(Double_t *x, Double_t *par) {
	Double_t x_val = x[0];
	Double_t amp   = par[0];
	Double_t mean  = par[1];
	Double_t sigma = std::abs(par[2]);
	Double_t alpha = par[3];
	Double_t n     = par[4];

	Double_t t = (x_val - mean) / sigma;
	if (alpha < 0) t = -t; // left tail

	Double_t abs_alpha = std::abs(alpha);
	if (t > -abs_alpha) {
		return amp * std::exp(-0.5 * t * t);
	} else {
		Double_t a = std::pow(n / abs_alpha, n) * std::exp(-0.5 * abs_alpha * abs_alpha);
		Double_t b = n / abs_alpha - abs_alpha;
		return amp * a / std::pow(b - t, n);
	}
}

// 좌우 sigma가 다른 비대칭 가우시안: par[0]=Amplitude, par[1]=Mean, par[2]=Sigma_L, par[3]=Sigma_R
Double_t SkewedGaussian(Double_t *x, Double_t *par) {
	Double_t x_val = x[0];
	Double_t amp   = par[0];
	Double_t mean  = par[1];
	Double_t sigL  = std::abs(par[2]);
	Double_t sigR  = std::abs(par[3]);

	if (x_val < mean) return amp * std::exp(-0.5 * std::pow((x_val - mean) / sigL, 2));
	else              return amp * std::exp(-0.5 * std::pow((x_val - mean) / sigR, 2));
}

// =============================================================
// [3] 데이터 구조체
// =============================================================
struct FitRange {
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
	double hadcLow, hadcHigh;
	double hadcLow_ch[FADC_NCH], hadcHigh_ch[FADC_NCH];
};

struct PedFitResult {
	double amplitude;
	double mean;
	double sigma;
	double chi2;
	double ndf;
	double error;
	bool   success;
};

struct GaussFitResult {
	double amplitude;
	double mean;
	double sigma;
	double chi2;
	double ndf;
	double error;
	double sys_error;
	double fitMin;
	double fitMax;
	bool   success;
};

struct MainRunFitSummary {
	Int_t    run_number;
	Double_t dummy_fraction;

	// Global (Total Qsum)
	std::vector<std::string> source_names_global;
	std::vector<double> mean_global;
	std::vector<double> mean_error_global;
	std::vector<double> mean_sys_err_global;
	std::vector<double> sigma_global;
	std::vector<double> chi2_global;
	std::vector<double> ndf_global;

	// Channel 0
	std::vector<std::string> source_names_ch0;
	std::vector<double> mean_ch0;
	std::vector<double> mean_error_ch0;
	std::vector<double> mean_sys_err_ch0;
	std::vector<double> sigma_ch0;
	std::vector<double> chi2_ch0;
	std::vector<double> ndf_ch0;
	std::vector<double> fitMin_ch0;
	std::vector<double> fitMax_ch0;

	// Channel 1
	std::vector<std::string> source_names_ch1;
	std::vector<double> mean_ch1;
	std::vector<double> mean_error_ch1;
	std::vector<double> mean_sys_err_ch1;
	std::vector<double> sigma_ch1;
	std::vector<double> chi2_ch1;
	std::vector<double> ndf_ch1;
	std::vector<double> fitMin_ch1;
	std::vector<double> fitMax_ch1;

	void Clear() {
		source_names_global.clear();
		mean_global.clear(); mean_error_global.clear(); mean_sys_err_global.clear(); sigma_global.clear();
		chi2_global.clear(); ndf_global.clear();

		source_names_ch0.clear();
		mean_ch0.clear(); mean_error_ch0.clear(); mean_sys_err_ch0.clear(); sigma_ch0.clear();
		chi2_ch0.clear(); ndf_ch0.clear();
		fitMin_ch0.clear(); fitMax_ch0.clear();

		source_names_ch1.clear();
		mean_ch1.clear(); mean_error_ch1.clear(); mean_sys_err_ch1.clear(); sigma_ch1.clear();
		chi2_ch1.clear(); ndf_ch1.clear();
		fitMin_ch1.clear(); fitMax_ch1.clear();
	}
};

struct SubrunFitSummary {
	Int_t    run_number;
	Int_t    subrun_id;
	Double_t timestamp;
	Double_t rate;          // CLEAN
	Long64_t n_events;      // CLEAN
	Double_t duration;
	Long64_t n_raw_events;  // RAW
	Double_t raw_rate;      // RAW
	Double_t dummy_fraction;

	// Pedestal Ch0
	Double_t ped_mean_ch0;
	Double_t ped_mean_error_ch0;
	Double_t ped_sigma_ch0;
	Double_t ped_chi2_ch0;
	Double_t ped_ndf_ch0;

	// Pedestal Ch1
	Double_t ped_mean_ch1;
	Double_t ped_mean_error_ch1;
	Double_t ped_sigma_ch1;
	Double_t ped_chi2_ch1;
	Double_t ped_ndf_ch1;

	// Qsum Fit - Global
	std::vector<std::string> source_names_global;
	std::vector<double> mean_global;
	std::vector<double> mean_error_global;
	std::vector<double> mean_sys_err_global;
	std::vector<double> sigma_global;
	std::vector<double> chi2_global;
	std::vector<double> ndf_global;

	// Qsum Fit - Ch0
	std::vector<std::string> source_names_ch0;
	std::vector<double> mean_ch0;
	std::vector<double> mean_error_ch0;
	std::vector<double> mean_sys_err_ch0;
	std::vector<double> sigma_ch0;
	std::vector<double> chi2_ch0;
	std::vector<double> ndf_ch0;

	// Qsum Fit - Ch1
	std::vector<std::string> source_names_ch1;
	std::vector<double> mean_ch1;
	std::vector<double> mean_error_ch1;
	std::vector<double> mean_sys_err_ch1;
	std::vector<double> sigma_ch1;
	std::vector<double> chi2_ch1;
	std::vector<double> ndf_ch1;

	void Clear() {
		source_names_global.clear();
		mean_global.clear(); mean_error_global.clear(); mean_sys_err_global.clear(); sigma_global.clear();
		chi2_global.clear(); ndf_global.clear();

		source_names_ch0.clear();
		mean_ch0.clear(); mean_error_ch0.clear(); mean_sys_err_ch0.clear(); sigma_ch0.clear();
		chi2_ch0.clear(); ndf_ch0.clear();

		source_names_ch1.clear();
		mean_ch1.clear(); mean_error_ch1.clear(); mean_sys_err_ch1.clear(); sigma_ch1.clear();
		chi2_ch1.clear(); ndf_ch1.clear();
	}
};

struct TempFitResults {
	std::vector<std::string> sources_global;
	std::vector<GaussFitResult> results_global;

	std::vector<std::string> sources_ch0;
	std::vector<GaussFitResult> results_ch0;

	std::vector<std::string> sources_ch1;
	std::vector<GaussFitResult> results_ch1;
};

// =============================================================
// [4] 전역 상태
// =============================================================
std::map<std::string, FitRange> sourceFitRangeMap;
MainRunFitSummary gMainFit;
SubrunFitSummary  gSubFit;

// =============================================================
// [5] 헬퍼
// =============================================================
void loadFitRangeConfig(const char* filename) {
	std::ifstream infile(filename);
	if (!infile.is_open()) {
		std::cerr << "[ERROR] Config file not found: " << filename << std::endl;
		return;
	}
	std::string line;
	while (std::getline(infile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream iss(line);
		std::string source; FitRange range;
		if (iss >> source >> range.hqLow >> range.hqHigh
				>> range.hqLow_ch[0] >> range.hqHigh_ch[0]
				>> range.hqLow_ch[1] >> range.hqHigh_ch[1]
				>> range.hadcLow >> range.hadcHigh
				>> range.hadcLow_ch[0] >> range.hadcHigh_ch[0]
				>> range.hadcLow_ch[1] >> range.hadcHigh_ch[1])
		{
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
}

void simplestyle(TH1 *hist) {
	if(!hist) return;
	hist->GetXaxis()->SetLabelSize(0.05);
	hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05);
	hist->GetYaxis()->SetTitleSize(0.05);
	hist->SetLineWidth(1);
}

// =============================================================
// [6] 피팅 함수
// =============================================================

// Pedestal 가우시안 피팅 (pre-fit 으로 중심/폭 잡고 ±3σ 범위에서 최종 피팅)
PedFitResult Fit(TH1D* hist) {
	PedFitResult result = { 0, 0, 0, 0, 0, 0, false };
	if(!hist || hist->GetEntries() < 50) return result;

	int    maxBin  = hist->GetMaximumBin();
	double xCenter = hist->GetXaxis()->GetBinCenter(maxBin);
	double yHigh   = hist->GetBinContent(maxBin);

	TF1* f_pre = new TF1(Form("f_ped_pre_%s", hist->GetName()), "gaus", xCenter - 20, xCenter + 20);
	f_pre->SetParameter(0, yHigh);
	f_pre->SetParameter(1, xCenter);
	hist->Fit(f_pre, "RQN");

	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 3.0 * sigma_pre;
	double fitMax = mean_pre + 3.0 * sigma_pre;

	TF1* f_final = new TF1(Form("f_ped_final_%s", hist->GetName()), "gaus", fitMin, fitMax);
	f_final->SetParameters(yHigh, mean_pre, sigma_pre);
	hist->Fit(f_final, "RQN");

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.chi2      = f_final->GetChisquare();
	result.ndf       = f_final->GetNDF();
	result.success   = true;

	delete f_final;
	return result;
}

// 피팅 범위(sigma 배율)를 여러 번 바꿔 평균값의 RMS 를 systematic error 로 추정
double CalcSystematicError(TH1D* hist, double mean, double sigma, double xLow, double xHigh) {
	std::vector<double> fit_means;
	std::vector<double> scale_factors = {0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 2};

	for (double scale : scale_factors) {
		double left_sigma  = 1.2 * scale;
		double right_sigma = 2.4 * scale;

		double fitMin = mean - left_sigma  * sigma;
		double fitMax = mean + right_sigma * sigma;
		if (fitMin < xLow)  fitMin = xLow;
		if (fitMax > xHigh) fitMax = xHigh;

		TF1* f_test = new TF1("f_sys_test", "gaus", fitMin, fitMax);
		f_test->SetParameters(hist->GetBinContent(hist->FindBin(mean)), mean, sigma);
		hist->Fit(f_test, "RQN0");

		fit_means.push_back(f_test->GetParameter(1));
		delete f_test;
	}

	double sum = std::accumulate(fit_means.begin(), fit_means.end(), 0.0);
	double m   = sum / fit_means.size();
	double sq_sum = 0;
	for(double v : fit_means) sq_sum += (v - m) * (v - m);

	return std::sqrt(sq_sum / fit_means.size());
}

// 소스 피크 가우시안 피팅: 범위 내 첫 local-maximum 을 찾아 pre-fit → 최종 피팅
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh, std::string srcName) {
	GaussFitResult result{0, 0, 0, 0, 0, 0, 0, 0, 0, false};
	if(!hist || hist->GetEntries() < 10) return result;

	int binLow  = hist->FindBin(xLow);
	int binHigh = hist->FindBin(xHigh);

	double yMaxInRange = 0;
	double xMaxCenter  = (xLow + xHigh) / 2.0;

	// 범위 내 최댓값과 그 5% 를 임계값으로 사용
	double localMax = 0;
	for (int i = binLow; i <= binHigh; ++i)
		if (hist->GetBinContent(i) > localMax) localMax = hist->GetBinContent(i);
	double threshold = localMax * 0.05;

	// 임계값을 넘는 첫 local peak 탐색
	for (int i = binLow + 2; i <= binHigh - 2; ++i) {
		double yCurr = hist->GetBinContent(i);
		double yPrev = hist->GetBinContent(i-1);
		double yNext = hist->GetBinContent(i+1);
		if (yCurr > yPrev && yCurr > yNext && yCurr > threshold) {
			yMaxInRange = yCurr;
			xMaxCenter  = hist->GetXaxis()->GetBinCenter(i);
			break;
		}
	}

	// local peak 을 못 찾으면 그냥 범위 내 최댓값 위치 사용
	if (yMaxInRange <= 0) {
		yMaxInRange = localMax;
		int maxBin = binLow;
		for (int i = binLow; i <= binHigh; ++i) {
			if (hist->GetBinContent(i) == localMax) { maxBin = i; break; }
		}
		xMaxCenter = hist->GetXaxis()->GetBinCenter(maxBin);
	}
	if (yMaxInRange <= 0) return result;

	// pre-fit: 중심/폭 추정
	TF1* f_pre = new TF1(Form("f_pre_%s_%s", hist->GetName(), srcName.c_str()), "gaus", xLow, xHigh);
	f_pre->SetParameter(1, xMaxCenter);
	hist->Fit(f_pre, "RQ0N");
	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	// 비대칭 피팅 범위 (왼쪽 좁게, 오른쪽 넓게). Co60 은 반대로.
	double fitMin = mean_pre - 1.2 * sigma_pre;
	double fitMax = mean_pre + 2.4 * sigma_pre;
	if(srcName.find("Co60_1.17_1.33") != std::string::npos || srcName.find("Co60_1.33") != std::string::npos) {
		fitMin = mean_pre - 2.0 * sigma_pre;
		fitMax = mean_pre + 1.2 * sigma_pre;
	}

	// 최종 가우시안 피팅 (소스별 sigma 제한)
	TF1* f_final = new TF1(Form("f_final_%s_%s", hist->GetName(), srcName.c_str()), "gaus", fitMin, fitMax);
	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	f_final->SetParLimits(1, xLow, xHigh);

	if      (srcName.find("weld1") != std::string::npos) f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName == "weld2")                         f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName == "weld3")                         f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName == "weld4")                         f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName.find("Co60_1.17_1.33") != std::string::npos) f_final->SetParLimits(2, 50.0, 150.0);
	else if (srcName.find("K40")  != std::string::npos)  f_final->SetParLimits(2, 15.0, 45.0);
	else if (srcName.find("Th232")!= std::string::npos)  f_final->SetParLimits(2, 25.0, 65.0);

	hist->Fit(f_final, "RQNS+");
	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.chi2      = f_final->GetChisquare();
	result.ndf       = f_final->GetNDF();
	result.fitMin    = fitMin;
	result.fitMax    = fitMax;
	result.sys_error = CalcSystematicError(hist, result.mean, result.sigma, xLow, xHigh);
	result.success   = true;

	delete f_final;
	return result;
}

// 메인 패드 위에 로그스케일 inset 패드 생성
TPad* DrawInsetPad(TVirtualPad* mainPad) {
	mainPad->cd();
	static int inset_count = 0;
	TString padName = Form("insetPad_%d", inset_count++);
	TPad* insetPad = new TPad(padName, padName, 0.48, 0.48, 0.91, 0.91);
	insetPad->Draw();
	insetPad->cd();
	gStyle->SetOptTitle(0);
	gPad->SetBottomMargin(0.18);
	gPad->SetLeftMargin(0.18);
	gPad->SetLogy();
	gPad->SetTickx();
	gPad->SetTicky();
	gStyle->SetOptStat(0);
	insetPad->SetFillStyle(4000);
	insetPad->SetFrameFillStyle(4000);
	insetPad->SetBorderSize(0);
	mainPad->cd();
	return insetPad;
}

// 단일 가우시안 피팅 곡선 + 중심선을 그리고, 옵션에 따라 결과 텍스트 출력
void DrawFitting(TH1D* h, GaussFitResult res, std::string srcName, Color_t color, int fitIndex, bool isInset, bool printRes) {
	if(!res.success) return;

	TF1* f = new TF1(Form("fit_%s_%s_%d_%s", h->GetName(), srcName.c_str(), fitIndex, isInset?"in":"out"),
			"gaus", res.mean - 5*res.sigma, res.mean + 5*res.sigma);
	f->SetParameters(res.amplitude, res.mean, res.sigma);
	f->SetLineColor(color);
	f->SetLineWidth(1);
	f->Draw("SAME");

	TLine *centerLine = new TLine(res.mean, 0, res.mean, res.amplitude);
	centerLine->SetLineColor(kRed);
	centerLine->SetLineStyle(3);
	centerLine->SetLineWidth(1);
	centerLine->Draw("same");

	if(printRes && !isInset) {
		double yStart = 0.35 - (fitIndex * 0.05);
		TLatex lat;
		lat.SetNDC();
		lat.SetTextFont(132);
		lat.SetTextSize(0.035);
		lat.SetTextColor(color);
		lat.SetTextAlign(33);

		double chi2ndf = (res.ndf > 0) ? res.chi2 / res.ndf : 0.0;
		lat.DrawLatex(0.88, yStart,
				Form("#mu=%.1f #pm%.2f(stat) #pm%.2f(sys), #chi^{2}/ndf=%.1f",
					res.mean, res.error, res.sys_error, chi2ndf));
	}
}

// Pedestal 피팅 후 곡선과 μ/σ 텍스트를 현재 패드에 그림
void AnalyzePedestal(TH1D* hist, int channel, bool doDraw) {
	if(!hist) return;

	PedFitResult res = Fit(hist);
	if(doDraw && res.success){
		TF1 *f = new TF1(Form("pedfit_func_%s", hist->GetName()), "gaus", res.mean - 5*res.sigma, res.mean + 5*res.sigma);
		f->SetParameters(res.amplitude, res.mean, res.sigma);
		f->SetLineColor(kGreen+2);
		f->SetLineWidth(1);
		f->Draw("SAME");

		TLatex lat;
		lat.SetNDC();
		lat.SetTextFont(132);
		lat.SetTextSize(0.045);
		lat.SetTextColor(kGreen+2);
		lat.DrawLatex(0.58, 0.75, Form("#mu = %.2f", res.mean));
		lat.DrawLatex(0.58, 0.68, Form("#sigma = %.2f", res.sigma));
	}
}

// =============================================================
// [7] Qsum 히스토그램 종합 피팅 (채널별로 등록된 소스들을 순서대로 피팅)
//   channel: -1=Global(Total), 0=Ch0, 1=Ch1
// =============================================================
TempFitResults DoFit(
		TH1D* hist,
		int channel,
		bool isInset,
		bool doPrint,
		bool isSubrun,
		const std::vector<std::string>& vec_Global,
		const std::vector<std::string>& vec_Ch0,
		const std::vector<std::string>& vec_Ch1
		) {
	TempFitResults tempResults;

	const std::vector<std::string>* currentTargets = nullptr;
	if      (channel == -1) currentTargets = &vec_Global;
	else if (channel ==  0) currentTargets = &vec_Ch0;
	else if (channel ==  1) currentTargets = &vec_Ch1;

	if (!currentTargets || currentTargets->empty()) return tempResults;

	Color_t compColors[] = {kBlue, kGreen+2, kMagenta, kOrange+7};
	int cIdx = 0;

	double totalLow = 9999, totalHigh = -9999;
	TString formula = "";

	std::vector<GaussFitResult> seeds;
	for(const auto& src : *currentTargets) {
		if(sourceFitRangeMap.count(src) == 0) continue;

		FitRange r = sourceFitRangeMap[src];
		double low  = (channel == -1) ? r.hqLow  : r.hqLow_ch[channel];
		double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];
		if(low  < totalLow)  totalLow  = low;
		if(high > totalHigh) totalHigh = high;

		GaussFitResult res = FinalFit(hist, low, high, src);
		seeds.push_back(res);

		DrawFitting(hist, res, src, compColors[cIdx % 5], cIdx, isInset, doPrint);

		// subrun 모드: 임시 결과 누적
		if(isSubrun && !isInset && res.success) {
			if(channel == -1)     { tempResults.sources_global.push_back(src); tempResults.results_global.push_back(res); }
			else if(channel == 0) { tempResults.sources_ch0.push_back(src);    tempResults.results_ch0.push_back(res); }
			else if(channel == 1) { tempResults.sources_ch1.push_back(src);    tempResults.results_ch1.push_back(res); }
		}

		// main-run 모드: 전역 요약에 직접 누적
		if(!isSubrun && !isInset && doPrint && res.success) {
			if (channel == -1) {
				gMainFit.source_names_global.push_back(src); gMainFit.mean_global.push_back(res.mean);
				gMainFit.mean_error_global.push_back(res.error);
				gMainFit.mean_sys_err_global.push_back(res.sys_error);
				gMainFit.sigma_global.push_back(res.sigma);
				gMainFit.chi2_global.push_back(res.chi2); gMainFit.ndf_global.push_back(res.ndf);
			} else if (channel == 0) {
				gMainFit.source_names_ch0.push_back(src); gMainFit.mean_ch0.push_back(res.mean);
				gMainFit.mean_error_ch0.push_back(res.error);
				gMainFit.mean_sys_err_ch0.push_back(res.sys_error);
				gMainFit.sigma_ch0.push_back(res.sigma);
				gMainFit.chi2_ch0.push_back(res.chi2); gMainFit.ndf_ch0.push_back(res.ndf);
				gMainFit.fitMin_ch0.push_back(res.fitMin);
				gMainFit.fitMax_ch0.push_back(res.fitMax);
			} else if (channel == 1) {
				gMainFit.source_names_ch1.push_back(src); gMainFit.mean_ch1.push_back(res.mean);
				gMainFit.mean_error_ch1.push_back(res.error);
				gMainFit.mean_sys_err_ch1.push_back(res.sys_error);
				gMainFit.sigma_ch1.push_back(res.sigma);
				gMainFit.chi2_ch1.push_back(res.chi2); gMainFit.ndf_ch1.push_back(res.ndf);
				gMainFit.fitMin_ch1.push_back(res.fitMin);
				gMainFit.fitMax_ch1.push_back(res.fitMax);
			}
		}

		if (cIdx > 0) formula += " + ";
		formula += Form("gaus(%d)", cIdx*3);
		cIdx++;
	}

	// 여러 피크를 합친 종합 가우시안 피팅 (seed 값으로 초기화 후 범위 제한)
	if (!isInset && seeds.size() > 0) {
		TF1* f_total = new TF1(Form("f_total_%s_%d", hist->GetName(), channel), formula, totalLow, totalHigh);

		for(int i=0; i<(int)seeds.size(); ++i) {
			if(seeds[i].success) {
				f_total->SetParameter(i*3 + 0, seeds[i].amplitude);
				f_total->SetParLimits(i*3 + 0, seeds[i].amplitude * 0.3, seeds[i].amplitude * 1.5);
				f_total->SetParameter(i*3 + 1, seeds[i].mean);
				f_total->SetParLimits(i*3 + 1, totalLow, totalHigh);
				f_total->SetParameter(i*3 + 2, seeds[i].sigma);
				f_total->SetParLimits(i*3 + 2, seeds[i].sigma * 0.5, seeds[i].sigma * 1.5);
			}
		}

		hist->Fit(f_total, "RQ+");
		f_total->SetLineColor(kRed);
		f_total->SetLineWidth(2);

		// 소스별 범위로 mean 제한을 다시 걸어 재설정 (개별 피크 위치 고정)
		for(int i=0; i<(int)seeds.size(); ++i) {
			if(seeds[i].success) {
				f_total->SetParameter(i*3 + 0, seeds[i].amplitude);
				f_total->SetParLimits(i*3 + 0, seeds[i].amplitude * 0.3, seeds[i].amplitude * 1.5);
				f_total->SetParameter(i*3 + 1, seeds[i].mean);

				std::string src = (*currentTargets)[i];
				FitRange r = sourceFitRangeMap[src];
				double pLow  = (channel == -1) ? r.hqLow  : r.hqLow_ch[channel];
				double pHigh = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];

				f_total->SetParLimits(i*3 + 1, pLow, pHigh);
				f_total->SetParameter(i*3 + 2, seeds[i].sigma);
				f_total->SetParLimits(i*3 + 2, seeds[i].sigma * 0.5, seeds[i].sigma * 1.5);
			}
		}

		if (doPrint) {
			for(int i=0; i<(int)seeds.size(); ++i)
				DrawFitting(hist, seeds[i], (*currentTargets)[i], compColors[i % 5], i, isInset, doPrint);
		}
	}

	return tempResults;
}

// =============================================================
// [8] 메인
// =============================================================
void DrawStep2_v6(int run, double veto_cut_us = 150.0) {

	// ---- 그리기 옵션 ----
	bool drawRaw   = true;
	bool drawClean = true;
	bool doFit     = false;

	// ---- run 번호별 소스 라벨 지정 ----
	std::string src_Global = "";
	std::string src_Ch0    = "";
	std::string src_Ch1    = "";

	if      (run >= 3912 && run <= 3919) src_Global = "^{137}Cs", src_Ch0 = "^{137}Cs", src_Ch1 = "^{137}Cs";
	else if (run >= 3923 && run <= 3935) src_Global = "^{65}Zn",  src_Ch0 = "^{65}Zn",  src_Ch1 = "^{65}Zn";
	else if (run >= 3937 && run <= 3953) src_Global = "^{60}Co",  src_Ch0 = "^{60}Co",  src_Ch1 = "^{60}Co";
	else if (run >= 4011 && run <= 4061) src_Global = "^{60}Co",  src_Ch0 = "^{60}Co",  src_Ch1 = "^{60}Co";
	else if (run >= 3956 && run <= 3961) src_Global = "AmBe",     src_Ch0 = "AmBe",     src_Ch1 = "AmBe";
	else if (run >= 3963 && run <= 3974) src_Global = "n-H,^{252}Cf(n-Gd)", src_Ch0 = "n-H,^{252}Cf(n-Gd)", src_Ch1 = "n-H,^{252}Cf(n-Gd)";
	else if (run >= 3975 && run <= 3985) src_Global = "^{22}Na(1.27),^{22}Na(Sum)",  src_Ch0 = "^{22}Na(1.27), ^{22}Na(Sum)",  src_Ch1 = "^{22}Na(1.27),^{22}Na(Sum)";
	else if (run >= 3987 && run <= 3999) src_Global = "^{232}Th", src_Ch0 = "^{232}Th", src_Ch1 = "^{232}Th";
	else if (run >= 4226 && run <= 4228) src_Global = "^{68}Ge",  src_Ch0 = "^{68}Ge",  src_Ch1 = "^{68}Ge";
	else if (run >= 4221 && run <= 4224) src_Global = "AmBe",     src_Ch0 = "AmBe",     src_Ch1 = "AmBe";

	std::cout << "You should check source and drawing boolean! " << std::endl;
	std::cout << "Current source - (Total) " << src_Global.c_str() << " (A) " << src_Ch0.c_str() << " (B) " << src_Ch1.c_str() << std::endl;
	std::cout << "Current drawing option - Raw: " << drawRaw << " Clean: " << drawClean << " Fit: " << doFit << std::endl;

	// 콤마로 구분된 소스 라벨 문자열을 trim 하여 vector 로 변환
	auto ParseString = [](std::string input) {
		std::vector<std::string> result;
		std::stringstream ss(input);
		std::string segment;
		while(std::getline(ss, segment, ',')) {
			size_t first = segment.find_first_not_of(' ');
			if (std::string::npos == first) continue;
			size_t last = segment.find_last_not_of(' ');
			result.push_back(segment.substr(first, (last - first + 1)));
		}
		return result;
	};

	std::vector<std::string> vec_Global = ParseString(src_Global);
	std::vector<std::string> vec_Ch0    = ParseString(src_Ch0);
	std::vector<std::string> vec_Ch1    = ParseString(src_Ch1);

	// ---- 전역 스타일 ----
	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.05);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.05, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gErrorIgnoreLevel = kError;
	gStyle->SetFrameLineWidth(1);

	char run_str[100]; sprintf(run_str, "%06d", run);
	loadFitRangeConfig("./SourceFitRange.dat");

	TString outputDir = "/scratch/junkyo/SampleFiles/Results_Step2/";
	gSystem->mkdir(outputDir, kTRUE);

	// ---- 입력 파일 열기 ----
	TString fileRawName   = Form("/scratch/junkyo/SampleFiles/Step1/step1_Run%s.root", run_str);
	TString fileCleanName = Form("/scratch/junkyo/SampleFiles/Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);

	TFile *fRaw   = TFile::Open(fileRawName);
	TFile *fClean = TFile::Open(fileCleanName);
	if (!fRaw || !fClean) {
		std::cerr << "[ERROR] Missing files." << std::endl;
		return;
	}

	TTree *tRaw   = (TTree*)fRaw->Get("T_Event");
	TTree *tClean = (TTree*)fClean->Get("Clean Event Data (Veto & Saturation Applied)");
	if(!tClean) tClean = (TTree*)fClean->Get("T_Event");

	// ---- subrun 별 live-time 로딩 ----
	TTree *tLive = (TTree*)fRaw->Get("T_LiveTime");
	std::map<int, double> map_duration;
	if (tLive) {
		Int_t sid; Double_t dur;
		tLive->SetBranchAddress("subrun_id", &sid);
		tLive->SetBranchAddress("duration_sec", &dur);
		for(int i=0; i<tLive->GetEntries(); ++i) {
			tLive->GetEntry(i);
			map_duration[sid] = dur;
		}
	} else {
		std::cout << "[WARNING] T_LiveTime tree not found!" << std::endl;
	}

	Long64_t nRaw   = (tRaw)   ? tRaw->GetEntries()   : 0;
	Long64_t nClean = (tClean) ? tClean->GetEntries() : 0;

	EventID r0, r1;
	EventID c0, c1;
	if(tRaw)   { tRaw->SetBranchAddress("ch0", &r0);   tRaw->SetBranchAddress("ch1", &r1); }
	if(tClean) { tClean->SetBranchAddress("ch0", &c0); tClean->SetBranchAddress("ch1", &c1); }

	bool rawOnlyMode = (drawRaw && !drawClean);
	bool cutOnlyMode = (!drawRaw && drawClean);
	bool compareMode = (drawRaw && drawClean);

	Long64_t nLoop = rawOnlyMode ? nRaw : nClean;
	TTree*   tLoop = rawOnlyMode ? tRaw : tClean;

	// ---- 결과 ROOT 파일 및 출력 트리 ----
	TString resultFileName = outputDir + Form("Result_Run%s.root", run_str);
	TFile*  resFile = new TFile(resultFileName, "RECREATE");

	TTree* mainTree = new TTree("T_MainRun", "Main Run Fit Results");
	mainTree->Branch("run_number", &gMainFit.run_number);
	mainTree->Branch("dummy_fraction", &gMainFit.dummy_fraction);

	mainTree->Branch("source_names_global", &gMainFit.source_names_global);
	mainTree->Branch("mean_global", &gMainFit.mean_global);
	mainTree->Branch("mean_error_global", &gMainFit.mean_error_global);
	mainTree->Branch("mean_sys_err_global", &gMainFit.mean_sys_err_global);
	mainTree->Branch("sigma_global", &gMainFit.sigma_global);
	mainTree->Branch("chi2_global", &gMainFit.chi2_global);
	mainTree->Branch("ndf_global", &gMainFit.ndf_global);

	mainTree->Branch("source_names_ch0", &gMainFit.source_names_ch0);
	mainTree->Branch("mean_ch0", &gMainFit.mean_ch0);
	mainTree->Branch("mean_error_ch0", &gMainFit.mean_error_ch0);
	mainTree->Branch("mean_sys_err_ch0", &gMainFit.mean_sys_err_ch0);
	mainTree->Branch("sigma_ch0", &gMainFit.sigma_ch0);
	mainTree->Branch("chi2_ch0", &gMainFit.chi2_ch0);
	mainTree->Branch("ndf_ch0", &gMainFit.ndf_ch0);

	mainTree->Branch("source_names_ch1", &gMainFit.source_names_ch1);
	mainTree->Branch("mean_ch1", &gMainFit.mean_ch1);
	mainTree->Branch("mean_error_ch1", &gMainFit.mean_error_ch1);
	mainTree->Branch("mean_sys_err_ch1", &gMainFit.mean_sys_err_ch1);
	mainTree->Branch("sigma_ch1", &gMainFit.sigma_ch1);
	mainTree->Branch("chi2_ch1", &gMainFit.chi2_ch1);
	mainTree->Branch("ndf_ch1", &gMainFit.ndf_ch1);

	TTree* subTree = new TTree("T_Subrun", "Subrun Fit Results");
	subTree->Branch("run_number", &gSubFit.run_number);
	subTree->Branch("subrun_id", &gSubFit.subrun_id);
	subTree->Branch("timestamp", &gSubFit.timestamp);
	subTree->Branch("rate", &gSubFit.rate);
	subTree->Branch("duration", &gSubFit.duration);
	subTree->Branch("n_events", &gSubFit.n_events);
	subTree->Branch("raw_rate", &gSubFit.raw_rate);
	subTree->Branch("n_raw_events", &gSubFit.n_raw_events);
	subTree->Branch("dummy_fraction", &gSubFit.dummy_fraction);

	subTree->Branch("ped_mean_ch0", &gSubFit.ped_mean_ch0);
	subTree->Branch("ped_mean_error_ch0", &gSubFit.ped_mean_error_ch0);
	subTree->Branch("ped_sigma_ch0", &gSubFit.ped_sigma_ch0);
	subTree->Branch("ped_chi2_ch0", &gSubFit.ped_chi2_ch0);
	subTree->Branch("ped_ndf_ch0", &gSubFit.ped_ndf_ch0);

	subTree->Branch("ped_mean_ch1", &gSubFit.ped_mean_ch1);
	subTree->Branch("ped_mean_error_ch1", &gSubFit.ped_mean_error_ch1);
	subTree->Branch("ped_sigma_ch1", &gSubFit.ped_sigma_ch1);
	subTree->Branch("ped_chi2_ch1", &gSubFit.ped_chi2_ch1);
	subTree->Branch("ped_ndf_ch1", &gSubFit.ped_ndf_ch1);

	subTree->Branch("source_names_global", &gSubFit.source_names_global);
	subTree->Branch("mean_global", &gSubFit.mean_global);
	subTree->Branch("mean_error_global", &gSubFit.mean_error_global);
	subTree->Branch("mean_sys_err_global", &gSubFit.mean_sys_err_global);
	subTree->Branch("sigma_global", &gSubFit.sigma_global);
	subTree->Branch("chi2_global", &gSubFit.chi2_global);
	subTree->Branch("ndf_global", &gSubFit.ndf_global);

	subTree->Branch("source_names_ch0", &gSubFit.source_names_ch0);
	subTree->Branch("mean_ch0", &gSubFit.mean_ch0);
	subTree->Branch("mean_error_ch0", &gSubFit.mean_error_ch0);
	subTree->Branch("mean_sys_err_ch0", &gSubFit.mean_sys_err_ch0);
	subTree->Branch("sigma_ch0", &gSubFit.sigma_ch0);
	subTree->Branch("chi2_ch0", &gSubFit.chi2_ch0);
	subTree->Branch("ndf_ch0", &gSubFit.ndf_ch0);

	subTree->Branch("source_names_ch1", &gSubFit.source_names_ch1);
	subTree->Branch("mean_ch1", &gSubFit.mean_ch1);
	subTree->Branch("mean_error_ch1", &gSubFit.mean_error_ch1);
	subTree->Branch("mean_sys_err_ch1", &gSubFit.mean_sys_err_ch1);
	subTree->Branch("sigma_ch1", &gSubFit.sigma_ch1);
	subTree->Branch("chi2_ch1", &gSubFit.chi2_ch1);
	subTree->Branch("ndf_ch1", &gSubFit.ndf_ch1);

	// =============================================================
	// 히스토그램 정의
	// =============================================================
	TH2D *QDist = new TH2D("Q_Distribution","QDist;NPE_{A};NPE_{B}",6000,0,6000,6000,0,6000);
	TH1D *hPed_raw[2], *hPedDev_raw[2], *hPedSlope_raw[2], *hPedRange_raw[2], *hTime_raw[2], *hQ_raw[2];
	TH1D *hPed[2], *hPedDev[2], *hPedSlope[2], *hPedRange[2], *hTime[2], *hQ[2];
	TH2D *hPed_vs_Dev[2];
	TH1D *hTotQ     = new TH1D("hTotQ", "Total Qsum (Cut);NPE;Entries", QBin, 0, QEnd);
	TH1D *hTotQ_raw = new TH1D("hTotQ_raw", "Total Qsum (Raw);NPE;Entries", QBin, 0, QEnd);
	TH1D *hTimeGap  = new TH1D("hTimeGap","Coincidence Time Gap;PMT_{A} - PMT_{B} Sample (2ns/sample);Entries",500,-500,500);
	TH1D *hDtMuon   = new TH1D("hDtMuon", "Time since last Muon;dt [us];Entries", 1000, 0, 10000);
	TH1D *hQRatio   = new TH1D("hQRatio", "Q Ratio;Ratio (NPE_{B}/NPE_{A});Entries", 200, 0, 3);
	hist_label_format(hQRatio);  simplestyle(hQRatio);
	hist_label_format(hTimeGap); simplestyle(hTimeGap);
	hDtMuon->SetLineColor(kBlack); hist_label_format(hDtMuon); simplestyle(hDtMuon);
	hist2d_label_format(QDist);  simplestyle(QDist);

	for(int i=0; i<2; ++i) {
		hPed_raw[i]      = new TH1D(Form("Raw_Ped_ch%d", i),     Form("Pedestal Ch%d;ADC;Entries", i), 1000, 0, 1000);
		hPedDev_raw[i]   = new TH1D(Form("Raw_PedDev_ch%d", i),  Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 60, -10, 50);
		hPedSlope_raw[i] = new TH1D(Form("Raw_PedSlope_ch%d", i),Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 70, -20, 50);
		hPedRange_raw[i] = new TH1D(Form("Raw_PedRange_ch%d", i),Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 60, -10, 60);
		hTime_raw[i]     = new TH1D(Form("Raw_Time_ch%d", i),    Form("Time Ch%d;Sample [2ns/Sample];Entries", i), 500, 0, 500);
		hQ_raw[i]        = new TH1D(Form("Raw_Q_ch%d", i),       Form("Qsum Ch%d;NPE;Entries", i), QBin/2, 0, QEnd/2);
		hPed_raw[i]->SetLineColor(kGray+1);      hPedDev_raw[i]->SetLineColor(kGray+1);
		hPedSlope_raw[i]->SetLineColor(kGray+1); hPedRange_raw[i]->SetLineColor(kGray+1);
		hTime_raw[i]->SetLineColor(kGray+1);     hQ_raw[i]->SetLineColor(kGray+1);

		hPed[i]      = new TH1D(Form("Main_Ped_ch%d", i),     Form("Pedestal Ch%d;ADC;Entries", i), 1000, 0, 1000);
		hPedDev[i]   = new TH1D(Form("Main_PedDev_ch%d", i),  Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 60, -10, 50);
		hPedSlope[i] = new TH1D(Form("Main_PedSlope_ch%d", i),Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 70, -20, 50);
		hPedRange[i] = new TH1D(Form("Main_PedRange_ch%d", i),Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 60, -10, 60);
		hTime[i]     = new TH1D(Form("Main_Time_ch%d", i),    Form("Time Ch%d;Sample [2ns/sample];Entries", i), 500, 0, 500);
		hQ[i]        = new TH1D(Form("Main_Q_ch%d", i),       Form("Qsum Ch%d;NPE;Entries", i), QBin/2, 0, QEnd/2);
		hPed_vs_Dev[i] = new TH2D(Form("Ped_vs_Dev_ch%d", i), "Pedestal vs Deviation;Pedestal [ADC];Deviation [ADC]", 500, 0, 1000, 150, -10, 300);
		simplestyle(hPed[i]); simplestyle(hPedDev[i]); simplestyle(hPedSlope[i]); simplestyle(hPedRange[i]);
		simplestyle(hTime[i]); simplestyle(hQ[i]);

		hist_label_format(hPed[i]); hist_label_format(hPedDev[i]); hist_label_format(hPedSlope[i]); hist_label_format(hPedRange[i]);
		hist_label_format(hTime[i]); hist_label_format(hQ[i]); hist2d_label_format(hPed_vs_Dev[i]);
	}

	hist_label_format(hTotQ); simplestyle(hTotQ);
	hTotQ_raw->SetLineColor(kGray+1); hTotQ_raw->SetLineWidth(1);

	// subrun 별 히스토그램 맵
	std::map<int, TH1D*> sub_Q0, sub_Q1, sub_TotQ;
	std::map<int, TH1D*> sub_Ped0, sub_Ped1;
	std::map<int, TH1D*> sub_PedDev0, sub_PedDev1;
	std::map<int, TH1D*> sub_Q0_raw, sub_Q1_raw, sub_TotQ_raw;
	std::map<int, TH1D*> sub_Ped0_raw, sub_Ped1_raw;
	std::map<int, TH1D*> sub_PedDev0_raw, sub_PedDev1_raw;
	std::map<int, double> sub_TimeMap;
	std::map<int, long long> sub_RawCounts;

	// =============================================================
	// Raw 이벤트 카운트 (rate 계산용)
	// =============================================================
	if (tRaw) {
		std::cout << "[INFO] Counting Raw Events for Rate Calculation..." << std::endl;
		for(Long64_t i=0; i<nRaw; ++i) {
			tRaw->GetEntry(i);
			sub_RawCounts[r0._subrun_id]++;
		}
	}

	long long total_raw_loop_cnt  = 0;
	long long dummy_time_event_cnt = 0;

	// =============================================================
	// Raw 데이터 채우기
	// =============================================================
	if (drawRaw && tRaw) {
		std::cout << "[INFO] Filling Raw Data..." << std::endl;
		for(Long64_t i=0; i<nRaw; ++i) {
			if (i % 100000 == 0) { std::cout << Form("Raw: %.1f %% \r", (double)i/nRaw*100.0); std::cout.flush(); }
			tRaw->GetEntry(i);

			hPed_raw[0]->Fill(r0._pedestal);     hPed_raw[1]->Fill(r1._pedestal);
			hPedDev_raw[0]->Fill(r0._ped_dev);   hPedDev_raw[1]->Fill(r1._ped_dev);
			hPedSlope_raw[0]->Fill(r0._ped_slope); hPedSlope_raw[1]->Fill(r1._ped_slope);
			hPedRange_raw[0]->Fill(r0._ped_range); hPedRange_raw[1]->Fill(r1._ped_range);
			hTime_raw[0]->Fill(r0._time);        hTime_raw[1]->Fill(r1._time);
			hQ_raw[0]->Fill(r0._qsum);           hQ_raw[1]->Fill(r1._qsum);
			hDtMuon->Fill(r0._dt);
			total_raw_loop_cnt++;

			// time 값이 비정상(>=900) 인 이벤트는 coincidence 비교에서 제외
			if (std::fabs(r0._time) >= 900.0 || std::fabs(r1._time) >= 900.0) {
				dummy_time_event_cnt++;
				continue;
			}

			double diff = r0._time - r1._time;
			hTimeGap->Fill(diff);

			double tot = (r0._qsum > 0 ? r0._qsum : 0) + (r1._qsum > 0 ? r1._qsum : 0);
			if(tot > 0) hTotQ_raw->Fill(tot);

			int subID = r0._subrun_id;
			if(sub_Q0_raw.find(subID) == sub_Q0_raw.end()) {
				sub_Q0_raw[subID]      = new TH1D(Form("r_s%d_Q0", subID), "", QBin/2, 0, QEnd/2);
				sub_Q1_raw[subID]      = new TH1D(Form("r_s%d_Q1", subID), "", QBin/2, 0, QEnd/2);
				sub_TotQ_raw[subID]    = new TH1D(Form("r_s%d_Tot", subID), "", QBin, 0, QEnd);
				sub_Ped0_raw[subID]    = new TH1D(Form("s%d_Ped0_raw", subID), ";ADC;Entries", 1000, 0, 1000);
				sub_Ped1_raw[subID]    = new TH1D(Form("s%d_Ped1_raw", subID), ";ADC;Entries", 1000, 0, 1000);
				sub_PedDev0_raw[subID] = new TH1D(Form("s%d_PedDev0_raw", subID), ";StdDev;Entries", 100, 0, 10);
				sub_PedDev1_raw[subID] = new TH1D(Form("s%d_PedDev1_raw", subID), ";StdDev;Entries", 100, 0, 10);

				sub_Q0_raw[subID]->SetLineColor(kGray+1);      sub_Q0_raw[subID]->SetLineWidth(1);
				sub_Q1_raw[subID]->SetLineColor(kGray+1);      sub_Q1_raw[subID]->SetLineWidth(1);
				sub_TotQ_raw[subID]->SetLineColor(kGray+1);    sub_TotQ_raw[subID]->SetLineWidth(1);
				sub_Ped0_raw[subID]->SetLineColor(kGray+1);    sub_Ped0_raw[subID]->SetLineWidth(1);
				sub_Ped1_raw[subID]->SetLineColor(kGray+1);    sub_Ped1_raw[subID]->SetLineWidth(1);
				sub_PedDev0_raw[subID]->SetLineColor(kGray+1); sub_PedDev0_raw[subID]->SetLineWidth(1);
				sub_PedDev1_raw[subID]->SetLineColor(kGray+1); sub_PedDev1_raw[subID]->SetLineWidth(1);
			}
			sub_Q0_raw[subID]->Fill(r0._qsum);
			sub_Q1_raw[subID]->Fill(r1._qsum);
			if (sub_TotQ_raw.count(subID) && sub_TotQ_raw[subID] && tot > 0) sub_TotQ_raw[subID]->Fill(tot);
			sub_Ped0_raw[subID]->Fill(r0._pedestal);
			sub_Ped1_raw[subID]->Fill(r1._pedestal);
			sub_PedDev0_raw[subID]->Fill(r0._ped_dev);
			sub_PedDev1_raw[subID]->Fill(r1._ped_dev);
		}
		std::cout << std::endl;
	}

	// coincidence timing 검증 요약
	if (total_raw_loop_cnt > 0) {
		double dummy_fraction = ((double)dummy_time_event_cnt / total_raw_loop_cnt) * 100.0;
		double true_coincidence_fraction = 100.0 - dummy_fraction;

		std::cout << "\n==============================================" << std::endl;
		std::cout << " COINCIDENCE TIMING VALIDATION SUMMARY        " << std::endl;
		std::cout << "==============================================" << std::endl;
		std::cout << Form("  Total Attempted Raw Events : %lld", total_raw_loop_cnt) << std::endl;
		std::cout << Form("  Dummy Missing-Time Events  : %lld", dummy_time_event_cnt) << std::endl;
		std::cout << "  ---------------------------------------" << std::endl;
		std::cout << Form("  [RESULT] Dummy Time Fraction : %5.2f %%", dummy_fraction) << std::endl;
		std::cout << Form("  [RESULT] True Coincidence Pass: %5.2f %%", true_coincidence_fraction) << std::endl;
		std::cout << "==============================================\n" << std::endl;
	}

	// =============================================================
	// 메인 이벤트 루프 (cut flow 카운트 + clean 히스토그램 채우기)
	// =============================================================
	long long nTotalRawInput = 0;
	long long nSatCutEvents  = 0;
	long long nVetoPass      = 0;
	long long nFinalPass     = 0;

	for(Long64_t i=0; i<nLoop; ++i) {
		if (i % 100000 == 0) { std::cout << Form("Processing: %.1f %% \r", (double)i/nLoop*100.0); std::cout.flush(); }
		tLoop->GetEntry(i);

		if (rawOnlyMode) { c0 = r0; c1 = r1; }

		int subID = c0._subrun_id;
		if (sub_TimeMap.find(subID) == sub_TimeMap.end()) sub_TimeMap[subID] = c0._timestamp;

		// clean 모드: subrun 별 히스토그램 lazy 생성
		if (!rawOnlyMode) {
			if (sub_Q0.find(subID) == sub_Q0.end()) {
				sub_Q0[subID]      = new TH1D(Form("hQ0_Subrun%d", subID), Form("QSum Ch0 - Subrun %d;QSum [NPE];Rate [Hz/bin]", subID), QBin/2, 0, QEnd/2);
				sub_Ped0[subID]    = new TH1D(Form("hPed0_Subrun%d", subID), Form("Pedestal Ch0 - Subrun %d;Pedestal [ADC];Entries", subID), PedBin, PedStart, PedEnd);
				sub_PedDev0[subID] = new TH1D(Form("hPedDev0_Subrun%d", subID), Form("PedDev Ch0 - Subrun %d;StdDev [ADC];Entries", subID), 100, 0, 10);
				sub_Q0[subID]->SetDirectory(0); sub_Ped0[subID]->SetDirectory(0); sub_PedDev0[subID]->SetDirectory(0);
			}
			if (sub_Q1.find(subID) == sub_Q1.end()) {
				sub_Q1[subID]      = new TH1D(Form("hQ1_Subrun%d", subID), Form("QSum Ch1 - Subrun %d;QSum [NPE];Rate [Hz/bin]", subID), QBin/2, 0, QEnd/2);
				sub_Ped1[subID]    = new TH1D(Form("hPed1_Subrun%d", subID), Form("Pedestal Ch1 - Subrun %d;Pedestal [ADC];Entries", subID), PedBin, PedStart, PedEnd);
				sub_PedDev1[subID] = new TH1D(Form("hPedDev1_Subrun%d", subID), Form("PedDev Ch1 - Subrun %d;StdDev [ADC];Entries", subID), 100, 0, 10);
				sub_Q1[subID]->SetDirectory(0); sub_Ped1[subID]->SetDirectory(0); sub_PedDev1[subID]->SetDirectory(0);
			}
			if (sub_TotQ.find(subID) == sub_TotQ.end()) {
				sub_TotQ[subID] = new TH1D(Form("hTotQ_Subrun%d", subID), Form("Total QSum - Subrun %d;Total QSum [NPE];Rate [Hz/bin]", subID), QBin, 0, QEnd);
				sub_TotQ[subID]->SetDirectory(0);
			}
		}

		// cut flag 들
		bool isSatEvent     = (c0._saturate || c1._saturate);
		bool isPhysicsEvent = true;   // muon veto window 밖
		bool isCleanPed0    = true;   // pedestal noise 컷 통과 (ch0)
		bool isCleanPed1    = true;   // pedestal noise 컷 통과 (ch1)

		nTotalRawInput++;
		if (isSatEvent) nSatCutEvents++;

		if (!rawOnlyMode) {
			isPhysicsEvent = (c0._dt < 0 || c0._dt > veto_cut_us);
			isCleanPed0 = (std::abs(c0._ped_slope) < 5.0) && (c0._ped_range < 60.0) && (c0._ped_dev < 5.0);
			isCleanPed1 = (std::abs(c1._ped_slope) < 5.0) && (c1._ped_range < 60.0) && (c1._ped_dev < 5.0);
		}

		if (isPhysicsEvent) {
			nVetoPass++;
			if (isCleanPed0 && isCleanPed1) nFinalPass++;
		}

		if (rawOnlyMode) {
			// raw-only: 모든 이벤트를 그대로 채움
			hPed_raw[0]->Fill(c0._pedestal);     hPedDev_raw[0]->Fill(c0._ped_dev);
			hPedSlope_raw[0]->Fill(c0._ped_slope); hPedRange_raw[0]->Fill(c0._ped_range);
			hTime_raw[0]->Fill(c0._time);        hQ_raw[0]->Fill(c0._qsum);

			hPed_raw[1]->Fill(c1._pedestal);     hPedDev_raw[1]->Fill(c1._ped_dev);
			hPedSlope_raw[1]->Fill(c1._ped_slope); hPedRange_raw[1]->Fill(c1._ped_range);
			hTime_raw[1]->Fill(c1._time);        hQ_raw[1]->Fill(c1._qsum);

			hPed_vs_Dev[0]->Fill(c0._pedestal, c0._ped_dev);
			hPed_vs_Dev[1]->Fill(c1._pedestal, c1._ped_dev);
			QDist->Fill(c0._qsum, c1._qsum);

			if (c0._qsum > 0) hQRatio->Fill(c1._qsum / c0._qsum);
		}
		else {
			// clean 모드: saturation/veto 통과 + pedestal 깨끗한 채널만 채움
			if (!isSatEvent && isPhysicsEvent) {
				if (isCleanPed0) {
					hPed[0]->Fill(c0._pedestal); hPedDev[0]->Fill(c0._ped_dev);
					hPedSlope[0]->Fill(c0._ped_slope); hPedRange[0]->Fill(c0._ped_range);
					hPed_vs_Dev[0]->Fill(c0._pedestal, c0._ped_dev); hTime[0]->Fill(c0._time); hQ[0]->Fill(c0._qsum);

					sub_Q0[subID]->Fill(c0._qsum);
					sub_Ped0[subID]->Fill(c0._pedestal);
					sub_PedDev0[subID]->Fill(c0._ped_dev);
				}
				if (isCleanPed1) {
					hPed[1]->Fill(c1._pedestal); hPedDev[1]->Fill(c1._ped_dev);
					hPedSlope[1]->Fill(c1._ped_slope); hPedRange[1]->Fill(c1._ped_range);
					hPed_vs_Dev[1]->Fill(c1._pedestal, c1._ped_dev); hTime[1]->Fill(c1._time); hQ[1]->Fill(c1._qsum);

					sub_Q1[subID]->Fill(c1._qsum);
					sub_Ped1[subID]->Fill(c1._pedestal);
					sub_PedDev1[subID]->Fill(c1._ped_dev);
				}
				if (isCleanPed0 && isCleanPed1) {
					double tot = c0._qsum + c1._qsum;
					hTotQ->Fill(tot);
					QDist->Fill(c0._qsum, c1._qsum);
					if (c0._qsum > 0) hQRatio->Fill(c1._qsum / c0._qsum);
					sub_TotQ[subID]->Fill(tot);
				}
			}
		}
	} // End Main Event Loop
	std::cout << std::endl;

	// =============================================================
	// Cut flow 리포트
	// =============================================================
	std::cout << "\n========================================================" << std::endl;
	std::cout << " [Sequential Cut Flow & Efficiency Report] " << std::endl;
	std::cout << "--------------------------------------------------------" << std::endl;

	if (rawOnlyMode) {
		std::cout << Form(" 1. Total Raw Input Events : %lld (100.00 %%)", nRaw) << std::endl;
		std::cout << " 2. Saturation Cut Events  : 0 events (Raw Display Mode Skip)" << std::endl;
		std::cout << Form(" 3. Muon Veto Cut Events   : %lld (Raw Display Mode Skip)", nRaw - nVetoPass) << std::endl;
		std::cout << " 4. Pedestal Noise Cut     : 0 events (Raw Display Mode Skip)" << std::endl;
		std::cout << Form(" 5. Final Displayed Events : %lld", nRaw) << std::endl;
	} else {
		long long nVetoed_from_step2 = nRaw - nClean - nSatCutEvents;
		long long calculatedTotal    = nRaw;

		double satRate  = (calculatedTotal > 0) ? (double)nSatCutEvents / calculatedTotal * 100.0 : 0.0;
		double vetoRate = (calculatedTotal > 0) ? (double)nVetoed_from_step2 / calculatedTotal * 100.0 : 0.0;
		double pedRate  = (calculatedTotal > 0) ? (double)(nVetoPass - nFinalPass) / calculatedTotal * 100.0 : 0.0;
		double finalEff = (calculatedTotal > 0) ? (double)nFinalPass / calculatedTotal * 100.0 : 0.0;

		std::cout << Form(" 1. Total Raw Input Events : %lld (100.00 %%)", calculatedTotal) << std::endl;
		std::cout << Form(" 2. Saturation Cut Events  : %lld (%6.3f %%) -> Removed", nSatCutEvents, satRate) << std::endl;
		std::cout << Form(" 3. Muon Veto Cut Events   : %lld (%6.3f %%) -> Removed", nVetoed_from_step2, vetoRate) << std::endl;
		std::cout << Form(" 4. Pedestal Noise Cut     : %lld (%6.3f %%) -> Removed", (nVetoPass - nFinalPass), pedRate) << std::endl;
		std::cout << Form(" 5. Final Accepted Events  : %lld (%6.3f %%) -> Clean Survival", nFinalPass, finalEff) << std::endl;
	}
	std::cout << "========================================================\n" << std::endl;

	// Raw/Cut 비교용 범례
	auto DrawLegend = [&](TH1* hRaw, TH1* hClean) {
		TLegend* leg = new TLegend(0.65, 0.35, 0.88, 0.50);
		leg->SetBorderSize(0);
		leg->SetFillStyle(4000);
		leg->SetTextFont(132);
		leg->SetTextSize(0.045);
		if (rawOnlyMode) {
			if(hRaw) leg->AddEntry(hRaw, "Raw", "l");
		} else {
			if(compareMode && hRaw) leg->AddEntry(hRaw, "Raw", "l");
			if(hClean) leg->AddEntry(hClean, "Cut", "l");
		}
		leg->Draw();
	};

	TString summaryPdfName = outputDir + Form("Step2_Summary_Run%s_veto%.0fus.pdf", run_str, veto_cut_us);

	// =============================================================
	// 1. Channel Summary (pedestal / ped-vs-dev / time)
	// =============================================================
	TCanvas *cChan = new TCanvas("cChan", "Channel Summary", 1800, 1200);
	cChan->Divide(3, 2);
	cChan->Print(summaryPdfName + "[");

	for(int i=0; i<2; ++i) {
		int rowOffset = i * 3;

		cChan->cd(rowOffset + 1);
		gPad->SetLeftMargin(0.15);

		TH1D* hTargetPed = rawOnlyMode ? hPed_raw[i] : hPed[i];
		int    pMaxBin = hTargetPed->GetMaximumBin();
		double pCenter = hTargetPed->GetXaxis()->GetBinCenter(pMaxBin);

		hPed[i]->GetXaxis()->SetRangeUser(pCenter - 20, pCenter + 20);
		hPed[i]->GetXaxis()->SetNdivisions(505);
		if(hPed_raw[i]) {
			hPed_raw[i]->GetXaxis()->SetRangeUser(pCenter - 20, pCenter + 20);
			hPed_raw[i]->GetXaxis()->SetNdivisions(505);
		}

		if (rawOnlyMode && hPed_raw[i]) {
			hPed_raw[i]->SetLineColor(kBlack); hPed_raw[i]->Draw("HIST E");
		} else {
			if(drawRaw && hPed_raw[i]) hPed_raw[i]->Draw("HIST E");
			hPed[i]->SetLineColor(kBlack);
			hPed[i]->Draw(drawRaw ? "SAME HIST" : "HIST E");
		}
		AnalyzePedestal(hTargetPed, i, true);

		cChan->cd(rowOffset + 2);
		gPad->SetLogz();
		hPed_vs_Dev[i]->GetXaxis()->SetRangeUser(pCenter - 25, pCenter + 25);
		hPed_vs_Dev[i]->GetXaxis()->SetNdivisions(505);

		TH1D* hTargetPedDev = rawOnlyMode ? hPedDev_raw[i] : hPedDev[i];
		double devMaxY = hTargetPedDev->GetXaxis()->GetBinCenter(hTargetPedDev->GetMaximumBin()) * 3.5;
		if(devMaxY < 10.0) devMaxY = 15.0;
		hPed_vs_Dev[i]->GetYaxis()->SetRangeUser(0, devMaxY);
		hPed_vs_Dev[i]->Draw("COLZ");

		cChan->cd(rowOffset + 3);
		gPad->SetLogy();
		hTime[i]->GetXaxis()->SetNdivisions(505);
		if (rawOnlyMode) {
			hTime_raw[i]->SetLineColor(kBlack); hTime_raw[i]->Draw("HIST");
		} else {
			if(drawRaw) hTime_raw[i]->Draw("HIST");
			hTime[i]->SetLineColor(kBlack); hTime[i]->Draw(drawRaw ? "SAME HIST" : "E");
		}
	}
	cChan->Print(summaryPdfName);

	// =============================================================
	// 1.2 Pedestal Diagnostics (dev / slope / range)
	// =============================================================
	TCanvas *cPedDiag = new TCanvas("cPedDiag", "Pedestal Diagnostics", 1800, 1200);
	cPedDiag->Divide(3, 2);
	gStyle->SetOptStat("emrou");

	for(int i=0; i<2; ++i) {
		int rowOffset = i * 3;

		cPedDiag->cd(rowOffset + 1); gPad->SetLeftMargin(0.15); gPad->SetLogy();
		hPedDev[i]->GetXaxis()->SetNdivisions(505);
		if (rawOnlyMode) {
			hPedDev_raw[i]->SetLineColor(kBlack); hPedDev_raw[i]->Draw("HIST E");
		} else {
			if(drawRaw) hPedDev_raw[i]->Draw("HIST E");
			hPedDev[i]->SetLineColor(kBlack); hPedDev[i]->Draw(drawRaw ? "SAME HIST" : "HIST E");
		}
		DrawLegend(hPedDev_raw[i], hPedDev[i]);

		cPedDiag->cd(rowOffset + 2); gPad->SetLogy();
		hPedSlope[i]->GetXaxis()->SetNdivisions(505);
		if (rawOnlyMode) {
			hPedSlope_raw[i]->SetLineColor(kBlack); hPedSlope_raw[i]->Draw("HIST E");
		} else {
			if(drawRaw) hPedSlope_raw[i]->Draw("HIST E");
			hPedSlope[i]->SetLineColor(kBlack); hPedSlope[i]->Draw(drawRaw ? "SAME HIST" : "HIST E");
		}
		DrawLegend(hPedSlope_raw[i], hPedSlope[i]);

		cPedDiag->cd(rowOffset + 3); gPad->SetLogy();
		hPedRange[i]->GetXaxis()->SetNdivisions(505);
		if (rawOnlyMode) {
			hPedRange_raw[i]->SetLineColor(kBlack); hPedRange_raw[i]->Draw("HIST E");
		} else {
			if(drawRaw) hPedRange_raw[i]->Draw("HIST E");
			hPedRange[i]->SetLineColor(kBlack); hPedRange[i]->Draw(drawRaw ? "SAME HIST" : "HIST E");
		}
		DrawLegend(hPedRange_raw[i], hPedRange[i]);
	}
	cPedDiag->Print(summaryPdfName);

	// =============================================================
	// 2. Qsum Summary (Ch0 / Ch1 / Total + 정보 패드)
	// =============================================================
	TCanvas *cQsum = new TCanvas("cQsum", "Qsum Summary", 2400, 2400);
	cQsum->Divide(2, 2);
	gStyle->SetOptStat(0);

	double TempRange = 8000;

	// Qsum 패드 하나를 그리는 람다 (top 메인 + inset 로그 + bottom pull)
	auto DrawPlot = [&](TVirtualPad* parentPad, TH1D* hR, TH1D* hC, int chIdx, bool isSubrun, TString title, bool runFittingOpt)->TempFitResults {
		TempFitResults resOut;

		if (rawOnlyMode && !hC && hR) hC = hR;
		if (!hC) return resOut;

		parentPad->cd();

		bool isFit = runFittingOpt;
		if      (chIdx == -1 && vec_Global.empty()) isFit = false;
		else if (chIdx == 0  && vec_Ch0.empty())    isFit = false;
		else if (chIdx == 1  && vec_Ch1.empty())    isFit = false;

		// 피팅이 있으면 top(70%)/bottom(30%) 분할, 없으면 전체
		TPad *padTop = nullptr; TPad *padBot = nullptr;
		if (isFit) {
			padTop = new TPad(Form("padTop_%s", hC->GetName()), "padTop", 0.0, 0.3, 1.0, 1.0);
			padTop->SetBottomMargin(0.02); padTop->SetLeftMargin(0.2); padTop->Draw();
			parentPad->cd();
			padBot = new TPad(Form("padBot_%s", hC->GetName()), "padBot", 0.0, 0.0, 1.0, 0.3);
			padBot->SetTopMargin(0.02); padBot->SetBottomMargin(0.35); padBot->SetLeftMargin(0.2); padBot->Draw();
		} else {
			padTop = new TPad(Form("padTop_%s", hC->GetName()), "padTop", 0.0, 0.0, 1.0, 1.0);
			padTop->SetBottomMargin(0.12); padTop->SetLeftMargin(0.2); padTop->Draw();
		}

		padTop->cd();

		// 활성 범위(0~TempRange) 내 min/max 로 Y 스케일 결정
		int binStart = hC->FindBin(0);
		int binEnd   = hC->FindBin(TempRange);
		double activeMax = 0.0; double activeMin = 1e9;
		for (int b = binStart; b <= binEnd; ++b) {
			double yC = hC->GetBinContent(b); if (yC > activeMax) activeMax = yC;
			if (hR) { double yR = hR->GetBinContent(b); if (yR > activeMax) activeMax = yR; }
			if (yC > 0 && yC < activeMin) activeMin = yC;
			if (hR) { double yR = hR->GetBinContent(b); if (yR > 0 && yR < activeMin) activeMin = yR; }
		}
		if (activeMax <= 0) activeMax = 10.0;
		if (activeMin >= activeMax || activeMin == 1e9) activeMin = 0.1;

		double dynamicMax      = activeMax * 1.3;
		double insetDynamicMax = activeMax * 5.0;
		double insetDynamicMin = activeMin * 0.2;
		if (insetDynamicMin < 0.1) insetDynamicMin = 0.1;

		hC->GetXaxis()->SetNdivisions(505);
		hC->GetXaxis()->SetRangeUser(0, TempRange);
		hC->GetYaxis()->SetTitle("Rate [Hz/bin]");
		hC->GetYaxis()->SetTitleOffset(1.5);
		if (hR) {
			hR->GetXaxis()->SetNdivisions(505);
			hR->GetXaxis()->SetRangeUser(0, TempRange);
			hR->GetYaxis()->SetTitle("Rate [Hz/bin]");
			hR->GetYaxis()->SetTitleOffset(1.5);
		}

		// 모드별 메인 히스토그램 그리기
		if (rawOnlyMode) {
			if (hR) {
				hR->SetLineColor(kBlack); hR->SetLineWidth(2);
				hR->GetYaxis()->SetRangeUser(0, dynamicMax);
				hR->Draw("HIST");
			}
		} else if (cutOnlyMode) {
			hC->SetLineColor(kBlack); hC->SetLineWidth(2);
			hC->GetYaxis()->SetRangeUser(0, dynamicMax);
			hC->Draw("HIST");
		} else if (compareMode) {
			if (hR) {
				hR->SetLineColor(kGray+1); hR->SetLineWidth(1);
				hR->GetYaxis()->SetRangeUser(0, dynamicMax);
				hR->Draw("HIST");
			}
			hC->SetLineColor(kBlack); hC->SetLineWidth(2);
			hC->Draw("SAME HIST");
		}

		if (isFit) resOut = DoFit(hC, chIdx, false, true, isSubrun, vec_Global, vec_Ch0, vec_Ch1);

		// inset 로그 패드
		TPad* inset = DrawInsetPad(padTop);
		if(inset) {
			inset->cd(); gPad->SetLogy();

			if (rawOnlyMode && hR) {
				TH1D* hR_in = (TH1D*)hR->DrawClone("HIST");
				hR_in->SetMinimum(insetDynamicMin); hR_in->SetMaximum(insetDynamicMax);
				hR_in->GetXaxis()->SetNdivisions(505);
			} else if (cutOnlyMode) {
				TH1D* hC_in = (TH1D*)hC->DrawClone("HIST");
				hC_in->SetMinimum(insetDynamicMin); hC_in->SetMaximum(insetDynamicMax);
				hC_in->GetXaxis()->SetNdivisions(505);
			} else if (compareMode) {
				if (hR) {
					TH1D* hR_in = (TH1D*)hR->DrawClone("HIST");
					hR_in->SetMinimum(insetDynamicMin); hR_in->SetMaximum(insetDynamicMax);
					hR_in->GetXaxis()->SetNdivisions(505);
				}
				TH1D* hC_in = (TH1D*)hC->DrawClone("SAME HIST");
				hC_in->SetMinimum(insetDynamicMin); hC_in->SetMaximum(insetDynamicMax);
				hC_in->GetXaxis()->SetNdivisions(505);
			}

			TLegend *legIn = new TLegend(0.60, 0.72, 0.90, 0.88);
			legIn->SetTextFont(132); legIn->SetBorderSize(0); legIn->SetFillStyle(0); legIn->SetTextSize(0.07);
			if      (rawOnlyMode) legIn->AddEntry(hC, "Raw", "l");
			else if (cutOnlyMode) legIn->AddEntry(hC, "Cut", "l");
			else if (compareMode) { legIn->AddEntry(hR, "Raw", "l"); legIn->AddEntry(hC, "Cut", "l"); }
			legIn->Draw();

			if (isFit) DoFit(hC, chIdx, true, false, isSubrun, vec_Global, vec_Ch0, vec_Ch1);
			gPad->Modified(); gPad->Update();
		}

		// bottom pull 패드 ((data-fit)/err)
		if (isFit && padBot) {
			padBot->cd();
			TF1 *fFit = hC->GetFunction(Form("f_total_%s_%d", hC->GetName(), chIdx));
			TH1D *hPull = (TH1D*)hC->Clone(Form("%s_pull", hC->GetName()));
			hPull->Reset(); hPull->SetTitle(""); hPull->GetXaxis()->SetRangeUser(0, TempRange);

			if (fFit) {
				for (int b = 1; b <= hC->GetNbinsX(); ++b) {
					double x = hC->GetBinCenter(b);
					if (x >= fFit->GetXmin() && x <= fFit->GetXmax()) {
						double data  = hC->GetBinContent(b);
						double error = hC->GetBinError(b);
						double fitVal = fFit->Eval(x);
						if (error > 0) { hPull->SetBinContent(b, (data - fitVal) / error); hPull->SetBinError(b, 0); }
					}
				}
			}
			hPull->SetLineColor(kBlack); hPull->SetMarkerStyle(20); hPull->SetMarkerSize(0.6);
			hPull->GetXaxis()->SetTitle("NPE"); hPull->GetXaxis()->SetLabelSize(0.12);
			hPull->GetXaxis()->SetTitleSize(0.15); hPull->GetXaxis()->SetTitleOffset(1.0);
			hPull->GetYaxis()->SetTitle("(Data-Fit)/Err"); hPull->GetYaxis()->SetLabelSize(0.1);
			hPull->GetYaxis()->SetTitleSize(0.12); hPull->GetYaxis()->SetTitleOffset(0.5);
			hPull->GetYaxis()->SetNdivisions(505);
			hPull->Draw("E2");

			TLine *line0 = new TLine(hPull->GetXaxis()->GetXmin(), 0, TempRange, 0);
			line0->SetLineColor(kRed); line0->SetLineStyle(2); line0->Draw("SAME");
		}
		return resOut;
	};

	// live-time 으로 rate(Hz/bin) 정규화
	double total_duration = 0;
	for (auto const& [sid, dur] : map_duration) {
		if (dur <= 0) continue;
		total_duration += dur;
		double sub_scale = 1.0 / dur;

		if (sub_Q0[sid])   sub_Q0[sid]->Scale(sub_scale);
		if (sub_Q1[sid])   sub_Q1[sid]->Scale(sub_scale);
		if (sub_TotQ[sid]) sub_TotQ[sid]->Scale(sub_scale);

		if (sub_Q0_raw.count(sid)   && sub_Q0_raw[sid])   sub_Q0_raw[sid]->Scale(sub_scale);
		if (sub_Q1_raw.count(sid)   && sub_Q1_raw[sid])   sub_Q1_raw[sid]->Scale(sub_scale);
		if (sub_TotQ_raw.count(sid) && sub_TotQ_raw[sid]) sub_TotQ_raw[sid]->Scale(sub_scale);
	}

	if (total_duration > 0) {
		double scale_factor = 1.0 / total_duration;
		hQ_raw[0]->Scale(scale_factor); hQ[0]->Scale(scale_factor);
		hQ_raw[1]->Scale(scale_factor); hQ[1]->Scale(scale_factor);
		hTotQ_raw->Scale(scale_factor); hTotQ->Scale(scale_factor);
	}

	DrawPlot(cQsum->cd(1), hQ_raw[0], hQ[0], 0, false, "Qsum Ch0", doFit);
	DrawPlot(cQsum->cd(2), hQ_raw[1], hQ[1], 1, false, "Qsum Ch1", doFit);
	DrawPlot(cQsum->cd(3), hTotQ_raw, hTotQ, -1, false, "Total Qsum", doFit);

	// Same Total Qsum panel, converted to MeV for display (bin-edge remap
	// only -- any fitting still belongs in NPE space, done elsewhere).
	{
		auto RemapToMeV = [](TH1D* h, const char* nm) {
			int n = h->GetNbinsX();
			std::vector<double> edges(n + 1);
			for (int b = 1; b <= n + 1; ++b) edges[b - 1] = NpeToMeV(h->GetBinLowEdge(b));
			TH1D* out = new TH1D(nm, "", n, edges.data());
			for (int b = 1; b <= n; ++b) { out->SetBinContent(b, h->GetBinContent(b)); out->SetBinError(b, h->GetBinError(b)); }
			return out;
		};
		TH1D *hTotQ_raw_MeV = RemapToMeV(hTotQ_raw, "hTotQ_raw_MeV");
		TH1D *hTotQ_MeV     = RemapToMeV(hTotQ,     "hTotQ_MeV");
		double xMaxMeV = NpeToMeV(TempRange);
		hTotQ_raw_MeV->GetXaxis()->SetTitle("Energy [MeV]"); hTotQ_raw_MeV->GetYaxis()->SetTitle("Rate [Hz/bin]");
		hTotQ_MeV->GetXaxis()->SetTitle("Energy [MeV]");     hTotQ_MeV->GetYaxis()->SetTitle("Rate [Hz/bin]");

		TCanvas *cMeV = new TCanvas("cTotQMeV", "Total Qsum (MeV)", 900, 700);
		cMeV->SetLeftMargin(0.15); cMeV->SetBottomMargin(0.13);
		double yMax = std::max(hTotQ_raw_MeV->GetMaximum(), hTotQ_MeV->GetMaximum()) * 1.3;
		hTotQ_raw_MeV->GetXaxis()->SetRangeUser(0, xMaxMeV);
		hTotQ_raw_MeV->GetYaxis()->SetRangeUser(0, yMax);
		hTotQ_raw_MeV->SetLineColor(kGray+1); hTotQ_raw_MeV->SetLineWidth(1);
		hTotQ_raw_MeV->SetTitle("Total Qsum;Energy [MeV];Rate [Hz/bin]");
		hTotQ_raw_MeV->Draw("HIST");
		hTotQ_MeV->SetLineColor(kBlack); hTotQ_MeV->SetLineWidth(2);
		hTotQ_MeV->Draw("SAME HIST");

		TPad *insetMeV = DrawInsetPad(cMeV);
		if (insetMeV) {
			insetMeV->cd(); gPad->SetLogy();
			TH1D *hR_in = (TH1D*)hTotQ_raw_MeV->DrawClone("HIST");
			hR_in->GetXaxis()->SetRangeUser(0, xMaxMeV);
			TH1D *hC_in = (TH1D*)hTotQ_MeV->DrawClone("SAME HIST");
			hC_in->GetXaxis()->SetRangeUser(0, xMaxMeV);
			TLegend *legMeV = new TLegend(0.60, 0.72, 0.90, 0.88);
			legMeV->SetTextFont(132); legMeV->SetBorderSize(0); legMeV->SetFillStyle(0); legMeV->SetTextSize(0.045);
			legMeV->AddEntry(hTotQ_raw_MeV, "Raw", "l");
			legMeV->AddEntry(hTotQ_MeV, "Cut", "l");
			legMeV->Draw();
		}
		cMeV->cd();
		TLegend *legMain = new TLegend(0.65, 0.80, 0.90, 0.90);
		legMain->SetTextFont(132); legMain->SetBorderSize(0); legMain->SetFillStyle(0);
		legMain->AddEntry(hTotQ_raw_MeV, "Raw", "l");
		legMain->AddEntry(hTotQ_MeV, "Cut", "l");
		legMain->Draw();
		cMeV->Print(summaryPdfName);
	}

	cQsum->cd(4);
	TLatex Info; Info.SetNDC(); Info.SetTextFont(132);
	double total_raw_rate = (total_duration > 0) ? nRaw / total_duration : 0.0;
	double total_cut_rate = (total_duration > 0) ? nClean / total_duration : 0.0;
	Info.DrawLatex(0.1, 0.85, Form("Run: %d", run));
	Info.DrawLatex(0.1, 0.75, Form("Live Time: %f s", total_duration));
	Info.DrawLatex(0.1, 0.65, Form("Raw Events: %lld", nRaw));
	Info.DrawLatex(0.1, 0.55, Form("Cut Events: %lld", nClean));
	Info.DrawLatex(0.1, 0.45, Form("Efficiency: %.1f %%", ((double)nClean / nRaw) * 100));
	Info.DrawLatex(0.1, 0.35, Form("Total Raw Rate: %.2f Hz", total_raw_rate));
	Info.DrawLatex(0.1, 0.25, Form("Total Cut Rate: %.2f Hz", total_cut_rate));
	cQsum->Print(summaryPdfName);

	// =============================================================
	// 2nd Loop: 메인 피크(±2σ) 영역을 time 분포 위에 색칠
	// =============================================================
	bool canRunSecondLoop = doFit && (gMainFit.mean_ch0.size() > 0) && (gMainFit.mean_ch1.size() > 0);
	if (canRunSecondLoop) {
		std::cout << "\n[INFO] 2nd Loop: Filling & Coloring Time for Main Peak..." << std::endl;
		double m0 = gMainFit.mean_ch0.back();  double s0 = gMainFit.sigma_ch0.back();
		double m1 = gMainFit.mean_ch1.back();  double s1 = gMainFit.sigma_ch1.back();
		double nSigma = 2.0;
		double minQ0 = m0 - nSigma * s0; double maxQ0 = m0 + nSigma * s0;
		double minQ1 = m1 - nSigma * s1; double maxQ1 = m1 + nSigma * s1;

		TH1D* hTime_Cut[2];
		for(int i=0; i<2; ++i) {
			hTime_Cut[i] = (TH1D*)hTime[i]->Clone(Form("Time_Cut_ch%d", i));
			hTime_Cut[i]->Reset(); hTime_Cut[i]->SetFillColor(kRed);
			hTime_Cut[i]->SetFillStyle(1001); hTime_Cut[i]->SetLineColor(kRed); hTime_Cut[i]->SetLineWidth(1);
		}

		Long64_t nLoopColor = rawOnlyMode ? nRaw : nClean;
		TTree*   tLoopColor = rawOnlyMode ? tRaw : tClean;

		for(Long64_t i=0; i<nLoopColor; ++i) {
			tLoopColor->GetEntry(i);
			if (i % 100000 == 0) { std::cout << Form("Coloring Time: %.1f %% \r", (double)i/nLoopColor*100.0); std::cout.flush(); }
			if (rawOnlyMode) { c0 = r0; c1 = r1; }
			if (c0._qsum > minQ0 && c0._qsum < maxQ0) hTime_Cut[0]->Fill(c0._time);
			if (c1._qsum > minQ1 && c1._qsum < maxQ1) hTime_Cut[1]->Fill(c1._time);
		}
		std::cout << std::endl;

		TCanvas *cTimeColor = new TCanvas("cTimeColor", "Time Distribution", 1800, 1800);
		cTimeColor->Divide(2, 1);
		for(int i=0; i<2; ++i) {
			cTimeColor->cd(i+1); gPad->SetLogy();
			hTime[i]->SetTitle(Form("Time Distribution Ch%d", i));
			hTime[i]->SetLineColor(kBlack); hTime[i]->SetLineWidth(2); hTime[i]->SetFillStyle(0);
			hTime_raw[i]->SetLineWidth(2);
			if(drawRaw) hTime_raw[i]->Draw("HIST");
			hTime[i]->Draw(drawRaw ? "HIST SAME" : "HIST");
			hTime_Cut[i]->Draw("SAME HIST");

			TLegend *leg = new TLegend(0.55, 0.65, 0.88, 0.85);
			leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(132);
			if(drawRaw) leg->AddEntry(hTime_raw[i], "All Events", "l");
			leg->AddEntry(hTime[i], rawOnlyMode ? "All Events" : "Event Selected", "l");
			leg->AddEntry(hTime_Cut[i], Form("Main Peak (#pm%.0f#sigma)", nSigma), "f");
			leg->Draw();
		}
		cTimeColor->Print(summaryPdfName);
		resFile->cd(); hTime_Cut[0]->Write(); hTime_Cut[1]->Write(); cTimeColor->Write();
	}

	// =============================================================
	// 3. Subrun Check
	// =============================================================
	TString outSubPdf = outputDir + Form("Step2_SubrunCheck_Run%s_veto%.0fus.pdf", run_str, veto_cut_us);

	TCanvas *cSub = new TCanvas("cSub", "Subrun", 2400, 2400);
	cSub->Divide(2, 2);
	cSub->Print(outSubPdf + "[");

	std::map<int, PedFitResult> pedResults_ch0;
	std::map<int, PedFitResult> pedResults_ch1;

	auto& subrunLoopMap = rawOnlyMode ? sub_Q0_raw : sub_Q0;

	// 3-0. subrun 별 pedestal 피팅 미리 수행
	for(auto const& [subID, dummyH] : subrunLoopMap) {
		TH1D* hPed0 = sub_Ped0.count(subID) ? sub_Ped0[subID] : nullptr;
		TH1D* hPed1 = sub_Ped1.count(subID) ? sub_Ped1[subID] : nullptr;
		if (hPed0) pedResults_ch0[subID] = Fit(hPed0);
		if (hPed1) pedResults_ch1[subID] = Fit(hPed1);
	}

	// 3-1. subrun 별 Qsum 피팅 + 결과 트리 채우기
	for(auto const& [subID, dummyH] : subrunLoopMap) {
		TH1D* hQ0  = sub_Q0.count(subID)   ? sub_Q0[subID]   : nullptr;
		TH1D* hQ1  = sub_Q1.count(subID)   ? sub_Q1[subID]   : nullptr;
		TH1D* hTot = sub_TotQ.count(subID) ? sub_TotQ[subID] : nullptr;
		TH1D* rQ0  = sub_Q0_raw.count(subID)   ? sub_Q0_raw[subID]   : nullptr;
		TH1D* rQ1  = sub_Q1_raw.count(subID)   ? sub_Q1_raw[subID]   : nullptr;
		TH1D* rTot = sub_TotQ_raw.count(subID) ? sub_TotQ_raw[subID] : nullptr;

		TempFitResults subRes0      = DrawPlot(cSub->cd(1), rQ0, hQ0, 0, true, Form("Subrun %d - Qsum Ch0", subID), doFit);
		TempFitResults subRes1      = DrawPlot(cSub->cd(2), rQ1, hQ1, 1, true, Form("Subrun %d - Qsum Ch1", subID), doFit);
		TempFitResults subResGlobal = DrawPlot(cSub->cd(3), rTot, hTot, -1, true, Form("Subrun %d - Total Q", subID), doFit);

		gSubFit.Clear();
		gSubFit.run_number = run;   gSubFit.subrun_id = subID;
		gSubFit.timestamp  = (sub_TimeMap.count(subID)) ? sub_TimeMap[subID] : 0;
		gSubFit.duration   = (map_duration.count(subID)) ? map_duration[subID] : 0.0;
		gSubFit.n_events   = hQ0 ? hQ0->GetEntries() : 0;
		gSubFit.rate       = (gSubFit.duration > 0) ? gSubFit.n_events / gSubFit.duration : 0;
		gSubFit.n_raw_events = sub_RawCounts.count(subID) ? sub_RawCounts[subID] : 0;
		gSubFit.raw_rate     = (gSubFit.duration > 0) ? (double)gSubFit.n_raw_events / gSubFit.duration : 0.0;
		gSubFit.dummy_fraction = (gSubFit.n_raw_events > 0) ? ((double)(gSubFit.n_raw_events - gSubFit.n_events) / gSubFit.n_raw_events) * 100.0 : 0.0;

		if (pedResults_ch0.count(subID)) {
			PedFitResult ped0 = pedResults_ch0[subID];
			gSubFit.ped_mean_ch0 = ped0.mean; gSubFit.ped_mean_error_ch0 = ped0.error; gSubFit.ped_sigma_ch0 = ped0.sigma;
		}
		if (pedResults_ch1.count(subID)) {
			PedFitResult ped1 = pedResults_ch1[subID];
			gSubFit.ped_mean_ch1 = ped1.mean; gSubFit.ped_mean_error_ch1 = ped1.error; gSubFit.ped_sigma_ch1 = ped1.sigma;
		}

		for(size_t k=0; k<subResGlobal.sources_global.size(); ++k) {
			gSubFit.source_names_global.push_back(subResGlobal.sources_global[k]);
			gSubFit.mean_global.push_back(subResGlobal.results_global[k].mean); gSubFit.mean_error_global.push_back(subResGlobal.results_global[k].error);
			gSubFit.mean_sys_err_global.push_back(subResGlobal.results_global[k].sys_error); gSubFit.sigma_global.push_back(subResGlobal.results_global[k].sigma);
		}
		for(size_t k=0; k<subRes0.sources_ch0.size(); ++k) {
			gSubFit.source_names_ch0.push_back(subRes0.sources_ch0[k]);
			gSubFit.mean_ch0.push_back(subRes0.results_ch0[k].mean); gSubFit.mean_error_ch0.push_back(subRes0.results_ch0[k].error);
			gSubFit.sigma_ch0.push_back(subRes0.results_ch0[k].sigma);
		}
		for(size_t k=0; k<subRes1.sources_ch1.size(); ++k) {
			gSubFit.source_names_ch1.push_back(subRes1.sources_ch1[k]);
			gSubFit.mean_ch1.push_back(subRes1.results_ch1[k].mean); gSubFit.mean_error_ch1.push_back(subRes1.results_ch1[k].error);
			gSubFit.sigma_ch1.push_back(subRes1.results_ch1[k].sigma);
		}
		subTree->Fill();

		cSub->cd(4); gPad->Clear();
		TLatex lat; lat.SetNDC(); lat.SetTextFont(132);
		lat.DrawLatex(0.1, 0.85, Form("Subrun: %d", subID));
		lat.DrawLatex(0.1, 0.75, Form("Raw Events: %lld", gSubFit.n_raw_events));
		lat.DrawLatex(0.1, 0.65, Form("Clean Events: %lld", gSubFit.n_events));
		lat.DrawLatex(0.1, 0.55, Form("Raw Rate: %.2f Hz", gSubFit.raw_rate));
		lat.DrawLatex(0.1, 0.45, Form("Cut Rate: %.2f Hz", gSubFit.rate));
		cSub->Update(); cSub->Print(outSubPdf);
	}

	// 3-2. subrun 별 pedestal/dev 비교 페이지
	for(auto const& [subID, dummyH] : subrunLoopMap) {
		TH1D* hPed0 = sub_Ped0.count(subID) ? sub_Ped0[subID] : nullptr;
		TH1D* hPed1 = sub_Ped1.count(subID) ? sub_Ped1[subID] : nullptr;
		TH1D* hDev0 = sub_PedDev0.count(subID) ? sub_PedDev0[subID] : nullptr;
		TH1D* hDev1 = sub_PedDev1.count(subID) ? sub_PedDev1[subID] : nullptr;
		TH1D* hPed0_raw = sub_Ped0_raw.count(subID) ? sub_Ped0_raw[subID] : nullptr;
		TH1D* hPed1_raw = sub_Ped1_raw.count(subID) ? sub_Ped1_raw[subID] : nullptr;
		TH1D* hDev0_raw = sub_PedDev0_raw.count(subID) ? sub_PedDev0_raw[subID] : nullptr;
		TH1D* hDev1_raw = sub_PedDev1_raw.count(subID) ? sub_PedDev1_raw[subID] : nullptr;

		gStyle->SetOptStat("emrou");

		cSub->cd(1); gPad->SetLogy();
		TH1D* activePed0 = rawOnlyMode ? hPed0_raw : hPed0;
		if (activePed0) {
			int maxBin0 = activePed0->GetMaximumBin(); double center0 = activePed0->GetXaxis()->GetBinCenter(maxBin0);
			if(hPed0_raw) { hPed0_raw->GetXaxis()->SetRangeUser(center0 - 20, center0 + 20); hPed0_raw->GetXaxis()->SetNdivisions(505); hPed0_raw->SetLineColor(kBlack); hPed0_raw->Draw("HIST"); }
			if(hPed0 && !rawOnlyMode) { hPed0->GetXaxis()->SetRangeUser(center0 - 20, center0 + 20); hPed0->GetXaxis()->SetNdivisions(505); hPed0->SetLineColor(kBlue); hPed0->Draw("SAME HIST"); }
			AnalyzePedestal(activePed0, 0, true);
		}

		cSub->cd(2); gPad->SetLogy();
		TH1D* activePed1 = rawOnlyMode ? hPed1_raw : hPed1;
		if (activePed1) {
			int maxBin1 = activePed1->GetMaximumBin(); double center1 = activePed1->GetXaxis()->GetBinCenter(maxBin1);
			if(hPed1_raw) { hPed1_raw->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20); hPed1_raw->GetXaxis()->SetNdivisions(505); hPed1_raw->SetLineColor(kBlack); hPed1_raw->Draw("HIST"); }
			if(hPed1 && !rawOnlyMode) { hPed1->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20); hPed1->GetXaxis()->SetNdivisions(505); hPed1->SetLineColor(kBlue); hPed1->Draw("SAME HIST"); }
			AnalyzePedestal(activePed1, 1, true);
		}

		cSub->cd(3); gPad->SetLogy(0);
		if(hDev0_raw) { hDev0_raw->SetLineColor(kBlack); hDev0_raw->GetXaxis()->SetNdivisions(505); hDev0_raw->Draw("HIST"); }
		if(hDev0 && !rawOnlyMode) { hDev0->SetLineColor(kBlue); hDev0->Draw("SAME HIST"); }

		cSub->cd(4); gPad->SetLogy(0);
		if(hDev1_raw) { hDev1_raw->SetLineColor(kBlack); hDev1_raw->GetXaxis()->SetNdivisions(505); hDev1_raw->Draw("HIST"); }
		if(hDev1 && !rawOnlyMode) { hDev1->SetLineColor(kRed); hDev1->Draw("SAME HIST"); }

		cSub->Update(); cSub->Print(outSubPdf);
	}

	// 3-3. clean pedestal 기준 subrun 페이지 (title 지정 포함)
	for(auto const& [subID, hPed0] : sub_Ped0) {
		TH1D* hPed1 = sub_Ped1[subID];
		TH1D* hDev0 = sub_PedDev0[subID];
		TH1D* hDev1 = sub_PedDev1[subID];

		if (!hPed0 || !hPed1 || !hDev0 || !hDev1) {
			std::cerr << "[WARNING] Missing subrun calibration histograms for Subrun " << subID << " due to strict cuts. Skipping this subrun page." << std::endl;
			continue;
		}

		TH1D* hPed0_raw = (drawRaw && sub_Ped0_raw.count(subID)) ? sub_Ped0_raw[subID] : nullptr;
		TH1D* hPed1_raw = (drawRaw && sub_Ped1_raw.count(subID)) ? sub_Ped1_raw[subID] : nullptr;
		TH1D* hDev0_raw = (drawRaw && sub_PedDev0_raw.count(subID)) ? sub_PedDev0_raw[subID] : nullptr;
		TH1D* hDev1_raw = (drawRaw && sub_PedDev1_raw.count(subID)) ? sub_PedDev1_raw[subID] : nullptr;

		gStyle->SetOptStat("emrou");

		// Pad 1: Pedestal Ch0
		cSub->cd(1);
		hPed0->SetTitle(Form("Subrun %d - Pedestal Ch0", subID));
		if(drawRaw && hPed0_raw) { hPed0_raw->SetLineColor(kGray+1); hPed0_raw->Draw("HIST"); }
		hPed0->SetLineColor(kBlue);
		hPed0->Draw((drawRaw && hPed0_raw) ? "SAME HIST" : "HIST");
		AnalyzePedestal(hPed0, 0, true);
		DrawLegend((drawRaw && hPed0_raw) ? hPed0_raw : nullptr, hPed0);
		int maxBin0 = hPed0->GetMaximumBin();
		double center0 = hPed0->GetXaxis()->GetBinCenter(maxBin0);
		if(drawRaw && hPed0_raw) hPed0_raw->GetXaxis()->SetRangeUser(center0 - 20, center0 + 20);
		hPed0->GetXaxis()->SetRangeUser(center0 - 20, center0 + 20);
		gPad->SetLogy();

		// Pad 2: Pedestal Ch1
		cSub->cd(2);
		hPed1->SetTitle(Form("Subrun %d - Pedestal Ch1", subID));
		if(drawRaw && hPed1_raw) { hPed1_raw->SetLineColor(kGray+1); hPed1_raw->Draw("HIST"); }
		hPed1->SetLineColor(kBlue);
		hPed1->Draw((drawRaw && hPed1_raw) ? "SAME HIST" : "HIST");
		AnalyzePedestal(hPed1, 1, true);
		DrawLegend((drawRaw && hPed1_raw) ? hPed1_raw : nullptr, hPed1);
		int maxBin1 = hPed1->GetMaximumBin();
		double center1 = hPed1->GetXaxis()->GetBinCenter(maxBin1);
		if(drawRaw && hPed1_raw) hPed1_raw->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20);
		hPed1->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20);
		gPad->SetLogy();

		// Pad 3: Ped Dev Ch0
		cSub->cd(3); gPad->SetLogy(0);
		hDev0->SetTitle(Form("Subrun %d - Ped Dev Ch0", subID));
		if(drawRaw && hDev0_raw) { hDev0_raw->SetLineColor(kGray+1); hDev0_raw->Draw("HIST"); }
		hDev0->SetLineColor(kBlue);
		hDev0->Draw((drawRaw && hDev0_raw) ? "SAME HIST" : "HIST");
		DrawLegend((drawRaw && hDev0_raw) ? hDev0_raw : nullptr, hDev0);

		// Pad 4: Ped Dev Ch1
		cSub->cd(4); gPad->SetLogy(0);
		hDev1->SetTitle(Form("Subrun %d - Ped Dev Ch1", subID));
		if(drawRaw && hDev1_raw) { hDev1_raw->SetLineColor(kGray+1); hDev1_raw->Draw("HIST"); }
		hDev1->SetLineColor(kRed);
		hDev1->Draw((drawRaw && hDev1_raw) ? "SAME HIST" : "HIST");
		DrawLegend((drawRaw && hDev1_raw) ? hDev1_raw : nullptr, hDev1);

		cSub->Update();
		cSub->Print(outSubPdf);
	}
	cSub->Print(outSubPdf + "]");

	// =============================================================
	// 4. Coincidence Time Gap
	// =============================================================
	TCanvas *cTimeGap = new TCanvas("cTimeGap","cTimeGap", 1800, 1800);
	cTimeGap->cd();
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetLogy();
	hTimeGap->GetXaxis()->SetLabelSize(0.03);
	hTimeGap->GetYaxis()->SetLabelSize(0.03);
	hTimeGap->GetXaxis()->SetTitleSize(0.03);
	hTimeGap->GetYaxis()->SetTitleSize(0.03);
	hTimeGap->Draw("HIST");
	cTimeGap->Print(summaryPdfName);

	// =============================================================
	// 5. Q Ratio (비대칭 가우시안 피팅으로 peak ratio 결정)
	// =============================================================
	TCanvas *cQDist = new TCanvas("cQDist","Qdist", 2000, 1800);
	cQDist->cd();
	gPad->SetLeftMargin(0.20); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.15); gPad->SetLogz();
	QDist->GetXaxis()->SetRangeUser(0, TempRange);
	QDist->GetYaxis()->SetRangeUser(0, TempRange);
	QDist->GetXaxis()->SetNdivisions(505);
	QDist->GetYaxis()->SetNdivisions(505);
	QDist->Draw("COLZ");

	gStyle->SetOptStat(0);
	TCanvas *cRatio = new TCanvas("cRatio", "Q Ratio", 1800, 1800);
	cRatio->cd();
	gPad->SetLeftMargin(0.25); gPad->SetBottomMargin(0.25);
	hQRatio->Draw("HIST");

	int maxBin = hQRatio->GetMaximumBin();
	double peakPos = hQRatio->GetBinCenter(maxBin);
	double peakVal = hQRatio->GetMaximum();
	double rms     = hQRatio->GetStdDev();

	double fitMin = peakPos - (rms * 1.5);
	double fitMax = peakPos + (rms * 1.5);

	TF1* ratio_fit = new TF1("ratio_fit", SkewedGaussian, fitMin, fitMax, 4);
	ratio_fit->SetParNames("Amplitude", "Mean", "Sigma_Left", "Sigma_Right");
	ratio_fit->SetParameters(peakVal, peakPos, rms * 0.8, rms * 1.2);
	ratio_fit->SetParLimits(0, peakVal * 0.5, peakVal * 1.5);
	ratio_fit->SetParLimits(1, fitMin, fitMax);
	ratio_fit->SetParLimits(2, 0.01, rms * 2.0);
	ratio_fit->SetParLimits(3, 0.01, rms * 2.0);
	hQRatio->Fit(ratio_fit, "RQMN");

	double res_amp  = ratio_fit->GetParameter(0);
	double res_mean = ratio_fit->GetParameter(1);
	double res_sigL = ratio_fit->GetParameter(2);
	double res_sigR = ratio_fit->GetParameter(3);

	TF1* ratio_draw = new TF1("ratio_draw", SkewedGaussian, 0, 3, 4);
	ratio_draw->SetParameters(res_amp, res_mean, res_sigL, res_sigR);
	ratio_draw->SetLineColor(kRed);
	ratio_draw->SetLineWidth(3);
	ratio_draw->Draw("SAME");

	double peak_ratio = res_mean;

	TLatex lat;
	lat.SetNDC();
	lat.SetTextFont(132);
	lat.SetTextSize(0.04);
	lat.DrawLatex(0.6, 0.7, Form("Peak Ratio = %.3f", peak_ratio));
	cRatio->Print(summaryPdfName);

	// QDist 위에 소스별 피팅 범위 박스 표시
	cQDist->cd();
	TLegend *legDist = new TLegend(0.65, 0.70, 0.88, 0.88);
	legDist->SetBorderSize(0);
	legDist->SetFillStyle(0);
	legDist->SetTextFont(132);

	TF1 *fSlope = new TF1("fSlope", "[0]*x", 0, 2000);
	fSlope->SetParameter(0, peak_ratio);
	fSlope->SetLineColor(kRed);
	fSlope->SetLineWidth(3);
	fSlope->SetLineStyle(2);

	Color_t boxColors[] = {kMagenta, kCyan, kGreen};
	int boxIdx = 0;
	for (size_t i = 0; i < gMainFit.source_names_ch0.size(); ++i) {
		std::string srcName = gMainFit.source_names_ch0[i];
		if (i < gMainFit.fitMin_ch1.size()) {
			double box_x1 = gMainFit.fitMin_ch0[i];
			double box_x2 = gMainFit.fitMax_ch0[i];
			double box_y1 = gMainFit.fitMin_ch1[i];
			double box_y2 = gMainFit.fitMax_ch1[i];

			TBox *peakBox = new TBox(box_x1, box_y1, box_x2, box_y2);
			peakBox->SetFillStyle(0);
			peakBox->SetLineColor(boxColors[boxIdx % 4]);
			peakBox->SetLineWidth(3);
			peakBox->Draw("SAME");

			legDist->AddEntry(peakBox, Form("%s Fit Range", srcName.c_str()), "l");
			boxIdx++;
		}
	}
	legDist->Draw();
	cQDist->Print(summaryPdfName);

	// =============================================================
	// 6. Time Since Last Veto
	// =============================================================
	TCanvas* cDt = new TCanvas("cDt", "Time Since Last VETO", 1200, 900);
	cDt->cd(); gPad->SetLogy(); gPad->SetGridx(); gPad->SetGridy(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15);
	hDtMuon->GetXaxis()->SetNdivisions(505); hDtMuon->Draw("HIST");
	double yMax = hDtMuon->GetMaximum(); if (yMax <= 0) yMax = 1.0;
	TLine* lVeto = new TLine(veto_cut_us, 0, veto_cut_us, yMax);
	lVeto->SetLineColor(kRed); lVeto->SetLineStyle(2); lVeto->SetLineWidth(2); lVeto->Draw("SAME");

	TLatex vetocut; vetocut.SetNDC(); vetocut.SetTextFont(132); vetocut.SetTextSize(0.045);
	vetocut.DrawLatex(0.35, 0.8, Form("Veto Cut Window: %.1f us", veto_cut_us));
	cDt->Print(summaryPdfName + "]");

	// =============================================================
	// 7. Main-run 피팅 결과 텍스트 요약
	// =============================================================
	std::cout << "==========================================================================" << std::endl;
	std::cout << "                 MAIN RUN FITTING RESULTS SUMMARY                 " << std::endl;
	std::cout << "==========================================================================" << std::endl;

	auto printFitBlock = [](const char* header,
	                        const std::vector<std::string>& names,
	                        const std::vector<double>& mean, const std::vector<double>& err,
	                        const std::vector<double>& sys,  const std::vector<double>& sig,
	                        const std::vector<double>& chi2, const std::vector<double>& ndf) {
		std::cout << header << std::endl;
		for(size_t i=0; i<names.size(); ++i) {
			double r_chi2 = (ndf[i] > 0) ? chi2[i]/ndf[i] : 0.0;
			std::cout << Form("%10s : Mean = %7.2f +/- %5.2f(stat) +/- %5.2f(sys) | Sigma = %6.2f | Chi2/NDF = %5.1f(%5.1f, %5.1f)",
					names[i].c_str(), mean[i], err[i], sys[i], sig[i], r_chi2, chi2[i], ndf[i]) << std::endl;
		}
	};

	printFitBlock("[GLOBAL FITS]", gMainFit.source_names_global, gMainFit.mean_global, gMainFit.mean_error_global,
	              gMainFit.mean_sys_err_global, gMainFit.sigma_global, gMainFit.chi2_global, gMainFit.ndf_global);
	printFitBlock("[CHANNEL 0 FITS]", gMainFit.source_names_ch0, gMainFit.mean_ch0, gMainFit.mean_error_ch0,
	              gMainFit.mean_sys_err_ch0, gMainFit.sigma_ch0, gMainFit.chi2_ch0, gMainFit.ndf_ch0);
	printFitBlock("[CHANNEL 1 FITS]", gMainFit.source_names_ch1, gMainFit.mean_ch1, gMainFit.mean_error_ch1,
	              gMainFit.mean_sys_err_ch1, gMainFit.sigma_ch1, gMainFit.chi2_ch1, gMainFit.ndf_ch1);

	std::cout << "=============================================================" << std::endl;
	std::cout << "\nTotal Subruns analyzed: " << sub_Q0.size() << std::endl;
	std::cout << "=============================================================" << std::endl;

	// =============================================================
	// 8. 결과 트리 저장
	// =============================================================
	gMainFit.run_number = run;
	gMainFit.dummy_fraction = (total_raw_loop_cnt > 0) ? ((double)dummy_time_event_cnt / total_raw_loop_cnt) * 100.0 : 0.0;
	mainTree->Fill();

	resFile->cd();
	hQ_raw[0]->Write("Main_Q_raw_ch0");
	hQ_raw[1]->Write("Main_Q_raw_ch1");
	hTotQ_raw->Write("hTotQ_raw");
	hQ[0]->Write("Main_Q_ch0");
	hQ[1]->Write("Main_Q_ch1");
	hTotQ->Write("hTotQ");
	QDist->Write();
	hQRatio->Write();
	mainTree->Write();
	subTree->Write();
	resFile->Close();

	std::cout << "\n[OUTPUT] Saved: " << resultFileName << std::endl;
	std::cout << "  - T_MainRun: 1 entry saved (Whole Run Summary)" << std::endl;
	std::cout << "  - T_Subrun : " << sub_Q0.size() << " entries saved (Per Subrun Profile)" << std::endl;

	fRaw->Close();
	fClean->Close();
}

#include "../analysis/src/Format.cc" 
#include <algorithm> // for std::minmax_element

// =============================================================
// [1] Data Structure
// =============================================================
static const int FADC_NCH = 2;
double PedStart = 0;
double PedEnd = 0;
double PedBin = 0;
double QEnd = 6000;
double QStart = 0;
double QBin = 500;

Double_t CrystalBallFunction(Double_t *x, Double_t *par) {
	// par[0]: Constant, par[1]: Mean, par[2]: Sigma, par[3]: Alpha, par[4]: N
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

struct EventID {/*{{{*/
	Int_t    _event_num;
	Int_t    _subrun_id;
	Double_t _dt;
	Bool_t   _saturate;
	Double_t _pedestal;
	Double_t _ped_dev;
	Double_t _ped_slope;
	Double_t _ped_range;
	Double_t _timestamp; 
	Double_t _time;
	Double_t _qsum;
	Double_t _adc;
	Double_t _max;
};
/*}}}*/
struct FitRange {/*{{{*/
	double hqLow, hqHigh;
	double hqLow_ch[FADC_NCH], hqHigh_ch[FADC_NCH];
	double hadcLow, hadcHigh;
	double hadcLow_ch[FADC_NCH], hadcHigh_ch[FADC_NCH];
};
/*}}}*/
struct PedFitResult {/*{{{*/
	double amplitude; 
	double mean; 
	double sigma;
	double chi2; 
	double ndf;
	double error;
	bool success;
};
/*}}}*/
struct GaussFitResult {/*{{{*/
	double amplitude; 
	double mean; 
	double sigma;
	double chi2; 
	double ndf; 
	double error;
	double sys_error; 
	double fitMin; 
	double fitMax; 
	bool success;
};
/*}}}*/
struct MainRunFitSummary {/*{{{*/
	Int_t run_number;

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
/*}}}*/
struct SubrunFitSummary {/*{{{*/
	Int_t run_number;
	Int_t subrun_id;
	Double_t timestamp;
	Double_t rate;
	Double_t duration;
	Long64_t n_events;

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
/*}}}*/
struct TempFitResults {/*{{{*/
	std::vector<std::string> sources_global;
	std::vector<GaussFitResult> results_global;

	std::vector<std::string> sources_ch0;
	std::vector<GaussFitResult> results_ch0;

	std::vector<std::string> sources_ch1;
	std::vector<GaussFitResult> results_ch1;
};
/*}}}*/
/*{{{*/ // Initiallzing
std::map<std::string, FitRange> sourceFitRangeMap;
MainRunFitSummary gMainFit;
SubrunFitSummary gSubFit;
/*}}}*/
// =============================================================
// Helpers
// =============================================================
void loadFitRangeConfig(const char* filename) {/*{{{*/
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
/*}}}*/
void simplestyle(TH1 *hist) {/*{{{*/
	if(!hist) return;
	hist->GetXaxis()->SetLabelSize(0.05);
	hist->GetYaxis()->SetLabelSize(0.05);
	hist->GetXaxis()->SetTitleSize(0.05);
	hist->GetYaxis()->SetTitleSize(0.05);
	hist->SetLineWidth(1);
}
/*}}}*/
// =============================================================
// Fitting Functions
// =============================================================
PedFitResult Fit(TH1D* hist) {/*{{{*/
	PedFitResult result = { 0, 0, 0, 0, 0, 0, false }; 
	if(!hist || hist->GetEntries() < 50) return result;

	int maxBin = hist->GetMaximumBin();
	double xCenter = hist->GetXaxis()->GetBinCenter(maxBin);
	double yHigh = hist->GetBinContent(maxBin);

	double preFitMin = xCenter - 20;
	double preFitMax = xCenter + 20;

	TF1* f_pre = new TF1(Form("f_ped_pre_%s", hist->GetName()), "gaus", preFitMin, preFitMax);
	f_pre->SetParameter(0, yHigh);
	f_pre->SetParameter(1, xCenter);
	hist->Fit(f_pre, "RQN");

	double mean_pre = f_pre->GetParameter(1); 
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
/*}}}*/
double CalcSystematicError(TH1D* hist, double mean, double sigma, double xLow, double xHigh) {/*{{{*/
	std::vector<double> fit_means;
	std::vector<double> test_factors = {1.0, 1.5, 2.0, 2.5, 3.0}; // +-1.5, 2.0, 2.5 sigma

	for (double factor : test_factors) {
		double fitMin = mean - factor * sigma;
		double fitMax = mean + factor * sigma;
		
		if (fitMin < xLow) fitMin = xLow;
		if (fitMax > xHigh) fitMax = xHigh;

		TF1* f_test = new TF1("f_sys_test", "gaus", fitMin, fitMax);
		f_test->SetParameters(hist->GetBinContent(hist->FindBin(mean)), mean, sigma);
		hist->Fit(f_test, "RQN0"); 
		
		fit_means.push_back(f_test->GetParameter(1));
		delete f_test;
	}
	//return (*minmax.second - *minmax.first) / 2.0; // (Maximum-mimimum)/2 => Systematic error 

	auto minmax = std::minmax_element(fit_means.begin(), fit_means.end());
		double sum = std::accumulate(fit_means.begin(), fit_means.end(), 0.0);
	double m = sum / fit_means.size();
	double sq_sum = 0;
	for(double v : fit_means) sq_sum += (v - m) * (v - m);

	double rms = std::sqrt(sq_sum / fit_means.size());
	//std::cout << Form("[SYS] Calculated RMS: %.4f from %zu variations", rms, fit_means.size()) << std::endl;

	return rms;
}/*}}}*/
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh, std::string srcName) {/*{{{*/
	GaussFitResult result{0, 0, 0, 0, 0, 0, 0, 0, 0, false};
	if(!hist || hist->GetEntries() < 10) return result;

	int binLow = hist->FindBin(xLow);
	int binHigh = hist->FindBin(xHigh);
	double yMaxInRange = 0;

	for (int i = binLow; i <= binHigh; ++i)
		if (hist->GetBinContent(i) > yMaxInRange) yMaxInRange = hist->GetBinContent(i);
	if (yMaxInRange <= 0) return result;

	TF1* f_pre = new TF1(Form("f_pre_%s_%s", hist->GetName(), srcName.c_str()), "gaus", xLow, xHigh);
	f_pre->SetParameter(1, (xLow + xHigh) / 2.0);
	//hist->Fit(f_pre, "RQN");
	hist->Fit(f_pre, "RQ");

	double mean_pre = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 3.0 * sigma_pre;
	double fitMax = mean_pre + 3.0 * sigma_pre;

	if (fitMin < xLow) fitMin = xLow;
	if (fitMax > xHigh) fitMax = xHigh;

	// Crystalball
	//TF1* f_final = new TF1(Form("f_final_cb_%s", srcName.c_str()), 
	//		"crystalball", xLow, xHigh); 
	TF1* f_final = new TF1(Form("f_final_cb_%s", srcName.c_str()), CrystalBallFunction, fitMin, fitMax, 5);

	f_final->SetParameters(yMaxInRange, mean_pre, sigma_pre, 1.2, 2.5); // initial vallue.
	f_final->SetParNames("Constant", "Mean", "Sigma", "Alpha", "N");

	f_final->SetParLimits(1, xLow, xHigh);     // Mean
	f_final->SetParLimits(2, 5.0, 100.0);      // Sigma
	f_final->SetParLimits(3, 0.1, 5.0);        // Alpha: 꼬리가 시작되는 지점
	f_final->SetParLimits(4, 1.0, 50.0);       // N: 꼬리의 기울기 강도

	hist->Fit(f_final, "RQNS+");

	//Exisiting function
	/*
	   TF1* f_final = new TF1(Form("f_final_%s_%s", hist->GetName(), srcName.c_str()), "gaus", fitMin, fitMax);
	   f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	   f_final->SetParLimits(1, xLow, xHigh); 
	   */
	if (srcName == "weld1")      f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName == "weld2") f_final->SetParLimits(2, 20.0, 100.0);
	else if (srcName == "weld3") f_final->SetParLimits(2, 20.0, 100.0); 
	else if (srcName == "weld4") f_final->SetParLimits(2, 20.0, 100.0); 

	//hist->Fit(f_final, "RQNS+");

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
/*}}}*/
TPad* DrawInsetPad(TVirtualPad* mainPad, TH1* hAll) {/*{{{*/
	mainPad->cd();
	TPad* insetPad = new TPad("insetPad", "insetPad", 0.45, 0.45, 0.91, 0.91);
	insetPad->Draw();
	insetPad->cd();
	gStyle->SetOptTitle(0);
	gPad->SetBottomMargin(0.15); 
	gPad->SetLeftMargin(0.15);
	gPad->SetLogy(); 
	gPad->SetTickx(); 
	gPad->SetTicky();
	gStyle->SetOptStat(0);
	insetPad->SetFillStyle(4000); 
	insetPad->SetFrameFillStyle(4000); 
	insetPad->SetBorderSize(0);

	TH1* hClone = (TH1*)hAll->DrawClone("HIST");
	hClone->SetTitle("");
	hClone->SetLineColor(kBlack);
	hClone->SetLineWidth(1);
	hClone->GetXaxis()->SetLabelSize(0.06); 
	hClone->GetYaxis()->SetLabelSize(0.06);
	hClone->GetXaxis()->SetTitleSize(0.06); 
	hClone->GetYaxis()->SetTitleSize(0.06);
	mainPad->cd();
	return insetPad;
}
/*}}}*/
void DrawFitOnPad(TH1D* h, GaussFitResult res, std::string srcName, Color_t color, int fitIndex, bool isInset, bool printRes) {/*{{{*/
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
		double yStart = 0.45 - (fitIndex * 0.05);
		TLatex lat; 
		lat.SetNDC(); 
		lat.SetTextFont(132);
		lat.SetTextSize(0.035); 
		lat.SetTextColor(color); 
		lat.SetTextAlign(33);

		lat.DrawLatex(0.88, yStart, Form("#mu=%.1f #pm%.2f(stat) #pm%.2f(sys)", res.mean, res.error, res.sys_error));
	}
}/*}}}*/
void AnalyzePedestal(TH1D* hist, int channel, bool doDraw) {/*{{{*/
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
/*}}}*/
// =============================================================
// Main Fit Function
// =============================================================
TempFitResults PerformAndDrawFits(/*{{{*/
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

	int nPeaks = currentTargets->size();
	double totalLow = 9999, totalHigh = -9999;
	TString formula = "";

	std::vector<GaussFitResult> seeds;
	for(const auto& src : *currentTargets) {
		if(sourceFitRangeMap.count(src) == 0) continue;

		FitRange r = sourceFitRangeMap[src];
		double low = (channel == -1) ? r.hqLow : r.hqLow_ch[channel];
		double high = (channel == -1) ? r.hqHigh : r.hqHigh_ch[channel];
		if(low < totalLow) totalLow = low;
		if(high > totalHigh) totalHigh = high;

		GaussFitResult res = FinalFit(hist, low, high, src);
		seeds.push_back(res);

		DrawFitOnPad(hist, res, src, compColors[cIdx % 5], cIdx, isInset, doPrint);

		if(isSubrun && !isInset && res.success) {
			if(channel == -1) { tempResults.sources_global.push_back(src); tempResults.results_global.push_back(res); }
			else if(channel == 0) { tempResults.sources_ch0.push_back(src); tempResults.results_ch0.push_back(res); }
			else if(channel == 1) { tempResults.sources_ch1.push_back(src); tempResults.results_ch1.push_back(res); }
		}

		if(!isSubrun && !isInset && doPrint && res.success) {
			if (channel == -1) {
				gMainFit.source_names_global.push_back(src); gMainFit.mean_global.push_back(res.mean);
				gMainFit.mean_error_global.push_back(res.error); 
				gMainFit.mean_sys_err_global.push_back(res.sys_error);  // From sigma adjusting (1.0 ~ 3.0)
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

		// Adding Crystalball function
		if (cIdx > 0) formula += " + ";
		formula += Form("crystalball(%d)", cIdx*5); 
		cIdx++;

		//Existing gaussian function
		/*
		   if (cIdx > 0) formula += " + ";
		   formula += Form("gaus(%d)", cIdx*3);
		   cIdx++;
		   */
	}
	if (!isInset && seeds.size() > 0) {
		//Exisiting
		//TF1* f_total = new TF1(Form("f_total_%s_%d", hist->GetName(), channel), formula, totalLow, totalHigh);
		double drawMax = hist->GetXaxis()->GetXmax();
		TF1* f_total = new TF1(Form("f_total_%s_%d", hist->GetName(), channel), CrystalBallFunction, 0, drawMax, seeds.size()*5);
		//TF1* f_total = new TF1(Form("f_total_%s_%d", hist->GetName(), channel), CrystalBallFunction, totalLow, totalHigh, seeds.size()*5);
		for(int i=0; i<(int)seeds.size(); ++i) {
			if(seeds[i].success) {
				// Existing gaussian function
				//f_total->SetParameter(i*3 + 0, seeds[i].amplitude);
				//f_total->SetParLimits(i*3 + 0, seeds[i].amplitude *0.7, seeds[i].amplitude * 1.2);
				//f_total->SetParameter(i*3 + 1, seeds[i].mean);
				//f_total->SetParameter(i*3 + 2, seeds[i].sigma);

				f_total->SetParameter(i*5 + 0, seeds[i].amplitude);
				f_total->SetParameter(i*5 + 1, seeds[i].mean);
				f_total->SetParameter(i*5 + 2, seeds[i].sigma);
				f_total->SetParameter(i*5 + 3, 1.5); // Alpha
				f_total->SetParameter(i*5 + 4, 2.0); // N 
			}
		}
		hist->Fit(f_total, "RQ0+R", "", totalLow, totalHigh);
		//hist->Fit(f_total, "RQ0+");
		f_total->SetLineColor(kRed); 
		f_total->SetLineWidth(2);
		f_total->Draw("SAME");
	}

	return tempResults;
}/*}}}*/

void DrawStep2_v5(int run, double veto_cut_us = 150.0, bool drawRaw = false, bool drawClean = true) {

	std::string src_Global = "Cs137"; 
	std::string src_Ch0    = "Cs137"; 
	std::string src_Ch1    = "Cs137"; 

	std::cout << "You should check source ! "<< std::endl;
	std::cout << "Current source: " << src_Global.c_str() << ", " << src_Ch0.c_str() << ", " << src_Ch1.c_str() << std::endl;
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

	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.05);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.05, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gErrorIgnoreLevel = kError; 
	gStyle->SetFrameLineWidth(1);

	char run_str[100]; sprintf(run_str, "%06d", run);
	loadFitRangeConfig("../analysis/SourceFitRange.dat"); 

	TString outputDir = "./SampleFiles/Results_Step2/";
	gSystem->mkdir(outputDir, kTRUE);

	TString fileRawName = Form("/scratch/junkyo/SampleFiles/Step1/step1_Run%s.root", run_str);
	TString fileCleanName = Form("/scratch/junkyo/SampleFiles/Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);

	TFile *fRaw = TFile::Open(fileRawName); 
	TFile *fClean = TFile::Open(fileCleanName);
	if (!fRaw || !fClean) { 
		std::cerr << "[ERROR] Missing files." << std::endl; 
		return; 
	}

	TTree *tRaw = (TTree*)fRaw->Get("T_Event");
	TTree *tClean = (TTree*)fClean->Get("Clean Event Data (Veto & Saturation Applied)");
	if(!tClean) tClean = (TTree*)fClean->Get("T_Event");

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

	Long64_t nRaw = (tRaw) ? tRaw->GetEntries() : 0;
	Long64_t nClean = (tClean) ? tClean->GetEntries() : 0;

	EventID r0, r1; 
	EventID c0, c1;
	if(tRaw) { 
		tRaw->SetBranchAddress("ch0", &r0); 
		tRaw->SetBranchAddress("ch1", &r1); 
	}
	if(tClean) { 
		tClean->SetBranchAddress("ch0", &c0); 
		tClean->SetBranchAddress("ch1", &c1); 
	}
	bool rawOnlyMode = (drawRaw && !drawClean);
	if (rawOnlyMode) {
		drawRaw = false; 
	}

	Long64_t nLoop = rawOnlyMode ? nRaw : nClean;
	TTree* tLoop = rawOnlyMode ? tRaw : tClean;

	TString resultFileName = outputDir + Form("Result_Run%s.root", run_str);
	TFile* resFile = new TFile(resultFileName, "RECREATE");

	TTree* mainTree = new TTree("T_MainRun", "Main Run Fit Results");
	mainTree->Branch("run_number", &gMainFit.run_number);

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

	// Pedestal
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

	// Qsum Fit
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

	// --- Histograms ---
	TH2D *QDist = new TH2D("Q_Distribution","QDist;NPE_Q1;NPE_Q2",6000,0,6000,6000,0,6000);
	TH1D *hPed_raw[2], *hPedDev_raw[2], *hPedSlope_raw[2], *hPedRange_raw[2], *hTime_raw[2], *hQ_raw[2];
	TH1D *hPed[2], *hPedDev[2], *hPedSlope[2], *hPedRange[2], *hTime[2], *hQ[2];
	TH2D *hPed_vs_Dev[2];
	TH1D *hTotQ = new TH1D("hTotQ", "Total Qsum (Cut);NPE;Entries", QBin, 0, QEnd);
	TH1D *hTotQ_raw = new TH1D("hTotQ_raw", "Total Qsum (Raw);NPE;Entries", QBin, 0, QEnd);
	TH1D* hDtMuon = new TH1D("hDtMuon", "Time since last Muon;dt [us];Entries", 1000, 0, 10000);
	TH1D *hQRatio = new TH1D("hQRatio", "Q Ratio;Ratio (Q1/Q0);Entries", 200, 0, 3);
	hist_label_format(hQRatio);
	simplestyle(hQRatio);
	hDtMuon->SetLineColor(kBlack);
	hist_label_format(hDtMuon);
	simplestyle(hDtMuon);
	hist2d_label_format(QDist);
	simplestyle(QDist);

	for(int i=0; i<2; ++i) {
		hPed_raw[i]       = new TH1D(Form("Raw_Ped_ch%d", i),  Form("Pedestal Ch%d;ADC;Entries", i), 1000, 0, 1000);
		hPedDev_raw[i]    = new TH1D(Form("Raw_PedDev_ch%d", i), Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 60, -10, 50);
		hPedSlope_raw[i]  = new TH1D(Form("Raw_PedSlope_ch%d", i), Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 70, -20, 50);
		hPedRange_raw[i]  = new TH1D(Form("Raw_PedRange_ch%d", i), Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 60, -10, 60);
		hTime_raw[i]      = new TH1D(Form("Raw_Time_ch%d", i), Form("Time Ch%d;Sample [2ns/Sample];Entries", i), 500, 0, 500);
		hQ_raw[i]         = new TH1D(Form("Raw_Q_ch%d", i),    Form("Qsum Ch%d;NPE;Entries", i), QBin/2, 0, QEnd/2);
		hPed_raw[i]->SetLineColor(kGray+1); hPedDev_raw[i]->SetLineColor(kGray+1);
		hPedSlope_raw[i]->SetLineColor(kGray+1); hPedRange_raw[i]->SetLineColor(kGray+1);
		hTime_raw[i]->SetLineColor(kGray+1); hQ_raw[i]->SetLineColor(kGray+1);

		hPed[i]        = new TH1D(Form("Main_Ped_ch%d", i),  Form("Pedestal Ch%d;ADC;Entries", i), 1000, 0, 1000);
		hPedDev[i]     = new TH1D(Form("Main_PedDev_ch%d", i), Form("Ped Dev Ch%d;StdDev [ADC];Entries", i), 60, -10, 50);
		hPedSlope[i]   = new TH1D(Form("Main_PedSlope_ch%d", i), Form("Ped Slope Ch%d;Slope [ADC/sample];Entries", i), 70, -20, 50);
		hPedRange[i]   = new TH1D(Form("Main_PedRange_ch%d", i), Form("Ped Range Ch%d;Max-Min [ADC];Entries", i), 60, -10, 60);
		hTime[i]       = new TH1D(Form("Main_Time_ch%d", i), Form("Time Ch%d;Sample [2ns/sample];Entries", i), 500, 0, 500);
		hQ[i]          = new TH1D(Form("Main_Q_ch%d", i),    Form("Qsum Ch%d;NPE;Entries", i), QBin/2, 0, QEnd/2);
		hPed_vs_Dev[i] = new TH2D(Form("Ped_vs_Dev_ch%d", i), "Pedestal vs Deviation;Pedestal [ADC];Deviation [ADC]", 500, 0, 1000, 150, -10, 300);
		simplestyle(hPed[i]); simplestyle(hPedDev[i]); simplestyle(hPedSlope[i]); simplestyle(hPedRange[i]);
		simplestyle(hTime[i]); simplestyle(hQ[i]);

		hist_label_format(hPed[i]); hist_label_format(hPedDev[i]); hist_label_format(hPedSlope[i]); hist_label_format(hPedRange[i]);
		hist_label_format(hTime[i]); hist_label_format(hQ[i]); hist2d_label_format(hPed_vs_Dev[i]);
	}

	hist_label_format(hTotQ); hTotQ_raw->SetLineColor(kGray+1); hTotQ_raw->SetLineWidth(1);
	simplestyle(hTotQ); hTotQ_raw->SetLineColor(kGray+1); hTotQ_raw->SetLineWidth(1);

	std::map<int, TH1D*> sub_Q0, sub_Q1, sub_TotQ;
	std::map<int, TH1D*> sub_Ped0, sub_Ped1;
	std::map<int, TH1D*> sub_PedDev0, sub_PedDev1;
	std::map<int, TH1D*> sub_Q0_raw, sub_Q1_raw, sub_TotQ_raw;
	std::map<int, TH1D*> sub_Ped0_raw, sub_Ped1_raw;
	std::map<int, TH1D*> sub_PedDev0_raw, sub_PedDev1_raw;
	std::map<int, double> sub_TimeMap; 
	std::map<int, long long> sub_RawCounts;

	// Raw Data Fill
	if (tRaw) {
		std::cout << "[INFO] Counting Raw Events for Rate Calculation..." << std::endl;
		for(Long64_t i=0; i<nRaw; ++i) {
			tRaw->GetEntry(i);
			sub_RawCounts[r0._subrun_id]++;
		}
	}

	// --- Fill Raw Data ---
	if (drawRaw && tRaw) {
		std::cout << "[INFO] Filling Raw Data..." << std::endl;
		for(Long64_t i=0; i<nRaw; ++i) {
			if (i % 100000 == 0) { 
				printf("Raw: %.1f %% \r", (double)i/nRaw*100.0); 
				fflush(stdout); 
			}
			tRaw->GetEntry(i);

			hPed_raw[0]->Fill(r0._pedestal); 
			hPed_raw[1]->Fill(r1._pedestal);
			hPedDev_raw[0]->Fill(r0._ped_dev); 
			hPedDev_raw[1]->Fill(r1._ped_dev);
			hPedSlope_raw[0]->Fill(r0._ped_slope); 
			hPedSlope_raw[1]->Fill(r1._ped_slope);
			hPedRange_raw[0]->Fill(r0._ped_range); 
			hPedRange_raw[1]->Fill(r1._ped_range);
			hTime_raw[0]->Fill(r0._time); 
			hTime_raw[1]->Fill(r1._time);
			hQ_raw[0]->Fill(r0._qsum); 
			hQ_raw[1]->Fill(r1._qsum);
			hDtMuon->Fill(r0._dt);

			double tot = (r0._qsum > 0 ? r0._qsum : 0) + (r1._qsum > 0 ? r1._qsum : 0);
			if(tot > 0) hTotQ_raw->Fill(tot);

			int subID = r0._subrun_id;
			if(sub_Q0_raw.find(subID) == sub_Q0_raw.end()) {
				sub_Q0_raw[subID] = new TH1D(Form("r_s%d_Q0", subID), "", 600, 0, 3000);
				sub_Q1_raw[subID] = new TH1D(Form("r_s%d_Q1", subID), "", 600, 0, 3000);
				sub_TotQ_raw[subID] = new TH1D(Form("r_s%d_Tot", subID), "", 1200, 0, 6000);

				sub_Ped0_raw[subID] = new TH1D(Form("s%d_Ped0_raw", subID), ";ADC;Entries", 1000, 0, 1000);
				sub_Ped1_raw[subID] = new TH1D(Form("s%d_Ped1_raw", subID), ";ADC;Entries", 1000, 0, 1000);

				sub_PedDev0_raw[subID] = new TH1D(Form("s%d_PedDev0_raw", subID), ";StdDev;Entries", 100, 0, 100);
				sub_PedDev1_raw[subID] = new TH1D(Form("s%d_PedDev1_raw", subID), ";StdDev;Entries", 100, 0, 100);

				sub_Q0_raw[subID]->SetLineColor(kGray+1); sub_Q0_raw[subID]->SetLineWidth(1);
				sub_Q1_raw[subID]->SetLineColor(kGray+1); sub_Q1_raw[subID]->SetLineWidth(1);
				sub_TotQ_raw[subID]->SetLineColor(kGray+1); sub_TotQ_raw[subID]->SetLineWidth(1);
				sub_Ped0_raw[subID]->SetLineColor(kGray+1); sub_Ped0_raw[subID]->SetLineWidth(1);
				sub_Ped1_raw[subID]->SetLineColor(kGray+1); sub_Ped1_raw[subID]->SetLineWidth(1);
				sub_PedDev0_raw[subID]->SetLineColor(kGray+1); sub_PedDev0_raw[subID]->SetLineWidth(1);
				sub_PedDev1_raw[subID]->SetLineColor(kGray+1); sub_PedDev1_raw[subID]->SetLineWidth(1);
			}
			sub_Q0_raw[subID]->Fill(r0._qsum);
			sub_Q1_raw[subID]->Fill(r1._qsum);
			sub_Ped0_raw[subID]->Fill(r0._pedestal);
			sub_Ped1_raw[subID]->Fill(r1._pedestal);
			sub_PedDev0_raw[subID]->Fill(r0._ped_dev);
			sub_PedDev1_raw[subID]->Fill(r1._ped_dev);
		}
		std::cout << std::endl;
	}

	long long nVetoPass = 0;   
	long long nFinalPass = 0;  

	for(Long64_t i=0; i<nLoop; ++i) {
		if (i % 100000 == 0) { 
			printf("Filling: %.1f %% \r", (double)i/nLoop*100.0); 
			fflush(stdout); 
		}
		tLoop->GetEntry(i);

		if (rawOnlyMode) {
			c0 = r0; c1 = r1;
		}

		int subID = c0._subrun_id;

		if (sub_TimeMap.find(subID) == sub_TimeMap.end()) {
			sub_TimeMap[subID] = c0._timestamp;
		}

		if(sub_Q0.find(subID) == sub_Q0.end()) {
			sub_Q0[subID]   = new TH1D(Form("s%d_Q0", subID), "", 500, 0, 3000);
			sub_Q1[subID]   = new TH1D(Form("s%d_Q1", subID), "", 500, 0, 3000);
			sub_TotQ[subID] = new TH1D(Form("s%d_Tot", subID), "", 1200, 0, 6000);

			sub_Ped0[subID] = new TH1D(Form("s%d_Ped0", subID), ";ADC;Entries", 1000, 0, 1000);
			sub_Ped1[subID] = new TH1D(Form("s%d_Ped1", subID), ";ADC;Entries", 1000, 0, 1000);

			sub_PedDev0[subID] = new TH1D(Form("s%d_PedDev0", subID), ";StdDev;Entries", 100, 0, 100);
			sub_PedDev1[subID] = new TH1D(Form("s%d_PedDev1", subID), ";StdDev;Entries", 100, 0, 100);

			hist_label_format(sub_Q0[subID]); hist_label_format(sub_Q1[subID]); 
			hist_label_format(sub_TotQ[subID]);
			hist_label_format(sub_Ped0[subID]); hist_label_format(sub_Ped1[subID]);
			hist_label_format(sub_PedDev0[subID]); hist_label_format(sub_PedDev1[subID]);

			simplestyle(sub_Q0[subID]); simplestyle(sub_Q1[subID]); 
			simplestyle(sub_TotQ[subID]);
			simplestyle(sub_Ped0[subID]); simplestyle(sub_Ped1[subID]);
			simplestyle(sub_PedDev0[subID]); simplestyle(sub_PedDev1[subID]);
		}

		bool isPhysicsEvent = true;
		bool isCleanPed0 = true;
		bool isCleanPed1 = true;

		if (!rawOnlyMode) { 
			isPhysicsEvent = (c0._dt < 0 || c0._dt > veto_cut_us);
			isCleanPed0 = (std::abs(c0._ped_slope) < 5.0) && (c0._ped_range < 60.0) && (c0._ped_dev < 5.0);
			isCleanPed1 = (std::abs(c1._ped_slope) < 5.0) && (c1._ped_range < 60.0) && (c1._ped_dev < 5.0);
		}

		if (isPhysicsEvent) {
			nVetoPass++; 
			if (isCleanPed0 && isCleanPed1) nFinalPass++;
		}

		if (isPhysicsEvent && isCleanPed0) {
			hPed[0]->Fill(c0._pedestal);
			hPedDev[0]->Fill(c0._ped_dev);
			hPedSlope[0]->Fill(c0._ped_slope);
			hPedRange[0]->Fill(c0._ped_range);
			hPed_vs_Dev[0]->Fill(c0._pedestal, c0._ped_dev);
			hTime[0]->Fill(c0._time);
			hQ[0]->Fill(c0._qsum); 

			if(sub_Q0.find(subID) != sub_Q0.end()) {
				sub_Q0[subID]->Fill(c0._qsum);
				sub_Ped0[subID]->Fill(c0._pedestal);
				sub_PedDev0[subID]->Fill(c0._ped_dev);
			}
		}

		if (isPhysicsEvent && isCleanPed1) {
			hPed[1]->Fill(c1._pedestal);
			hPedDev[1]->Fill(c1._ped_dev);
			hPedSlope[1]->Fill(c1._ped_slope);
			hPedRange[1]->Fill(c1._ped_range);
			hPed_vs_Dev[1]->Fill(c1._pedestal, c1._ped_dev);
			hTime[1]->Fill(c1._time);
			hQ[1]->Fill(c1._qsum); 

			if(sub_Q1.find(subID) != sub_Q1.end()) {
				sub_Q1[subID]->Fill(c1._qsum);
				sub_Ped1[subID]->Fill(c1._pedestal);
				sub_PedDev1[subID]->Fill(c1._ped_dev);
			}
		}

		if (isPhysicsEvent && isCleanPed0 && isCleanPed1) {
			double tot = c0._qsum + c1._qsum;
			hTotQ->Fill(tot);
			QDist->Fill(c0._qsum, c1._qsum);
			if (c0._qsum > 0) { 
				double ratio = c1._qsum / c0._qsum;
				hQRatio->Fill(ratio);
			}

			if(sub_TotQ.find(subID) != sub_TotQ.end()) {
				sub_TotQ[subID]->Fill(tot);
			}
		}
	}

	std::cout << std::endl;
	std::cout << "\n========================================" << std::endl;
	std::cout << " [Cut Efficiency Check] " << std::endl;
	std::cout << " 1. Total Raw Entries : " << nClean << std::endl;
	std::cout << " 2. Veto Pass Events  : " << nVetoPass << std::endl;
	std::cout << " 3. Final Good Events : " << nFinalPass << std::endl;
	std::cout << " ----------------------------------------" << std::endl;
	std::cout << " -> Pedestal Cut Removed : " << nVetoPass - nFinalPass 
		<< " events (" << (double)(nVetoPass - nFinalPass)/nVetoPass*100.0 << "%)" << std::endl;
	std::cout << "========================================" << std::endl;

	auto DrawLegend = [&](TH1* hRaw, TH1* hClean) {
		TLegend* leg = new TLegend(0.65, 0.35, 0.88, 0.50);
		leg->SetBorderSize(0); 
		leg->SetFillStyle(0); 
		leg->SetTextFont(132); 
		leg->SetTextSize(0.045);
		if(hRaw) leg->AddEntry(hRaw, "Raw", "l");
		if(hClean) leg->AddEntry(hClean, rawOnlyMode ? "Raw" : "Selected", "l");
		leg->Draw();
	};

	TString summaryPdfName = outputDir + Form("Step2_Summary_Run%s.pdf", run_str);

	// 1. Channel Summary
	TCanvas *cChan = new TCanvas("cChan", "Channel Summary", 1800, 1200);
	cChan->Divide(3, 2); 
	cChan->Print(summaryPdfName + "[");
	gStyle->SetOptStat("emrou");

	for(int i=0; i<2; ++i) {
		int rowOffset = i * 3;

		cChan->cd(rowOffset + 1); 
		gPad->SetLeftMargin(0.15);
		if(drawRaw) hPed_raw[i]->Draw("HIST");
		hPed[i]->SetLineColor(kBlack); 
		hPed[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
		AnalyzePedestal(hPed[i], i, true); 
		DrawLegend(drawRaw ? hPed_raw[i] : nullptr, hPed[i]);
		int maxBin = hPed[i]->GetMaximumBin();
		double center = hPed[i]->GetXaxis()->GetBinCenter(maxBin);
		if(drawRaw && hPed_raw[i]) hPed_raw[i]->GetXaxis()->SetRangeUser(center-20, center+20);
		hPed[i]->GetXaxis()->SetRangeUser(center-20, center+20);
		gPad->SetLogy();

		cChan->cd(rowOffset + 2); 
		gPad->SetLogz();
		hPed_vs_Dev[i]->Draw("COLZ");
		hPed_vs_Dev[i]->GetXaxis()->SetRangeUser(130, 190);	
		hPed_vs_Dev[i]->GetYaxis()->SetRangeUser(0, 30);	

		cChan->cd(rowOffset + 3);
		if(drawRaw) hTime_raw[i]->Draw("HIST");
		hTime[i]->SetLineColor(kBlack); 
		hTime[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
		DrawLegend(drawRaw ? hTime_raw[i] : nullptr, hTime[i]);
	}
	cChan->Print(summaryPdfName);

	// 1-2. Pedestal Diagnostics
	TCanvas *cPedDiag = new TCanvas("cPedDiag", "Pedestal Diagnostics", 1800, 1200);
	cPedDiag->Divide(3, 2);
	gStyle->SetOptStat("emrou");

	for(int i=0; i<2; ++i) {
		int rowOffset = i * 3;

		cPedDiag->cd(rowOffset + 1); 
		gPad->SetLeftMargin(0.15);
		if(drawRaw) hPedDev_raw[i]->Draw("HIST");
		hPedDev[i]->SetLineColor(kBlack); 
		hPedDev[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
		DrawLegend(drawRaw ? hPedDev_raw[i] : nullptr, hPedDev[i]);
		gPad->SetLogy();

		cPedDiag->cd(rowOffset + 2); 
		if(drawRaw) hPedSlope_raw[i]->Draw("HIST");
		hPedSlope[i]->SetLineColor(kBlack); 
		hPedSlope[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
		DrawLegend(drawRaw ? hPedSlope_raw[i] : nullptr, hPedSlope[i]);
		gPad->SetLogy();
		cPedDiag->cd(rowOffset + 3); 
		if(drawRaw) hPedRange_raw[i]->Draw("HIST");
		hPedRange[i]->SetLineColor(kBlack); 
		hPedRange[i]->Draw(drawRaw ? "SAME HIST" : "HIST");
		DrawLegend(drawRaw ? hPedRange_raw[i] : nullptr, hPedRange[i]);
		gPad->SetLogy();
	}
	cPedDiag->Print(summaryPdfName);

	// 2. Qsum Summary (Main Run)
	TCanvas *cQsum = new TCanvas("cQsum", "Qsum Summary", 2400, 2400);
	cQsum->Divide(2, 2);
	gStyle->SetOptStat(0);

	auto DrawChannelWithInset = [&](int padNum, TH1D* hR, TH1D* hC, int chIdx) {
		TVirtualPad* mainPad = cQsum->cd(padNum);

		mainPad->cd();
		TPad *padTop = new TPad(Form("padTop_%d", padNum), "padTop", 0.0, 0.3, 1.0, 1.0);
		padTop->SetBottomMargin(0.02); 
		padTop->SetLeftMargin(0.15);
		padTop->Draw();

		mainPad->cd();
		TPad *padBot = new TPad(Form("padBot_%d", padNum), "padBot", 0.0, 0.0, 1.0, 0.3);
		padBot->SetTopMargin(0.02); 
		padBot->SetBottomMargin(0.35); 
		padBot->SetLeftMargin(0.15);
		padBot->Draw();

		padTop->cd();
		if(drawRaw) hR->Draw("HIST");
		hC->SetLineColor(kBlack); 

		double TempRange = 1500;

		hC->GetXaxis()->SetRangeUser(0,TempRange);

		hC->Draw(drawRaw ? "SAME HIST" : "HIST");

		hC->GetXaxis()->SetLabelSize(0);
		hC->GetXaxis()->SetTitleSize(0);
		hC->GetYaxis()->SetLabelSize(0.05);

		PerformAndDrawFits(hC, chIdx, false, true, false, vec_Global, vec_Ch0, vec_Ch1); 

		TPad* inset = DrawInsetPad(padTop, hC);
		if(inset) { 
			inset->cd(); 
			PerformAndDrawFits(hC, chIdx, true, true, false, vec_Global, vec_Ch0, vec_Ch1);
		}

		//padBot->cd();{{{
		//TString fitName = Form("f_total_%s_%d", hC->GetName(), chIdx);
		//TF1 *fFit = hC->GetFunction(fitName);
		/*
		   TH1D *hPull = (TH1D*)hC->Clone(Form("%s_pull", hC->GetName()));
		   hPull->Reset();
		   hPull->SetTitle("");
		   hPull->GetXaxis()->SetRangeUser(0,TempRange);
		   if (fFit) {
		   for (int i = 1; i <= hC->GetNbinsX(); ++i) {
		   double x = hC->GetBinCenter(i);
		   if (x >= fFit->GetXmin() && x <= fFit->GetXmax()) {
		   double data = hC->GetBinContent(i);
		   double error = hC->GetBinError(i); 
		   double fitVal = fFit->Eval(x);

		   if (error > 0) {
		   hPull->SetBinContent(i, (data - fitVal) / error);
		   hPull->SetBinError(i, 0); 
		   }
		   }
		   }
		   }
		   */
		/*}}}*/
		padBot->cd();

		TH1D *hPull = (TH1D*)hC->Clone(Form("%s_pull", hC->GetName()));
		hPull->Reset(); 
		hPull->SetTitle("");
		hPull->GetXaxis()->SetRangeUser(0, TempRange);

		TF1 *fFit = nullptr;
		TList *funcs = hC->GetListOfFunctions(); 
		if (funcs) {
			for (int k = 0; k < funcs->GetSize(); ++k) {
				TObject *obj = funcs->At(k);
				if (obj && obj->InheritsFrom(TF1::Class())) {
					if (TString(obj->GetName()).BeginsWith("f_total")) {
						fFit = (TF1*)obj;
						break;
					}
				}
			}
		}

		if (fFit) {
			for (int i = 1; i <= hC->GetNbinsX(); ++i) {
				double x = hC->GetBinCenter(i);
				if (x > 0 && x < TempRange) {
					double data = hC->GetBinContent(i);
					double error = hC->GetBinError(i); 
					double fitVal = fFit->Eval(x); 

					if (error > 0) {
						hPull->SetBinContent(i, (data - fitVal) / error);
						hPull->SetBinError(i, 0); 
					}
				}
			}
		} else {
			std::cout << "[WARNING] No fit function found for " << hC->GetName() << std::endl;
		}

	
		hPull->SetLineColor(kBlack);
		hPull->SetMarkerStyle(20);
		hPull->SetMarkerSize(0.6);

		hPull->SetLineColor(kBlack);
		hPull->SetMarkerStyle(20);
		hPull->SetMarkerSize(0.6);

		hPull->GetXaxis()->SetLabelSize(0.12);
		hPull->GetXaxis()->SetTitleSize(0.15);
		hPull->GetXaxis()->SetTitleOffset(1.0);

		hPull->GetYaxis()->SetTitle("(Data-Fit)/Err");
		hPull->GetYaxis()->SetLabelSize(0.1);
		hPull->GetYaxis()->SetTitleSize(0.12);
		hPull->GetYaxis()->SetTitleOffset(0.5);
		hPull->GetYaxis()->SetNdivisions(505); 

		//hPull->SetMinimum(-5.0);
		//hPull->SetMaximum(5.0);

		hPull->Draw("P"); 

		TLine *line0 = new TLine(hPull->GetXaxis()->GetXmin(), 0, TempRange, 0);
		line0->SetLineColor(kRed);
		line0->SetLineStyle(2);
		line0->Draw("SAME");	

	};

	DrawChannelWithInset(1, hQ_raw[0], hQ[0], 0);  // Pad 1: Ch0
	DrawChannelWithInset(2, hQ_raw[1], hQ[1], 1);  // Pad 2: Ch1
	DrawChannelWithInset(3, hTotQ_raw, hTotQ, -1); // Pad 3: Total Qsum

	cQsum->cd(4);
	TLatex Info; 
	Info.SetNDC(); 
	Info.SetTextFont(132); 
	double total_duration = 0;
	for (auto const& [sid, dur] : map_duration) total_duration += dur;
	double total_raw_rate = (total_duration > 0) ? nRaw / total_duration : 0.0;
	double total_cut_rate = (total_duration > 0) ? nClean / total_duration : 0.0;

	Info.DrawLatex(0.1, 0.85, Form("Run: %d", run));
	Info.DrawLatex(0.1, 0.75, Form("Raw Events: %lld", nRaw));
	Info.DrawLatex(0.1, 0.65, Form("Cut Events: %lld", nClean));
	Info.DrawLatex(0.1, 0.55, Form("Efficiency: %.1f %%", ((double)nClean / nRaw) * 100));
	Info.DrawLatex(0.1, 0.45, Form("Total Raw Rate: %.2f Hz", total_raw_rate));
	Info.DrawLatex(0.1, 0.35, Form("Total Cut Rate: %.2f Hz", total_cut_rate));

	cQsum->Print(summaryPdfName);

	std::cout << "\n[INFO] 2nd Loop: Filling & Coloring Time for Main Peak..." << std::endl;

	double m0 = (gMainFit.mean_ch0.size() > 0) ? gMainFit.mean_ch0.back() : 0;
	double s0 = (gMainFit.sigma_ch0.size() > 0) ? gMainFit.sigma_ch0.back() : 0;

	double m1 = (gMainFit.mean_ch1.size() > 0) ? gMainFit.mean_ch1.back() : 0;
	double s1 = (gMainFit.sigma_ch1.size() > 0) ? gMainFit.sigma_ch1.back() : 0;

	double nSigma = 5.0; 
	double minQ0 = m0 - nSigma * s0; 
	double maxQ0 = m0 + nSigma * s0;
	double minQ1 = m1 - nSigma * s1; 
	double maxQ1 = m1 + nSigma * s1;

	TH1D* hTime_Cut[2];
	for(int i=0; i<2; ++i) {
		hTime_Cut[i] = (TH1D*)hTime[i]->Clone(Form("Time_Cut_ch%d", i));
		hTime_Cut[i]->Reset(); 

		hTime_Cut[i]->SetFillColor(kRed);  
		hTime_Cut[i]->SetFillStyle(1001);    
		hTime_Cut[i]->SetLineColor(kRed);    
		hTime_Cut[i]->SetLineWidth(1);
	}

	Long64_t nLoopColor = rawOnlyMode ? nRaw : nClean;
	TTree* tLoopColor = rawOnlyMode ? tRaw : tClean;

	for(Long64_t i=0; i<nLoopColor; ++i) {

		tLoopColor->GetEntry(i);

		if (i % 100000 == 0) { 
			printf("Coloring Time: %.1f %% \r", (double)i/nLoopColor*100.0); 
			fflush(stdout); 
		}

		if (rawOnlyMode) { c0 = r0; c1 = r1; } 
		if (c0._qsum > minQ0 && c0._qsum < maxQ0) hTime_Cut[0]->Fill(c0._time);
		if (c1._qsum > minQ1 && c1._qsum < maxQ1) hTime_Cut[1]->Fill(c1._time);
	}
	std::cout << std::endl;

	TCanvas *cTimeColor = new TCanvas("cTimeColor", "Time Distribution", 1800, 1200);
	cTimeColor->Divide(2, 1);

	for(int i=0; i<2; ++i) {
		cTimeColor->cd(i+1);

		gPad->SetLogy();
		hTime[i]->SetTitle(Form("Time Distribution Ch%d (Peak Selection)", i));
		hTime[i]->SetLineColor(kGray+2);
		hTime[i]->SetLineWidth(2);
		hTime[i]->SetFillStyle(0);

		if(drawRaw) hTime_raw[i]->Draw("HIST");
		hTime[i]->Draw(drawRaw ? "HIST SAME" : "HIST");

		hTime_Cut[i]->Draw("SAME HIST");

		TLegend *leg = new TLegend(0.55, 0.65, 0.88, 0.85);
		leg->SetBorderSize(0); 
		leg->SetFillStyle(0); 
		leg->SetTextFont(132);
		if(drawRaw) leg->AddEntry(hTime_raw[i], "All Events", "l");
		leg->AddEntry(hTime[i], rawOnlyMode ? "All Events" : "Event Selected", "l");
		leg->AddEntry(hTime_Cut[i], Form("Main Peak (#pm%.0f#sigma)", nSigma), "f"); 
		leg->Draw();

		TLatex lat; 
		lat.SetNDC(); 
		lat.SetTextSize(0.04); 
		lat.SetTextFont(132);
		lat.DrawLatex(0.15, 0.85, Form("Cut: %.1f < Q < %.1f", (i==0?minQ0:minQ1), (i==0?maxQ0:maxQ1)));
	}

	cTimeColor->Print(summaryPdfName);         
	cTimeColor->Print(summaryPdfName + "]");   

	resFile->cd();
	QDist->Write();       
	hTime_Cut[0]->Write();
	hTime_Cut[1]->Write();
	cTimeColor->Write();

	// 3. Subrun Check
	TString outSubPdf = outputDir + Form("Step2_SubrunCheck_Run%s.pdf", run_str);
	TCanvas *cSub = new TCanvas("cSub", "Subrun", 2400, 2400);
	cSub->Divide(2, 2);
	cSub->Print(outSubPdf + "[");

	std::map<int, PedFitResult> pedResults_ch0;
	std::map<int, PedFitResult> pedResults_ch1;

	for(auto const& [subID, hPed0] : sub_Ped0) {
		TH1D* hPed1 = sub_Ped1[subID];
		pedResults_ch0[subID] = Fit(hPed0);
		pedResults_ch1[subID] = Fit(hPed1);
	}

	for(auto const& [subID, hQ0] : sub_Q0) {

		gStyle->SetOptStat(0);
		TH1D* hQ1 = sub_Q1[subID];
		TH1D* hTot = sub_TotQ[subID];
		TH1D* rQ0 = (drawRaw && sub_Q0_raw.count(subID)) ? sub_Q0_raw[subID] : nullptr;
		TH1D* rQ1 = (drawRaw && sub_Q1_raw.count(subID)) ? sub_Q1_raw[subID] : nullptr;
		TH1D* rTot = (drawRaw && sub_TotQ_raw.count(subID)) ? sub_TotQ_raw[subID] : nullptr;

		// --- Pad 1: Channel 0 ---
		TVirtualPad* p1 = cSub->cd(1); 
		gPad->SetLeftMargin(0.15);
		if (rQ0) { 
			rQ0->SetTitle(Form("Subrun %d - Qsum Ch0", subID)); 
			rQ0->Draw("HIST"); 
		}
		hQ0->SetTitle(Form("Subrun %d - Qsum Ch0", subID)); 
		hQ0->SetLineColor(kBlack); 
		hQ0->Draw(rQ0 ? "SAME HIST" : "HIST"); 

		TempFitResults subRes0 = PerformAndDrawFits(hQ0, 0, false, true, true, vec_Global, vec_Ch0, vec_Ch1); 

		TPad* in1 = DrawInsetPad(p1, hQ0);
		if(in1) { 
			in1->cd(); 
			PerformAndDrawFits(hQ0, 0, true, false, true, vec_Global, vec_Ch0, vec_Ch1); 
		}

		// --- Pad 2: Channel 1 ---
		TVirtualPad* p2 = cSub->cd(2); 
		gPad->SetLeftMargin(0.15);
		if (rQ1) { 
			rQ1->SetTitle(Form("Subrun %d - Qsum Ch1", subID)); 
			rQ1->Draw("HIST"); 
		}
		hQ1->SetTitle(Form("Subrun %d - Qsum Ch1", subID)); 
		hQ1->SetLineColor(kBlack); 
		hQ1->Draw(rQ1 ? "SAME HIST" : "HIST");

		TempFitResults subRes1 = PerformAndDrawFits(hQ1, 1, false, true, true, vec_Global, vec_Ch0, vec_Ch1);

		TPad* in2 = DrawInsetPad(p2, hQ1);
		if(in2) { 
			in2->cd(); 
			PerformAndDrawFits(hQ1, 1, true, false, true, vec_Global, vec_Ch0, vec_Ch1); 
		}

		// --- Pad 3: Total Q ---
		TVirtualPad* p3 = cSub->cd(3); 
		gPad->SetLeftMargin(0.15);
		if (rTot) { 
			rTot->SetTitle(Form("Subrun %d - Total Q", subID)); 
			rTot->Draw("HIST"); 
		}
		hTot->SetLineColor(kBlack); 
		hTot->Draw(rTot ? "SAME HIST" : "HIST");

		TempFitResults subResGlobal = PerformAndDrawFits(hTot, -1, false, true, true, vec_Global, vec_Ch0, vec_Ch1);

		TPad* in3 = DrawInsetPad(p3, hTot);
		if(in3) { 
			in3->cd(); 
			PerformAndDrawFits(hTot, -1, true, false, true, vec_Global, vec_Ch0, vec_Ch1); 
		}

		gSubFit.Clear();

		gSubFit.run_number = run;
		gSubFit.subrun_id = subID;
		gSubFit.timestamp = (sub_TimeMap.count(subID)) ? sub_TimeMap[subID] : 0;
		gSubFit.duration = (map_duration.count(subID)) ? map_duration[subID] : 0.0;

		gSubFit.n_events = hQ0->GetEntries();
		gSubFit.rate = (gSubFit.duration > 0) ? gSubFit.n_events / gSubFit.duration : 0;

		// Pedestal
		PedFitResult ped0 = pedResults_ch0[subID];
		PedFitResult ped1 = pedResults_ch1[subID];

		gSubFit.ped_mean_ch0 = ped0.mean;
		gSubFit.ped_mean_error_ch0 = ped0.error;
		gSubFit.ped_sigma_ch0 = ped0.sigma;
		gSubFit.ped_chi2_ch0 = ped0.chi2;
		gSubFit.ped_ndf_ch0 = ped0.ndf;

		gSubFit.ped_mean_ch1 = ped1.mean;
		gSubFit.ped_mean_error_ch1 = ped1.error;
		gSubFit.ped_sigma_ch1 = ped1.sigma;
		gSubFit.ped_chi2_ch1 = ped1.chi2;
		gSubFit.ped_ndf_ch1 = ped1.ndf;

		for(size_t i=0; i<subResGlobal.sources_global.size(); ++i) {
			gSubFit.source_names_global.push_back(subResGlobal.sources_global[i]);
			gSubFit.mean_global.push_back(subResGlobal.results_global[i].mean);
			gSubFit.mean_error_global.push_back(subResGlobal.results_global[i].error);

			gSubFit.mean_sys_err_global.push_back(subResGlobal.results_global[i].sys_error);
			gSubFit.sigma_global.push_back(subResGlobal.results_global[i].sigma);
			gSubFit.chi2_global.push_back(subResGlobal.results_global[i].chi2);
			gSubFit.ndf_global.push_back(subResGlobal.results_global[i].ndf);
		}

		for(size_t i=0; i<subRes0.sources_ch0.size(); ++i) {
			gSubFit.source_names_ch0.push_back(subRes0.sources_ch0[i]);
			gSubFit.mean_ch0.push_back(subRes0.results_ch0[i].mean);
			gSubFit.mean_error_ch0.push_back(subRes0.results_ch0[i].error);

			gSubFit.mean_sys_err_ch0.push_back(subRes0.results_ch0[i].sys_error);
			gSubFit.sigma_ch0.push_back(subRes0.results_ch0[i].sigma);
			gSubFit.chi2_ch0.push_back(subRes0.results_ch0[i].chi2);
			gSubFit.ndf_ch0.push_back(subRes0.results_ch0[i].ndf);
		}


		for(size_t i=0; i<subRes1.sources_ch1.size(); ++i) {
			gSubFit.source_names_ch1.push_back(subRes1.sources_ch1[i]);
			gSubFit.mean_ch1.push_back(subRes1.results_ch1[i].mean);
			gSubFit.mean_error_ch1.push_back(subRes1.results_ch1[i].error);

			gSubFit.mean_sys_err_ch1.push_back(subRes1.results_ch1[i].sys_error);
			gSubFit.sigma_ch1.push_back(subRes1.results_ch1[i].sigma);
			gSubFit.chi2_ch1.push_back(subRes1.results_ch1[i].chi2);
			gSubFit.ndf_ch1.push_back(subRes1.results_ch1[i].ndf);
		}

		subTree->Fill();

		cSub->cd(4); 
		gPad->Clear();
		TLatex lat; 
		lat.SetNDC(); 
		lat.SetTextFont(132); 
		lat.DrawLatex(0.1, 0.85, Form("Subrun: %d", subID));
		if(rQ0) lat.DrawLatex(0.1, 0.75, Form("Raw Ent: %.0f", rQ0->GetEntries())); 
		lat.DrawLatex(0.1, 0.65, Form("Clean Ent: %.0f", hQ0->GetEntries()));

		double raw_evt_cnt = sub_RawCounts.count(subID) ? sub_RawCounts[subID] : 0;
		double current_raw_rate = (gSubFit.duration > 0) ? raw_evt_cnt / gSubFit.duration : 0.0;

		lat.DrawLatex(0.1, 0.55, Form("Raw Rate: %.2f Hz", current_raw_rate));
		lat.DrawLatex(0.1, 0.45, Form("Cut Rate: %.2f Hz", gSubFit.rate));	

		cSub->Update(); 
		cSub->Print(outSubPdf);
	}

	for(auto const& [subID, hPed0] : sub_Ped0) {
		TH1D* hPed1 = sub_Ped1[subID];
		TH1D* hDev0 = sub_PedDev0[subID];
		TH1D* hDev1 = sub_PedDev1[subID];

		TH1D* hPed0_raw = (drawRaw && sub_Ped0_raw.count(subID)) ? sub_Ped0_raw[subID] : nullptr;
		TH1D* hPed1_raw = (drawRaw && sub_Ped1_raw.count(subID)) ? sub_Ped1_raw[subID] : nullptr;
		TH1D* hDev0_raw = (drawRaw && sub_PedDev0_raw.count(subID)) ? sub_PedDev0_raw[subID] : nullptr;
		TH1D* hDev1_raw = (drawRaw && sub_PedDev1_raw.count(subID)) ? sub_PedDev1_raw[subID] : nullptr;

		gStyle->SetOptStat("emrou");

		// Pad 1: Pedestal Ch0
		cSub->cd(1); 
		hPed0->SetTitle(Form("Subrun %d - Pedestal Ch0", subID)); 
		if(drawRaw && hPed0_raw) { 
			hPed0_raw->SetLineColor(kGray+1); 
			hPed0_raw->Draw("HIST"); 
		}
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
		if(drawRaw && hPed1_raw) { 
			hPed1_raw->SetLineColor(kGray+1); 
			hPed1_raw->Draw("HIST"); 
		}
		hPed1->SetLineColor(kRed); 
		hPed1->Draw((drawRaw && hPed1_raw) ? "SAME HIST" : "HIST"); 
		AnalyzePedestal(hPed1, 1, true);
		DrawLegend((drawRaw && hPed1_raw) ? hPed1_raw : nullptr, hPed1);
		int maxBin1 = hPed1->GetMaximumBin();
		double center1 = hPed1->GetXaxis()->GetBinCenter(maxBin1);
		if(drawRaw && hPed1_raw) hPed1_raw->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20);
		hPed1->GetXaxis()->SetRangeUser(center1 - 20, center1 + 20);
		gPad->SetLogy();

		// Pad 3: Ped Dev Ch0
		cSub->cd(3); 
		gPad->SetLogy(0); 
		hDev0->SetTitle(Form("Subrun %d - Ped Dev Ch0", subID)); 
		if(drawRaw && hDev0_raw) { 
			hDev0_raw->SetLineColor(kGray+1); 
			hDev0_raw->Draw("HIST"); 
		}
		hDev0->SetLineColor(kBlue); 
		hDev0->Draw((drawRaw && hDev0_raw) ? "SAME HIST" : "HIST");
		DrawLegend((drawRaw && hDev0_raw) ? hDev0_raw : nullptr, hDev0);

		// Pad 4: Ped Dev Ch1
		cSub->cd(4); 
		gPad->SetLogy(0);
		hDev1->SetTitle(Form("Subrun %d - Ped Dev Ch1", subID)); 
		if(drawRaw && hDev1_raw) { 
			hDev1_raw->SetLineColor(kGray+1); 
			hDev1_raw->Draw("HIST"); 
		}
		hDev1->SetLineColor(kRed); 
		hDev1->Draw((drawRaw && hDev1_raw) ? "SAME HIST" : "HIST");
		DrawLegend((drawRaw && hDev1_raw) ? hDev1_raw : nullptr, hDev1);

		cSub->Update(); 
		cSub->Print(outSubPdf);
	}

	cSub->Print(outSubPdf + "]");

	TCanvas *cQDist = new TCanvas("cQDist","Qdist", 1800, 1800);
	cQDist->cd();
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15);
	gPad->SetLogz();
	QDist->GetXaxis()->SetRangeUser(0,2000);
	QDist->GetYaxis()->SetRangeUser(0,2000);
	QDist->GetXaxis()->SetLabelSize(0.03);
	QDist->GetYaxis()->SetLabelSize(0.03);
	QDist->GetXaxis()->SetTitleSize(0.03);
	QDist->GetYaxis()->SetTitleSize(0.03);

	QDist->Draw("COLZ");

	gStyle->SetOptStat(0);
	TCanvas *cRatio = new TCanvas("cRatio", "Q Ratio", 1800, 1800);
	cRatio->cd();
	gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15);
	hQRatio->Draw("HIST");

	int maxBin = hQRatio->GetMaximumBin();
	double peakPos = hQRatio->GetBinCenter(maxBin);
	double peakVal = hQRatio->GetMaximum();
	double rms = hQRatio->GetStdDev(); 

	double fitMin = peakPos - (rms * 0.6);
	double fitMax = peakPos + (rms * 0.6);

	TF1* ratio_fit = new TF1("ratio_fit", "gaus", fitMin, fitMax);
	ratio_fit->SetParameters(peakVal, peakPos, rms * 0.5); 

	hQRatio->Fit(ratio_fit, "RQMN"); 

	double res0 = ratio_fit->GetParameter(0);
	double res1 = ratio_fit->GetParameter(1);
	double res2 = ratio_fit->GetParameter(2);

	TF1* ratio_draw = new TF1("ratio_draw", "gaus", 0, 5);
	ratio_draw->SetParameters(res0, res1, res2); 
	ratio_draw->SetLineColor(kRed); 

	ratio_draw->Draw("same"); 

	double peak_ratio = res1; 

	TLatex lat;
	lat.SetNDC();
	lat.SetTextFont(132);
	lat.SetTextSize(0.04);
	lat.DrawLatex(0.6, 0.7, Form("Peak Ratio = %.3f", peak_ratio));

	cRatio->Print(outputDir + Form("QRatio_run%d.png",run));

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
	fSlope->Draw("SAME");
	legDist->AddEntry(fSlope, Form("Ratio = %.3f", peak_ratio), "l");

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
	cQDist->Print(outputDir + Form("QDist_run%d.png",run));

	// dt plot
	TCanvas* cDt = new TCanvas("cDt", "dt", 800, 600);
	cDt->cd();
	hDtMuon->Draw("HIST");
	hDtMuon->GetXaxis()->SetRangeUser(0,1000);

	TLine* lVeto = new TLine(veto_cut_us, 0, veto_cut_us, hDtMuon->GetMaximum());
	lVeto->SetLineColor(kRed); 
	lVeto->SetLineStyle(2); 
	lVeto->SetLineWidth(2);
	lVeto->Draw();

	TLatex vetocut;
	vetocut.SetNDC();
	vetocut.SetTextFont(22);
	vetocut.DrawLatex(0.25, 0.8, Form("Veto cut time: %.f us", veto_cut_us));

	std::cout << "\n\n";
	std::cout << "==========================================================================" << std::endl;
	std::cout << "                 MAIN RUN FITTING RESULTS SUMMARY                 " << std::endl;
	std::cout << "==========================================================================" << std::endl;

	// Global
	std::cout << "\n[GLOBAL FITS]" << std::endl;
	for(size_t i=0; i<gMainFit.source_names_global.size(); ++i) {
		std::string src = gMainFit.source_names_global[i];
		double m = gMainFit.mean_global[i];
		double err_stat = gMainFit.mean_error_global[i];      
		double err_sys = gMainFit.mean_sys_err_global[i];     
		double s = gMainFit.sigma_global[i];
		double chi2 = gMainFit.chi2_global[i];
		double ndf = gMainFit.ndf_global[i];
		double r_chi2 = (ndf > 0) ? chi2/ndf : 0.0;

		std::cout<<Form("%10s : Mean = %7.2f +/- %5.2f(stat) +/- %5.2f(sys) | Sigma = %6.2f | Chi2/NDF = %5.1f(%5.1f, %5.1f)\n", 
				src.c_str(), m, err_stat, err_sys, s, r_chi2,chi2,ndf) << std::endl;
	}

	// Channel 0
	std::cout << "\n[CHANNEL 0 FITS]" << std::endl;
	for(size_t i=0; i<gMainFit.source_names_ch0.size(); ++i) {
		std::string src = gMainFit.source_names_ch0[i];
		double m = gMainFit.mean_ch0[i];
		double err_stat = gMainFit.mean_error_ch0[i];          
		double err_sys = gMainFit.mean_sys_err_ch0[i];         
		double s = gMainFit.sigma_ch0[i];
		double chi2 = gMainFit.chi2_ch0[i];
		double ndf = gMainFit.ndf_ch0[i];
		double r_chi2 = (ndf > 0) ? chi2/ndf : 0.0;

		std::cout<<Form("%10s : Mean = %7.2f +/- %5.2f(stat) +/- %5.2f(sys) | Sigma = %6.2f | Chi2/NDF = %5.1f(%5.1f, %5.1f)\n", 
				src.c_str(), m, err_stat, err_sys, s, r_chi2,chi2,ndf) << std::endl;
	}

	// Channel 1
	std::cout << "\n[CHANNEL 1 FITS]" << std::endl;
	for(size_t i=0; i<gMainFit.source_names_ch1.size(); ++i) {
		std::string src = gMainFit.source_names_ch1[i];
		double m = gMainFit.mean_ch1[i];
		double err_stat = gMainFit.mean_error_ch1[i];          
		double err_sys = gMainFit.mean_sys_err_ch1[i];         
		double s = gMainFit.sigma_ch1[i];
		double chi2 = gMainFit.chi2_ch1[i];
		double ndf = gMainFit.ndf_ch1[i];
		double r_chi2 = (ndf > 0) ? chi2/ndf : 0.0;

		std::cout<<Form("%10s : Mean = %7.2f +/- %5.2f(stat) +/- %5.2f(sys) | Sigma = %6.2f | Chi2/NDF = %5.1f(%5.1f, %5.1f)\n", 
				src.c_str(), m, err_stat, err_sys, s, r_chi2,chi2,ndf) << std::endl;
	}

	std::cout << "=============================================================" << std::endl;
	std::cout << "\nTotal Subruns analyzed: " << sub_Q0.size() << std::endl;
	std::cout << "=============================================================" << std::endl;

	gMainFit.run_number = run;
	mainTree->Fill();

	resFile->cd();
	mainTree->Write();
	subTree->Write();
	resFile->Close();

	std::cout << "\n[OUTPUT] Saved: " << resultFileName << std::endl;
	std::cout << "  - T_MainRun: 1 entry (whole run summary)" << std::endl;
	std::cout << "  - T_Subrun: " << sub_Q0.size() << " entries (per subrun)" << std::endl;

	fRaw->Close();
	fClean->Close();
}

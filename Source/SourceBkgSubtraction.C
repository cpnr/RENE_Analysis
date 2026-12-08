// Source/SourceBkgSubtraction.C
//   Source run minus background run (rate spectra from Source/SourceSpectra.C), then the peak fits
//   with the ranges in Source/SourceFitRange.dat.
//
// Usage:   root -l -b -q 'Source/SourceBkgSubtraction.C(<source run>, <bkg run>)'
//          root -l -b -q 'Source/SourceBkgSubtraction.C(<source run>, <bkg run>, "^{60}Co")'   source name given explicitly
// Output:  <SAMPLE_DIR>Results_Step2/Result_Src<run>_Bkg<bkg>.root, Summary_Src<run>_Bkg<bkg>.pdf, FitResults_Summary.csv

#include "../Essential/PathCondition.h"
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TString.h>
#include <TF1.h>
#include <TLine.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TFitResult.h>
#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <numeric>
#include <cmath>
#include <map>
#include <string>

struct FitRange {/*{{{*/
	double hqLow, hqHigh;
	double hqLow_ch[2], hqHigh_ch[2];
	double hadcLow, hadcHigh;
	double hadcLow_ch[2], hadcHigh_ch[2];
};
/*}}}*/
struct GaussFitResult {/*{{{*/
	double amplitude; double mean; double sigma;
	double chi2; double ndf; double error; double sys_error;
	double sigmaErr;
	bool success;
};
/*}}}*/
std::map<std::string, FitRange> sourceFitRangeMap;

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
				>> range.hqLow_ch[1] >> range.hqHigh_ch[1]) {
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
}
/*}}}*/
double CalcSystematicError(TH1D* hist, double mean, double sigma, double xLow, double xHigh) {/*{{{*/
	double binWidth = hist->GetBinWidth(hist->FindBin(mean));
	std::cout << Form("[INFO] Histogram Bin Width around peak: %.2f p.e./bin", binWidth) << std::endl;

	std::vector<double> range_means;
	std::vector<double> scale_factors = {0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2};

	for (double scale : scale_factors) {
		double fitMin = mean - 1.2 * scale * sigma;
		double fitMax = mean + 2.4 * scale * sigma;

		if (fitMin < xLow) fitMin = xLow;
		if (fitMax > xHigh) fitMax = xHigh;
		if (fitMin >= fitMax) continue;

		TF1* f_test = new TF1("f_range_test", "gaus", fitMin, fitMax);
		f_test->SetParameters(hist->GetBinContent(hist->FindBin(mean)), mean, sigma);
		f_test->SetParLimits(1, xLow, xHigh); 

		TFitResultPtr r_test = hist->Fit(f_test, "RQS0N");
		if (r_test.Get() && r_test->Status() == 0) {
			double val = f_test->GetParameter(1);
			if (std::abs(val - mean) > 1e-6) {
				range_means.push_back(val);
			}
		}
		delete f_test;
	}

	double sys_range = 0.0;
	if (!range_means.empty()) {
		double sum = std::accumulate(range_means.begin(), range_means.end(), 0.0);
		double m = sum / range_means.size();
		double sq_sum = 0;
		for(double v : range_means) sq_sum += (v - m) * (v - m);
		sys_range = std::sqrt(sq_sum / range_means.size());
	}

	std::vector<double> rebin_means;
	std::vector<int> rebin_factors = {1, 2, 3, 4}; 
	double fitMin_fixed = mean - 1.2 * sigma;
	double fitMax_fixed = mean + 2.4 * sigma;
	if (fitMin_fixed < xLow) fitMin_fixed = xLow;
	if (fitMax_fixed > xHigh) fitMax_fixed = xHigh;

	for (int factor : rebin_factors) {
		TH1D* h_test = (TH1D*)hist->Clone(Form("%s_rebin_sys_%d", hist->GetName(), factor));
		if (factor > 1) h_test->Rebin(factor);

		TF1* f_test = new TF1("f_rebin_test", "gaus", fitMin_fixed, fitMax_fixed);
		f_test->SetParameters(h_test->GetBinContent(h_test->FindBin(mean)), mean, sigma);
		f_test->SetParLimits(1, xLow, xHigh); 

		TFitResultPtr r_test = h_test->Fit(f_test, "RQS0N");
		if (r_test.Get() && r_test->Status() == 0) {
			double val = f_test->GetParameter(1);
			if (val > xLow && val < xHigh) {
				rebin_means.push_back(val);
			}
		}
		delete f_test;
		delete h_test;
	}

	double sys_rebin = 0.0;
	if (!rebin_means.empty()) {
		double sum = std::accumulate(rebin_means.begin(), rebin_means.end(), 0.0);
		double m = sum / rebin_means.size();
		double sq_sum = 0;
		for(double v : rebin_means) sq_sum += (v - m) * (v - m);
		sys_rebin = std::sqrt(sq_sum / rebin_means.size());
	}

	double total_sys = std::sqrt(sys_range * sys_range + sys_rebin * sys_rebin);

	if (total_sys < 0.01) {
		int bin = hist->FindBin(mean);
		double stat_err = hist->GetBinError(bin);
		total_sys = (stat_err > 0) ? stat_err * 0.5 : 0.01;
	}

	return total_sys;
}
/*}}}*/
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh, std::string srcName) {/*{{{*/
	GaussFitResult result{0, 0, 0, 0, 0, 0, 0, 0, false};
	if(!hist || hist->GetEntries() < 10) return result;

	int maxBin = hist->GetXaxis()->FindBin((xLow + xHigh) / 2.0);
	double yMax = hist->GetBinContent(maxBin);

	TF1* f_pre = new TF1(Form("f_pre_%s_%s", hist->GetName(), srcName.c_str()), "gaus", xLow, xHigh);
	f_pre->SetParameter(1, (xLow + xHigh) / 2.0);
	hist->Fit(f_pre, "RQ0N");

	double mean_pre = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitMin = mean_pre - 1.2 * sigma_pre;
	double fitMax = mean_pre + 2.4 * sigma_pre;

	if (fitMin < xLow) fitMin = xLow;
	if (fitMax > xHigh) fitMax = xHigh;

	TF1* f_final = new TF1(Form("f_final_%s_%s", hist->GetName(), srcName.c_str()), "gaus", fitMin, fitMax);
	f_final->SetParameters(yMax, mean_pre, sigma_pre);
	f_final->SetParLimits(1, xLow, xHigh);

	TFitResultPtr r_final = hist->Fit(f_final, "RQNS+");

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);
	result.sigmaErr  = f_final->GetParError(2);
	result.chi2      = f_final->GetChisquare();
	result.ndf       = f_final->GetNDF();
	result.success   = (r_final.Get() && r_final->Status() == 0);

	if(result.success) {
		result.sys_error = CalcSystematicError(hist, result.mean, result.sigma, xLow, xHigh);
	} else {
		result.sys_error = 0.0;
	}

	delete f_final;
	return result;
}
/*}}}*/
void SourceBkgSubtraction(int sourceRun, int bkgRun = 4084, const char* sourceName = "") {
	TString inputDir = SAMPLE_DIR "Results_Step2/";
	loadFitRangeConfig("Source/SourceFitRange.dat"); 

	std::string src_Global = "";
	std::string src_Ch0 = "";
	std::string src_Ch1 = "";

	if(sourceRun >= 3912 && sourceRun <= 3919)       { src_Global = "^{137}Cs"; src_Ch0 = "^{137}Cs"; src_Ch1 = "^{137}Cs"; }
	else if (sourceRun >= 3923 && sourceRun <= 3935) { src_Global = "^{65}Zn";  src_Ch0 = "^{65}Zn";  src_Ch1 = "^{65}Zn";  }
	else if (sourceRun >= 3937 && sourceRun <= 3953) { src_Global = "^{60}Co";  src_Ch0 = "^{60}Co";  src_Ch1 = "^{60}Co";  }
	else if (sourceRun >= 4011 && sourceRun <= 4061) { src_Global = "^{60}Co";  src_Ch0 = "^{60}Co";  src_Ch1 = "^{60}Co";  }
	else if (sourceRun >= 3956 && sourceRun <= 3961) { src_Global = "n-H,AmBe(n-Gd)"; src_Ch0 = "n-H,AmBe(n-Gd)"; src_Ch1 = "n-H,AmBe(n-Gd)"; }
	else if (sourceRun == 4221 || sourceRun == 4222) { src_Global = "n-H,AmBe(n-Gd)"; src_Ch0 = "n-H,AmBe(n-Gd)"; src_Ch1 = "n-H,AmBe(n-Gd)"; }
	else if (sourceRun >= 3963 && sourceRun <= 3974) { src_Global = "n-H,^{252}Cf(n-Gd)"; src_Ch0 = "n-H,^{252}Cf(n-Gd)"; src_Ch1 = "n-H,^{252}Cf(n-Gd)"; }
	else if (sourceRun >= 3975 && sourceRun <= 3985) { src_Global = "^{22}Na(1.27), ^{22}Na(Sum)";  src_Ch0 = "^{22}Na(1.27),^{22}Na(Sum)";  src_Ch1 = "^{22}Na(1.27),^{22}Na(Sum)";  }
	else if (sourceRun >= 3987 && sourceRun <= 3999) { src_Global = "^{232}Th";   src_Ch0 = "^{232}Th";   src_Ch1 = "^{232}Th";   }
	else if (sourceRun >= 4226 && sourceRun <= 4228) { src_Global = "^{68}Ge";  src_Ch0 = "^{68}Ge";  src_Ch1 = "^{68}Ge";  }

	// a name given as the third argument overrides the run table (names as in Source/SourceFitRange.dat, comma-separated)
	if (sourceName && sourceName[0]) { src_Global = sourceName; src_Ch0 = sourceName; src_Ch1 = sourceName; }
	if (src_Global.empty()) { std::cerr << "[ERROR] no source name for run " << sourceRun << ": pass it as the third argument" << std::endl; return; }
	std::cout << "You should check source and drawing boolean!" << std::endl;
	std::cout << "Current source - (Total) " << src_Global << " (A) " << src_Ch0 << " (B) " << src_Ch1 << std::endl;

	auto ParseString = [](std::string input) {
		std::vector<std::string> result;
		std::stringstream ss(input);
		std::string segment;
		while(std::getline(ss, segment, ',')) {
			size_t first = segment.find_first_not_of(" \t");
			if (std::string::npos == first) {
				result.push_back(segment);
				continue;
			}
			size_t last = segment.find_last_not_of(" \t");
			result.push_back(segment.substr(first, (last - first + 1)));
		}
		return result;
	};

	std::vector<std::string> vec_Global = ParseString(src_Global);

	std::vector<std::string> active_sources;
	if(sourceFitRangeMap.count(src_Global) > 0) {
		active_sources.push_back(src_Global); 
	} else {
		for(const auto& s : vec_Global) {
			if(sourceFitRangeMap.count(s) > 0) {
				active_sources.push_back(s); 
			}
		}
	}

	if(active_sources.empty()) {
		std::cerr << "[ERROR] Source name not found in config: " << src_Global << std::endl;
		return;
	}

	double MaxTempRange = 0;
	for (const auto& active_src : active_sources) {
		double TempRange = 3000;
		if (active_src.find("^{137}Cs") != std::string::npos)      TempRange = 1500; 
		else if (active_src.find("^{232}Th") != std::string::npos) TempRange = 6000;  
		else if (active_src.find("^{65}Zn") != std::string::npos)  TempRange = 3000;
		else if (active_src.find("^{22}Na(1.27), ^{22}Na(Sum)") != std::string::npos)  TempRange = 3000;
		else if (active_src.find("^{60}Co") != std::string::npos)  TempRange = 6000;
		//else if (active_src.find("nH") != std::string::npos)    TempRange = 4000; 
		else if (active_src.find("^{252}Cf(n-Gd)") != std::string::npos) TempRange = 8000;

		if (TempRange > MaxTempRange) MaxTempRange = TempRange;
	}
	if (MaxTempRange == 0) MaxTempRange = 8000;

	TFile *fSrc = TFile::Open(inputDir + Form("Result_Run%06d.root", sourceRun), "READ");
	TFile *fBkg = TFile::Open(inputDir + Form("Result_Run%06d.root", bkgRun), "READ");
	if (!fSrc || !fBkg) {
		std::cerr << "[ERROR] Input ROOT files open failed!" << std::endl;
		return;
	}

	TString outRootName = inputDir + Form("Result_Src%06d_Bkg%06d.root", sourceRun, bkgRun);
	TFile *fOut = new TFile(outRootName, "RECREATE");

	int    tr_ch;
	char   tr_histType[16];
	char   tr_source[64];
	double tr_mean, tr_meanErr, tr_sigma, tr_sigmaErr, tr_chi2, tr_ndf, tr_sysErr, tr_resolution;
	double tr_resolutionStatErr, tr_resolutionSysErr;

	TTree *tFit = new TTree("FitResults", "Gaussian fit results per channel/source");
	tFit->Branch("sourceRun",   &sourceRun,   "sourceRun/I");
	tFit->Branch("bkgRun",      &bkgRun,      "bkgRun/I");
	tFit->Branch("channel",     &tr_ch,       "channel/I");
	tFit->Branch("histType",    tr_histType,  "histType/C");
	tFit->Branch("source",      tr_source,    "source/C");
	tFit->Branch("mean",        &tr_mean,     "mean/D");
	tFit->Branch("meanErr",     &tr_meanErr,  "meanErr/D");
	tFit->Branch("sigma",       &tr_sigma,    "sigma/D");
	tFit->Branch("sigmaErr",    &tr_sigmaErr, "sigmaErr/D");
	tFit->Branch("chi2",        &tr_chi2,     "chi2/D");
	tFit->Branch("ndf",         &tr_ndf,      "ndf/D");
	tFit->Branch("sysErr",      &tr_sysErr,   "sysErr/D");
	tFit->Branch("resolution",  &tr_resolution, "resolution/D");
	tFit->Branch("resolutionStatErr", &tr_resolutionStatErr, "resolutionStatErr/D");
	tFit->Branch("resolutionSysErr",  &tr_resolutionSysErr,  "resolutionSysErr/D");

	TString csvFileName = inputDir + "FitResults_Summary.csv";
	bool csvExists = !gSystem->AccessPathName(csvFileName);
	std::ofstream csvOut(csvFileName.Data(), std::ios::app);
	if (!csvExists) {
		csvOut << "sourceRun,bkgRun,channel,histType,source,mean,meanErr,sigma,sigmaErr,chi2,ndf,sysErr,resolution_pct,resolution_statErr,resolution_sysErr\n";
	}

	auto FillFitResult = [&](int ch, const char* histType, const std::string& srcName, const GaussFitResult& res) {
		tr_ch = ch;
		snprintf(tr_histType, sizeof(tr_histType), "%s", histType);
		snprintf(tr_source, sizeof(tr_source), "%s", srcName.c_str());
		tr_mean = res.mean; tr_meanErr = res.error; tr_sigma = res.sigma; tr_sigmaErr = res.sigmaErr;
		tr_chi2 = res.chi2; tr_ndf = res.ndf; tr_sysErr = res.sys_error;
		tr_resolution = (res.mean != 0) ? res.sigma / res.mean * 100.0 : 0.0;
		// stat error: propagate sigma & mean stat errors through R = sigma/mean * 100
		tr_resolutionStatErr = (res.mean != 0 && res.sigma != 0)
			? tr_resolution * std::sqrt(std::pow(res.sigmaErr / res.sigma, 2) + std::pow(res.error / res.mean, 2))
			: 0.0;
		// sys error: propagate mean's systematic (peak-position) uncertainty through R = sigma/mean * 100
		tr_resolutionSysErr = (res.mean != 0) ? tr_resolution * (res.sys_error / res.mean) : 0.0;
		tFit->Fill();

		csvOut << sourceRun << "," << bkgRun << "," << ch << "," << histType << "," << srcName << ","
			   << res.mean << "," << res.error << "," << res.sigma << "," << res.sigmaErr << "," << res.chi2 << "," << res.ndf << ","
			   << res.sys_error << "," << tr_resolution << "," << tr_resolutionStatErr << "," << tr_resolutionSysErr << "\n";
	};

	TString pdfFileName = inputDir + Form("Summary_Src%06d_Bkg%06d.pdf", sourceRun, bkgRun);
	TCanvas *cDummy = new TCanvas("cDummy", "Dummy", 1800, 600);
	cDummy->Print(pdfFileName + "[");

	TString cutHists[3] = {"Main_Q_ch0", "Main_Q_ch1", "hTotQ"};
	TString rawHists[3] = {"Main_Q_raw_ch0", "Main_Q_raw_ch1", "hTotQ_raw"};

	int fitColors[] = {kRed, kMagenta, kGreen+2, kOrange+2, kCyan+2};

	TCanvas *cRaw = new TCanvas("cRaw", "RAW Subtraction & Fitting", 1800, 700);
	cRaw->Divide(3, 1);
	gStyle->SetOptStat(0);

	for (int i = 0; i < 3; i++) {
		TH1D *hSrc = (TH1D*)fSrc->Get(rawHists[i]);
		TH1D *hBkg = (TH1D*)fBkg->Get(rawHists[i]);

		if (!hSrc || !hBkg || hSrc->GetEntries() == 0) {
			std::cout << "[WARNING] Missing RAW data for " << rawHists[i].Data() << ". Skipping." << std::endl;
			continue;
		}

		TVirtualPad *pMain = cRaw->cd(i + 1);
		gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.10); gPad->SetTopMargin(0.12);

		TH1D *hSig = (TH1D*)hSrc->Clone(rawHists[i] + "_SubFitted");
		hSig->Add(hBkg, -1.0);

		hSrc->SetLineColor(kBlack);    hSrc->SetLineWidth(1);
		hBkg->SetLineColor(kOrange+7); hBkg->SetLineWidth(1); hBkg->SetLineStyle(1); 
		hSig->SetLineColor(kBlue);     hSig->SetLineWidth(1);

		std::cout << "[A]" << std::endl;
		double srcMax = hSrc->GetMaximum();
		hSrc->GetYaxis()->SetRangeUser(0, srcMax * 1.2);
		hSrc->GetXaxis()->SetRangeUser(0, MaxTempRange);

		if(i==0) hSrc->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
		else if(i==1) hSrc->GetXaxis()->SetRangeUser(0, MaxTempRange/1.4);

		std::cout << "[B]" << std::endl;
		hSrc->Draw("HIST");
		hBkg->Draw("HIST SAME");
		hSig->Draw("HIST SAME");

		double y_offset = 0.0;
		int color_idx = 0;

		for (const auto& active_src : active_sources) {
			FitRange r = sourceFitRangeMap[active_src];
			double low  = (i == 2) ? r.hqLow  : r.hqLow_ch[i];
			double high = (i == 2) ? r.hqHigh : r.hqHigh_ch[i];

			GaussFitResult res = FinalFit(hSig, low, high, active_src);

			if(res.success) {
				FillFitResult(i, "RAW", active_src, res);
				int currentColor = fitColors[color_idx % 5];

				TF1 *fDraw = new TF1(Form("f_draw_raw_%d_%s", i, active_src.c_str()), "gaus", res.mean - 4*res.sigma, res.mean + 4*res.sigma);
				fDraw->SetParameters(res.amplitude, res.mean, res.sigma);
				fDraw->SetLineColor(currentColor); fDraw->SetLineWidth(2);
				fDraw->Draw("SAME");

				TLine *line = new TLine(res.mean, 0, res.mean, res.amplitude);
				line->SetLineColor(currentColor); line->SetLineStyle(3); line->Draw("SAME");

				TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.035); lat.SetTextColor(currentColor);
				double chi2ndf = (res.ndf > 0) ? res.chi2 / res.ndf : 0.0;

				lat.DrawLatex(0.18, 0.85 - y_offset, Form("%s: %.1f +/- %.2f(stat) +/- %.2f(sys)", active_src.c_str(), res.mean, res.error, res.sys_error));
				lat.DrawLatex(0.18, 0.81 - y_offset, Form("#chi^{2}/ndf = %.1f", chi2ndf));

				y_offset += 0.10; 
			}
			color_idx++;
		}

		pMain->cd();
		TPad *pInset = new TPad(Form("pInset_raw_%d", i), "Inset Pad", 0.50, 0.30, 0.85, 0.85);
		pInset->SetTopMargin(0.05); pInset->SetBottomMargin(0.15);
		pInset->SetLeftMargin(0.15); pInset->SetRightMargin(0.05);
		pInset->Draw();
		pInset->cd();

		//		std::cout << "[C]" << std::endl;
		TH1D *hSrc_inset = (TH1D*)hSrc->Clone(Form("%s_inset", hSrc->GetName()));
		TH1D *hBkg_inset = (TH1D*)hBkg->Clone(Form("%s_bkg_inset", hBkg->GetName()));
		TH1D *hSig_inset = (TH1D*)hSig->Clone(Form("%s_sig_inset", hSig->GetName()));

		double logMin = 0.1; 

		for(int b=1; b<=hSrc_inset->GetNbinsX(); ++b) {
			if(hSrc_inset->GetBinContent(b) < logMin) hSrc_inset->SetBinContent(b, logMin);
			if(hBkg_inset->GetBinContent(b) < logMin) hBkg_inset->SetBinContent(b, logMin);
			if(hSig_inset->GetBinContent(b) < logMin) hSig_inset->SetBinContent(b, logMin);
		}

		double globalMax = hSrc_inset->GetMaximum();
		hSrc_inset->SetMinimum(logMin); hSrc_inset->SetMaximum(globalMax * 50.0);
		hBkg_inset->SetMinimum(logMin); hBkg_inset->SetMaximum(globalMax * 50.0);
		hSig_inset->SetMinimum(logMin); hSig_inset->SetMaximum(globalMax * 50.0);

		hSrc_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		hBkg_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		hSig_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		if(i==0) {
			hSrc_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
			hBkg_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
			hSig_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
		} else if(i==1) {
			hSrc_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/1.4);
			hBkg_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/1.4);
			hSig_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/1.4);
		}

		hSrc_inset->SetTitle(""); hBkg_inset->SetTitle(""); hSig_inset->SetTitle("");
		hSrc_inset->GetXaxis()->SetLabelSize(0.06); 
		hSrc_inset->GetYaxis()->SetLabelSize(0.06);
		hSrc_inset->GetXaxis()->SetTitleSize(0.06); 
		hSrc_inset->GetYaxis()->SetTitleSize(0.06);


		hSrc_inset->Draw("HIST");
		hBkg_inset->Draw("HIST SAME"); 
		hSig_inset->Draw("HIST SAME");	

		pInset->SetLogy(1);

		gPad->Update();
		gPad->Modified();
		//		std::cout <<"[F]" << std::endl;

		for (const auto& active_src : active_sources) {
			FitRange r = sourceFitRangeMap[active_src];
			double low  = (i == 2) ? r.hqLow  : r.hqLow_ch[i];
			double high = (i == 2) ? r.hqHigh : r.hqHigh_ch[i];

			GaussFitResult res = FinalFit(hSig, low, high, active_src);

			if(res.success) {
				TF1 *fDraw_inset = new TF1(Form("f_draw_raw_inset_%d_%s", i, active_src.c_str()), 
						"gaus", res.mean - 4*res.sigma, res.mean + 4*res.sigma);
				fDraw_inset->SetParameters(res.amplitude, res.mean, res.sigma);

				int color_idx_temp = 0;
				for(const auto& s : active_sources) { if(s == active_src) break; color_idx_temp++; }
				fDraw_inset->SetLineColor(fitColors[color_idx_temp % 5]); 
				fDraw_inset->SetLineWidth(1); 
				fDraw_inset->Draw("SAME");
			}
		}

		TLegend *leg = new TLegend(0.50, 0.65, 0.95, 0.95);
		leg->SetTextFont(132); leg->SetTextSize(0.05); leg->SetBorderSize(1); leg->SetFillStyle(0);
		leg->AddEntry(hSrc_inset, Form("%s", src_Global.c_str()), "l");
		leg->AddEntry(hBkg_inset, Form("BKG (%d)", bkgRun), "l");
		leg->AddEntry(hSig_inset, "Subtracted", "l");
		leg->Draw();

		fOut->cd();
		hSig->Write();
	}
	cRaw->Print(pdfFileName);
	delete cRaw;

	///	std::cout <<"[G]" << std::endl;
	// ==========================================================
	// 2. VETO Cut Subtraction & Fitting
	// ==========================================================
	TCanvas *cCut = new TCanvas("cCut", "VETO Cut Subtraction & Fitting", 1800, 700);
	cCut->Divide(3, 1);

	for (int i = 0; i < 3; i++) {
		TH1D *hSrc = (TH1D*)fSrc->Get(cutHists[i]);
		TH1D *hBkg = (TH1D*)fBkg->Get(cutHists[i]);

		if (!hSrc || !hBkg || hSrc->GetEntries() == 0) {
			continue;
		}

		TVirtualPad *pMain = cCut->cd(i + 1);
		gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15); gPad->SetRightMargin(0.10); gPad->SetTopMargin(0.12);

		//		std::cout <<"[H]" << std::endl;
		TH1D *hSig = (TH1D*)hSrc->Clone(cutHists[i] + "_SubFitted");
		hSig->Add(hBkg, -1.0);

		hSrc->SetLineColor(kBlack);    hSrc->SetLineWidth(1);
		hBkg->SetLineColor(kOrange+7); hBkg->SetLineWidth(1); hBkg->SetLineStyle(1);
		hSig->SetLineColor(kBlue);     hSig->SetLineWidth(1);

		double srcMax = hSrc->GetMaximum();
		hSrc->GetYaxis()->SetRangeUser(0, srcMax * 1.2);
		hSrc->GetXaxis()->SetRangeUser(0, MaxTempRange);
		if(i==0 || i==1) hSrc->GetXaxis()->SetRangeUser(0, MaxTempRange/2);

		hSrc->Draw("HIST");
		hBkg->Draw("SAME HIST");
		hSig->Draw("SAME HIST E");

		//		std::cout <<"[I]" << std::endl;
		double y_offset = 0.0;
		int color_idx = 0;

		for (const auto& active_src : active_sources) {
			FitRange r = sourceFitRangeMap[active_src];
			double low  = (i == 2) ? r.hqLow  : r.hqLow_ch[i];
			double high = (i == 2) ? r.hqHigh : r.hqHigh_ch[i];

			GaussFitResult res = FinalFit(hSig, low, high, active_src);

			if(res.success) {
				FillFitResult(i, "CUT", active_src, res);
				int currentColor = fitColors[color_idx % 5];

				TF1 *fDraw = new TF1(Form("f_draw_cut_%d_%s", i, active_src.c_str()), "gaus", res.mean - 4*res.sigma, res.mean + 4*res.sigma);
				fDraw->SetParameters(res.amplitude, res.mean, res.sigma);
				fDraw->SetLineColor(currentColor); fDraw->SetLineWidth(1);
				fDraw->Draw("SAME");

				TLine *line = new TLine(res.mean, 0, res.mean, res.amplitude);
				line->SetLineColor(currentColor); line->SetLineStyle(3); line->Draw("SAME");

				TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.035); lat.SetTextColor(currentColor);
				double chi2ndf = (res.ndf > 0) ? res.chi2 / res.ndf : 0.0;

				lat.DrawLatex(0.18, 0.85 - y_offset, Form("%s: %.1f +/- %.2f(stat) +/- %.2f(sys)", active_src.c_str(), res.mean, res.error, res.sys_error));
				lat.DrawLatex(0.18, 0.81 - y_offset, Form("#chi^{2}/ndf = %.1f", chi2ndf));

				y_offset += 0.10;
			}
			color_idx++;
		}

		//		std::cout <<"[J]" << std::endl;
		// --- Inset Pad ---
		pMain->cd();
		TPad *pInset = new TPad(Form("pInset_cut_%d", i), "Inset Pad", 0.50, 0.35, 0.85, 0.75);
		pInset->SetLogy(1); 
		pInset->SetTopMargin(0.05); pInset->SetBottomMargin(0.15);
		pInset->SetLeftMargin(0.15); pInset->SetRightMargin(0.05);
		pInset->Draw();
		pInset->cd();

		TH1D *hSrc_inset = (TH1D*)hSrc->Clone(Form("%s_inset_cut", hSrc->GetName()));
		TH1D *hBkg_inset = (TH1D*)hBkg->Clone(Form("%s_bkg_inset_cut", hBkg->GetName()));
		TH1D *hSig_inset = (TH1D*)hSig->Clone(Form("%s_sig_inset_cut", hSig->GetName()));

		double logMin = 0.1;
		hSrc_inset->SetMinimum(logMin);
		for(int b=1; b<=hSrc_inset->GetNbinsX(); ++b) {
			if(hSrc_inset->GetBinContent(b) < logMin) hSrc_inset->SetBinContent(b, logMin);
			if(hBkg_inset->GetBinContent(b) < logMin) hBkg_inset->SetBinContent(b, logMin);
			if(hSig_inset->GetBinContent(b) < logMin) hSig_inset->SetBinContent(b, logMin);
		}

		hSrc_inset->SetTitle(""); hBkg_inset->SetTitle(""); hSig_inset->SetTitle("");

		hSrc_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		hBkg_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		hSig_inset->GetXaxis()->SetRangeUser(0, MaxTempRange);
		if(i==0 || i==1) {
			hSrc_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
			hBkg_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
			hSig_inset->GetXaxis()->SetRangeUser(0, MaxTempRange/2);
		}

		//		std::cout <<"[L]" << std::endl;
		//		hSrc_inset->GetYaxis()->SetRangeUser(logMin, srcMax * 3.0);
		hSrc_inset->GetXaxis()->SetLabelSize(0.06); hSrc_inset->GetYaxis()->SetLabelSize(0.06);
		/*
		   hBkg_inset->SetLineStyle(1); 
		   hBkg_inset->SetLineColor(kOrange+7);
		   hBkg_inset->SetLineWidth(1);
		   hSrc_inset->SetLineColor(kBlack);
		   hSrc_inset->SetLineWidth(1);
		   hSig_inset->SetLineColor(kBlue);
		   hSig_inset->SetLineWidth(1);
		   */
		hSrc_inset->Draw("HIST");
		hBkg_inset->Draw("SAME HIST");
		hSig_inset->Draw("SAME HIST E");
		for (const auto& active_src : active_sources) {
			FitRange r = sourceFitRangeMap[active_src];
			double low  = (i == 2) ? r.hqLow  : r.hqLow_ch[i];
			double high = (i == 2) ? r.hqHigh : r.hqHigh_ch[i];

			GaussFitResult res = FinalFit(hSig, low, high, active_src);

			if(res.success) {
				TF1 *fDraw_inset = new TF1(Form("f_draw_cut_inset_%d_%s", i, active_src.c_str()), 
						"gaus", res.mean - 4*res.sigma, res.mean + 4*res.sigma);
				fDraw_inset->SetParameters(res.amplitude, res.mean, res.sigma);

				int color_idx_temp = 0;
				for(const auto& s : active_sources) { if(s == active_src) break; color_idx_temp++; }
				fDraw_inset->SetLineColor(fitColors[color_idx_temp % 5]); 
				fDraw_inset->SetLineWidth(1); 
				fDraw_inset->Draw("SAME");

                std::cout <<"Channel: " << i << ", Energy Resolution: " <<res.sigma/res.mean* 100 << "%" << std::endl;
			}
		}

		//		std::cout <<"[M]" << std::endl;
		TLegend *leg = new TLegend(0.50, 0.65, 0.95, 0.95);
		leg->SetTextFont(132); leg->SetTextSize(0.05); leg->SetBorderSize(1); leg->SetFillStyle(0);
		leg->AddEntry(hSrc_inset, Form("%s", src_Global.c_str()), "l");
		leg->AddEntry(hBkg_inset, Form("BKG (%d)", bkgRun), "l");
		leg->AddEntry(hSig_inset, "Subtracted", "l");
		leg->Draw();

		fOut->cd();
		hSig->Write();
	}
	cCut->Print(pdfFileName);
	delete cCut;

	cDummy->Print(pdfFileName + "]");
	delete cDummy;

	//	std::cout <<"[N]" << std::endl;
	fOut->cd();
	tFit->Write();
	fOut->Write();
	fOut->Close();
	fSrc->Close();
	fBkg->Close();
	csvOut.close();

	std::cout << "\n============================================================" << std::endl;
	std::cout << "[INFO] Unified Results saved to: " << outRootName << " / " << pdfFileName << std::endl;
	std::cout << "============================================================" << std::endl;
}

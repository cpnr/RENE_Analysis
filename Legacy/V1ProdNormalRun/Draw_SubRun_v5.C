#include "src/Format.cc"
#include <cmath> 
#include "TArrow.h"
#include "TLatex.h"
#include "TLine.h"

static const int FADC_NCH = 2;
enum class FitType { ADC, Qsum };
//------------------------------------------------------------------
/*{{{*/ 
void simplestyle(TH1D *hist){
	gPad->SetLeftMargin(0.2);
	gPad->SetBottomMargin(0.15);
	hist->GetXaxis()->SetLabelSize(0.06);
	hist->GetYaxis()->SetLabelSize(0.06);
	hist->GetXaxis()->SetTitleSize(0.06);
	hist->GetYaxis()->SetTitleSize(0.06);
}
/*}}}*/
//------------------------------------------------------------------
struct FitRange {/*{{{*/
	double hqLow,   hqHigh;    
	double hadcLow, hadcHigh; 
	double hqLow_ch[FADC_NCH],    hqHigh_ch[FADC_NCH];
	double hadcLow_ch[FADC_NCH],  hadcHigh_ch[FADC_NCH];
};/*}}}*/
//------------------------------------------------------------------
static std::map<std::string, FitRange> sourceFitRangeMap;
void loadFitRangeConfig(const char* filename)/*{{{*/
{
	std::ifstream infile(filename);
	std::string line;
	while (std::getline(infile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream iss(line);
		std::string source;
		FitRange range;
		if (iss >> source
				>> range.hqLow   >> range.hqHigh
				>> range.hqLow_ch[0]   >> range.hqHigh_ch[0]
				>> range.hqLow_ch[1]   >> range.hqHigh_ch[1]
				>> range.hadcLow >> range.hadcHigh
				>> range.hadcLow_ch[0] >> range.hadcHigh_ch[0]
				>> range.hadcLow_ch[1] >> range.hadcHigh_ch[1])
		{
			sourceFitRangeMap[source] = range;
		}
	}
	infile.close();
}/*}}}*/
//------------------------------------------------------------------
struct FitResult/*{{{*/
{
	std::string source;
	// Global (gaus)
	double mean_ADC_global; double mean_err_ADC_global; double sigma_ADC_global;
	double amplitude_ADC_global; double chi2ndf_ADC_global; double integral_ADC_global;

	// Global (gaus)
	double mean_Qsum_global; double mean_err_Qsum_global; double sigma_Qsum_global;
	double amplitude_Qsum_global; double chi2ndf_Qsum_global; double integral_Qsum_global;

	// Channel (gaus)
	double mean_ADC_ch[FADC_NCH]; double mean_err_ADC_ch[FADC_NCH]; double sigma_ADC_ch[FADC_NCH];
	double amplitude_ADC_ch[FADC_NCH]; double chi2ndf_ADC_ch[FADC_NCH]; double integral_ADC_ch[FADC_NCH];

	// Channel (gaus)
	double mean_Qsum_ch[FADC_NCH]; double mean_err_Qsum_ch[FADC_NCH]; double sigma_Qsum_ch[FADC_NCH];
	double amplitude_Qsum_ch[FADC_NCH]; double chi2ndf_Qsum_ch[FADC_NCH]; double integral_Qsum_ch[FADC_NCH];
};/*}}}*/
//------------------------------------------------------------------
struct SourceFitInfo {/*{{{*/ 
	std::string name;
	UChar_t* useFlag;
	FitResult* result;
};/*}}}*/
//------------------------------------------------------------------
/*{{{*/ 
static const std::map<std::string, Color_t> kSourceColor = {
	{"Co60", kAzure+6}, {"Co60_2", kAzure-1}, {"Cs137", kRed},
	{"Cf252", kGreen+2}, {"K40", kMagenta}, {"Th232", kBlue}, {"nH", kOrange},
	{"Zn60", kRed}, {"Zn65", kRed}
};
static const std::map<std::string, std::string> kAnsiColor = {
	{"Co60", "\033[36m"}, {"Co60_2", "\033[34m"}, {"Cs137", "\033[31m"},
	{"Cf252", "\033[32m"}, {"K40", "\033[35m"}, {"Th232", "\033[34m"}, {"nH", "\033[33m"},
	{"Zn60", "\033[31m"}, {"Zn65", "\033[31m"}
};
static const std::string kAnsiReset = "\033[0m";
static Color_t GetColor(const std::string& name) {
	auto it = kSourceColor.find(name);
	return (it != kSourceColor.end() ? it->second : kBlack);
}
static std::string GetAnsi(const std::string& name) {
	auto it = kAnsiColor.find(name);
	return (it != kAnsiColor.end() ? it->second : kAnsiColor.at("Co60"));
}/*}}}*/
//------------------------------------------------------------------
struct GaussFitResult {/*{{{*/
	double amplitude; double mean; double sigma;
	double chi2ndf; double error;
};/*}}}*/
//------------------------------------------------------------------
GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh)
{
	GaussFitResult result{0, 0, 0, 0, 0}; 

	int binLow = hist->FindBin(xLow);
	int binHigh = hist->FindBin(xHigh);
	double yMaxInRange = 0;
	int binMaxInRange = -1;

	for (int i = binLow; i <= binHigh; ++i) {
		double currentBinContent = hist->GetBinContent(i);
		if (currentBinContent > yMaxInRange) {
			yMaxInRange = currentBinContent;
			binMaxInRange = i;
		}
	}
	double xAtMax = (binMaxInRange > 0) ? hist->GetXaxis()->GetBinCenter(binMaxInRange) : (xLow + xHigh) / 2.0;

	double sigmaGuess = (xHigh - xLow) / 6.0;

	TF1* f_pre = new TF1("f_pre", "gaus", xLow, xHigh);
	f_pre->SetParameters(yMaxInRange, xAtMax, sigmaGuess);
	f_pre->SetParLimits(2, 0, (xHigh - xLow)); 
	hist->Fit(f_pre, "RQN"); 

	double mean_pre  = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	double fitRange_Min = mean_pre - 3 * sigma_pre; 
	double fitRange_Max = mean_pre + 3 * sigma_pre; 

	if (fitRange_Min < xLow) fitRange_Min = xLow;
	if (fitRange_Max > xHigh) fitRange_Max = xHigh;

	TF1* f_final = new TF1("f_final", "gaus", fitRange_Min, fitRange_Max);

	f_final->SetParameters(hist->GetBinContent(hist->FindBin(mean_pre)), mean_pre, sigma_pre);
	f_final->SetParLimits(1, fitRange_Min, fitRange_Max); 
	f_final->SetParLimits(2, sigma_pre * 0.2, sigma_pre * 5.0); 

	hist->Fit(f_final, "RQNS+"); 

	result.amplitude = f_final->GetParameter(0);
	result.mean      = f_final->GetParameter(1);
	result.error     = f_final->GetParError(1);
	result.sigma     = f_final->GetParameter(2);

	if (f_final->GetNDF() > 0) {
		result.chi2ndf = f_final->GetChisquare() / f_final->GetNDF();
	} else {
		result.chi2ndf = 0;
	}

	delete f_final; 
	return result;
}
//------------------------------------------------------------------
GaussFitResult Fit_Histogram_Global(const std::string& source, TH1D* hist, FitResult& fitResult, FitType type, bool DEBUG) {/*{{{*/
	FitRange range = sourceFitRangeMap[source];
	double xLow, xHigh;

	if (type == FitType::ADC) {
		xLow = range.hadcLow;
		xHigh = range.hadcHigh;
	} else {
		xLow = range.hqLow;
		xHigh = range.hqHigh;
	}

	GaussFitResult gf_gaus = FinalFit(hist, xLow, xHigh); 

	double fit_range_low = gf_gaus.mean - 5.0 * TMath::Abs(gf_gaus.sigma); 
	double fit_range_high = gf_gaus.mean + 5.0 * TMath::Abs(gf_gaus.sigma);
	int binLow_fit = hist->FindBin(fit_range_low);
	int binHigh_fit = hist->FindBin(fit_range_high);
	binLow_fit = TMath::Max(1, binLow_fit); 
	binHigh_fit = TMath::Min(hist->GetNbinsX(), binHigh_fit); 
	double integral = hist->Integral(binLow_fit, binHigh_fit); 

	if (type == FitType::ADC) {
		fitResult.amplitude_ADC_global = gf_gaus.amplitude;
		fitResult.mean_ADC_global = gf_gaus.mean;
		fitResult.mean_err_ADC_global = gf_gaus.error;
		fitResult.sigma_ADC_global = gf_gaus.sigma;
		fitResult.chi2ndf_ADC_global = gf_gaus.chi2ndf;
		fitResult.integral_ADC_global = integral; 

		if(DEBUG) {
			std::cout << GetAnsi(source) << "[DEBUG] Total ADC gaus(0) Mean="  << gf_gaus.mean << ", Integral(5s, gaus)=" << integral << kAnsiReset << std::endl;
		}
	} else { // Qsum
		fitResult.amplitude_Qsum_global = gf_gaus.amplitude;
		fitResult.mean_Qsum_global = gf_gaus.mean;
		fitResult.mean_err_Qsum_global = gf_gaus.error;
		fitResult.sigma_Qsum_global = gf_gaus.sigma;
		fitResult.chi2ndf_Qsum_global = gf_gaus.chi2ndf;
		fitResult.integral_Qsum_global = integral; 

		if(DEBUG) {
			std::cout << GetAnsi(source) << "[DEBUG] Total Qsum gaus(0) Mean="  << gf_gaus.mean << ", Integral(5s, gaus)=" << integral << kAnsiReset << std::endl;
		}
	}
	return gf_gaus; 
}/*}}}*/
//------------------------------------------------------------------
GaussFitResult Fit_Histogram_Channel(const std::string& source, TH1D* hist, FitResult& fitResult, int ich, FitType type, bool DEBUG) {/*{{{*/
	FitRange range = sourceFitRangeMap[source];
	double xLow, xHigh;

	if (type == FitType::ADC) {
		xLow = range.hadcLow_ch[ich];
		xHigh = range.hadcHigh_ch[ich];
	} else {
		xLow = range.hqLow_ch[ich];
		xHigh = range.hqHigh_ch[ich];
	}

	GaussFitResult gf_gaus = FinalFit(hist, xLow, xHigh); 

	double fit_range_low = gf_gaus.mean - 5.0 * TMath::Abs(gf_gaus.sigma); 
	double fit_range_high = gf_gaus.mean + 5.0 * TMath::Abs(gf_gaus.sigma);

	int binLow_fit = hist->FindBin(fit_range_low);
	int binHigh_fit = hist->FindBin(fit_range_high);
	binLow_fit = TMath::Max(1, binLow_fit);
	binHigh_fit = TMath::Min(hist->GetNbinsX(), binHigh_fit);
	double integral = hist->Integral(binLow_fit, binHigh_fit);

	if (type == FitType::ADC) {
		fitResult.amplitude_ADC_ch[ich] = gf_gaus.amplitude;
		fitResult.mean_ADC_ch[ich] = gf_gaus.mean;
		fitResult.mean_err_ADC_ch[ich] = gf_gaus.error;
		fitResult.sigma_ADC_ch[ich] = gf_gaus.sigma;
		fitResult.chi2ndf_ADC_ch[ich] = gf_gaus.chi2ndf;
		fitResult.integral_ADC_ch[ich] = integral; 

		if(DEBUG) {
			std::cout << GetAnsi(source) << "[DEBUG] CH " << ich << " ADC gaus(0) Mean="  << gf_gaus.mean << ", Integral(5s, gaus)=" << integral << kAnsiReset << std::endl;
		}
	} else { // Qsum
		fitResult.amplitude_Qsum_ch[ich] = gf_gaus.amplitude;
		fitResult.mean_Qsum_ch[ich] = gf_gaus.mean;
		fitResult.mean_err_Qsum_ch[ich] = gf_gaus.error;
		fitResult.sigma_Qsum_ch[ich] = gf_gaus.sigma;
		fitResult.chi2ndf_Qsum_ch[ich] = gf_gaus.chi2ndf;
		fitResult.integral_Qsum_ch[ich] = integral; 

		if(DEBUG) {
			std::cout << GetAnsi(source) << "[DEBUG] CH " << ich << " Qsum gaus(0) Mean="  << gf_gaus.mean << ", Integral(5s, gaus)=" << integral << kAnsiReset << std::endl;
		}
	}
	return gf_gaus; 
}/*}}}*/
//------------------------------------------------------------------
TF1* DrawFit(const char* name, double ampl, double mean, double sigma,
		double xMin, double xMax, Color_t color, int Style = 1, int Width = 1) 
{
	TF1* f = new TF1(name, "gaus(0)", xMin, xMax);
	f->SetParameter(0, ampl);
	f->SetParameter(1, mean);
	f->SetParameter(2, sigma);
	f->SetLineColor(color);
	f->SetLineWidth(Width);
	f->SetLineStyle(Style);
	f->Draw("same");

	TLine *lineMean = new TLine(mean, 0, mean, ampl);
	lineMean->SetLineColor(color); 
	lineMean->SetLineStyle(3);     
	lineMean->SetLineWidth(1);     
	lineMean->Draw("same");


	double halfMax = ampl / 2.0;
	double sigmaAbs = TMath::Abs(sigma);
	double hwhm = 1.177 * sigmaAbs; 

	double xLeft  = mean - hwhm;
	double xRight = mean + hwhm;

	TArrow *arrowFWHM = new TArrow(xLeft, halfMax, xRight, halfMax, 0.01, "<|>");
	arrowFWHM->SetLineColor(kBlack);
	arrowFWHM->SetFillColor(kBlack);
	arrowFWHM->SetLineWidth(1);
	//arrowFWHM->Draw();

	TLatex *textFWHM = new TLatex();
	textFWHM->SetTextFont(132); 
	textFWHM->SetTextSize(0.04);
	textFWHM->SetTextAlign(23); 
	textFWHM->SetTextColor(kBlack);

	double fwhmVal = 2.355 * sigmaAbs;
	//textFWHM->DrawLatex(mean, halfMax * 0.3, Form("FWHM = %.1f", fwhmVal));

	return f;
}//------------------------------------------------------------------
TPad* DrawInsetPad(TVirtualPad* mainPad, TH1* hAll, bool drawAll = true) {/*{{{*/
	if (!drawAll) {
		return nullptr;
	}
	mainPad->cd();

	TPad* insetPad = new TPad("insetPad", "insetPad", 0.42, 0.42, 0.92, 0.92); 
	insetPad->Draw();
	insetPad->cd();
	gPad->SetBottomMargin(0.15);
	gPad->SetLeftMargin(0.2);
	gPad->SetLogy();
	//gPad->SetGrid();
	gPad->SetTickx();
	gPad->SetTicky();
	gStyle->SetOptStat(0);

	insetPad->SetFillColor(0);       
	insetPad->SetFillStyle(4000);    
	insetPad->SetFrameFillStyle(4000); 
	insetPad->SetBorderSize(0);      

	TH1* firstClone = nullptr;
	if (drawAll && hAll) {
		firstClone = static_cast<TH1*>(hAll->DrawClone("HIST"));
		firstClone->SetTitle(""); 
		firstClone->GetYaxis()->SetLabelSize(0.065); 
		firstClone->GetYaxis()->SetTitleSize(0.065); 
		firstClone->GetXaxis()->SetLabelSize(0.065); 
		firstClone->GetXaxis()->SetTitleSize(0.065);
		gStyle->SetFrameLineWidth(1);
	}
	mainPad->cd();
	firstClone->SetTitle("");
	return insetPad; 
}/*}}}*/
//------------------------------------------------------------------
void Draw_SubRun_v5(int run)
{

	bool DEBUG = false;
	bool print_pdf = true;
	if(DEBUG) std::cout <<"[DEBUG MODE ON]" << std::endl;
	if(print_pdf) std::cout <<"[PDF Create ON]" << std::endl;
	gErrorIgnoreLevel = kError;
	gStyle->SetFrameLineWidth(2);

	gStyle->SetStatFont(132);
	gStyle->SetStatFontSize(0.03);
	gStyle->SetTitleFont(22, "T"); 
	gStyle->SetTitleSize(0.07, "T"); 
	gStyle->SetLabelFont(132, "XYZ"); 
	gStyle->SetTitleFont(132, "XYZ"); 

	char run_str[100];
	sprintf(run_str, "%06d", run);

	TFile *file = TFile::Open(Form("Data/SubRunCheck_%s.root", run_str));
	if (!file || file->IsZombie()) {
		std::cerr << "Error: Could not open file for run " << run_str << std::endl;
		return;
	}

	std::vector<std::string> source_vec;
	std::string src;
	if (run >= 1731 && run <= 1733) { src = "Co60"; source_vec.push_back(src);
	} else if (run >= 1734 && run <= 1735) { src = "Na22"; source_vec.push_back(src);  
	} else if (run == 1736) { src = "Cs137"; source_vec.push_back(src);
	} else if (run == 1737) { src = "Zn65"; source_vec.push_back(src);
	} else if (run == 1738 || run == 1739 ){ src = "Eu152"; source_vec.push_back(src);
	} else if (run == 1740) { src = "Cf252"; source_vec.push_back(src); 
	} else if (run == 1742) { src = "Cosmic"; source_vec.push_back(src);
	} else if (run >= 1743 && run <= 1767) { src = "Cs137"; source_vec.push_back(src);
	} else if (run >= 1768 && run <= 1811) { src = "Co60"; source_vec.push_back(src);
	} else if (run >= 1815 && run <= 1830 ) { src = "Cf252"; source_vec.push_back(src);
	} else if (run >= 1892 && run <= 1913) { src = "Co60"; source_vec.push_back(src); 
	} else if (run >= 1919 && run <= 1926) { src = "Cs137"; source_vec.push_back(src);
	} else if ( run >= 1927 && run <= 1930) { src = "Cf252"; source_vec.push_back(src);
	} else if (run >= 2447 && run <= 2463) { src = "Cs137";    source_vec.push_back(src);
	} else if (run >= 2722 && run <= 2760) { src = "Zn65";    source_vec.push_back(src);
	} else { std::cerr << "Check Run.dat" << std::endl; return; }

	UChar_t useK40 = false; 
	UChar_t useTh232 = true; 
	UChar_t usenH = false; 
	UChar_t useCo60_2 = false;
	if (src == "Co60") { useK40 = true; useTh232 = true; useCo60_2 = true; }
	if (src == "Cf252") { usenH = true; }
	if(useK40)   source_vec.push_back("K40");
	if(useTh232) source_vec.push_back("Th232");
	if(usenH)    source_vec.push_back("nH");
	if(useCo60_2) source_vec.push_back("Co60_2");

	Int_t   nSources    = source_vec.size();
	std::string sourcesList;
	for (size_t i = 0; i < source_vec.size(); ++i) { sourcesList += source_vec[i]; if (i + 1 < source_vec.size()) sourcesList += ","; }
	std::cout << "[INFO] Sources: "; for (const auto &s : source_vec) { std::cout << s << " "; }
	std::cout << std::endl;
	std::cout << "=======================================" << std::endl;
	loadFitRangeConfig("SourceFitRange.dat");
	TTree *tree = (TTree*)file->Get("T_RunInfo");
	if (!tree) { std::cerr << "Error: T_RunInfo not found in " << run_str << std::endl; return; }
	int nTrees;
	tree->SetBranchAddress("nTrees", &nTrees);
	tree->GetEntry(0);
	int NumberOfReadTree = 1e+4;
	int maxSubRun =std::min(nTrees, NumberOfReadTree);
	TFile* resultFile = new TFile(Form("./Result/Result_SubRun_%s.root", run_str), "RECREATE");

	TTree* resultTree = new TTree("FitResults", "Fit results per subrun (Entry=SubRun)");

	FitResult fitResultForTree;
	FitResult fitResult_K40_ForTree, fitResult_Th232_ForTree, fitResult_nH_ForTree, fitResult_Co60_2_ForTree;

	fitResultForTree.source = src; 
	resultTree->Branch("source",      &fitResultForTree.source);
	resultTree->Branch("nSources",    &nSources,    "nSources/I");
	resultTree->Branch("sourcesList", &sourcesList);
	resultTree->Branch("iSub",        &maxSubRun,   "iSub/I"); 
	resultTree->Branch("useK40",      &useK40,      "useK40/b"); 
	resultTree->Branch("useTh232",    &useTh232,    "useTh232/b"); 
	resultTree->Branch("usenH",       &usenH,       "usenH/b");
	resultTree->Branch("useCo60_2",   &useCo60_2,   "useCo60_2/b");

	resultTree->Branch("mean_ADC_tot",      &fitResultForTree.mean_ADC_global);
	resultTree->Branch("mean_err_ADC_tot",  &fitResultForTree.mean_err_ADC_global);
	resultTree->Branch("integral_ADC_tot",  &fitResultForTree.integral_ADC_global);
	resultTree->Branch("mean_Qsum_tot",     &fitResultForTree.mean_Qsum_global);
	resultTree->Branch("mean_err_Qsum_tot", &fitResultForTree.mean_err_Qsum_global);
	resultTree->Branch("integral_Qsum_tot", &fitResultForTree.integral_Qsum_global);

	for (int ich=0; ich<2; ich++) {
		resultTree->Branch(Form("mean_ADC_ch%d", ich),      &fitResultForTree.mean_ADC_ch[ich]);
		resultTree->Branch(Form("mean_err_ADC_ch%d", ich),  &fitResultForTree.mean_err_ADC_ch[ich]);
		resultTree->Branch(Form("integral_ADC_ch%d", ich),  &fitResultForTree.integral_ADC_ch[ich]);
		resultTree->Branch(Form("mean_Qsum_ch%d", ich),     &fitResultForTree.mean_Qsum_ch[ich]);
		resultTree->Branch(Form("mean_err_Qsum_ch%d", ich), &fitResultForTree.mean_err_Qsum_ch[ich]);
		resultTree->Branch(Form("integral_Qsum_ch%d", ich), &fitResultForTree.integral_Qsum_ch[ich]);
	}

	FitResult* resultsForTree[] = {&fitResult_K40_ForTree, &fitResult_Th232_ForTree, &fitResult_nH_ForTree, &fitResult_Co60_2_ForTree};
	std::string names[] = {"K40", "Th232", "nH", "Co60_2"};
	UChar_t* flags[] = {&useK40, &useTh232, &usenH, &useCo60_2};

	for (size_t i = 0; i < 4; ++i) {
		if (!*(flags[i])) continue;
		std::string tag = names[i];
		resultTree->Branch(Form("mean_ADC_tot_%s", tag.c_str()),      &resultsForTree[i]->mean_ADC_global);
		resultTree->Branch(Form("mean_err_ADC_tot_%s", tag.c_str()),  &resultsForTree[i]->mean_err_ADC_global);
		resultTree->Branch(Form("integral_ADC_tot_%s", tag.c_str()),  &resultsForTree[i]->integral_ADC_global);
		resultTree->Branch(Form("mean_Qsum_tot_%s", tag.c_str()),     &resultsForTree[i]->mean_Qsum_global);
		resultTree->Branch(Form("mean_err_Qsum_tot_%s", tag.c_str()), &resultsForTree[i]->mean_err_Qsum_global);
		resultTree->Branch(Form("integral_Qsum_tot_%s", tag.c_str()), &resultsForTree[i]->integral_Qsum_global);
		for (int ich = 0; ich < FADC_NCH; ich++) {
			resultTree->Branch(Form("mean_ADC_ch%d_%s", ich, tag.c_str()),      &resultsForTree[i]->mean_ADC_ch[ich]);
			resultTree->Branch(Form("mean_err_ADC_ch%d_%s", ich, tag.c_str()),  &resultsForTree[i]->mean_err_ADC_ch[ich]);
			resultTree->Branch(Form("integral_ADC_ch%d_%s", ich, tag.c_str()),  &resultsForTree[i]->integral_ADC_ch[ich]);
			resultTree->Branch(Form("mean_Qsum_ch%d_%s", ich, tag.c_str()),      &resultsForTree[i]->mean_Qsum_ch[ich]);
			resultTree->Branch(Form("mean_err_Qsum_ch%d_%s", ich, tag.c_str()),  &resultsForTree[i]->mean_err_Qsum_ch[ich]);
			resultTree->Branch(Form("integral_Qsum_ch%d_%s", ich, tag.c_str()),  &resultsForTree[i]->integral_Qsum_ch[ich]);
		}
	}


	TH1D* HQsum_sub_all[FADC_NCH][maxSubRun];
	TH1D* HADC_sub_all[FADC_NCH][maxSubRun];
	TH1D* TotHQsum_sub_all[maxSubRun];
	TH1D* TotHADC_sub_all[maxSubRun];

	for (int iSub = 0; iSub < maxSubRun; ++iSub) {
		for (int ich = 0; ich < FADC_NCH; ++ich) {
			HQsum_sub_all[ich][iSub] = (TH1D*)file->Get(Form("HQsum_sub%d_ch%d", iSub, ich));
			HQsum_sub_all[ich][iSub]->Rebin(20); 
			HADC_sub_all[ich][iSub]  = (TH1D*)file->Get(Form("HADC_sub%d_ch%d", iSub, ich));
			HADC_sub_all[ich][iSub]->Rebin(20);
			if (!HQsum_sub_all[ich][iSub] || !HADC_sub_all[ich][iSub]) { std::cerr << "Error: Histogram not found for subrun " << iSub << " and channel " << ich << std::endl; return; }
			HQsum_sub_all[ich][iSub]->GetXaxis()->SetTitle("NPE"); HQsum_sub_all[ich][iSub]->GetYaxis()->SetTitle("Entries"); 
			HADC_sub_all[ich][iSub]->GetXaxis()->SetTitle("ADC"); HADC_sub_all[ich][iSub]->GetYaxis()->SetTitle("Entries");
			hist_label_format(HADC_sub_all[ich][iSub]); hist_label_format(HQsum_sub_all[ich][iSub]);
		}
		TotHQsum_sub_all[iSub] = (TH1D*)file->Get(Form("TotHQsum_sub%d", iSub));
		TotHQsum_sub_all[iSub]->Rebin(20);
		TotHADC_sub_all[iSub]  = (TH1D*)file->Get(Form("TotHADC_sub%d", iSub));
		TotHADC_sub_all[iSub]->Rebin(20);
		if (!TotHQsum_sub_all[iSub] || !TotHADC_sub_all[iSub]) { std::cerr << "Error: Total histogram not found for subrun " << iSub << std::endl; return; }
		TotHQsum_sub_all[iSub]->GetXaxis()->SetTitle("NPE"); TotHQsum_sub_all[iSub]->GetYaxis()->SetTitle("Entries"); 
		TotHADC_sub_all[iSub]->GetXaxis()->SetTitle("ADC"); TotHADC_sub_all[iSub]->GetYaxis()->SetTitle("Entries");
		hist_label_format(TotHQsum_sub_all[iSub]); hist_label_format(TotHADC_sub_all[iSub]);
	}

	TCanvas* c1 = new TCanvas("FADC_Subrun_Channel", "Subrun Fits (Channel)", 800, 600);
	TCanvas* c2 = new TCanvas("FADC_Subrun_Total", "Subrun Fits (Total)", 700, 1300);

	TString channelPdfName = Form("./image/FADC_Subrun_Channel_%s.pdf", run_str);
	TString totalPdfName = Form("./image/FADC_Subrun_Total_%s.pdf", run_str);
	if(print_pdf){
		c1->Print(channelPdfName + "[");
		c2->Print(totalPdfName + "[");
	}

	for (int iSub = 0; iSub < maxSubRun; ++iSub) {
		if(!DEBUG)std::cout << Form("(%d / %d)", iSub, maxSubRun) << "\r";
		std::cout.flush();

		if(DEBUG)std::cout << "\033[1;32m=============[Subrun] " << iSub << "=================\033[0m" << std::endl;

		FitResult fitResult;
		FitResult fitResult_K40, fitResult_Th232, fitResult_nH, fitResult_Co60_2;

		std::vector<SourceFitInfo> extraSources = {
			{"K40",     &useK40,     &fitResult_K40}, {"Th232",   &useTh232,   &fitResult_Th232},
			{"nH",      &usenH,      &fitResult_nH},    {"Co60_2",  &useCo60_2,  &fitResult_Co60_2}
		};
		fitResult.source = src;

		c1->Clear();
		c1->Divide(FADC_NCH, FADC_NCH); 

		for (int ich = 0; ich < FADC_NCH; ++ich) {

			// --- ADC Plot (Pad ich*2 + 1) ---
			TVirtualPad* mainPad_adc_ch = c1->cd(ich * 2 + 1);
			if (HADC_sub_all[ich][iSub]) {
				HADC_sub_all[ich][iSub]->Draw("HIST");
				simplestyle(HADC_sub_all[ich][iSub]);
				TPad* insetPad_adc = DrawInsetPad(mainPad_adc_ch, HADC_sub_all[ich][iSub]);
				HADC_sub_all[ich][iSub]->GetXaxis()->SetRangeUser(0,70000);

				TLatex *tex_adc = new TLatex();
				tex_adc->SetTextFont(132);
				tex_adc->SetTextSize(0.04); 
				tex_adc->SetTextAlign(33); 
				int extraSourceIndex_adc = 0;

				GaussFitResult gf_adc = Fit_Histogram_Channel(src, HADC_sub_all[ich][iSub], fitResult, ich, FitType::ADC, DEBUG);

				if(insetPad_adc) {
					insetPad_adc->cd();
					DrawFit(Form("srcChFit_ADC_%d_inset", ich), 
							gf_adc.amplitude, gf_adc.mean, gf_adc.sigma, 
							gf_adc.mean - 5.0 * gf_adc.sigma, 
							gf_adc.mean + 5.0 * gf_adc.sigma, 
							kRed, 1, 1); 

					TLegend* legInset = new TLegend(0.65, 0.75, 0.85, 0.88);
					legInset->SetTextFont(132);
					legInset->SetTextSize(0.09);
					legInset->SetFillStyle(0);
					legInset->SetBorderSize(0);
					HADC_sub_all[ich][iSub]->GetXaxis()->SetRangeUser(0,70000);

					TF1 *fMain = (TF1*)gROOT->GetFunction(Form("srcChFit_ADC_%d_inset", ich));
					if(fMain) legInset->AddEntry(fMain, src.c_str(), "l");
					legInset->Draw();
				}

				mainPad_adc_ch->cd();
				tex_adc->SetTextColor(kBlack);
				double y_pos_src_adc = 0.40; 
				tex_adc->DrawLatexNDC(0.68, y_pos_src_adc, Form("%s", src.c_str())); 
				tex_adc->DrawLatexNDC(0.68, y_pos_src_adc - 0.04, Form("#mu = %.1f #pm %.2f", gf_adc.mean, gf_adc.error));
				delete tex_adc;
			}

			// --- Qsum Plot (Pad ich*2 + 2) ---
			TVirtualPad* mainPad_qsum_ch = c1->cd(ich * 2 + 2);
			if (HQsum_sub_all[ich][iSub]) {
				HQsum_sub_all[ich][iSub]->Draw("HIST");
				simplestyle(HQsum_sub_all[ich][iSub]);
				HQsum_sub_all[ich][iSub]->GetXaxis()->SetRangeUser(0,2000);

				TPad* insetPad_qsum = DrawInsetPad(mainPad_qsum_ch, HQsum_sub_all[ich][iSub]);

				TLatex *tex_qsum = new TLatex();
				tex_qsum->SetTextFont(132);
				tex_qsum->SetTextSize(0.05);
				tex_qsum->SetTextAlign(33); 
				int extraSourceIndex_qsum = 0;

				GaussFitResult gf_qsum = Fit_Histogram_Channel(src, HQsum_sub_all[ich][iSub], fitResult, ich, FitType::Qsum, DEBUG);
				DrawFit(Form("srcChFit_Qsum_%d_inset", ich), 
						gf_qsum.amplitude, gf_qsum.mean, gf_qsum.sigma,
						gf_qsum.mean - 5.0 * gf_qsum.sigma, 
						gf_qsum.mean + 5.0 * gf_qsum.sigma, 
						kRed, 1, 1);

				if (insetPad_qsum) {
					insetPad_qsum->cd();
					DrawFit(Form("srcChFit_Qsum_%d_inset", ich), 
							gf_qsum.amplitude, gf_qsum.mean, gf_qsum.sigma,
							gf_qsum.mean - 5.0 * gf_qsum.sigma, 
							gf_qsum.mean + 5.0 * gf_qsum.sigma, 
							kRed, 1, 2);

					TLegend* legInset = new TLegend(0.55, 0.75, 0.75, 0.88);
					legInset->SetTextFont(132);
					legInset->SetTextSize(0.09);
					legInset->SetFillStyle(0);
					legInset->SetBorderSize(0);

					TF1 *fMain = (TF1*)gROOT->GetFunction(Form("srcChFit_Qsum_%d_inset", ich));
					if(fMain) legInset->AddEntry(fMain, src.c_str(), "l");

					legInset->Draw();
				}

				mainPad_qsum_ch->cd();
				tex_qsum->SetTextColor(kRed);
				double y_pos_src_qsum = 0.40; 
				tex_qsum->DrawLatexNDC(0.88, y_pos_src_qsum, Form("%s", src.c_str())); 
				tex_qsum->DrawLatexNDC(0.88, y_pos_src_qsum - 0.04, Form("#mu = %.1f #pm %.2f", gf_qsum.mean, gf_qsum.error));

				delete tex_qsum;
			}
		}
		c1->Modified();
		c1->Update();
		if(print_pdf)c1->Print(channelPdfName);

		c2->Clear();
		c2->Divide(1, 2); 
		TVirtualPad* mainPad_adc = c2->cd(1);
		if (TotHADC_sub_all[iSub]) {
			TotHADC_sub_all[iSub]->SetLineWidth(2);
			TotHADC_sub_all[iSub]->Draw("HIST");
			hist_label_format(TotHADC_sub_all[iSub]);
			simplestyle(TotHADC_sub_all[iSub]);
			TotHADC_sub_all[iSub]->GetXaxis()->SetRangeUser(0,150000);

			GaussFitResult gf_adc_g = Fit_Histogram_Global(src, TotHADC_sub_all[iSub], fitResult, FitType::ADC, DEBUG);
			DrawFit(Form("srcFit_%s",src.c_str()), 
					gf_adc_g.amplitude, gf_adc_g.mean, gf_adc_g.sigma,
					gf_adc_g.mean - 5.0 * gf_adc_g.sigma,
					gf_adc_g.mean + 5.0 * gf_adc_g.sigma, 
					kRed, 1, 2);

			for (const auto& srcInfo : extraSources) {
				if (!*(srcInfo.useFlag)) continue;
				GaussFitResult gf_ext_adc_g = Fit_Histogram_Global(srcInfo.name, TotHADC_sub_all[iSub], *srcInfo.result, FitType::ADC, DEBUG);
				DrawFit(Form("fit_TotADC_%s", srcInfo.name.c_str()),
						gf_ext_adc_g.amplitude, gf_ext_adc_g.mean, gf_ext_adc_g.sigma,
						gf_ext_adc_g.mean - 5.0 * gf_ext_adc_g.sigma,
						gf_ext_adc_g.mean + 5.0 * gf_ext_adc_g.sigma,
						GetColor(srcInfo.name), 1, 2);

				if(DEBUG)std::cout << GetAnsi(srcInfo.name) << "[RESULT] (ADC) " << srcInfo.name << ": " << srcInfo.result->mean_ADC_global << " +- " << srcInfo.result->mean_err_ADC_global << kAnsiReset << std::endl;
			}

			TLatex text1;
			text1.SetTextColor(kRed);
			text1.SetTextSize(0.04);
			text1.SetTextFont(132);
			text1.SetTextAlign(33); 
			text1.DrawLatexNDC(0.88, 0.68, Form("#mu: %.1f #pm %.2f", fitResult.mean_ADC_global, fitResult.mean_err_ADC_global)); 
		}

		TVirtualPad* mainPad_qsum = c2->cd(2);
		if (TotHQsum_sub_all[iSub]) {
			TotHQsum_sub_all[iSub]->SetLineWidth(2);
			TotHQsum_sub_all[iSub]->Draw("HIST");
			hist_label_format(TotHQsum_sub_all[iSub]);
			simplestyle(TotHQsum_sub_all[iSub]);
			TotHQsum_sub_all[iSub]->GetXaxis()->SetRangeUser(0,3000);

			TPad* insetPad = DrawInsetPad(mainPad_qsum, TotHQsum_sub_all[iSub]);

			TLatex *tex = new TLatex();
			tex->SetTextFont(132);
			tex->SetTextSize(0.035);
			tex->SetTextAlign(33); 

			int extraSourceIndex = 0; 

			GaussFitResult gf_qsum_g = Fit_Histogram_Global(src, TotHQsum_sub_all[iSub], fitResult, FitType::Qsum, DEBUG);

			DrawFit(Form("srcQFit_%s_inset", src.c_str()), 
					gf_qsum_g.amplitude, gf_qsum_g.mean, gf_qsum_g.sigma,
					gf_qsum_g.mean - 5.0 * gf_qsum_g.sigma, 
					gf_qsum_g.mean + 5.0 * gf_qsum_g.sigma, 
					kRed, 1, 2);

			TLegend* legInset = new TLegend(0.68, 0.73, 0.95, 0.85);
			legInset->SetTextFont(132);
			legInset->SetTextSize(0.035);
			legInset->SetFillStyle(0);
			legInset->SetBorderSize(0);

			TF1 *fMain = (TF1*)gROOT->GetFunction(Form("srcQFit_%s_inset", src.c_str()));
			if(fMain) legInset->AddEntry(fMain, src.c_str(), "l");

			for (const auto& srcInfo : extraSources) {
				if (!*(srcInfo.useFlag)) continue;
				Color_t col = GetColor(srcInfo.name);
				GaussFitResult gf_ext_qsum = Fit_Histogram_Global(srcInfo.name, TotHQsum_sub_all[iSub], *srcInfo.result, FitType::Qsum, DEBUG);

				TF1 *fExt = DrawFit(Form("fit_TotQsum_%s_inset", srcInfo.name.c_str()),
						gf_ext_qsum.amplitude, gf_ext_qsum.mean, gf_ext_qsum.sigma,
						gf_ext_qsum.mean - 5.0 * gf_ext_qsum.sigma,
						gf_ext_qsum.mean + 5.0 * gf_ext_qsum.sigma,
						col, 1, 2); 

			}

			if (insetPad) {
				insetPad->cd(); 
				DrawFit(Form("srcQFit_%s_inset_zoom", src.c_str()), 
						gf_qsum_g.amplitude, gf_qsum_g.mean, gf_qsum_g.sigma,
						gf_qsum_g.mean - 5.0 * gf_qsum_g.sigma, 
						gf_qsum_g.mean + 5.0 * gf_qsum_g.sigma, 
						kRed, 1, 2);

				for (const auto& srcInfo : extraSources) {
					if (!*(srcInfo.useFlag)) continue;
					Color_t col = GetColor(srcInfo.name);
					GaussFitResult gf_ext_qsum = Fit_Histogram_Global(srcInfo.name, TotHQsum_sub_all[iSub], *srcInfo.result, FitType::Qsum, DEBUG);

					TF1 *fExt = DrawFit(Form("fit_TotQsum_%s_inset_zoom", srcInfo.name.c_str()),
							gf_ext_qsum.amplitude, gf_ext_qsum.mean, gf_ext_qsum.sigma,
							gf_ext_qsum.mean - 5.0 * gf_ext_qsum.sigma,
							gf_ext_qsum.mean + 5.0 * gf_ext_qsum.sigma,
							col, 1, 2); 

					legInset->AddEntry(fExt, srcInfo.name.c_str(), "l");

					mainPad_qsum->cd();
			
					tex->SetTextColor(col);
					double y_pos_ext = 0.30 - 0.15 * extraSourceIndex;
					tex->DrawLatexNDC(0.88, y_pos_ext, Form("%s", srcInfo.name.c_str()));
					tex->DrawLatexNDC(0.88, y_pos_ext - 0.04, Form("#mu = %.1f #pm %.2f", srcInfo.result->mean_Qsum_global, srcInfo.result->mean_err_Qsum_global)); 
					tex->DrawLatexNDC(0.88, y_pos_ext - 0.08, Form("#sigma = %.1f", TMath::Abs(srcInfo.result->sigma_Qsum_global))); 

					if(DEBUG)std::cout << GetAnsi(srcInfo.name) << "[RESULT] (NPE) " << srcInfo.name << ": " << srcInfo.result->mean_Qsum_global << " +- " << srcInfo.result->mean_err_Qsum_global << kAnsiReset << std::endl;
					extraSourceIndex++;
				}
				legInset->Draw();
			}

			mainPad_qsum->cd();
			tex->SetTextColor(kRed);
			double y_pos_src = 0.42; 
			tex->DrawLatexNDC(0.88, y_pos_src, Form("%s", src.c_str())); 
			tex->DrawLatexNDC(0.88, y_pos_src - 0.04, Form("#mu = %.1f #pm %.2f", gf_qsum_g.mean, gf_qsum_g.error));
			tex->DrawLatexNDC(0.88, y_pos_src - 0.08, Form("#sigma = %.1f", TMath::Abs(gf_qsum_g.sigma)));

			delete tex; 
			mainPad_qsum->cd(); 

		}

		c2->Modified();
		c2->Update();

		if(print_pdf) c2->Print(totalPdfName);

		fitResultForTree = fitResult;
		fitResult_K40_ForTree = fitResult_K40;
		fitResult_Th232_ForTree = fitResult_Th232;
		fitResult_nH_ForTree = fitResult_nH;
		fitResult_Co60_2_ForTree = fitResult_Co60_2;

		resultTree->Fill();
		if(DEBUG)std::cout << std::endl;
	}
	if(print_pdf){
		c1->Print(channelPdfName + "]");
		c2->Print(totalPdfName + "]");
	}
	resultFile->cd();
	resultTree->Write();
	resultFile->Close();
	delete c1;
	delete c2;
}

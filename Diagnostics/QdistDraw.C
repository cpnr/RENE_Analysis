#include "../Essential/PathCondition.h"
#include "../analysis/src/Format.cc"


bool GetMeanAndError(TTree* tr, std::string branchName, std::string errBranchName, std::string sourceKey, double& val, double& err) {
	std::vector<std::string> *vec_names = nullptr;
	std::vector<double> *vec_vals = nullptr;
	std::vector<double> *vec_errs = nullptr;

	tr->SetBranchAddress(Form("source_names_%s", branchName.substr(branchName.find("_")+1).c_str()), &vec_names);
	tr->SetBranchAddress(branchName.c_str(), &vec_vals);
	tr->SetBranchAddress(errBranchName.c_str(), &vec_errs);
	tr->GetEntry(0);

	if (!vec_names || !vec_vals) return false;
	for (size_t i = 0; i < vec_names->size(); ++i) {
		if (vec_names->at(i) == sourceKey) {
			val = vec_vals->at(i);
			err = (vec_errs && i < vec_errs->size()) ? vec_errs->at(i) : 0;
			return true;
		}
	}
	return false;
}

void QdistDraw() {
	//std::vector<int> runList = {3912, 3914, 3916, 3917, 3918, 3919}; 
	//std::vector<int> runList = {3923,3927,3928,3929,3930,3931,3932,3933,3935}; 
	std::vector<int> runList = {3937,3938,3939,3941,3942,3943,3946,3947,3950,3953}; 
	//std::string sourceKey = "Cs137";
	//std::string sourceKey = "Zn65";
	std::string sourceKey = "Co60";

	int nRuns = runList.size();
	if (nRuns == 0) return;

	gStyle->SetOptStat(0);
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetLabelFont(132, "XYZ");

	int nCols = std::ceil(std::sqrt(nRuns));
	int nRows = std::ceil((double)nRuns / nCols);

	TCanvas *cQDistAll = new TCanvas("cQDistAll", "Q Distribution", nCols * 800, nRows * 800);
	cQDistAll->Divide(nCols, nRows);

	TGraphErrors *grRatio = new TGraphErrors();
	grRatio->SetName("grRatio");

	for (int i = 0; i < nRuns; ++i) {
		int run = runList[i];
		TString fileName = Form("./SampleFiles/Results_Step2/Result_Run%06d.root", run);
		TFile *f = TFile::Open(fileName);
		if (!f || f->IsZombie()) {
			std::cout << "[ERROR] Cannot open Run " << run << std::endl;
			continue;
		}

		// --- Task 1: QDist Drawing ---
		cQDistAll->cd(i + 1);
		gPad->SetRightMargin(0.15);
		gPad->SetLogz();

		TH2D *hOrigin = (TH2D*)f->Get("Q_Distribution");
		if (hOrigin) {
			TH2D *hQDist = (TH2D*)hOrigin->Clone(Form("hQDist_Run%d", run));
			gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
			hQDist->SetDirectory(0); 
			hQDist->SetTitle(Form("Run %d - QDist", run));
			hQDist->GetYaxis()->SetTitle("NPE_Q2");
			hQDist->GetXaxis()->SetRangeUser(0, 1500); 
			hQDist->GetYaxis()->SetRangeUser(0, 1500);
			hQDist->Draw("COLZ");
			std::cout << "[INFO] Run " << run << " : Q_Distribution loaded." << std::endl;
		} else {
			std::cout << "[WARNING] Run " << run << " : Q_Distribution NOT found!" << std::endl;
		}

		// --- Task 2: Ratio Calculation ---
		TTree *tr = (TTree*)f->Get("T_MainRun");
		if (tr) {
			double m0, e0, m1, e1;
			if (GetMeanAndError(tr, "mean_ch0", "mean_error_ch0", sourceKey, m0, e0) &&
					GetMeanAndError(tr, "mean_ch1", "mean_error_ch1", sourceKey, m1, e1)) {

				double ratio = m1 / m0;
				double ratioErr = ratio * std::sqrt(std::pow(e1/m1, 2) + std::pow(e0/m0, 2));

				int n = grRatio->GetN();
				grRatio->SetPoint(n, (double)run, ratio);
				grRatio->SetPointError(n, 0, ratioErr);
			}
		}
		f->Close(); 
	}

	cQDistAll->Update();
	TString savePath = SAMPLE_DIR "Results_Step2/";
	gSystem->mkdir(savePath, kTRUE);
	cQDistAll->SaveAs(savePath + "Summary_QDist.png");

	TCanvas *cRatioTrend = new TCanvas("cRatio", "Q Ratio vs Run Number", 1000, 600);
	cRatioTrend->SetGrid();
	double xMin = runList.front() - 1;
	double xMax = runList.back() + 1;
	TH2F *fFrame = new TH2F("fFrame", Form("Q Ratio (%s);Run Number;Ratio (NPE_{B}/NPE_{A})", sourceKey.c_str()), 100, xMin, xMax, 100, 0.5, 2.5);
	fFrame->SetStats(0);
	fFrame->Draw();

	grRatio->SetMarkerStyle(20);
	grRatio->SetMarkerSize(1.1);
	grRatio->SetMarkerColor(kBlue+1);
	grRatio->SetLineColor(kBlue+1);
	grRatio->SetLineWidth(2);
	grRatio->Draw("P SAME");

	double avgRatio = grRatio->GetMean(2);
	TLine *lAvg = new TLine(xMin, avgRatio, xMax, avgRatio);
	lAvg->SetLineColor(kRed);
	lAvg->SetLineStyle(7);
	lAvg->Draw();

	auto leg = new TLegend(0.6, 0.6, 0.85, 0.85);
	legend_label_format(leg);
	leg->AddEntry(lAvg, Form("Mean: %.2f", avgRatio), "l");
	leg->Draw();


	cRatioTrend->Update();
	cRatioTrend->SaveAs(savePath + "Summary_QRatio.png");

	std::cout << "[SUCCESS] Saved Summary_QDist_All.png and Summary_QRatio_Trend.png in " << savePath.Data() << std::endl;
}

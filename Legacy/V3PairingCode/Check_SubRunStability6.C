#include "src/Format.cc"
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h> 
#include <TLegend.h> 
#include <TLine.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TMath.h>
#include <TBox.h> 
#include <vector>
#include <iostream>

struct BinData {/*{{{*/
	double sumVal = 0.0;
	double sumErrSq = 0.0;
	int count = 0;

	void add(double val, double err) {
		sumVal += val;
		sumErrSq += err * err;
		count++;
	}

	void reset() {
		sumVal = 0.0;
		sumErrSq = 0.0;
		count = 0;
	}

	double getMean() { return (count > 0) ? sumVal / count : 0.0; }
	double getError() { return (count > 0) ? TMath::Sqrt(sumErrSq) / count : 0.0; }
	bool hasData() { return count > 0; }
};
/*}}}*/
void DrawStatsBand(TGraphErrors* g, double x_ndc, double y_ndc, int color) {/*{{{*/
	if (!g || g->GetN() == 0) return;

	int n = g->GetN();
	double* y = g->GetY();

	double sum = 0.0;
	for(int i=0; i<n; ++i) sum += y[i];
	double mean = sum / n;

	double sumSq = 0.0;
	for(int i=0; i<n; ++i) sumSq += std::pow(y[i] - mean, 2);
	double stdDev = std::sqrt(sumSq / n); 
	double stdErr = (n > 0) ? stdDev / std::sqrt(n) : 0.0; 

	gPad->Update();
	double xmin = gPad->GetUxmin();
	double xmax = gPad->GetUxmax();

	TBox *band = new TBox(xmin, mean - stdDev, xmax, mean + stdDev);
	band->SetFillColor(kGray+2);
	band->SetFillStyle(3004); 
	// band->SetFillStyle(3001);
	band->Draw();

	TLine *l_up = new TLine(xmin, mean + stdDev, xmax, mean + stdDev);
	TLine *l_dn = new TLine(xmin, mean - stdDev, xmax, mean - stdDev);
	l_up->SetLineColor(kGray+2); l_up->SetLineStyle(3); // 3: Dotted Line
	l_dn->SetLineColor(kGray+2); l_dn->SetLineStyle(3);
	l_up->Draw(); l_dn->Draw();

	TLine *line = new TLine(xmin, mean, xmax, mean);
	//line->SetLineColor(color);
	line->SetLineColor(kGray+2);
	line->SetLineStyle(7); // 7: Long Dash
	line->SetLineWidth(2);
	line->Draw();

	TLatex latex;
	latex.SetNDC();
	latex.SetTextSize(0.08); 
	latex.SetTextAlign(12);  
	latex.SetTextFont(132);
	//latex.SetTextColor(color);
	latex.SetTextColor(kBlack);


	latex.DrawLatex(x_ndc, y_ndc, Form("Mean: %.2f #pm %.2f (#sigma: %.2f)", mean, stdErr, stdDev));
}
/*}}}*/
void Check_SubRunStability6(int run, int startSubrun = 0, int nSubruns = -1, bool enableK40 = false, bool enableTh232 = true, double integrationMin = 1.0) {

	const int FADC_NCH = 2;

	gStyle->SetTitleFont(22, "t");
	gStyle->SetTitleSize(0.08, "");      
	gStyle->SetTitleAlign(23);           
	gStyle->SetTitleX(0.55);             
	gStyle->SetTitleBorderSize(0);       

	gStyle->SetStatFont(132);
	gStyle->SetLabelFont(132, "XYZ");
	gStyle->SetLabelSize(0.05, "XYZ");
	gStyle->SetFrameLineWidth(3);
	gStyle->SetLineWidth(1);

	//gStyle->SetEndErrorSize(0); 

	std::vector<int> runList;
	////////////////////////////////////
	////////////////////////////////////
	////////////////////////////////////
	////////////////////////////////////
	//runList = {2722}; 
	runList.push_back(run);

	////////////////////////////////////
	////////////////////////////////////
	////////////////////////////////////
	////////////////////////////////////
	if (runList.empty()) {
		std::cerr << "Error: Run list is empty." << std::endl;
		return;
	}

	int firstRun = runList.front();
	int lastRun  = runList.back();
	TString runInfoStr;
	if (firstRun == lastRun) runInfoStr.Form("Run%d", firstRun);
	else runInfoStr.Form("Run%d_to_%d", firstRun, lastRun);

	TGraphErrors* gADC[3][FADC_NCH]; 
	TGraphErrors* gQsum[3][FADC_NCH];
	TGraphErrors* gADC_tot[3];
	TGraphErrors* gQsum_tot[3];

	BinData binADC[3][FADC_NCH];
	BinData binQsum[3][FADC_NCH];
	BinData binADC_tot[3];
	BinData binQsum_tot[3];

	for(int s = 0; s < 3; s++) {
		gADC_tot[s]      = new TGraphErrors();
		gQsum_tot[s]     = new TGraphErrors();
		for(int ich = 0; ich < FADC_NCH; ich++) {
			gADC[s][ich]      = new TGraphErrors();
			gQsum[s][ich]     = new TGraphErrors();
		}
	}

	double nextBinTime = 0; 
	int pointIdx[3] = {0, 0, 0}; 

	auto FlushBins = [&](double timePoint) {
		std::vector<int> activeIndices = {0};
		if(enableK40) activeIndices.push_back(1);
		if(enableTh232) activeIndices.push_back(2);

		for(int s : activeIndices) {
			if(binADC_tot[s].hasData()) {
				gADC_tot[s]->SetPoint(pointIdx[s], timePoint, binADC_tot[s].getMean());
				gADC_tot[s]->SetPointError(pointIdx[s], 0, binADC_tot[s].getError());
				binADC_tot[s].reset();
			}
			if(binQsum_tot[s].hasData()) {
				gQsum_tot[s]->SetPoint(pointIdx[s], timePoint, binQsum_tot[s].getMean());
				gQsum_tot[s]->SetPointError(pointIdx[s], 0, binQsum_tot[s].getError());
				binQsum_tot[s].reset();
			}
			for(int ich=0; ich<FADC_NCH; ++ich) {
				if(binADC[s][ich].hasData()) {
					gADC[s][ich]->SetPoint(pointIdx[s], timePoint, binADC[s][ich].getMean());
					gADC[s][ich]->SetPointError(pointIdx[s], 0, binADC[s][ich].getError());
					binADC[s][ich].reset();
				}
				if(binQsum[s][ich].hasData()) {
					gQsum[s][ich]->SetPoint(pointIdx[s], timePoint, binQsum[s][ich].getMean());
					gQsum[s][ich]->SetPointError(pointIdx[s], 0, binQsum[s][ich].getError());
					binQsum[s][ich].reset();
				}
			}
			pointIdx[s]++; 
		}
	};

	int actualEndSubrun = 0; 

	for(auto current_run : runList) {
		char rs[16]; 
		sprintf(rs, "%06d", current_run);
		TFile* file = TFile::Open(Form("./Result/Result_SubRun_%s.root", rs));
		if(!file || file->IsZombie()) { continue; }
		TTree* tree = (TTree*)file->Get("FitResults");
		if(!tree) { file->Close(); continue; }

		int nSub = tree->GetEntries();
		int endSubrun;
		if (nSubruns <= 0) endSubrun = nSub;
		else endSubrun = startSubrun + nSubruns;

		if (endSubrun > nSub) {
			std::cout << "[Warning] Requested range exceeds file entries. Adjusting to end." << std::endl;
			endSubrun = nSub;
		}
		actualEndSubrun = endSubrun; 

		std::cout << ">> Run " << current_run << ": " << startSubrun << " ~ " << endSubrun - 1 << std::endl;

		double mADC[3][FADC_NCH], eADC[3][FADC_NCH];
		double mQ[3][FADC_NCH], eQ[3][FADC_NCH];
		double mADC_T[3], eADC_T[3];
		double mQ_T[3], eQ_T[3];

		tree->SetBranchAddress("mean_ADC_tot", &mADC_T[0]); tree->SetBranchAddress("mean_err_ADC_tot", &eADC_T[0]);
		tree->SetBranchAddress("mean_Qsum_tot", &mQ_T[0]); tree->SetBranchAddress("mean_err_Qsum_tot", &eQ_T[0]);
		for(int ich=0; ich<FADC_NCH; ++ich) {
			tree->SetBranchAddress(Form("mean_ADC_ch%d", ich), &mADC[0][ich]); tree->SetBranchAddress(Form("mean_err_ADC_ch%d", ich), &eADC[0][ich]);
			tree->SetBranchAddress(Form("mean_Qsum_ch%d", ich), &mQ[0][ich]); tree->SetBranchAddress(Form("mean_err_Qsum_ch%d", ich), &eQ[0][ich]);
		}
		if(enableK40 && tree->GetBranch("mean_ADC_tot_K40")) {
			tree->SetBranchAddress("mean_ADC_tot_K40", &mADC_T[1]); tree->SetBranchAddress("mean_err_ADC_tot_K40", &eADC_T[1]);
			tree->SetBranchAddress("mean_Qsum_tot_K40", &mQ_T[1]); tree->SetBranchAddress("mean_err_Qsum_tot_K40", &eQ_T[1]);
			for(int ich=0; ich<FADC_NCH; ++ich) {
				tree->SetBranchAddress(Form("mean_ADC_ch%d_K40", ich), &mADC[1][ich]); tree->SetBranchAddress(Form("mean_err_ADC_ch%d_K40", ich), &eADC[1][ich]);
				tree->SetBranchAddress(Form("mean_Qsum_ch%d_K40", ich), &mQ[1][ich]); tree->SetBranchAddress(Form("mean_err_Qsum_ch%d_K40", ich), &eQ[1][ich]);
			}
		}
		if(enableTh232 && tree->GetBranch("mean_ADC_tot_Th232")) {
			tree->SetBranchAddress("mean_ADC_tot_Th232", &mADC_T[2]); tree->SetBranchAddress("mean_err_ADC_tot_Th232", &eADC_T[2]);
			tree->SetBranchAddress("mean_Qsum_tot_Th232", &mQ_T[2]); tree->SetBranchAddress("mean_err_Qsum_tot_Th232", &eQ_T[2]);
		}

		nextBinTime = (double)startSubrun + integrationMin;

		for(int i = startSubrun; i < endSubrun; i++) {
			tree->GetEntry(i);
			double currentTime = (double)i; 

			std::vector<int> activeIndices = {0};
			if(enableK40) activeIndices.push_back(1);
			if(enableTh232) activeIndices.push_back(2);

			for(int s : activeIndices) {
				if (s != 0 && !tree->GetBranch(Form("mean_ADC_tot_%s", (s==1?"K40":"Th232")))) continue;
				binADC_tot[s].add(mADC_T[s], eADC_T[s]);
				binQsum_tot[s].add(mQ_T[s], eQ_T[s]);
				for(int ich=0; ich<FADC_NCH; ++ich) {
					binADC[s][ich].add(mADC[s][ich], eADC[s][ich]);
					binQsum[s][ich].add(mQ[s][ich], eQ[s][ich]);
				}
			}

			if ((currentTime + 1.0) >= nextBinTime - 0.001) { 
				double timeInteger = nextBinTime - integrationMin; 
				FlushBins(timeInteger);
				nextBinTime += integrationMin;
			}
		}
		file->Close();
	}

	std::vector<int> plotOrder;
	plotOrder.push_back(0); 
	if(enableK40) plotOrder.push_back(1);
	if(enableTh232) plotOrder.push_back(2);

	int nPads = plotOrder.size();
	std::string srcName[3] = {"Main", "K40", "Th232"};
	Color_t srcColor[3] = {kRed, kMagenta, kBlue};

	TCanvas* c_tot = new TCanvas("c_tot", "SubRun Stability Total", 1200, 500 * nPads); 
	c_tot->Divide(1, nPads); 

	for(int i = 0; i < nPads; ++i) {
		int srcIdx = plotOrder[i];
		c_tot->cd(i + 1);
		gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.05); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.15);
		gPad->SetTickx(); gPad->SetTicky();

		gQsum_tot[srcIdx]->SetMarkerStyle(21); 
		gQsum_tot[srcIdx]->SetMarkerSize(1.5);
		gQsum_tot[srcIdx]->GetXaxis()->SetNdivisions(505);
		gQsum_tot[srcIdx]->SetMarkerColor(srcColor[srcIdx]);

		gQsum_tot[srcIdx]->GetYaxis()->SetTitle("NPE");
		gQsum_tot[srcIdx]->GetYaxis()->SetLabelSize(0.06); 
		gQsum_tot[srcIdx]->GetXaxis()->SetLabelSize(0.06); 
		gQsum_tot[srcIdx]->GetYaxis()->SetTitleSize(0.06); 
		gQsum_tot[srcIdx]->GetXaxis()->SetTitleSize(0.06); 
		gQsum_tot[srcIdx]->GetYaxis()->SetTitleOffset(0.9);

		gQsum_tot[srcIdx]->GetXaxis()->SetTitle("Time [min]");
		gQsum_tot[srcIdx]->SetTitle(Form("%s Mean Qsum (Total)", srcName[srcIdx].c_str()));

		Egraph_label_format(gQsum_tot[srcIdx]);
		gQsum_tot[srcIdx]->Draw("AP");
		DrawStatsBand(gQsum_tot[srcIdx], 0.15, 0.80, kBlack);

	}

	TCanvas* c_ch = new TCanvas("c_ch", "SubRun Channel", 1200, 800);
	int srcIdx = 0; 

	TPad *padQ_Top = new TPad("pQ_T", "", 0.0, 0.5, 1.0, 1.0);
	TPad *padQ_Bot = new TPad("pQ_B", "", 0.0, 0.0, 1.0, 0.5);

	padQ_Top->SetBottomMargin(0.12); padQ_Top->SetLeftMargin(0.12); padQ_Top->SetRightMargin(0.05); padQ_Top->SetTopMargin(0.1);
	padQ_Bot->SetTopMargin(0.1);     padQ_Bot->SetLeftMargin(0.12); padQ_Bot->SetRightMargin(0.05); padQ_Bot->SetBottomMargin(0.2);

	padQ_Top->Draw(); padQ_Bot->Draw();

	padQ_Top->cd(); gPad->SetTickx(); gPad->SetTicky();
	gQsum[srcIdx][0]->SetMarkerStyle(21); gQsum[srcIdx][0]->SetMarkerColor(kMagenta); gQsum[srcIdx][0]->SetMarkerSize(1.5);
	gQsum[srcIdx][0]->SetTitle(Form("%s Qsum CH0", srcName[srcIdx].c_str()));

	gQsum[srcIdx][0]->GetYaxis()->SetTitle("NPE");
	gQsum[srcIdx][0]->GetYaxis()->SetLabelSize(0.06);
	gQsum[srcIdx][0]->GetYaxis()->SetTitleSize(0.07);
	gQsum[srcIdx][0]->GetYaxis()->SetTitleOffset(0.7);

	gQsum[srcIdx][0]->GetXaxis()->SetTitle("Time [min]");
	gQsum[srcIdx][0]->GetXaxis()->SetLabelSize(0.06);
	gQsum[srcIdx][0]->GetXaxis()->SetTitleSize(0.07);
	gQsum[srcIdx][0]->GetXaxis()->SetTitleOffset(0.8);
	gQsum[srcIdx][0]->GetXaxis()->SetNdivisions(505);
	Egraph_label_format(gQsum[srcIdx][0]);
	gQsum[srcIdx][0]->Draw("AP");
	DrawStatsBand(gQsum[srcIdx][0], 0.15, 0.85, kMagenta);

	padQ_Bot->cd(); gPad->SetTickx(); gPad->SetTicky();
	gQsum[srcIdx][1]->SetMarkerStyle(21); gQsum[srcIdx][1]->SetMarkerColor(kMagenta); gQsum[srcIdx][1]->SetMarkerSize(1.5);
	gQsum[srcIdx][1]->SetTitle(Form("%s Qsum CH1", srcName[srcIdx].c_str()));

	gQsum[srcIdx][1]->GetXaxis()->SetTitle("Time [min]");
	gQsum[srcIdx][1]->GetXaxis()->SetLabelSize(0.06);
	gQsum[srcIdx][1]->GetXaxis()->SetTitleSize(0.07);
	gQsum[srcIdx][1]->GetXaxis()->SetTitleOffset(0.9); 
	gQsum[srcIdx][1]->GetXaxis()->SetNdivisions(505);

	gQsum[srcIdx][1]->GetYaxis()->SetTitle("NPE");
	gQsum[srcIdx][1]->GetYaxis()->SetLabelSize(0.06);
	gQsum[srcIdx][1]->GetYaxis()->SetTitleSize(0.07);
	gQsum[srcIdx][1]->GetYaxis()->SetTitleOffset(0.7);

	Egraph_label_format(gQsum[srcIdx][1]);
	gQsum[srcIdx][1]->Draw("AP");
	DrawStatsBand(gQsum[srcIdx][1], 0.15, 0.85, kMagenta);

	c_tot->SaveAs(Form("./image/SubrunDependency_%s_Total_%d_%d.pdf", runInfoStr.Data(), startSubrun, actualEndSubrun));
	c_ch->SaveAs(Form("./image/SubrunDependency_%s_Channel_%d_%d.pdf", runInfoStr.Data(), startSubrun, actualEndSubrun));

	delete c_tot; delete c_ch;
}

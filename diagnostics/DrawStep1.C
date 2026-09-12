#include "./essential/Format.cc"
#include "./essential/AnalysisCondition.h"

TF1 *GaussianFit(TH1D* hist, double start, double end) {
	int maxBin = hist->GetMaximumBin();
	double xCenter = hist->GetXaxis()->GetBinCenter(maxBin);
	double yHigh = hist->GetBinContent(maxBin);

	double preFitMin = start;
	double preFitMax = end;

	TF1* f_pre = new TF1(Form("f_pre_%s", hist->GetName()), "gaus", preFitMin, preFitMax);
	f_pre->SetParameters(yHigh, xCenter, (end - start) / 4.0);
	hist->Fit(f_pre, "RQ0"); 

	double mean_pre = f_pre->GetParameter(1);
	double sigma_pre = f_pre->GetParameter(2);
	delete f_pre;

	std::vector<double> scale_factors = {0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 2};

	int colors[] = {kBlue, kGreen+2, kRed, kMagenta, kOrange+7,kCyan+2, kPink+3};
	int styles[] = {2, 3, 1, 4, 5,6,7}; 

	std::vector<double> fit_means;
	double final_mean = 0;
	double final_stat_err = 0;
	TF1* f_final = nullptr;

	TLegend* leg = new TLegend(0.45, 0.45, 0.88, 0.85);
	leg->SetBorderSize(0);
	leg->SetFillStyle(0);
	leg->SetTextSize(0.03); 
	leg->SetTextFont(132);

	double histMax = hist->GetMaximum(); 

	for (size_t i = 0; i < scale_factors.size(); ++i) {
		double scale = scale_factors[i];

		double left_sigma = 2.0 * scale;
		double right_sigma = 2.0 * scale;

		double fitMin = mean_pre - left_sigma * sigma_pre;
		double fitMax = mean_pre + right_sigma * sigma_pre;

		TF1* f_test = new TF1(Form("f_fit_%s_v%zu", hist->GetName(), i), "gaus", fitMin, fitMax);
		f_test->SetParameters(yHigh, mean_pre, sigma_pre);
		f_test->SetLineColor(colors[i]);
		f_test->SetLineStyle(styles[i]);

		if (scale == 1.0) f_test->SetLineWidth(2);
		else f_test->SetLineWidth(1);

		hist->Fit(f_test, "RQ+"); 

		double current_mean = f_test->GetParameter(1);
		fit_means.push_back(current_mean);

		TLine *lineMin = new TLine(fitMin, 0, fitMin, histMax);
		TLine *lineMax = new TLine(fitMax, 0, fitMax, histMax);
		lineMin->SetLineColor(colors[i]);
		lineMin->SetLineStyle(styles[i]);
		lineMax->SetLineColor(colors[i]);
		lineMax->SetLineStyle(styles[i]);

		if (scale == 1.0) {
			lineMin->SetLineWidth(2);
			lineMax->SetLineWidth(2);
		} else {
			lineMin->SetLineWidth(1);
			lineMax->SetLineWidth(1);
		}

		//if(scale == 1.0 || scale == 0.8 || scale == 1.2) lineMin->Draw("SAME");
		//if(scale == 1.0 || scale == 0.8 || scale == 1.2)lineMax->Draw("SAME");

		if (scale == 1.0) {
			leg->AddEntry(f_test, Form("-1.2 ~ +2.4#sigma (#mu=%.2f)", current_mean), "l");
			final_mean = current_mean;
			final_stat_err = f_test->GetParError(1);
			f_final = f_test; 
		} else {
			leg->AddEntry(f_test, Form("-%.2f ~ +%.2f#sigma (#mu=%.2f)", left_sigma, right_sigma, current_mean), "l");
		}
	}
	leg->Draw("SAME");

	// Systematic error estimation,,
	double sum = 0;
	for (double v : fit_means) sum += v;
	double m = sum / fit_means.size();
	double sq_sum = 0;
	for (double v : fit_means) sq_sum += (v - m) * (v - m);
	double sys_err = std::sqrt(sq_sum / fit_means.size()); 

	TLatex* latex = new TLatex();
	latex->SetNDC();
	latex->SetTextSize(0.04);
	latex->SetTextFont(132);
	latex->SetTextColor(kRed); 

	latex->DrawLatex(0.35, 0.35, Form("#mu = %.2f #pm %.2f(stat) #pm %.2f(sys)", final_mean, final_stat_err, sys_err));

	return f_final; 
}

void DrawStep1(int run) {
	gStyle->SetOptStat(111111);

	char run_str[100]; 
	sprintf(run_str, "%06d", run);

	// Directory check
	TString outputDir = "/scratch/junkyo/SampleFiles/Result_Step1/";
	gSystem->mkdir(outputDir, kTRUE);

	TString inFileName = Form("/scratch/junkyo/SampleFiles/Step1/step1_Run%s.root", run_str);
	TFile *fIn = TFile::Open(inFileName);
	if (!fIn || fIn->IsZombie()) {
		std::cerr << "[ERROR] Cannot open Step1 file: " << inFileName << std::endl;
		return;
	}

	TTree *tIn = (TTree*)fIn->Get("T_Event");

	const int n_channels = 2;
	std::vector<EventID> ch(n_channels);
	tIn->SetBranchAddress("ch0", &ch[0]);
	tIn->SetBranchAddress("ch1", &ch[1]);

	std::vector<TH1D*> hQsum(n_channels);
	std::vector<TH1D*> hPed(n_channels);

	for(int c = 0; c < n_channels; ++c) {
		hQsum[c] = new TH1D(Form("hQsum_ch%d", c), Form("Qsum Ch%d;NPE;Entries", c), 500, 0, 5000);
		hPed[c]  = new TH1D(Form("hPed_ch%d", c), Form("Pedestal Ch%d;ADC;Entries", c), 300, 100, 400);

		hist_label_format(hQsum[c]);
		hist_label_format(hPed[c]);
	}

	TH1D* hQsum_Total = new TH1D("hQsum_Total", "Total Qsum;NPE;Entries", 500, 0, 6000);
	TH1D* hDt = new TH1D("hDt", "dt;dt [us];Entries", 2000, -2, 1e5);
	TH2D* hMichel = new TH2D("hMichel", "dt vs Qsum;dt [us];Total Qsum [NPE]", 1000, 0, 1e5, 500, 0, 5000);

	hist_label_format(hQsum_Total);
	hist_label_format(hDt);
	hist2d_label_format(hMichel);

	Long64_t nEntries = tIn->GetEntries();
	std::cout << "[INFO] Acquiring Step1 Data... Total Entries: " << nEntries << std::endl;

	// Event Loop
	for (Long64_t i = 0; i < nEntries; i++) {
		tIn->GetEntry(i);

		double tot_q = 0.0;
		bool has_valid_q = false;

		for(int c = 0; c < n_channels; ++c) {
			if (ch[c]._qsum != -999) {
				hQsum[c]->Fill(ch[c]._qsum);
				tot_q += ch[c]._qsum;
				has_valid_q = true;
			}
			if (ch[c]._pedestal != -999) {
				hPed[c]->Fill(ch[c]._pedestal);
			}
		}

		if (has_valid_q) {
			hQsum_Total->Fill(tot_q);
		}

		hDt->Fill(ch[0]._dt);
		//	if (ch[0]._dt > 0 && ch[0]._dt < 1e5){// && has_valid_q) {
		//	hMichel->Fill(ch[0]._dt, tot_q);
		//	}
	}

	TCanvas* c1 = new TCanvas("c1", "11", 1800, 1200);
	c1->Divide(3, 2);
	gStyle->SetOptStat(0);

	c1->cd(1);
	gPad->SetLogy(0); 
	hQsum[0]->GetXaxis()->SetRangeUser(0,800);
	hQsum[0]->Draw("E");
	GaussianFit(hQsum[0],100,150);

	c1->cd(2); 
	gPad->SetLogy(0);
	hQsum[1]->GetXaxis()->SetRangeUser(0,900);
	hQsum[1]->Draw("E");
	GaussianFit(hQsum[1],150,250);

	c1->cd(3); 
	gPad->SetLogy(0); 
	hQsum_Total->GetXaxis()->SetRangeUser(0,1400);
	hQsum_Total->Draw("E");
	GaussianFit(hQsum_Total,300,400);


	c1->cd(4); gPad->SetLogy(0); hPed[0]->Draw("HIST");
	c1->cd(5); gPad->SetLogy(0); hPed[1]->Draw("HIST");
	c1->cd(6); gPad->SetLogy();  hDt->Draw("HIST");

	TCanvas* c2 = new TCanvas("c2", "cosmic", 800, 600);
	c2->cd();
	gPad->SetLogz();
	hMichel->Draw("COLZ");
	TString savePdfName = outputDir + Form("Step1_%s.pdf", run_str);
	c1->Print(savePdfName);
	TString saveMichelPdf = outputDir + Form("Step1_cosmic_%s.pdf", run_str);
	c2->Print(saveMichelPdf);

	}

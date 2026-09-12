#include "../analysis/src/Format.cc"

struct EventID {
	int    _event_num;
	int    _subrun_id;
	double _dt;        
	bool   _saturate;       
	bool   _is_muon;
	double _pedestal;
	double _ped_dev;   
	double _ped_slope; 
	double _ped_range; 
	double _timestamp; 
	double _time;
	double _qsum;
	double _adc;
	double _max;
};

Double_t DoubleGaussian(Double_t *x, Double_t *par) {
	Double_t x_val = x[0];
	
	// Core Peak 1
	Double_t amp1  = par[0];
	Double_t mean1 = par[1];
	Double_t sig1  = std::abs(par[2]);
	Double_t g1 = amp1 * std::exp(-0.5 * std::pow((x_val - mean1) / sig1, 2));

	// Shoulder Peak 2
	Double_t amp2  = par[3];
	Double_t mean2 = par[4];
	Double_t sig2  = std::abs(par[5]);
	Double_t g2 = amp2 * std::exp(-0.5 * std::pow((x_val - mean2) / sig2, 2));

	return g1 + g2;
}

void SeperateRatio(int run, double veto_cut_us = 150.0) {
	char run_str[100]; sprintf(run_str, "%06d", run);
	TString fileRawName   = Form("/scratch/junkyo/SampleFiles/Step1/step1_Run%s.root", run_str);
	TString fileCleanName = Form("/scratch/junkyo/SampleFiles/Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);

	TFile *fRaw = TFile::Open(fileRawName, "READ");
	double total_duration = 0.0;
	if (fRaw && !fRaw->IsZombie()) {
		TTree *tLive = (TTree*)fRaw->Get("T_LiveTime");
		if (tLive) {
			Int_t sid; Double_t dur;
			tLive->SetBranchAddress("subrun_id", &sid);
			tLive->SetBranchAddress("duration_sec", &dur);
			for(int i=0; i<tLive->GetEntries(); ++i) {
				tLive->GetEntry(i);
				if (dur > 0) total_duration += dur;
			}
		}
		fRaw->Close();
	}
	if (total_duration <= 0) total_duration = 1.0;

	// [2] Open Filtered Tree
	TFile *fClean = TFile::Open(fileCleanName, "READ");
	if (!fClean || fClean->IsZombie()) {
		std::cerr << "[ERROR] Clean data file not found: " << fileCleanName << std::endl;
		return;
	}
	TTree *tClean = (TTree*)fClean->Get("Clean Event Data (Veto & Saturation Applied)");
	if(!tClean) tClean = (TTree*)fClean->Get("T_Event");

	EventID ch0, ch1;
	tClean->SetBranchAddress("ch0", &ch0);
	tClean->SetBranchAddress("ch1", &ch1);

	// [3] Initialize Histograms
	TH1D *hQRatio = new TH1D("hQRatio", "Q Ratio Distribution;Ratio (NPE_{B}/NPE_{A});Rate [Hz/bin]", 200, 0, 3);

	TH1D *hQ0_All   = new TH1D("hQ0_All",   "Ch0 Qsum Distribution;NPE;Rate [Hz/bin]", 300, 0, 3000);
	TH1D *hQ1_All   = new TH1D("hQ1_All",   "Ch1 Qsum Distribution;NPE;Rate [Hz/bin]", 300, 0, 3000);
	TH1D *hTotQ_All = new TH1D("hTotQ_All", "Total Qsum Distribution;NPE;Rate [Hz/bin]", 600, 0, 6000);

	TH1D *hQ0_Peak1 = new TH1D("hQ0_Peak1", "Ch0 Qsum (Ratio Peak 1)", 300, 0, 3000);
	TH1D *hQ0_Peak2 = new TH1D("hQ0_Peak2", "Ch0 Qsum (Ratio Peak 2)", 300, 0, 3000);
	TH1D *hQ1_Peak1 = new TH1D("hQ1_Peak1", "Ch1 Qsum (Ratio Peak 1)", 300, 0, 3000);
	TH1D *hQ1_Peak2 = new TH1D("hQ1_Peak2", "Ch1 Qsum (Ratio Peak 2)", 300, 0, 3000);
	TH1D *hTotQ_Peak1 = new TH1D("hTotQ_Peak1", "Total Qsum (Ratio Peak 1)", 600, 0, 6000);
	TH1D *hTotQ_Peak2 = new TH1D("hTotQ_Peak2", "Total Qsum (Ratio Peak 2)", 600, 0, 6000);

	Long64_t nEntries = tClean->GetEntries();
	for (Long64_t i = 0; i < nEntries; i++) {
		tClean->GetEntry(i);
		if (ch0._qsum > 0) hQRatio->Fill(ch1._qsum / ch0._qsum);
	}
	hQRatio->Scale(1.0 / total_duration);

	std::cout << "[INFO] Performing Double Gaussian Fit on Ratio Shoulder..." << std::endl;
	TF1 *f_double = new TF1("f_double", DoubleGaussian, 0.4, 2.6, 6);
	f_double->SetParNames("Amp1", "Mean1", "Sigma1", "Amp2", "Mean2", "Sigma2");
	
	double global_max = hQRatio->GetMaximum();
	f_double->SetParameters(global_max, 1.1, 0.15, global_max * 0.4, 1.6, 0.25);
	f_double->SetParLimits(1, 0.8, 1.3);  // Mean 1 boundary
	f_double->SetParLimits(4, 1.3, 2.2);  // Mean 2 boundary (Shoulder)
	f_double->SetParLimits(2, 0.05, 0.4); // Sigmas
	f_double->SetParLimits(5, 0.05, 0.5);

	hQRatio->Fit(f_double, "RQ");

	double m1 = f_double->GetParameter(1); double s1 = f_double->GetParameter(2);
	double m2 = f_double->GetParameter(4); double s2 = f_double->GetParameter(5);

	double ratio_cut1_min = m1 - 5.0 * s1;
	double ratio_cut1_max = m1 + 1.0 * s1; 
	double ratio_cut2_min = ratio_cut1_max; 
	double ratio_cut2_max = m2 + 5.0 * s2;

	for (Long64_t i = 0; i < nEntries; i++) {
		tClean->GetEntry(i);
		double time_difference = ch0._time - ch1._time;
		if (std::fabs(time_difference) > 20.0) {
			continue; 
		}

		if (ch0._qsum > 0) {
			double ratio = ch1._qsum / ch0._qsum;
			double total_q = ch0._qsum + ch1._qsum;


			hQ0_All->Fill(ch0._qsum); hQ1_All->Fill(ch1._qsum); hTotQ_All->Fill(total_q);

			if (ratio >= ratio_cut1_min && ratio < ratio_cut1_max) {
				hQ0_Peak1->Fill(ch0._qsum); hQ1_Peak1->Fill(ch1._qsum); hTotQ_Peak1->Fill(total_q);
			} else if (ratio >= ratio_cut2_min && ratio < ratio_cut2_max) {
				hQ0_Peak2->Fill(ch0._qsum); hQ1_Peak2->Fill(ch1._qsum); hTotQ_Peak2->Fill(total_q);
				//if(i%1000==0) {std::cout << ch0._subrun_id << "\t\t" 
				//	<< ch0._event_num << "\t\t" 
				//		<< Form("%.3f", ratio) << std::endl;
				//}
			}
		}
	}

	double scale_fact = 1.0 / total_duration;
	hQ0_All->Scale(scale_fact);   hQ1_All->Scale(scale_fact);   hTotQ_All->Scale(scale_fact);
	hQ0_Peak1->Scale(scale_fact); hQ0_Peak2->Scale(scale_fact);
	hQ1_Peak1->Scale(scale_fact); hQ1_Peak2->Scale(scale_fact);
	hTotQ_Peak1->Scale(scale_fact); hTotQ_Peak2->Scale(scale_fact);

	TH1D *hQRatio_Color1 = (TH1D*)hQRatio->Clone("hQRatio_Color1");
	TH1D *hQRatio_Color2 = (TH1D*)hQRatio->Clone("hQRatio_Color2");
	hQRatio_Color1->Reset(); hQRatio_Color2->Reset();
	for (int b = 1; b <= hQRatio->GetNbinsX(); ++b) {
		double x = hQRatio->GetBinCenter(b); double y = hQRatio->GetBinContent(b);
		if (x >= ratio_cut1_min && x < ratio_cut1_max) hQRatio_Color1->SetBinContent(b, y);
		if (x >= ratio_cut2_min && x < ratio_cut2_max) hQRatio_Color2->SetBinContent(b, y);
	}
	hQRatio_Color1->SetFillColorAlpha(kBlue, 0.25);  hQRatio_Color1->SetLineColor(kBlue);
	hQRatio_Color2->SetFillColorAlpha(kRed, 0.25);   hQRatio_Color2->SetLineColor(kRed);

	hQ0_Peak1->SetFillColorAlpha(kBlue, 0.25);   hQ0_Peak1->SetLineColor(kBlue);
	hQ0_Peak2->SetFillColorAlpha(kRed, 0.25);    hQ0_Peak2->SetLineColor(kRed);
	hQ1_Peak1->SetFillColorAlpha(kBlue, 0.25);   hQ1_Peak1->SetLineColor(kBlue);
	hQ1_Peak2->SetFillColorAlpha(kRed, 0.25);    hQ1_Peak2->SetLineColor(kRed);
	hTotQ_Peak1->SetFillColorAlpha(kBlue, 0.25);  hTotQ_Peak1->SetLineColor(kBlue);
	hTotQ_Peak2->SetFillColorAlpha(kRed, 0.25);   hTotQ_Peak2->SetLineColor(kRed);

	TString outPdfName = Form("/scratch/junkyo/SampleFiles/Results_Step2/DoubleGauss_Separated_Run%s.pdf", run_str);
	TCanvas *cMain = new TCanvas("cMain", "cMain", 1600, 1200);
	cMain->Divide(2, 2);

	cMain->cd(1); //gPad->SetGridx(); gPad->SetGridy();
	hQRatio->SetLineColor(kBlack); hQRatio->SetLineWidth(2); hQRatio->Draw("HIST");
	hQRatio_Color1->Draw("SAME HIST"); hQRatio_Color2->Draw("SAME HIST");
	f_double->SetLineColor(kGreen+2); f_double->SetLineWidth(3);
// f_double->Draw("SAME");

	TF1 *f_comp1 = new TF1("f_comp1", "gaus", 0, 3);
	f_comp1->SetParameters(f_double->GetParameter(0), m1, s1);
	f_comp1->SetLineColor(kBlue+2); f_comp1->SetLineStyle(2);
// f_comp1->Draw("SAME");

	TF1 *f_comp2 = new TF1("f_comp2", "gaus", 0, 3);
	f_comp2->SetParameters(f_double->GetParameter(3), m2, s2);
	f_comp2->SetLineColor(kRed+2); f_comp2->SetLineStyle(2);
// f_comp2->Draw("SAME");

	double bin_width = hQRatio->GetBinWidth(1);
	double area1 = std::sqrt(2 * M_PI) * f_double->GetParameter(0) * s1 / bin_width;
	double area2 = std::sqrt(2 * M_PI) * f_double->GetParameter(3) * s2 / bin_width;

	TLegend *leg1 = new TLegend(0.48, 0.60, 0.89, 0.89);
	leg1->SetBorderSize(0); leg1->SetFillStyle(0); leg1->SetTextFont(132);
	leg1->AddEntry(hQRatio, "Data", "l");
	leg1->AddEntry(f_double, "Total Fit", "l");
	leg1->AddEntry(hQRatio_Color1, Form("Area 1 (Rate: %.1f Hz)", area1), "f");
	leg1->AddEntry(hQRatio_Color2, Form("Area 2 (Rate: %.1f Hz)", area2), "f");
	leg1->Draw();

	int panels[] = {2, 3, 4};
	TH1D* total_hists[] = {hQ0_All, hQ1_All, hTotQ_All};
	TH1D* p1_hists[] = {hQ0_Peak1, hQ1_Peak1, hTotQ_Peak1};
	TH1D* p2_hists[] = {hQ0_Peak2, hQ1_Peak2, hTotQ_Peak2};
	TString titles[] = {"Ch0 Qsum", "Ch1 Qsum", "Total Qsum"};

	for(int p=0; p<3; ++p) {
		cMain->cd(panels[p]); //gPad->SetGridx(); gPad->SetGridy();
		total_hists[p]->SetLineColor(kBlack); total_hists[p]->SetLineWidth(2);
		//p1_hists[p]->GetXaxis()->SetRangeUser(0,1500);
		//p2_hists[p]->GetXaxis()->SetRangeUser(0,1500);
		total_hists[p]->GetXaxis()->SetRangeUser(0,3000);

		total_hists[p]->Draw("HIST");
		p1_hists[p]->Draw("SAME HIST");
		p2_hists[p]->Draw("SAME HIST");
		total_hists[p]->Draw("SAME HIST"); 

		TLegend *legQ = new TLegend(0.55, 0.70, 0.88, 0.88);
		legQ->SetBorderSize(0); legQ->SetFillStyle(0); legQ->SetTextFont(132);
		legQ->AddEntry(total_hists[p], "Data", "l");
		legQ->AddEntry(p1_hists[p], "Area 1", "f");
		legQ->AddEntry(p2_hists[p], "Area 2", "f");
		legQ->Draw();
	}

	cMain->SaveAs(outPdfName);
	std::cout << "[OUTPUT] Unfolding complete. Double Gaussian PDF report saved to: " << outPdfName << std::endl;
	fClean->Close();
}

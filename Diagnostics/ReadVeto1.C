#include "../Essential/PathCondition.h"
#include "../analysis/src/HelperFunctions.cc"
void DoLandauFit(TH1D* h, double rangeMin, double rangeMax) {/*{{{*/
	if (!h || h->GetEntries() < 50) return; 

	int maxBin = h->GetMaximumBin();
	double peakX = h->GetBinCenter(maxBin);
	double peakY = h->GetBinContent(maxBin);

	TF1* lanFit = new TF1(Form("lanFit_%s", h->GetName()), "landau", peakX * 0.5, peakX * 5.0);
	//TF1* lanFit = new TF1(Form("lanFit_%s", h->GetName()), "landau", peakX * 0.5, rangeMax);
	lanFit->SetParameters(peakY, peakX, peakX * 0.1);
	lanFit->SetLineColor(kRed);
	lanFit->SetLineWidth(2);

	h->Fit(lanFit, "RQ");

	double mpv = lanFit->GetParameter(1);
	double mpvErr = lanFit->GetParError(1);
	double sigma = lanFit->GetParameter(2);

	TLatex l;
	l.SetNDC();     
	l.SetTextFont(132);
	l.SetTextSize(0.060);
	l.SetTextColor(kRed);

	l.DrawLatex(0.45, 0.65, Form("MPV: %.1f #pm %.1f", mpv, mpvErr));
	//l.DrawLatex(0.55, 0.76, Form("#sigma: %.1f", sigma));
}/*}}}*/

void DoExpoFit(TH1D* h, double rangeMin, double rangeMax) {
	if (!h || h->GetEntries() < 50) return; 

	int maxBin = h->GetMaximumBin();
	double peakX = h->GetBinCenter(maxBin);
	double peakY = h->GetBinContent(maxBin);

	TF1* expFit = new TF1(Form("expFit_%s", h->GetName()), "expo", 50, rangeMax);
	expFit->SetLineColor(kRed);
	expFit->SetLineWidth(2);

	h->Fit(expFit, "RQ");
}

void ReadVeto1(int run) {
	TString run_str; run_str.Form("%06d", run);
	TFile *file = TFile::Open(Form(SAMPLE_DIR "VETO_Step1/VETO_analysis_run_%s.root", run_str.Data()));
	if (!file || file->IsZombie()) {
		std::cout << "Error: cannot open file for Run " << run << std::endl;
		return;
	}

	gSystem->Exec("mkdir -p ./image");
	gSystem->Exec("mkdir -p ./report"); 

	TString pdf_name = Form(SAMPLE_DIR "Result_VETO1/Veto_Analysis_Report_Run%s.pdf", run_str.Data());

	gStyle->SetLabelFont(132, "XYZ");
	gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetTitleFont(132, "T");

	// 1. DT Panels 0-8
	TCanvas *c_dt_1 = new TCanvas("c_dt_1", "DT Panels 0-8",3000, 3000);
	c_dt_1->Divide(3, 3);
	for (int i = 0; i < 9; ++i) {
		c_dt_1->cd(i + 1);
		gPad->SetLogy();
		TH1D *h = nullptr;
		file->GetObject(Form("h_veto_dt_panel_%d", i), h);
		if (h) {
			h->SetLineColor(kBlack);
			h->Draw("HIST");
		}
	}
//	c_dt_1->SaveAs(Form("./image/dt_panels_Atype_0_8_Run%s.png", run_str.Data()));
	c_dt_1->Print(pdf_name + "(", "pdf"); 

	// 2. DT Panels 9-14
	TCanvas *c_dt_2 = new TCanvas("c_dt_2", "DT Panels 9-14", 3000, 1400);
	c_dt_2->Divide(3, 2);
	for (int i = 9; i < 15; ++i) {
		c_dt_2->cd(i - 8);
		gPad->SetLogy();
		TH1D *h = nullptr;
		file->GetObject(Form("h_veto_dt_panel_%d", i), h);
		if (h) {
			h->SetLineColor(kBlack);
			h->Draw("HIST");
		}
	}
	c_dt_2->Print(pdf_name, "pdf"); 

	// 3. SADC Panels 0-8
	TCanvas *c_sp_1 = new TCanvas("c_sp_1", "SADC Panels 0-8", 3000, 3000);
	c_sp_1->Divide(3, 3);
	for (int i = 0; i < 9; ++i) {
		c_sp_1->cd(i + 1);
		gPad->SetLogy();
		TH1D *h = (TH1D*)file->Get(Form("h_sadc_panel_%d", i));
		if (h) {
			h->SetLineColor(kBlue);
			h->Draw("HIST");
			DoLandauFit(h, 100, 4000);
		}
	}
//	c_sp_1->SaveAs(Form("./image/sadc_panels_Atype_0_8_Run%s.png", run_str.Data()));
	c_sp_1->Print(pdf_name, "pdf");

	// 4. SADC Panels 9-14
	TCanvas *c_sp_2 = new TCanvas("c_sp_2", "SADC Panels 9-14", 2400,1600);
	c_sp_2->Divide(3, 2);
	for (int i = 9; i < 15; ++i) {
		c_sp_2->cd(i - 8);
		gPad->SetLogy();
		TH1D *h = (TH1D*)file->Get(Form("h_sadc_panel_%d", i));
		if (h) {
			h->SetLineColor(kBlue);
			h->Draw("HIST");
			DoLandauFit(h, 100, 4000);
		}
	}
	c_sp_2->Print(pdf_name, "pdf");

	// 5. SADC PMTs 0-17
	TCanvas *c_pmt_1 = new TCanvas("c_pmt_1", "SADC PMTs 0-17", 3000, 1800);
	c_pmt_1->Divide(6, 3);
	for (int i = 0; i < 18; ++i) {
		c_pmt_1->cd(i + 1);
		gPad->SetLogy();
		TH1D *h = (TH1D*)file->Get(Form("h_sadc_pmt_%d", i));
		if (h) {
			h->SetLineColor(kGreen+2);
			h->Draw("HIST");
			DoLandauFit(h, 100, 4000);
		}
	}
//	c_pmt_1->SaveAs(Form("./image/sadc_pmts_Atype_0_17_Run%s.png", run_str.Data()));
	c_pmt_1->Print(pdf_name, "pdf");

	// 6. SADC PMTs 18-29
	TCanvas *c_pmt_2 = new TCanvas("c_pmt_2", "SADC PMTs 18-29", 2400, 1800);
	c_pmt_2->Divide(4, 3);
	for (int i = 18; i < 30; ++i) {
		c_pmt_2->cd(i - 17);
		gPad->SetLogy();
		TH1D *h = (TH1D*)file->Get(Form("h_sadc_pmt_%d", i));
		if (h) {
			h->SetLineColor(kGreen+2);
			h->Draw("HIST");
			DoLandauFit(h, 100, 4000);
		}
	}
	c_pmt_2->Print(pdf_name, "pdf");

	// 7. Misc Graphs
	TCanvas *c_etc = new TCanvas("c_etc", "Misc", 3000, 1500);
	c_etc->Divide(3, 1);
	c_etc->cd(1); gPad->SetLogy();
	TH1D *h_dt_all = (TH1D*)file->Get("h_veto_dt_all");
	if (h_dt_all) h_dt_all->Draw("HIST");

	c_etc->cd(2); gPad->SetLogy();
	TH1D *h_sadc_all = (TH1D*)file->Get("h_sadc_all");
	if (h_sadc_all) h_sadc_all->Draw("HIST");

	c_etc->cd(3); gPad->SetLogy();
	TH1D *h_mult_all = (TH1D*)file->Get("h_veto_mult_all");
	if (h_mult_all) h_mult_all->Draw("HIST");
//	c_etc->SaveAs(Form("./image/misc_Run%s.png", run_str.Data()));
	c_etc->Print(pdf_name, "pdf");

	// 8. Complete Dropout Analysis
	TCanvas *c_missing_all = new TCanvas("c_missing_all", "Complete Dropout Analysis", 2400, 2000);
	c_missing_all->Divide(2, 2);
	c_missing_all->cd(1);
	TH2D *h_dropout_map = (TH2D*)file->Get("h_pmt_dropout_map");
	if (h_dropout_map) {
		gStyle->SetOptStat("eou");
		h_dropout_map->Draw("COLZ TEXT");
	}
	c_missing_all->cd(2);
	TH2D *h_dropout_cause = (TH2D*)file->Get("h_pmt_dropout_cause");
	if (h_dropout_cause) h_dropout_cause->Draw("COLZ TEXT");

	c_missing_all->cd(3);
	TH1D *h_dropout_total = (TH1D*)file->Get("h_pmt_dropout_total");
	if (h_dropout_total) h_dropout_total->Draw("HIST");
//	c_missing_all->SaveAs(Form("./image/Total_Dropout_Analysis_Run%s.png", run_str.Data()));
	c_missing_all->Print(pdf_name, "pdf");

	// 9. PMT dT 0-17
	TCanvas *c_pmt_dt_all = new TCanvas("c_pmt_dt_all", "PMT dT 0-17", 3000, 1800);
	c_pmt_dt_all->Divide(6, 3);
	for (int i = 0; i < 18; ++i) {
		c_pmt_dt_all->cd(i + 1);
		TH1D *h_dt = (TH1D*)file->Get(Form("h_pmt_dt_%d", i));
		if (h_dt) {
			h_dt->SetLineColor(kAzure+1);
			h_dt->Draw("HIST");
		}
	}
//	c_pmt_dt_all->SaveAs(Form("./image/pmt_dt_0_17_Run%s.png", run_str.Data()));
	c_pmt_dt_all->Print(pdf_name, "pdf");

	// 10. Multiplicity Check
	TCanvas *c10 = new TCanvas("c10", "Recorded Multiplicity Check", 800, 600);
	gPad->SetLogy();
	TH1D *h_mult_check = (TH1D*)file->Get("h_recorded_multiplicity");
	if (h_mult_check) {
		h_mult_check->SetXTitle("Multiplicity");
		h_mult_check->SetLineColor(kBlack);
		h_mult_check->Draw("HIST");
	}
//	c10->SaveAs(Form("./image/Multiplicity_Check_Run%s.png", run_str.Data()));
	c10->Print(pdf_name, "pdf");

	// 11. All PMT Energy at Sbit=0
	TCanvas *c11 = new TCanvas("c11", "All PMT Energy at Sbit=0", 2500, 1500);
	c11->Divide(6, 3);
	for (int i = 0; i < 18; ++i) {
		c11->cd(i + 1);
		gPad->SetLogy();
		TH1D *h_s0 = (TH1D*)file->Get(Form("h_sadc_at_sbit0_pmt_%d", i));
		if (h_s0) {
			h_s0->SetXTitle("SADC [counts]");
			h_s0->SetLineColor(kBlue);
			h_s0->Draw("HIST");
			DoLandauFit(h_s0, 100, 4000);
		}
	}
//	c11->SaveAs(Form("./image/All_PMT_Energy_Sbit0_Run%s.png", run_str.Data()));
	c11->Print(pdf_name, "pdf");

	// 12. Energy Stack by Multiplicity
	TCanvas *c11_stack = new TCanvas("c11_stack", "Energy Stack by Multiplicity", 2500, 1500);
	c11_stack->Divide(6, 3);
	for (int i = 0; i < 18; ++i) {
		c11_stack->cd(i + 1);
		TH2D *h2 = (TH2D*)file->Get(Form("h_sadc_at_sbit0_2D_pmt_%d", i));
		if (!h2) continue;
		gStyle->SetOptStat("eou");
		THStack *hs = new THStack(Form("hs_%d", i), h2->GetTitle());
		TLegend *leg = new TLegend(0.5, 0.1, 0.9, 0.5);

		int colors[] = {kRed, kBlue, kGreen, kOrange, kMagenta, kCyan, kYellow, kGray};
		int colorIdx = 0;

		for (int m = 17; m >= 0; --m) {
			TH1D *h_proj = h2->ProjectionX(Form("proj_%d_%d", i, m), m+1, m+1);
			if (h_proj->GetEntries() > 0) {
				hs->Add(h_proj);
				leg->AddEntry(h_proj, Form("Sbit=%d", m), "f");
				colorIdx++;
			}
		}
		hs->Draw("PLC PMC HIST"); 
		leg->Draw();
	}
//	c11_stack->SaveAs(Form("./image/All_PMT_Energy_Sbit0_2D_Run%s.png", run_str.Data()));
	c11_stack->Print(pdf_name, "pdf");

	// 13. All PMT Timing at Sbit=0
	TCanvas *c12 = new TCanvas("c12", "All PMT Timing at Sbit=0", 2500, 1500);
	c12->Divide(6, 3);
	for (int i = 0; i < 18; ++i) {
		c12->cd(i + 1);
		TH1D *ht = (TH1D*)file->Get(Form("h_speaktime_at_sbit0_pmt_%d", i));
		if (ht) {
			ht->SetXTitle("SpeakTime [counts]");
			ht->SetLineColor(kRed);
			ht->Draw("HIST");
		}
	}
//	c12->SaveAs(Form("./image/All_PMT_Timing_Sbit0_Run%s.png", run_str.Data()));
	c12->Print(pdf_name + ")", "pdf"); 

	std::cout << "[SUCCESS] Unified PDF report generated: " << pdf_name << std::endl;
	file->Close();
}

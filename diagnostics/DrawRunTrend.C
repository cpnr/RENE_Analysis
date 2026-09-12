#include "../analysis/src/Format.cc"



void simplestyle(TGraphErrors *g) {
	if(!g) return;
	g->GetXaxis()->SetLabelSize(0.05);
	g->GetXaxis()->SetTitleSize(0.05);
	g->GetYaxis()->SetLabelSize(0.05);
	g->GetYaxis()->SetTitleSize(0.05);
}

void DrawRunTrend() {

	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.05);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.05, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gErrorIgnoreLevel = kError;
	gStyle->SetFrameLineWidth(1);

	std::vector<int> run_list; 
	for(int i = 3871; i <= 3872; i++) run_list.push_back(i);

	std::vector<double> v_sub_time;       
	std::vector<double> v_sub_total_rate; 
	std::vector<double> v_sub_cut_rate;   
	std::vector<double> v_zero;

	std::vector<double> v_run_number;
	std::vector<double> v_run_livetime;
	std::vector<double> v_run_total_rate;
	std::vector<double> v_run_cut_rate;

	std::vector<double> v_boundary_lines;
	std::vector<std::pair<double, int>> v_run_labels;

	double cumulative_time = 0; 

	std::cout << "  Run-Subrun  |  Duration [s]  |  Total Events  |  Total Rate [Hz] |  Cut Events    |  Cut Rate [Hz]  " << std::endl;

	for (int run : run_list) {
		char run_str[100]; sprintf(run_str, "%06d", run);
		TString fileName = Form("/scratch/junkyo/SampleFiles/Results_Step2/Result_Run%s.root", run_str);

		TFile* f = TFile::Open(fileName);
		if (!f || f->IsZombie()) {
			std::cout <<" [!] No File, Pass!" << std::endl;
			continue;
		}

		TTree* subTree = (TTree*)f->Get("T_Subrun");
		if (!subTree) { f->Close(); continue; }

		Int_t subrun_id;
		Double_t duration;
		Double_t cut_rate; 
		Long64_t n_events; 
		Long64_t n_raw_events; 
		Double_t rate; 

		subTree->SetBranchAddress("subrun_id", &subrun_id);
		subTree->SetBranchAddress("duration", &duration);
		subTree->SetBranchAddress("rate", &cut_rate);
		subTree->SetBranchAddress("n_events", &n_events);
		subTree->SetBranchAddress("raw_rate", &rate);
		subTree->SetBranchAddress("n_raw_events", &n_raw_events);

		double run_total_livetime = 0;
		double run_total_cut_events = 0;

		double run_start_x = cumulative_time;

		std::cout << "---------------------------------------------------------------------------------------------------------" << std::endl;
		for (int i = 0; i < subTree->GetEntries(); ++i) {
			subTree->GetEntry(i);
			if (duration <= 0) continue;
			//v_sub_time.push_back(map_run_to_coin[run]);
			v_sub_time.push_back(cumulative_time + (duration / 2.0));
			v_sub_cut_rate.push_back(cut_rate);

			v_sub_total_rate.push_back(cut_rate * 1.01);
			v_zero.push_back(0);

			std::cout << Form("   %06d-%02d  |   %10.2f   |   %10lld   |   %12.2f   |   %10lld   |   %12.2f ", 
					run, subrun_id, duration, n_raw_events, rate, n_events, cut_rate) << std::endl;

			run_total_livetime += duration;
			run_total_cut_events += n_events;
			cumulative_time += duration; 
		}

		TString fileCleanName = Form("/scratch/junkyo/SampleFiles/Step2/step2_Run%s_veto150.root", run_str);
		TFile* fCleanOriginal = TFile::Open(fileCleanName);
		long long run_total_raw_events = 0;

		if (fCleanOriginal && !fCleanOriginal->IsZombie()) {
			TTree* tCleanRaw = (TTree*)fCleanOriginal->Get("T_Event");
			if (tCleanRaw) run_total_raw_events = tCleanRaw->GetEntries(); 
			fCleanOriginal->Close();
		}

		double run_avg_total_rate = (run_total_livetime > 0) ? (double)run_total_raw_events / run_total_livetime : 0;
		double run_avg_cut_rate   = (run_total_livetime > 0) ? (double)run_total_cut_events / run_total_livetime : 0;

		v_run_number.push_back(run);
		/*if (map_run_to_coin.count(run)) {
			v_run_number.push_back(map_run_to_coin[run]); 
		} else {
			continue; 
		}*/
		v_run_livetime.push_back(run_total_livetime);
		v_run_total_rate.push_back(run_avg_total_rate);
		v_run_cut_rate.push_back(run_avg_cut_rate);

		v_boundary_lines.push_back(cumulative_time);
		v_run_labels.push_back(std::make_pair(run_start_x + 10.0, run)); 

		f->Close();
	}


	std::cout << "  Run Number  |  Total LiveTime [s]  |  Total Raw Events  |  Total Raw Rate [Hz]  |  Cut Event Rate [Hz] " << std::endl;
	std::cout << "---------------------------------------------------------------------------------------------------------" << std::endl;
	for(size_t r=0; r<v_run_number.size(); ++r) {
		long long tot_evts = (v_run_total_rate[r] * v_run_livetime[r]);
		std::cout << Form("   Run %06d  |     %12.2f   |     %12lld   |     %17.2f   |     %17.2f", 
				(int)v_run_number[r], v_run_livetime[r], tot_evts, v_run_total_rate[r], v_run_cut_rate[r]) << std::endl;
	}

	if (!v_sub_time.empty()) {
		TCanvas* cStability = new TCanvas("cStability", "DAQ Stability Long-Term Trend", 1600, 1000);
		cStability->Divide(1, 2); 

		cStability->cd(1);
		 gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.15); gPad->SetTicky();

		TGraphErrors* grSubCut = new TGraphErrors(v_sub_time.size(), &v_sub_time[0], &v_sub_cut_rate[0], &v_zero[0], &v_zero[0]);
		Egraph_label_format(grSubCut); simplestyle(grSubCut);
		grSubCut->SetTitle("Subrun Event Rate;Accumulated Live Time [sec];Event Rate [Hz]");
		grSubCut->SetMarkerStyle(21); grSubCut->SetMarkerSize(0.9);
		grSubCut->SetMarkerColor(kRed+1); grSubCut->SetLineColor(kRed+1); grSubCut->SetLineWidth(2);
		grSubCut->Draw("AP");

		gPad->Update(); 
		double yMax = gPad->GetUymax(); 
		double yMin = gPad->GetUymin(); 

		for (double x_line : v_boundary_lines) {
			if (x_line >= cumulative_time) continue; 

			TLine* line = new TLine(x_line, yMin, x_line, yMax);
			line->SetLineColor(kGray+2); 
			line->SetLineStyle(2);        
			line->SetLineWidth(1);
			line->Draw("SAME");           
		}

		TLatex* lat = new TLatex();
		lat->SetTextFont(132); lat->SetTextSize(0.045); lat->SetTextColor(kRed+2);
		for (auto const& label : v_run_labels) {
			double x_pos = label.first;
			int run_num  = label.second;
		//	lat->DrawLatex(x_pos, yMin + (yMax - yMin) * 0.8, Form("Run %d", run_num));
		}

		cStability->cd(2);
		gPad->SetGridx(); gPad->SetGridy(); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.15); gPad->SetTicky();

		TGraphErrors* grRunTotal = new TGraphErrors(v_run_number.size(), &v_run_number[0], &v_run_total_rate[0], &v_zero[0], &v_zero[0]);
		TGraphErrors* grRunCut   = new TGraphErrors(v_run_number.size(), &v_run_number[0], &v_run_cut_rate[0], &v_zero[0], &v_zero[0]);
		Egraph_label_format(grRunCut); Egraph_label_format(grRunTotal); simplestyle(grRunCut); simplestyle(grRunTotal);

		//grRunTotal->SetTitle("Coincidence Scan;Coincidence Window [ns];Event Rate [Hz]");
		grRunTotal->SetTitle("Main Run;Run;Event Rate [Hz]");
		grRunTotal->SetMarkerStyle(20); grRunTotal->SetMarkerSize(1.2);
		grRunTotal->SetMarkerColor(kRed); grRunTotal->SetLineColor(kRed); grRunTotal->SetLineWidth(2);

		//grRunTotal->GetXaxis()->SetNdivisions(505);
		grRunTotal->Draw("AP");

		grRunCut->SetMarkerStyle(kOpenTriangleDown); grRunCut->SetMarkerSize(1.2);
		grRunCut->SetMarkerColor(kBlue+1); grRunCut->SetLineColor(kBlue+1); grRunCut->SetLineWidth(2);
		grRunCut->Draw("P SAME");

		TLegend* leg = new TLegend(0.65, 0.2, 0.88, 0.45);
		leg->SetBorderSize(3); leg->SetTextFont(132);
		leg->AddEntry(grRunTotal, "Rate (Raw)", "p");
		leg->AddEntry(grRunCut, "Rate (Cut)", "p");
		leg->Draw();

		cStability->Print("/scratch/junkyo/SampleFiles/Results_Step2/LongTerm_Run_Stability_Trend.png");
	}

}

#include "../Essential/PathCondition.h"
#include "../Essential/Format.cc"
#include <numeric>
#include <iostream>

enum GroupType { kMain, kEnv }; 

struct ConfigRow {/*{{{*/
	bool enable;            
	GroupType type;         
	std::string name;       
	std::string sourceKey;  
	std::map<double, std::vector<int>>* runs; 
	int color;              
	int marker;             
	std::string suffix;     
};/*}}}*/
struct PlotCollection {/*{{{*/
	TGraphErrors* gr_avg_A;
	TGraphErrors* gr_avg_B;
	TGraphErrors* gr_avg_TOT;
	TGraphErrors* gr_avg_DIFF;
	ConfigRow config;
};/*}}}*/
void SetupFrameStyle(TH2F* frame) {/*{{{*/
	if (!frame) return;

	frame->GetXaxis()->SetLabelFont(132);
	frame->GetYaxis()->SetLabelFont(132);
	frame->GetXaxis()->SetTitleFont(132);
	frame->GetYaxis()->SetTitleFont(132);

	float labelSize = 0.05;
	float titleSize = 0.06;

	frame->GetXaxis()->SetLabelSize(labelSize);
	frame->GetYaxis()->SetLabelSize(labelSize);
	frame->GetXaxis()->SetTitleSize(titleSize);
	frame->GetYaxis()->SetTitleSize(titleSize);

	frame->GetXaxis()->CenterTitle(true);
	frame->GetYaxis()->CenterTitle(true);

	frame->GetYaxis()->SetTitleOffset(1.1);
	frame->GetXaxis()->SetTitleOffset(1.0); 
}/*}}}*/
void SetupGraphStyle(TGraphErrors* gr, int color, int style, float size = 1.2) {/*{{{*/
	if (!gr) return;
	gr->SetMarkerColor(color);
	gr->SetLineColor(color);
	gr->SetMarkerStyle(style);
	gr->SetMarkerSize(size);
	gr->SetLineWidth(2);

	gr->GetXaxis()->SetLabelFont(132);
	gr->GetYaxis()->SetLabelFont(132);
	gr->GetXaxis()->SetLabelSize(0.05); 
	gr->GetYaxis()->SetLabelSize(0.05);
}/*}}}*/
void SetupLegendStyle(TLegend *leg, int font = 132, double size = 0.03, int border = 3, int fill = 0) {/*{{{*/
	if (!leg) return;
	leg->SetTextFont(font);
	leg->SetTextSize(size); 
	leg->SetBorderSize(border);
}/*}}}*/
void DrawStabilityBand(TGraphErrors* g) {/*{{{*/
	if (!g || g->GetN() == 0) return;

	gPad->Update();
	double ymin = gPad->GetUymin();
	double ymax = gPad->GetUymax();

	double sumX = 0;
	std::vector<double> vals;
	for(int i=0; i<g->GetN(); ++i) {
		double x, y;
		g->GetPoint(i, x, y);
		sumX += x;
		vals.push_back(x);
	}
	double mean = sumX / g->GetN();
	
	double sq_sum = 0;
	for(double v : vals) sq_sum += (v - mean) * (v - mean);
	double sigma = std::sqrt(sq_sum / vals.size());

	// error band 
	TBox *band = new TBox(mean - sigma, ymin, mean + sigma, ymax);
	band->SetFillColorAlpha(kGray, 0.5); 
	band->SetLineWidth(0);
	band->Draw();

	// mean line  
	TLine *line = new TLine(mean, ymin, mean, ymax);
	line->SetLineColor(kRed);
	line->SetLineStyle(7); 
	line->SetLineWidth(2);
	line->Draw();

	printf("[STABILITY] Band drawn | Mean: %.2f (Red Line), Sigma: %.2f (Gray Band)\n", mean, sigma);
}/*}}}*/

void PrintSummaryTable(const std::vector<PlotCollection>& results) {
    for (const auto& r : results) {
        if (r.gr_avg_TOT->GetN() == 0) continue;

        printf("\n==================================================================================================================================\n");
        printf(" [SUMMARY TABLE] Source: %-10s | Key: %-10s\n", r.config.name.c_str(), r.config.sourceKey.c_str());
        printf("----------------------------------------------------------------------------------------------------------------------------------\n");
        printf("%10s | %18s | %18s | %18s | %18s\n", "Z-Pos[mm]", "Mean Q_A +/- Err", "Mean Q_B +/- Err", "Total Q +/- Err", "Diff [%] +/- Err");
        printf("----------------------------------------------------------------------------------------------------------------------------------\n");

        std::vector<double> all_qa, all_qb, all_q, all_diff;
        int nPoints = r.gr_avg_TOT->GetN();

        for (int i = 0; i < nPoints; ++i) {
            double z, qa, qb, qtot, diff, dummy;
            double eqa, eqb, eqtot, ediff;

            r.gr_avg_A->GetPoint(i, qa, z);
            r.gr_avg_B->GetPoint(i, qb, dummy);
            r.gr_avg_TOT->GetPoint(i, qtot, dummy);
            r.gr_avg_DIFF->GetPoint(i, diff, dummy);

            eqa = r.gr_avg_A->GetErrorX(i);
            eqb = r.gr_avg_B->GetErrorX(i);
            eqtot = r.gr_avg_TOT->GetErrorX(i);
            ediff = r.gr_avg_DIFF->GetErrorX(i);

            printf("%10.0f | %8.2f +/- %5.2f | %8.2f +/- %5.2f | %8.2f +/- %5.2f | %8.2f +/- %5.2f\n", 
                   z, qa, eqa, qb, eqb, qtot, eqtot, diff, ediff);

            all_qa.push_back(qa);
            all_qb.push_back(qb);
            all_q.push_back(qtot);
            all_diff.push_back(diff);
        }

        auto calc_stats = [](const std::vector<double>& v) {
            if(v.empty()) return std::make_tuple(0.0, 0.0, 0.0, 0.0);
            double min = *std::min_element(v.begin(), v.end());
            double max = *std::max_element(v.begin(), v.end());
            double sum = std::accumulate(v.begin(), v.end(), 0.0);
            double mean = sum / v.size();
            double sq_sum = 0;
            for(double x : v) sq_sum += (x - mean) * (x - mean);
            double sigma = std::sqrt(sq_sum / v.size());
            return std::make_tuple(min, max, mean, sigma);
        };

        auto [qaMin, qaMax, qaMean, qaSig] = calc_stats(all_qa);
        auto [qbMin, qbMax, qbMean, qbSig] = calc_stats(all_qb);
        auto [qMin, qMax, qMean, qSig] = calc_stats(all_q);
        auto [dMin, dMax, dMean, dSig] = calc_stats(all_diff);

        printf("----------------------------------------------------------------------------------------------------------------------------------\n");
        printf("%10s | %18.2f | %18.2f | %18.2f | %18.2f\n", "MIN", qaMin, qbMin, qMin, dMin);
        printf("%10s | %18.2f | %18.2f | %18.2f | %18.2f\n", "MAX", qaMax, qbMax, qMax, dMax);
        printf("%10s | %18.2f | %18.2f | %18.2f | %18.2f\n", "MEAN", qaMean, qbMean, qMean, dMean);
        printf("%10s | %18.2f | %18.2f | %18.2f | %18.2f\n", "SIGMA(RMS)", qaSig, qbSig, qSig, dSig);
        printf("==================================================================================================================================\n\n");
    }
}

PlotCollection ProcessDataSet(const ConfigRow& config) {/*{{{*/
	const double Z_OFFSET = 0;
	std::map<double, std::vector<double>> vecA, vecB, vecTOT, vecDIFF;
	std::map<double, std::vector<double>> vecA_err, vecB_err, vecTOT_err;

	for (auto const& [position, runs] : *(config.runs)) {
		double current_z = position + Z_OFFSET;
		for (int run : runs) {
			std::string filename = Form("./SampleFiles/Results_Step2/Result_Run%06d.root", run);
			TFile* f = TFile::Open(filename.c_str());
			if (!f || f->IsZombie()) continue;

			TTree* tr = f->Get<TTree>("T_MainRun"); 
			if (!tr) { f->Close(); continue; }

			std::vector<std::string> *vec_names_ch0 = nullptr, *vec_names_ch1 = nullptr, *vec_names_global = nullptr;
			std::vector<double> *vec_m_ch0 = nullptr, *vec_m_ch1 = nullptr, *vec_m_global = nullptr;
			std::vector<double> *vec_e_ch0 = nullptr, *vec_e_ch1 = nullptr, *vec_e_global = nullptr;

			std::vector<double> *vec_sys_ch0 = nullptr, *vec_sys_ch1 = nullptr, *vec_sys_global = nullptr;

			tr->SetBranchAddress("source_names_ch0", &vec_names_ch0);
			tr->SetBranchAddress("mean_ch0", &vec_m_ch0);
			tr->SetBranchAddress("mean_error_ch0", &vec_e_ch0);
			tr->SetBranchAddress("mean_sys_err_ch0", &vec_sys_ch0); 

			tr->SetBranchAddress("source_names_ch1", &vec_names_ch1);
			tr->SetBranchAddress("mean_ch1", &vec_m_ch1);
			tr->SetBranchAddress("mean_error_ch1", &vec_e_ch1);
			tr->SetBranchAddress("mean_sys_err_ch1", &vec_sys_ch1); 

			tr->SetBranchAddress("source_names_global", &vec_names_global);
			tr->SetBranchAddress("mean_global", &vec_m_global);
			tr->SetBranchAddress("mean_error_global", &vec_e_global);
			tr->SetBranchAddress("mean_sys_err_global", &vec_sys_global); 

			tr->GetEntry(0);

			auto get_val = [&](std::vector<std::string>* names, std::vector<double>* vals, double& out) {
				if(!names || !vals) return false;
				for(size_t i=0; i<names->size(); ++i) {
					if(names->at(i) == config.sourceKey) { out = vals->at(i); return true; }
				}
				return false;
			};
			auto get_err = [&](std::vector<std::string>* names, std::vector<double>* errs, double& out) {
				if(!names || !errs) return false;
				for(size_t i=0; i<names->size(); ++i) {
					if(names->at(i) == config.sourceKey) { out = errs->at(i); return true; }
				}
				return false;
			};

			double v_ch0=0, v_ch1=0, v_tot=0;
			double e_stat_ch0=0, e_stat_ch1=0, e_stat_tot=0;
			double e_sys_ch0=0, e_sys_ch1=0, e_sys_tot=0; 

			if (get_val(vec_names_ch0, vec_m_ch0, v_ch0) && get_val(vec_names_ch1, vec_m_ch1, v_ch1)) {
				get_val(vec_names_global, vec_m_global, v_tot);

				get_err(vec_names_ch0, vec_e_ch0, e_stat_ch0);
				get_err(vec_names_ch1, vec_e_ch1, e_stat_ch1);
				get_err(vec_names_global, vec_e_global, e_stat_tot);


				if (vec_sys_ch0) get_err(vec_names_ch0, vec_sys_ch0, e_sys_ch0);
				if (vec_sys_ch1) get_err(vec_names_ch1, vec_sys_ch1, e_sys_ch1);
				if (vec_sys_global) get_err(vec_names_global, vec_sys_global, e_sys_tot);

				double err_ch0 = std::sqrt(e_stat_ch0 * e_stat_ch0 + e_sys_ch0 * e_sys_ch0);
				double err_ch1 = std::sqrt(e_stat_ch1 * e_stat_ch1 + e_sys_ch1 * e_sys_ch1);
				double err_tot = std::sqrt(e_stat_tot * e_stat_tot + e_sys_tot * e_sys_tot);

				vecA[current_z].push_back(v_ch0);
				vecB[current_z].push_back(v_ch1);
				vecTOT[current_z].push_back(v_tot);

				vecA_err[current_z].push_back(err_ch0); 
				vecB_err[current_z].push_back(err_ch1); 
				vecTOT_err[current_z].push_back(err_tot);

				double diff = (v_ch0 + v_ch1 != 0) ? (v_ch0 - v_ch1)/(v_ch0 + v_ch1)*100.0 : 0.0;
				vecDIFF[current_z].push_back(diff);

		
			} else {
				std::cout << "[Warning] Source '" << config.sourceKey << "' not found in Run " << run << std::endl;
			}
			f->Close();
		}
	}

	PlotCollection plots;
	plots.config = config;
	plots.gr_avg_A = new TGraphErrors();
	plots.gr_avg_B = new TGraphErrors();
	plots.gr_avg_TOT = new TGraphErrors();
	plots.gr_avg_DIFF = new TGraphErrors();

	for (auto const& [z_pos, values] : vecA) {
		if (values.empty()) continue;
		auto get_stats = [&](const std::vector<double>& v, const std::vector<double>& e_v, double& mean, double& err) {
			double sum = std::accumulate(v.begin(), v.end(), 0.0);
			mean = sum / v.size();
			if (v.size() > 1) { 
				double sq_sum = 0.0;
				for(double val : v) sq_sum += (val - mean) * (val - mean);
				err = std::sqrt(sq_sum / (v.size() - 1)) / std::sqrt(v.size());
			} else { err = e_v.empty() ? 0 : e_v[0]; }
		};

		double mA, mB, mT, mD, eA, eB, eT, eD;
		get_stats(vecA[z_pos], vecA_err[z_pos], mA, eA);
		get_stats(vecB[z_pos], vecB_err[z_pos], mB, eB);
		get_stats(vecTOT[z_pos], vecTOT_err[z_pos], mT, eT);
		get_stats(vecDIFF[z_pos], {}, mD, eD);

		double z_err = 10.0; 

		int n = plots.gr_avg_A->GetN();
		plots.gr_avg_A->SetPoint(n, mA, z_pos); plots.gr_avg_A->SetPointError(n, eA, z_err);
		plots.gr_avg_B->SetPoint(n, mB, z_pos); plots.gr_avg_B->SetPointError(n, eB, z_err);
		plots.gr_avg_TOT->SetPoint(n, mT, z_pos); plots.gr_avg_TOT->SetPointError(n, eT, z_err);
		plots.gr_avg_DIFF->SetPoint(n, mD, z_pos); plots.gr_avg_DIFF->SetPointError(n, eD, z_err);
	}

	SetupGraphStyle(plots.gr_avg_A, config.color, config.marker);
	int marker_B = kOpenCircle; 
	if (config.marker == kFullCircle)      marker_B = kOpenCircle;
	else if (config.marker == kFullSquare) marker_B = kOpenSquare;
	else if (config.marker == kFullTriangleUp) marker_B = kOpenTriangleUp;
	else marker_B = kOpenStar;
	SetupGraphStyle(plots.gr_avg_B, config.color, marker_B);
	SetupGraphStyle(plots.gr_avg_TOT, config.color, config.marker);
	SetupGraphStyle(plots.gr_avg_DIFF, config.color, config.marker);

	return plots;
}/*}}}*/

void DrawGroup(const std::vector<ConfigRow>& configs, const std::string& groupName, /*{{{*/
		double xMin_PMT, double xMax_PMT, double xMin_Tot, double xMax_Tot,
		bool draw_details = true) {

	if (configs.empty()) return;
	std::vector<PlotCollection> results;
	for(const auto& cfg : configs) results.push_back(ProcessDataSet(cfg));
	PrintSummaryTable(results);

	TString saveDir = SAMPLE_DIR "Results_Step2/";
	gSystem->mkdir(saveDir, kTRUE);

	TBox *legBand = new TBox(); legBand->SetFillColorAlpha(kGray, 0.2);
	TLine *legLine = new TLine(); legLine->SetLineColor(kRed); legLine->SetLineStyle(7); legLine->SetLineWidth(2);

	if (draw_details) {
		TCanvas* c1 = new TCanvas(Form("c1_%s", groupName.c_str()), Form("%s: PMTs & Diff", groupName.c_str()), 1000, 1200);
		c1->Divide(1, 2);

		// Pad 1: Each PMT
		c1->cd(1); gPad->SetGrid(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.12); 
		TH2F* fUp = new TH2F(Form("fUp_%s", groupName.c_str()), Form("%s - Each PMT;NPE;Z-position [mm]", groupName.c_str()), 100, xMin_PMT, xMax_PMT, 16, -400, 300);
		fUp->SetStats(0); SetupFrameStyle(fUp); fUp->Draw();
		gPad->Update();

		auto leg1 = new TLegend(0.60, 0.65, 0.85, 0.88); SetupLegendStyle(leg1); 
		for(auto& r : results) {
			if(r.gr_avg_A->GetN() == 0) continue;
			DrawStabilityBand(r.gr_avg_A);
			DrawStabilityBand(r.gr_avg_B); 
			r.gr_avg_A->Draw("P SAME"); r.gr_avg_B->Draw("P SAME");
			leg1->AddEntry(r.gr_avg_A, Form("PMT A - %s", r.config.name.c_str()), "p");
			leg1->AddEntry(r.gr_avg_B, Form("PMT B - %s", r.config.name.c_str()), "p");
		}
		leg1->AddEntry(legBand, "Error (#pm1#sigma)", "f");
		leg1->AddEntry(legLine, "Mean", "l");
		leg1->Draw();

		// Pad 2: Difference
		c1->cd(2); gPad->SetGrid(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.12);
		TH2F* fDown = new TH2F(Form("fDown_%s", groupName.c_str()), "(NPE_{A}-NPE_{B})/(NPE_{A}+NPE_{B}) [%];Difference [%];Z-position [mm]", 25, -25, -15, 16, -400, 300); 
		fDown->SetStats(0); SetupFrameStyle(fDown); fDown->Draw();
		gPad->Update();

		auto legDiff = new TLegend(0.60, 0.70, 0.85, 0.88); SetupLegendStyle(legDiff);
		for(auto& r : results) {
			if(r.gr_avg_DIFF->GetN() == 0) continue;
			DrawStabilityBand(r.gr_avg_DIFF);
			r.gr_avg_DIFF->Draw("P SAME");
			legDiff->AddEntry(r.gr_avg_DIFF, r.config.name.c_str(), "p");
		}
		legDiff->AddEntry(legBand, "Error (#pm1#sigma)", "f");
		legDiff->AddEntry(legLine, "Mean", "l");
		legDiff->Draw();
		c1->SaveAs(saveDir + Form("%s_Comparison_EachPMT_Diff.png", groupName.c_str()));
	}

	// Canvas 2: Total NPE
	TCanvas* c2 = new TCanvas(Form("c2_%s", groupName.c_str()), Form("%s: Total NPE", groupName.c_str()), 1600, 1200);
	c2->SetGrid(); c2->SetLeftMargin(0.15); c2->SetBottomMargin(0.12);
	TH2F* fTot = new TH2F(Form("fTot_%s", groupName.c_str()), Form("%s - Total NPE;NPE;Z-position [mm]", groupName.c_str()), 100, xMin_Tot, xMax_Tot, 16, -400, 300);
	fTot->SetStats(0); SetupFrameStyle(fTot); fTot->Draw();
	gPad->Update();

	auto legTot = new TLegend(0.65, 0.70, 0.91, 0.88); SetupLegendStyle(legTot, 132, 0.04); 
	for(auto& r : results) {
		if(r.gr_avg_TOT->GetN() == 0) continue;
		DrawStabilityBand(r.gr_avg_TOT);
		r.gr_avg_TOT->Draw("P SAME");
		legTot->AddEntry(r.gr_avg_TOT, r.config.name.c_str(), "p");
	}
	legTot->AddEntry(legBand, "Error (#pm1#sigma)", "f");
	legTot->AddEntry(legLine, "Mean", "l");
	legTot->Draw();
	c2->SaveAs(saveDir + Form("%s_Comparison_Total.png", groupName.c_str()));
}/*}}}*/

void DrawQsumOverlay(const std::vector<ConfigRow>& configs) {/*{{{*/
	if (configs.empty()) return;

	for (const auto& config : configs) {
		TCanvas* cOver = new TCanvas(Form("cOverlay_%s", config.sourceKey.c_str()), 
				Form("Qsum Overlay - %s", config.name.c_str()), 2400, 800);
		cOver->Divide(3, 1);

		double xMin = 0, xMax = 1000;
		if (config.sourceKey == "Cs137") { xMin = 0; xMax = 600; }
		else if (config.sourceKey == "Zn65") { xMin = 0; xMax = 1500; }
		else if (config.sourceKey == "Co60") { xMin = 0; xMax = 2500; }

		TLegend* legs[3];
		int colors[] = {kRed, kBlue, kGreen+2, kMagenta, kOrange+7, kCyan, kBlack, kYellow+2, kRed-6, kOrange-3};
		int colorIdx = 0;

		for (auto const& [position, runs] : *(config.runs)) {
			if (runs.empty()) continue;
			int run = runs[0]; 

			TFile* f = TFile::Open(Form("./SampleFiles/Results_Step2/Result_Run%06d.root", run));
			if (!f || f->IsZombie()) continue;

			TH1D* hists[3];
			hists[0] = (TH1D*)f->Get("Main_Q_ch0");
			hists[1] = (TH1D*)f->Get("Main_Q_ch1");
			hists[2] = (TH1D*)f->Get("hTotQ");

			for (int i = 0; i < 3; ++i) {
				if (!hists[i]) continue;
				cOver->cd(i + 1);
				gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15);
				if (colorIdx == 0) legs[i] = new TLegend(0.55, 0.55, 0.88, 0.88);

				hists[i]->SetDirectory(0); 
				if(hists[i]->GetMaximum() > 0) hists[i]->Scale(1.0 / hists[i]->GetMaximum());

				hists[i]->SetLineColor(colors[colorIdx % 10]);
				hists[i]->SetLineWidth(2);
				hists[i]->SetStats(0);
				hists[i]->GetXaxis()->SetRangeUser(xMin, (i == 2 ? xMax*1.5 : xMax));
				hists[i]->GetYaxis()->SetRangeUser(0, 1.2);
				hists[i]->GetXaxis()->SetLabelSize(0.05); 
				hists[i]->GetXaxis()->SetLabelFont(132);
				hists[i]->GetXaxis()->SetTitle("NPE");
				hists[i]->GetYaxis()->SetTitle("a.u.");

				hists[i]->Draw(colorIdx == 0 ? "HIST" : "HIST SAME");

				legs[i]->AddEntry(hists[i], Form("%+.0f mm", position), "l");
			}
			colorIdx++;
			f->Close();
		}

		for (int i = 0; i < 3; ++i) {
			cOver->cd(i + 1);
			if (legs[i]) {
				SetupLegendStyle(legs[i]);
				legs[i]->Draw();
			}
		}
		cOver->SaveAs(Form("./SampleFiles/Results_Step2/Overlay_%s.png", config.sourceKey.c_str()));
	}
}
/*}}}*/

void DrawZaxis() {
	gStyle->SetFrameLineWidth(3);
	gStyle->SetTitleFont(22,"");
	gStyle->SetLabelFont(132, "XYZ"); 
	gStyle->SetTitleFont(132, "XYZ");

	static std::map<double, std::vector<int>> runs_Cs137 = {
		{355-100, {3912}}, {355-200, {3914}}, {355-300,{3916}}, {355-350,{3917}},{355-400,{3918}}, {355-500,{3919}}
	};
	static std::map<double, std::vector<int>> runs_Zn65 = {
		/*{355-400, {3923}},*/ {355-100, {3927}}, {355-200,{3928}}, {355-300,{3929}},{355-350,{3930}}, {355-400,{3931}}
		,{355-450, {3932}}, {355-500, {3933}}, {355-550, {3935}}
	};
	static std::map<double, std::vector<int>> runs_Co60 = {
		{355-100, {3937}}, {355-150, {3938}}, {355-200,{3939}}, {355-250,{3941}},{355-300,{3942}}, {355-350,{3943}}
		,{355-400, {3946}}, {355-450, {3947}}, {355-500, {3950}},{355-550, {3953}}

	};

	static std::map<double, std::vector<int>> runs_Na22 = {
		{355-100, {3977}}, {355-200, {3979}}, {355-300,{3980}}, {355-350,{3981}},{355-400,{3982}}, {355-450,{3983}}
		,{355-500, {3984}}, {355-550, {3985}}

	};

	std::vector<ConfigRow> all_inputs = {
		// { Enable, Group, "Legend", "Source", &RunMap, Color, Marker, Suffix }
		{ true, kMain, "^{137}Cs", "Cs137", &runs_Cs137, kBlack, kFullCircle, "" }
	//	{ true, kMain, "^{22}Na", "Na22", &runs_Na22, kBlack, kFullCircle, "" }
		//{ true, kMain, "^{65}Zn", "Zn65", &runs_Zn65, kBlack, kFullCircle, "" }
		//{ true, kMain, "^{60}Co", "Co60", &runs_Co60, kBlack, kFullCircle, "" }
	};


	////Co60
	double main_pmt_min = 450,  main_pmt_max =1150;  
	double main_tot_min =1400, main_tot_max =1600;  

	////Zn65
	//double main_pmt_min = 200,  main_pmt_max = 550;  
	//double main_tot_min = 550, main_tot_max = 700;  
	//// Cs137
	//double main_pmt_min = 100,  main_pmt_max = 300;  
	//double main_tot_min = 280, main_tot_max = 450;  


	std::vector<ConfigRow> main_sets;
	for(const auto& item : all_inputs) {
		if(item.enable && item.type == kMain) main_sets.push_back(item);
	}

	DrawGroup(main_sets, "MainSource", main_pmt_min, main_pmt_max, main_tot_min, main_tot_max, true);
	DrawQsumOverlay(main_sets);
}

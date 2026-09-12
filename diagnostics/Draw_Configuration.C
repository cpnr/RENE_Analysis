#include <iostream>
#include <vector>
#include <algorithm>
#include <map>
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TCut.h>
#include <TPaveText.h>

void Draw_Configuration(int start, int end) {
	std::vector<int> run_list;
	for(int i = start; i <= end; i++) {
		run_list.push_back(i);
	}

	if (run_list.empty()) {
		std::cerr << "[WARNING] Run list is empty." << std::endl;
		return;
	}
	std::sort(run_list.begin(), run_list.end());

	gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.06);
	gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.06, "T");
	gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
	gStyle->SetFrameLineWidth(1);

	TString rootPath = "/scratch/junkyo/Configuration/list_config_tree.root";
	TFile *file = TFile::Open(rootPath, "READ");
	if (!file || file->IsZombie()) {
		std::cerr << "[ERROR] Cannot open " << rootPath << ". Run the parser first." << std::endl;
		return;
	}

	TTree *tree = (TTree*)file->Get("configTree");
	if (!tree) {
		std::cerr << "[ERROR] configTree container is missing." << std::endl;
		file->Close();
		return;
	}

	// Define output PDF file name in the current code directory
	TString pdfName = Form("%d_%d_configuration.pdf", run_list.front(), run_list.back());

	// Generate TCut filter for the explicit run list
	TString cutStr = "(";
	for (size_t i = 0; i < run_list.size(); ++i) {
		if (i > 0) cutStr += " || ";
		cutStr += Form("run_number == %d", run_list[i]);
	}
	cutStr += ")";
	TCut run_selection = cutStr.Data();

	// Collect all configuration parameter names
	std::vector<TString> single_params = {
		"tcb_type", "tcb_cw", "tcb_ptrig", "tcb_mthrf", "tcb_mthrsm", "tcb_pscf", "tcb_trgon",
		"fadc_mod_id", "fadc_enabled", "fadc_dly", "fadc_cw",
		"sadc_mod_id", "sadc_enabled", "sadc_cw", "sadc_gw", "sadc_dly", "sadc_psw"
	};

	std::vector<TString> all_params = single_params;
	for (int i = 0; i < 4; ++i) {
		all_params.push_back(Form("tcb_swf[%d]", i));
		all_params.push_back(Form("tcb_swsm[%d]", i));
		all_params.push_back(Form("fadc_thr[%d]", i));
	}
	for (int i = 0; i < 30; ++i) {
		all_params.push_back(Form("sadc_thr[%d]", i));
	}

	// Append String TLT Parameters dynamically to the plot loop
	all_params.push_back("fadc_tlt");
	for (int i = 1; i <= 8; i++) {
		all_params.push_back(Form("sadc_tlt%d", i));
	}

	std::cout << "[INFO] Compiling all trends into a single PDF: " << pdfName << std::endl;

	TCanvas *cTmp = new TCanvas("cTmp", "Processing Canvas", 850, 600);
	gPad->SetLeftMargin(0.15); 
	cTmp->SetGrid();

	// Multi-page PDF print loop
	for (size_t i = 0; i < all_params.size(); ++i) {
		TString param = all_params[i];
		TGraph *gr = nullptr;
		TPaveText *ptMap = nullptr;

		if (param.Contains("tlt")) {
			gPad->SetLogy(0); // Discrete states must be linear scale

			Char_t tlt_buffer[64] = "";
			Int_t r_num = 0;
			
			tree->SetBranchAddress(param.Data(), tlt_buffer);
			tree->SetBranchAddress("run_number", &r_num);

			std::vector<Double_t> x_runs;
			std::vector<Double_t> y_state_ids;
			std::map<std::string, int> tlt_state_map;
			tlt_state_map["Empty/Missing"] = 0; 

			for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
				tree->GetEntry(entry);
				if (std::find(run_list.begin(), run_list.end(), r_num) != run_list.end()) {
					std::string current_logic = tlt_buffer;
					if (current_logic.empty() || current_logic == "") {
						current_logic = "Empty/Missing";
					}

					if (tlt_state_map.find(current_logic) == tlt_state_map.end()) {
						int next_id = tlt_state_map.size();
						tlt_state_map[current_logic] = next_id;
					}

					x_runs.push_back((Double_t)r_num);
					y_state_ids.push_back((Double_t)tlt_state_map[current_logic]);
				}
			}
			tree->ResetBranchAddresses(); // Clear addresses to restore safety for tree->Draw()

			gr = new TGraph(x_runs.size(), &x_runs[0], &y_state_ids[0]);
			gr->SetTitle(Form("DAQ Parameter Trend: %s;Run Number;TLT", param.Data()));
			gr->SetMarkerStyle(21); // Distinct square marker
			gr->SetMarkerSize(1.2);
			gr->SetMarkerColor(kMagenta+2);
			gr->SetLineColor(kMagenta-9);
			gr->Draw("AP");

			//gr->GetYaxis()->SetRangeUser(-0.5, tlt_state_map.size() - 0.5);

			// Overlay a clean alphanumeric index map on the plot canvas
			ptMap = new TPaveText(0.22, 0.68, 0.48, 0.88, "NDC");
			ptMap->SetFillColor(0);
			ptMap->SetLineColor(kGray+1);
			ptMap->SetTextAlign(12);
			ptMap->SetTextFont(132);
			ptMap->AddText("TLT:");

			std::vector<std::pair<std::string, int>> sorted_states(tlt_state_map.begin(), tlt_state_map.end());
			std::sort(sorted_states.begin(), sorted_states.end(), [](const auto& a, const auto& b){ return a.second < b.second; });
			for (auto const& state : sorted_states) {
				ptMap->AddText(Form("%d: %s", state.second, state.first.c_str()));
			}
			ptMap->Draw();
		} 
		else {
			Long64_t nSelected = tree->Draw(Form("%s:run_number", param.Data()), run_selection, "GOFF");
			gr = new TGraph(nSelected, tree->GetV2(), tree->GetV1());
			gr->SetTitle(Form("Configuration: %s;Run number;Parameter", param.Data()));
			
			if(param == "fadc_cw") gPad->SetLogy(1);
			else                   gPad->SetLogy(0); 
			
			gr->SetMarkerStyle(20);
			gr->SetMarkerSize(1.1);
			gr->SetMarkerColor(kBlue+1);
			gr->SetLineColor(kGray+1);
			gr->Draw("AP");
		}

		gr->GetXaxis()->SetLabelFont(132);
		gr->GetYaxis()->SetLabelFont(132);
		gr->GetXaxis()->SetNoExponent(kTRUE);

		cTmp->Update();

		TString pdfMode = "";
		if (i == 0) pdfMode = "(";                            
		else if (i == all_params.size() - 1) pdfMode = ")";   

		cTmp->Print(pdfName + pdfMode, "pdf");
		
		delete gr;
		if (ptMap) delete ptMap;
	}

	delete cTmp;
	file->Close();
	std::cout << "[SUCCESS] PDF compilation completed at current directory location." << std::endl;
}

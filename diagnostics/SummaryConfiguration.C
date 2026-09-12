#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <cstring>
#include <TFile.h>
#include <TTree.h>
#include <TString.h>

std::string TrimLine(const std::string& str) {
	size_t first = str.find_first_not_of(" \t\r\n");
	if (std::string::npos == first) return "";
	size_t last = str.find_last_not_of(" \t\r\n");
	return str.substr(first, (last - first + 1));
}

void SummaryConfiguration() {
	std::vector<int> run_list;
	for(int i = 3842; i <= 4217; i++) {
		run_list.push_back(i);
	}

	if (run_list.empty()) {
		std::cerr << "[WARNING] Run list is empty. Terminating process." << std::endl;
		return;
	}

	TString dirPath = "/scratch/CONFIG";
	TString targetDir = "/scratch/junkyo/Configuration";

	TString rootPath = targetDir + "/list_config_tree.root";
	TFile *outputFile = new TFile(rootPath, "RECREATE");
	TTree *tree = new TTree("configTree", "Tree containing complete parameters for specific run list");

	Int_t run_number = 0;

	// TCB
	Int_t tcb_type = 0, tcb_cw = 0, tcb_ptrig = 0, tcb_mthrf = 0, tcb_mthrsm = 0, tcb_pscf = 0, tcb_trgon = 0;
	Int_t tcb_swf[4] = {0}, tcb_swsm[4] = {0};

	// FADC
	Int_t fadc_mod_id = 0, fadc_n_ch = 0, fadc_daq_id = 0, fadc_enabled = 0, fadc_trgon = 0;
	Int_t fadc_cid[4] = {0}, fadc_pid[4] = {0}, fadc_dacoff = 0, fadc_dly = 0, fadc_cw = 0, fadc_tm = 0, fadc_pct = 0, fadc_pci = 0, fadc_rl = 0;
	Int_t fadc_thr[4] = {0};
	Char_t fadc_tlt[32] = ""; // Added for FADC TLT string

	// SADC
	Int_t sadc_mod_id = 0, sadc_n_ch = 0, sadc_daq_id = 0, sadc_enabled = 0;
	Int_t sadc_cid[30] = {0}, sadc_pid[30] = {0}, sadc_cw = 0, sadc_gw = 0, sadc_dly = 0, sadc_psw = 0;
	Int_t sadc_thr[30] = {0};
	Char_t sadc_tlt[8][32];  // Added for SADC TLT1 ~ TLT8 strings

	tree->Branch("run_number", &run_number, "run_number/I");

	// TCB branches
	tree->Branch("tcb_type", &tcb_type, "tcb_type/I");
	tree->Branch("tcb_cw", &tcb_cw, "tcb_cw/I");
	tree->Branch("tcb_ptrig", &tcb_ptrig, "tcb_ptrig/I");
	tree->Branch("tcb_mthrf", &tcb_mthrf, "tcb_mthrf/I");
	tree->Branch("tcb_mthrsm", &tcb_mthrsm, "tcb_mthrsm/I");
	tree->Branch("tcb_pscf", &tcb_pscf, "tcb_pscf/I");
	tree->Branch("tcb_trgon", &tcb_trgon, "tcb_trgon/I");
	tree->Branch("tcb_swf", tcb_swf, "tcb_swf[4]/I");
	tree->Branch("tcb_swsm", tcb_swsm, "tcb_swsm[4]/I");

	// FADC branches
	tree->Branch("fadc_mod_id", &fadc_mod_id, "fadc_mod_id/I");
	tree->Branch("fadc_n_ch", &fadc_n_ch, "fadc_n_ch/I");
	tree->Branch("fadc_daq_id", &fadc_daq_id, "fadc_daq_id/I");
	tree->Branch("fadc_enabled", &fadc_enabled, "fadc_enabled/I");
	tree->Branch("fadc_cid", fadc_cid, "fadc_cid[4]/I");
	tree->Branch("fadc_pid", fadc_pid, "fadc_pid[4]/I");
	tree->Branch("fadc_trgon", &fadc_trgon, "fadc_trgon/I");
	tree->Branch("fadc_dacoff", &fadc_dacoff, "fadc_dacoff/I");
	tree->Branch("fadc_dly", &fadc_dly, "fadc_dly/I");
	tree->Branch("fadc_cw", &fadc_cw, "fadc_cw/I");
	tree->Branch("fadc_tm", &fadc_tm, "fadc_tm/I");
	tree->Branch("fadc_pct", &fadc_pct, "fadc_pct/I");
	tree->Branch("fadc_pci", &fadc_pci, "fadc_pci/I");
	tree->Branch("fadc_thr", fadc_thr, "fadc_thr[4]/I");
	tree->Branch("fadc_tlt", fadc_tlt, "fadc_tlt/C"); // Added FADC TLT
	tree->Branch("fadc_rl", &fadc_rl, "fadc_rl/I");

	// SADC branches
	tree->Branch("sadc_mod_id", &sadc_mod_id, "sadc_mod_id/I");
	tree->Branch("sadc_n_ch", &sadc_n_ch, "sadc_n_ch/I");
	tree->Branch("sadc_daq_id", &sadc_daq_id, "sadc_daq_id/I");
	tree->Branch("sadc_enabled", &sadc_enabled, "sadc_enabled/I");
	tree->Branch("sadc_cid", sadc_cid, "sadc_cid[30]/I");
	tree->Branch("sadc_pid", sadc_pid, "sadc_pid[30]/I");
	tree->Branch("sadc_cw", &sadc_cw, "sadc_cw/I");
	tree->Branch("sadc_gw", &sadc_gw, "sadc_gw/I");
	tree->Branch("sadc_dly", &sadc_dly, "sadc_dly/I");
	tree->Branch("sadc_psw", &sadc_psw, "sadc_psw/I");
	tree->Branch("sadc_thr", sadc_thr, "sadc_thr[30]/I");

	for(int i = 0; i < 8; i++) {
		TString bname = TString::Format("sadc_tlt%d", i+1);
		TString btype = TString::Format("sadc_tlt%d/C", i+1);
		tree->Branch(bname.Data(), sadc_tlt[i], btype.Data());
	}
	std::sort(run_list.begin(), run_list.end());
	std::cout << "[INFO] Commencing file parsing for the target run list..." << std::endl;

	for (int run : run_list) {
		TString fname = Form("%06d.config", run);
		TString fullPath = Form("%s/%s", dirPath.Data(), fname.Data());

		std::cout << "Reading: " << run << std::endl;
		std::ifstream infile(fullPath.Data());
		if (!infile.is_open()) {
			std::cout << "[WARNING] Missing config file: " << fname << " (Skipped)" << std::endl;
			continue; 
		}

		// Reset variables for current run file
		run_number = run;
		tcb_type = tcb_cw = tcb_ptrig = tcb_mthrf = tcb_mthrsm = tcb_pscf = tcb_trgon = 0;
		std::fill_n(tcb_swf, 4, 0); std::fill_n(tcb_swsm, 4, 0);
		fadc_mod_id = fadc_n_ch = fadc_daq_id = fadc_enabled = fadc_trgon = fadc_dacoff = fadc_dly = fadc_cw = fadc_tm = fadc_pct = fadc_pci = fadc_rl = 0;
		std::fill_n(fadc_cid, 4, 0); std::fill_n(fadc_pid, 4, 0); std::fill_n(fadc_thr, 4, 0);
		std::strcpy(fadc_tlt, ""); 
		sadc_mod_id = sadc_n_ch = sadc_daq_id = sadc_enabled = sadc_cw = sadc_gw = sadc_dly = sadc_psw = 0;
		std::fill_n(sadc_cid, 30, 0); std::fill_n(sadc_pid, 30, 0); std::fill_n(sadc_thr, 30, 0);
		for(int i = 0; i < 8; i++) std::strcpy(sadc_tlt[i], ""); 

		std::string line;
		std::string current_block = "";

		while (std::getline(infile, line)) {
			size_t comment_pos = line.find('#');
			if (comment_pos != std::string::npos) line = line.substr(0, comment_pos);
			line = TrimLine(line);
			if (line.empty()) continue;

			std::stringstream ss(line);
			std::string key;
			ss >> key;

			if (key == "TCB") { current_block = key; continue; }
			if (key == "FADCT") { current_block = key; ss >> fadc_mod_id >> fadc_n_ch >> fadc_daq_id; continue; }
			if (key == "SADCT") { current_block = key; ss >> sadc_mod_id >> sadc_n_ch >> sadc_daq_id; continue; }
			if (key == "END" || key == "DAQ") { current_block = ""; continue; }

			if (current_block == "TCB") {
				if (key == "TYPE") ss >> tcb_type;
				else if (key == "CW") ss >> tcb_cw;
				else if (key == "PTRIG") ss >> tcb_ptrig;
				else if (key == "MTHRF") ss >> tcb_mthrf;
				else if (key == "MTHRSM") ss >> tcb_mthrsm;
				else if (key == "PSCF")  ss >> tcb_pscf;
				else if (key == "TRGON") ss >> tcb_trgon;
				else if (key == "SWF") { for(int i=0; i<4; ++i) ss >> tcb_swf[i]; }
				else if (key == "SWSM") { for(int i=0; i<4; ++i) ss >> tcb_swsm[i]; }
			} 
			else if (current_block == "FADCT") {
				if (key == "ENABLED") ss >> fadc_enabled;
				else if (key == "CID") { for(int i=0; i<4; ++i) ss >> fadc_cid[i]; }
				else if (key == "PID") { for(int i=0; i<4; ++i) ss >> fadc_pid[i]; }
				else if (key == "TRGON") ss >> fadc_trgon;
				else if (key == "DACOFF") ss >> fadc_dacoff;
				else if (key == "DLY") ss >> fadc_dly;
				else if (key == "CW") ss >> fadc_cw;
				else if (key == "TM") ss >> fadc_tm;
				else if (key == "PCT") ss >> fadc_pct;
				else if (key == "PCI") ss >> fadc_pci;
				else if (key == "THR") { for(int i=0; i<4; ++i) ss >> fadc_thr[i]; }
				else if (key == "TLT") { std::string tmp_tlt; ss >> tmp_tlt; std::strcpy(fadc_tlt, tmp_tlt.c_str()); } 
				else if (key == "RL") ss >> fadc_rl;
			} 
			else if (current_block == "SADCT") {
				if (key == "ENABLED") ss >> sadc_enabled;
				else if (key == "CID") { for(int i=0; i<30; ++i) ss >> sadc_cid[i]; }
				else if (key == "PID") { for(int i=0; i<30; ++i) ss >> sadc_pid[i]; }
				else if (key == "CW")  ss >> sadc_cw;
				else if (key == "GW")  ss >> sadc_gw;
				else if (key == "DLY") ss >> sadc_dly;
				else if (key == "PSW") ss >> sadc_psw;
				else if (key == "THR") { for(int i=0; i<30; ++i) ss >> sadc_thr[i]; }
				// Dynamic match for TLT1 ~ TLT8 keys
				else if (key.substr(0, 3) == "TLT") {
					int idx = std::atoi(key.substr(3).c_str()) - 1;
					if (idx >= 0 && idx < 8) {
						std::string tmp_tlt;
						ss >> tmp_tlt;
						std::strcpy(sadc_tlt[idx], tmp_tlt.c_str());
					}
				}
			}
		}
		tree->Fill();
		infile.close();
	}

	tree->Write();
	outputFile->Close();
	std::cout << "[SUCCESS] Saved all parameters for target list into 'list_config_tree.root'" << std::endl;
}

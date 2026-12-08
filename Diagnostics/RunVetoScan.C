void RunVetoScan(int run) {
	std::vector<double> veto_list = {10.0, 50.0, 150.0, 300.0, 500.0};

	std::cout << "=============================================================" << std::endl;
	std::cout << Form("[MASTER START] Starting Automated VETO Cut Scan for Run %06d", run) << std::endl;
	std::cout << "=============================================================" << std::endl;

	gROOT->ProcessLine(".L AnalysisStep2.C");
	gROOT->ProcessLine(".L Legacy/V5Step3Step4V2/DrawStep2_v6.C");

	for (double veto : veto_list) {
		std::cout << "\n-------------------------------------------------------------" << std::endl;
		std::cout << Form("[PROCESS] Target VETO Window --> %.1f us", veto) << std::endl;
		std::cout << "-------------------------------------------------------------" << std::endl;

		std::cout << "[INFO] Executing Event Filtering (Step2)..." << std::endl;
		AnalysisStep2(run, 0, 99999, veto);

		std::cout << "[INFO] Executing Spectrum Fitting & Canvas Drawing..." << std::endl;
		DrawStep2_v6(run, veto);
	}

	std::cout << "\n=============================================================" << std::endl;
	std::cout << "[MASTER SUCCESS] All VETO scan pipelines successfully finished!" << std::endl;
	std::cout << "=============================================================" << std::endl;
}

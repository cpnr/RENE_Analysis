// PulseShapeAverage.C
// Na22 PSD pulse-shape study, upgraded from PulseShapeCompare.C's "overlay a
// handful of raw traces" approach: accumulate as many waveforms as available,
// normalize EACH ONE to its own peak = 1 before averaging (so a few large
// pulses can't dominate the shape), then overlay the resulting average curves
// linear + log-scale inset, same layout as the reference PSD figure (e/gamma,
// n, alpha template shapes).
//
// Na22 only emits gammas (511 keV annihilation + 1.275 MeV nuclear line), so
// this produces the e/gamma-type template curve(s) -- not a 3-particle
// comparison. Two energy windows (511 keV-ish and 1.275 MeV) are overlaid to
// check the pulse shape is energy-independent, which is the actual PSD
// assumption being tested.
//
// Usage:  root -l -b -q 'PulseShapeAverage.C+(3981, 2000, 400)'
//         (run, maxEventsPerWindow, subrunScanMax)
#include <iostream>
#include <vector>
#include <algorithm>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>

#include "../Essential/HelperFunctions.cc"
#include "../Essential/Format.cc"
#include "../Essential/AnalysisCondition.h"

static const double CHARGE_TO_NPE_LOCAL = 1.6 * 0.7;

struct PedResultLocal { double mean, std_dev, slope, range; };
static PedResultLocal calcPedestalLocal(const std::vector<unsigned short> &wf, int n_ped) {
	if (n_ped > (int)wf.size()) n_ped = (int)wf.size();
	if (n_ped == 0) return {0, 0, 0, 0};
	double sum = 0, sum_sq = 0;
	for (int k = 0; k < n_ped; k++) { double adc = wf[k]; sum += adc; sum_sq += adc * adc; }
	double mean = sum / n_ped;
	double variance = (sum_sq / n_ped) - (mean * mean);
	return {mean, (variance > 0) ? sqrt(variance) : 0, 0, 0};
}

// windowMode: 0 = Na22 defaults (511 keV annihilation vs 1.275 MeV nuclear line,
//             both e/gamma -- checks shape is energy-independent), 1 = custom
//             [loA,hiA]/[loB,hiB] with custom legend labels, e.g. Cf252 Run 4231
//             prompt (fission gamma, e/gamma-like) vs delayed (n-Gd capture, ~8 MeV).
void PulseShapeAverage(int run, int maxEventsPerWindow = 2000, int subrunScanMax = 400, int plotWindow = 80,
                       int windowMode = 0,
                       double loA = -1, double hiA = -1, double loB = -1, double hiB = -1,
                       const char* labelA = "", const char* labelB = "") {
	gStyle->SetOptStat(0);
	gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
	char run_str[100]; sprintf(run_str, "%06d", run);

	TString legA, legB;
	if (windowMode == 0) {
		// Na22: 511 keV annihilation region and the 1.275 MeV nuclear line.
		loA = 0.40; hiA = 0.62;    // ~511 keV window
		loB = 1.10; hiB = 1.45;    // ~1.275 MeV window
		legA = "~511 keV"; legB = "~1.275 MeV";
	} else {
		legA = labelA; legB = labelB;
	}

	TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
	TSystemDirectory dir("prddir", dirPath);
	TList *files = dir.GetListOfFiles();
	std::vector<TString> prdFiles;
	if (files) {
		TIter next(files); TSystemFile *sf;
		while ((sf = (TSystemFile*)next())) {
			TString nm = sf->GetName();
			if (!sf->IsDirectory() && nm.BeginsWith(Form("PRD_%s.", run_str)) && nm.EndsWith(".root"))
				prdFiles.push_back(nm);
		}
	}
	std::sort(prdFiles.begin(), prdFiles.end());
	int nScan = std::min((int)prdFiles.size(), subrunScanMax);
	std::cout << "[INFO] scanning " << nScan << " / " << prdFiles.size() << " PRD files for Run " << run_str << "\n";

	std::vector<double> sumA(plotWindow, 0.0), sumB(plotWindow, 0.0);
	int nA = 0, nB = 0;

	for (int f = 0; f < nScan && (nA < maxEventsPerWindow || nB < maxEventsPerWindow); ++f) {
		TChain *chain = new TChain("Event");
		chain->Add(dirPath + "/" + prdFiles[f]);
		chain->SetBranchStatus("*", 0);
		chain->SetBranchStatus("F_Triggered",  1);
		chain->SetBranchStatus("F_Waveform_*", 1);
		chain->SetBranchStatus("TCBTRGTime",   1);
		chain->SetBranchStatus("F_THR",        1);
		chain->SetBranchStatus("F_NDP",        1);
		setbranch(chain);

		Long64_t n = chain->GetEntries();
		if (n == 0) { delete chain; continue; }
		chain->GetEntry(0);
		int timeWindow = Fndp[0];

		for (Long64_t i = 0; i < n; i++) {
			if (nA >= maxEventsPerWindow && nB >= maxEventsPerWindow) break;
			chain->GetEntry(i);

			double qsum[2] = {0, 0};
			std::vector<double> aligned[2];
			bool ok = true;
			for (int ch = 0; ch < 2; ch++) {
				if (Fbit[ch] == 0 || !FFwaveform[ch]) { ok = false; break; }
				auto ped = calcPedestalLocal(*FFwaveform[ch], PEDESTAL_RANGE);
				auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ch], 0, timeWindow, ped.mean, Fthr[ch]);
				if (thrTime < 0) { ok = false; break; }
				int sIdx = std::max(0, (int)thrTime - 10);
				int eIdx = std::min((int)FFwaveform[ch]->size(), (int)thrTime + 240);
				double integral = GetQsum(FFwaveform[ch], sIdx, eIdx, ped.mean);
				double charge_pC = DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE;
				qsum[ch] = (charge_pC / CHARGE_TO_NPE_LOCAL) / _NPE_MEV;   // MeV, this channel only

				for (int k = 0; k < plotWindow; k++) {
					int idx = (int)thrTime + k;
					double v = (idx < (int)FFwaveform[ch]->size()) ? FFwaveform[ch]->at(idx) - ped.mean : 0.0;
					aligned[ch].push_back(v);
				}
			}
			if (!ok) continue;
			double eTot = qsum[0] + qsum[1];

			std::vector<double> combined(plotWindow, 0.0);
			for (int k = 0; k < plotWindow; k++) combined[k] = aligned[0][k] + aligned[1][k];
			double peak = *std::max_element(combined.begin(), combined.end());
			if (peak <= 0) continue;
			for (auto& v : combined) v /= peak;   // normalize THIS waveform to its own peak before averaging

			if (eTot >= loA && eTot <= hiA && nA < maxEventsPerWindow) {
				for (int k = 0; k < plotWindow; k++) sumA[k] += combined[k];
				nA++;
			} else if (eTot >= loB && eTot <= hiB && nB < maxEventsPerWindow) {
				for (int k = 0; k < plotWindow; k++) sumB[k] += combined[k];
				nB++;
			}
		}
		delete chain;
	}
	std::cout << "[INFO] accumulated " << nA << " events in [" << loA << "," << hiA << "] MeV, "
	          << nB << " events in [" << loB << "," << hiB << "] MeV\n";
	if (nA == 0 && nB == 0) { std::cout << "[ERROR] no events collected -- try a larger subrunScanMax.\n"; return; }

	TH1D *hA = new TH1D("hA", "", plotWindow, 0, plotWindow * DT_NS);
	TH1D *hB = new TH1D("hB", "", plotWindow, 0, plotWindow * DT_NS);
	for (int k = 0; k < plotWindow; k++) {
		if (nA > 0) hA->SetBinContent(k + 1, sumA[k] / nA);
		if (nB > 0) hB->SetBinContent(k + 1, sumB[k] / nB);
	}
	// re-normalize the averaged curve itself to peak = 1 (averaging slightly
	// broadens/lowers the peak vs any single normalized trace)
	if (nA > 0 && hA->GetMaximum() > 0) hA->Scale(1.0 / hA->GetMaximum());
	if (nB > 0 && hB->GetMaximum() > 0) hB->Scale(1.0 / hB->GetMaximum());

	TCanvas *c = new TCanvas("cPulseAvg", "PulseShapeAverage", 800, 650);
	c->SetLeftMargin(0.13); c->SetBottomMargin(0.12);
	hA->SetTitle(Form("Run %s accumulated, normalized pulse shape;Time (ns);Accumulated counts (arbitrary unit)", run_str));
	hA->SetLineColor(kMagenta + 2); hA->SetLineWidth(2);
	hB->SetLineColor(kGreen + 2);   hB->SetLineWidth(2);
	hA->GetYaxis()->SetRangeUser(0, 1.05);
	hA->Draw("HIST");
	hB->Draw("HIST SAME");

	TLegend *lg = new TLegend(0.55, 0.65, 0.88, 0.82);
	lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.032);
	lg->AddEntry(hA, Form("%s (N=%d)", legA.Data(), nA), "l");
	lg->AddEntry(hB, Form("%s (N=%d)", legB.Data(), nB), "l");
	lg->Draw();

	// log-scale inset, same idea as the reference figure's tail-charge zoom
	TPad *pInset = new TPad("pInset", "log inset", 0.45, 0.42, 0.88, 0.85);
	pInset->SetLogy(); pInset->SetLeftMargin(0.18); pInset->SetBottomMargin(0.15);
	pInset->Draw(); pInset->cd();
	TH1D *hA_log = (TH1D*)hA->Clone("hA_log");
	TH1D *hB_log = (TH1D*)hB->Clone("hB_log");
	hA_log->SetTitle(";Time (ns);Log scale");
	hA_log->GetYaxis()->SetRangeUser(1e-3, 1.5);
	hA_log->GetXaxis()->SetLabelSize(0.08); hA_log->GetYaxis()->SetLabelSize(0.08);
	hA_log->GetXaxis()->SetTitleSize(0.08); hA_log->GetYaxis()->SetTitleSize(0.08);
	hA_log->Draw("HIST");
	hB_log->Draw("HIST SAME");

	c->cd();
	TString outPdf = ResultDir() + Form("PulseShapeAverage_Run%s.pdf", run_str);
	c->SaveAs(outPdf);
	std::cout << "[OUTPUT] " << outPdf << "\n";
}

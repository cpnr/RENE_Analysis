// SaturationCheck.C
// Look directly at the raw Step1 stream (before Step2 drops saturated events)
// to see at what energy PMT/ADC saturation starts kicking in. This tells us
// the effective upper energy limit our 2-channel FADC can reliably measure,
// which is needed context for interpreting FastNeutronCheck.C's high-energy
// tail (that tail goes quiet quickly -- is that a real spectral feature, or
// just saturated events being silently dropped in Step2?).
//
// Usage:  root -l -b -q 'SaturationCheck.C+(4237)'

#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step1Reader.h"

void SaturationCheck(int run, double eMaxMeV = 100.0, int subrunStride = 10) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);

    TChain *t = OpenStep1EventsSampled(run_str, subrunStride);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step1 events missing for Run " << run_str << std::endl; return; }

    EventID ch0, ch1;
    t->SetBranchAddress("ch0", &ch0);
    t->SetBranchAddress("ch1", &ch1);
    Long64_t n = t->GetEntries();
    std::cout << "[INFO] Scanning " << n << " raw Step1 events for Run " << run_str << std::endl;

    int nBins = (int)(eMaxMeV / 0.5);
    TH1D *hAll = new TH1D("hAll", Form("Run %s  Raw event energy;Energy [MeV];Events / 0.5 MeV", run_str), nBins, 0, eMaxMeV);
    TH1D *hSat = new TH1D("hSat", "Saturated events", nBins, 0, eMaxMeV);
    TH1D *hOK  = new TH1D("hOK",  "Non-saturated events", nBins, 0, eMaxMeV);

    Long64_t nSatTotal = 0;
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        double e = (ch0._qsum + ch1._qsum) / _NPE_MEV;
        bool sat = ch0._saturate || ch1._saturate;
        hAll->Fill(e);
        if (sat) { hSat->Fill(e); nSatTotal++; }
        else       hOK->Fill(e);
        if ((i & 0xFFFFF) == 0) printProgress("Scan Step1 for saturation", i, n);
    }
    delete t;

    // Find the energy where the saturated fraction first exceeds 10% and 50%,
    // scanning upward -- this marks where the FADC dynamic range starts to fail.
    double e10 = -1, e50 = -1;
    for (int b = 1; b <= nBins; b++) {
        double all = hAll->GetBinContent(b);
        if (all < 5) continue;   // skip low-stat bins
        double frac = hSat->GetBinContent(b) / all;
        double eBin = hAll->GetBinCenter(b);
        if (e10 < 0 && frac >= 0.10) e10 = eBin;
        if (e50 < 0 && frac >= 0.50) e50 = eBin;
    }

    std::cout << "\n==========================================================\n";
    std::cout << "  SaturationCheck  Run " << run_str << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << "  Total raw events              : " << n << "\n";
    std::cout << "  Saturated events               : " << nSatTotal
               << "  (" << 100.0 * nSatTotal / n << "%)\n";
    std::cout << "  Energy where sat. fraction >=10%: " << (e10 > 0 ? Form("%.1f MeV", e10) : "not reached") << "\n";
    std::cout << "  Energy where sat. fraction >=50%: " << (e50 > 0 ? Form("%.1f MeV", e50) : "not reached") << "\n";
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cSat", "SaturationCheck", 900, 600);
    gPad->SetLogy();
    hOK->SetLineColor(kBlack);  hOK->SetLineWidth(2);
    hSat->SetLineColor(kRed);   hSat->SetLineWidth(2);
    hOK->SetTitle(Form("Run %s  Raw energy: saturated vs clean;Energy [MeV];Events / 0.5 MeV", run_str));
    hOK->Draw("HIST");
    hSat->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.55, 0.75, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hOK,  "Non-saturated (kept by Step2)", "l");
    lg->AddEntry(hSat, "Saturated (dropped by Step2)", "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "SaturationCheck_Run%s.pdf", run_str));
    std::cout << "[OUTPUT] SaturationCheck_Run" << run_str << ".pdf" << std::endl;
}

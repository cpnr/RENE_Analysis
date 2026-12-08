// SaturationChannelCheck.C
// Break down Step1 raw-event saturation by WHICH channel saturated
// (ch0 only / ch1 only / both), across the full energy range, to see
// whether the low-energy (~5-7 MeV) saturated bump seen in
// SaturationCheck.C is an asymmetric single-channel effect (e.g. a
// near-PMT hit that spikes one channel's waveform without depositing
// much total charge) or a genuine two-channel high-energy event.
//
// Usage:  root -l -b -q 'SaturationChannelCheck.C+(4237)'

#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step1Reader.h"

void SaturationChannelCheck(int run, double eMaxMeV = 100.0, int subrunStride = 10) {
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
    TH1D *hNone  = new TH1D("hNone",  "Neither saturated", nBins, 0, eMaxMeV);
    TH1D *hCh0   = new TH1D("hCh0",   "Only ch0 saturated", nBins, 0, eMaxMeV);
    TH1D *hCh1   = new TH1D("hCh1",   "Only ch1 saturated", nBins, 0, eMaxMeV);
    TH1D *hBoth  = new TH1D("hBoth",  "Both saturated",     nBins, 0, eMaxMeV);
    for (TH1D* h : {hNone, hCh0, hCh1, hBoth}) h->SetDirectory(0);

    Long64_t nNone = 0, nCh0Only = 0, nCh1Only = 0, nBoth = 0;
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        double e = (ch0._qsum + ch1._qsum) / _NPE_MEV;
        bool s0 = ch0._saturate, s1 = ch1._saturate;
        if (s0 && s1)      { hBoth->Fill(e);  nBoth++; }
        else if (s0)       { hCh0->Fill(e);   nCh0Only++; }
        else if (s1)       { hCh1->Fill(e);   nCh1Only++; }
        else               { hNone->Fill(e);  nNone++; }
        if ((i & 0xFFFFF) == 0) printProgress("Scan Step1 ch0/ch1 saturation", i, n);
    }
    delete t;

    std::cout << "\n==========================================================\n";
    std::cout << "  SaturationChannelCheck  Run " << run_str << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << "  Neither saturated   : " << nNone    << "  (" << 100.0 * nNone    / n << "%)\n";
    std::cout << "  Only ch0 saturated  : " << nCh0Only << "  (" << 100.0 * nCh0Only / n << "%)\n";
    std::cout << "  Only ch1 saturated  : " << nCh1Only << "  (" << 100.0 * nCh1Only / n << "%)\n";
    std::cout << "  Both saturated      : " << nBoth    << "  (" << 100.0 * nBoth    / n << "%)\n";
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cSatCh", "SaturationChannelCheck", 900, 600);
    gPad->SetLogy();
    hCh0->SetLineColor(kBlue);    hCh0->SetLineWidth(2);
    hCh1->SetLineColor(kGreen+2); hCh1->SetLineWidth(2);
    hBoth->SetLineColor(kRed);    hBoth->SetLineWidth(2);
    hCh0->SetTitle(Form("Run %s  Saturated-event energy by channel;Energy [MeV];Events / 0.5 MeV", run_str));
    hCh0->Draw("HIST");
    hCh1->Draw("HIST SAME");
    hBoth->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.55, 0.72, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hCh0,  "Only ch0 saturated", "l");
    lg->AddEntry(hCh1,  "Only ch1 saturated", "l");
    lg->AddEntry(hBoth, "Both saturated",     "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "SaturationChannelCheck_Run%s.pdf", run_str));
    std::cout << "[OUTPUT] SaturationChannelCheck_Run" << run_str << ".pdf" << std::endl;
}

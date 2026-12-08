// MuonRecoveryRate.C
//
// Draws 2 panels: (1) raw dt distribution (counts, before rate conversion)
//                 (2) rate [Hz] vs dt, with baseline + veto_cut_us markers
//
// Usage:  root -l -b -q 'MuonRecoveryRate.C+(4237, 1000.0, 10, 150.0, 5.0)'
//         (run, dtMaxUs, subrunStride, veto_cut_us, displayBinUs)

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

void MuonRecoveryRate(int run, double dtMaxUs = 1000.0, int subrunStride = 10,
        double veto_cut_us = 150.0, double displayBinUs = 5.0, int run2 = -1) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    TString label = (run2 > 0) ? Form("%06d+%06d", run, run2) : TString(run_str);

    std::vector<int> runList = { run };
    if (run2 > 0) runList.push_back(run2);

    int nBins = (int)(dtMaxUs / displayBinUs);
    TH1D *hDtRaw = new TH1D("hDtRaw", Form("Run %s;Time since last muon [#mus];Entries / %.0f #mus",
                             label.Data(), displayBinUs), nBins, 0, dtMaxUs);
    hDtRaw->SetDirectory(0);

    Long64_t nMuon = 0, nFilled = 0;
    std::vector<double> gaps;   // us, gap from one muon to the next

    for (int r : runList) {
        char rstr[100]; sprintf(rstr, "%06d", r);
        TString partDir = Form(SAMPLE_DIR "Step1/parts");
        TSystemDirectory d("d", partDir);
        TList *files = d.GetListOfFiles();
        std::vector<TString> parts;
        TString pref = Form("step1_Run%s_sub", rstr);
        if (files) {
            TIter next(files); TSystemFile *sf;
            while ((sf = (TSystemFile*)next())) {
                TString nm = sf->GetName();
                if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) parts.push_back(nm);
            }
        }
        std::sort(parts.begin(), parts.end());
        if (parts.empty()) { std::cout << "[ERROR] Step1 parts missing for Run " << rstr << ".\n"; continue; }

        TChain *t1 = new TChain("T_Event");
        int nAdded = 0;
        for (size_t k = 0; k < parts.size(); k += subrunStride) { t1->Add(partDir + "/" + parts[k]); nAdded++; }
        std::cout << "[INFO] Run " << rstr << ": sampling " << nAdded << " / " << parts.size()
                   << " subrun files (stride=" << subrunStride << ")" << std::endl;

        EventID ch0, ch1;
        t1->SetBranchAddress("ch0", &ch0);
        t1->SetBranchAddress("ch1", &ch1);
        Long64_t n = t1->GetEntries();
        std::cout << "[INFO] Run " << rstr << ": scanning " << n << " sampled Step1 events" << std::endl;

        double lastMuonTime = -1;   // reset per run
        for (Long64_t i = 0; i < n; i++) {
            t1->GetEntry(i);
            if (ch0._is_muon) {
                nMuon++;
                if (lastMuonTime >= 0) gaps.push_back(ch0._timestamp * DAQ_NS_TO_US - lastMuonTime);
                lastMuonTime = ch0._timestamp * DAQ_NS_TO_US;
                continue;
            }
            if (ch0._dt < 0 || ch0._dt > dtMaxUs) continue;
            hDtRaw->Fill(ch0._dt);
            nFilled++;
            if ((i & 0xFFFFF) == 0) printProgress(Form("Scan Step1 %s for muon-dt", rstr), i, n);
        }
        delete t1;
    }
    std::sort(gaps.begin(), gaps.end());
    std::cout << "\n[INFO] N_muon (sampled) = " << nMuon << ",  N_filled (dt<=dtMax) = " << nFilled
               << ",  N_gaps = " << gaps.size() << std::endl;

    // (2) rate [Hz] histogram, same fine binning as display, using the
    // at-risk-corrected exposure per bin.
    TH1D *hRate = (TH1D*)hDtRaw->Clone("hRate");
    hRate->SetDirectory(0);
    hRate->GetYaxis()->SetTitle("Single event rate (FADC) [Hz]");
    double binWidthSec = hRate->GetBinWidth(1) * 1e-6;
    for (int b = 1; b <= nBins; b++) {
        double dtBin = hRate->GetBinCenter(b);
        Long64_t nCensoredBefore = std::lower_bound(gaps.begin(), gaps.end(), dtBin) - gaps.begin();
        Long64_t atRisk = (Long64_t)gaps.size() - nCensoredBefore;
        double cRaw = hDtRaw->GetBinContent(b);
        double exposureSec = atRisk * binWidthSec;
        if (exposureSec <= 0) { hRate->SetBinContent(b, 0); hRate->SetBinError(b, 0); continue; }
        hRate->SetBinContent(b, cRaw / exposureSec);
        hRate->SetBinError(b, sqrt(cRaw) / exposureSec);
    }

    // Settle-point detection: use a COARSE rebin (20 us groups) purely for
    // the check, so single noisy fine bins can't trigger a false "not yet
    // settled" verdict. This does not affect the fine-binned display plot.
    int rebinFactor = std::max(1, (int)(20.0 / displayBinUs));
    TH1D *hRateCoarse = (TH1D*)hRate->Clone("hRateCoarse");
    hRateCoarse->Rebin(rebinFactor);
    hRateCoarse->Scale(1.0 / rebinFactor);   // Rebin() sums bin content; average back down for a rate
    int nCoarseBins = hRateCoarse->GetNbinsX();

    int bLo = (int)(0.8 * nCoarseBins) + 1;
    double baseline = 0; int nb = 0;
    for (int b = bLo; b <= nCoarseBins; b++) { baseline += hRateCoarse->GetBinContent(b); nb++; }
    baseline /= nb;

    double settleDt = -1;
    for (int b = 1; b <= nCoarseBins; b++) {
        bool allInside = true;
        for (int bb = b; bb <= nCoarseBins; bb++) {
            double v = hRateCoarse->GetBinContent(bb);
            if (v < 0.9 * baseline || v > 1.1 * baseline) { allInside = false; break; }
        }
        if (allInside) { settleDt = hRateCoarse->GetBinLowEdge(b); break; }
    }
    delete hRateCoarse;

    std::cout << "\n==========================================================\n";
    std::cout << "  MuonRecoveryRate  Run " << label << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  N_muon (sampled)         : %lld\n", nMuon);
    std::cout << Form("  Baseline rate (far tail) : %.2f Hz\n", baseline);
    std::cout << Form("  Rate settles to +-10%% of baseline at dt = %.1f us\n", settleDt);
    std::cout << Form("  Current veto_cut_us       : %.1f us  (%s)\n", veto_cut_us,
                       (settleDt > 0 && settleDt <= veto_cut_us) ? "OK: margin covers settling" : "WARNING: may be too short");
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cMuonRec", "MuonRecoveryRate", 900, 900);
    c->Divide(1, 2);

    // ---- panel 1: raw dt counts ----
    c->cd(1);
    hDtRaw->SetLineColor(kBlack); hDtRaw->SetLineWidth(2);
    hDtRaw->SetMinimum(0);
    hDtRaw->Draw("HIST");
    {
        double ymax = hDtRaw->GetMaximum() * 1.05;
        TLine *lVetoRaw = new TLine(veto_cut_us, 0, veto_cut_us, ymax);
        lVetoRaw->SetLineColor(kRed); lVetoRaw->SetLineStyle(2); lVetoRaw->SetLineWidth(2); lVetoRaw->Draw();
        TLegend *lgRaw = new TLegend(0.5, 0.75, 0.88, 0.88);
        lgRaw->SetBorderSize(0); lgRaw->SetFillStyle(0);
        lgRaw->AddEntry(lVetoRaw, Form("Veto cut = %.0f #mus", veto_cut_us), "l");
        lgRaw->Draw();
    }

    // ---- panel 2: rate [Hz] ----
    c->cd(2);
    hRate->SetLineColor(kBlack); hRate->SetLineWidth(2);
    double ymax = hRate->GetMaximum() * 1.05;
    hRate->SetMinimum(0);
    hRate->SetMaximum(ymax);
    hRate->Draw("HIST");
    TLine *lBase = new TLine(0, baseline, dtMaxUs, baseline);
    lBase->SetLineColor(kGreen+2); lBase->SetLineStyle(2); lBase->SetLineWidth(2); lBase->Draw();
    TLine *lVeto = new TLine(veto_cut_us, 0, veto_cut_us, ymax);
    lVeto->SetLineColor(kRed); lVeto->SetLineStyle(2); lVeto->SetLineWidth(2); lVeto->Draw();

    TLegend *lg = new TLegend(0.5, 0.68, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    // Name the detector explicitly: this is the INNER detector's event rate,
    // not the outer veto's muon tagging rate. The two are often shown side by
    // side and a bare "Rate" invites confusing them.
    lg->AddEntry(lBase, Form("Single event rate (FADC) = %.1f Hz", baseline), "l");
    lg->AddEntry(lVeto, Form("Veto cut = %.0f #mus", veto_cut_us), "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "MuonRecoveryRate_Run%s.pdf", label.Data()));
    std::cout << "[OUTPUT] MuonRecoveryRate_Run" << label << ".pdf" << std::endl;
}

// PulseShapeCompare.C
// Overlay a handful of raw waveforms for AmBe (Run 4221) Prompt (~4.44 MeV
// gamma + proton recoil) events vs Delayed (~8 MeV n-Gd capture) events, to
// visually compare pulse shape between the two populations -- a quick,
// low-statistics companion to the PSD tail-fraction study.
//
// Scans raw PRD directly (same reader as AnalysisStep1.C) rather than Step1
// output, because Step1 does not keep the waveform array, only derived
// quantities (_qsum etc). Each waveform is pedestal-subtracted and aligned
// on its threshold-crossing sample so shapes overlay regardless of trigger
// jitter across the record window.
//
// Usage:  root -l -b -q 'PulseShapeCompare.C+(4221)'
//         root -l -b -q 'PulseShapeCompare.C+(4221, 5, 40, 20)'
//         (run, nEach, endSubrun scan limit, plotWindow samples after align)

#include <iostream>
#include <vector>
#include <algorithm>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>

#include "../Essential/HelperFunctions.cc"
#include "../Essential/Format.cc"
#include "../Essential/AnalysisCondition.h"

static const double CHARGE_TO_NPE_LOCAL = 1.6 * 0.7;

// calcPedestal is a static helper local to AnalysisStep1.C, not exported via
// HelperFunctions.cc, so it is duplicated here rather than pulling in the
// whole of AnalysisStep1.C (which would also try to run its own main logic).
struct PedResultLocal { double mean, std_dev, slope, range; };
static PedResultLocal calcPedestal(const std::vector<unsigned short> &wf, int n_ped) {
    if (n_ped > (int)wf.size()) n_ped = (int)wf.size();
    if (n_ped == 0) return {0, 0, 0, 0};
    double sum = 0, sum_sq = 0, sumX = 0, sumY = 0, sumXY = 0, sumX2 = 0;
    double minV = 1e9, maxV = -1e9;
    for (int k = 0; k < n_ped; k++) {
        double adc = wf[k];
        sum += adc; sum_sq += adc * adc;
        sumX += k; sumY += adc; sumXY += k * adc; sumX2 += k * k;
        if (adc < minV) minV = adc;
        if (adc > maxV) maxV = adc;
    }
    double mean = sum / n_ped;
    double variance = (sum_sq / n_ped) - (mean * mean);
    double std_dev = (variance > 0) ? sqrt(variance) : 0;
    double denom = (n_ped * sumX2 - sumX * sumX);
    double slope = (denom != 0) ? (n_ped * sumXY - sumX * sumY) / denom : 0;
    return {mean, std_dev, slope, maxV - minV};
}

// windowMode: 0 = AmBe defaults (4.2-4.7 MeV "prompt-like" gamma vs n-Gd
//             capture window), 1 = custom [promptLo,promptHi] /
//             [delayedLo,delayedHi] supplied by the caller (e.g. Na-22
//             511 keV annihilation / 1.275 MeV line, a GENUINE e+ source --
//             AmBe's "prompt-like" 4.44 MeV line is actually a neutron
//             inelastic-scatter gamma off 12C, not an e+ signal at all, so
//             it is only an energy-matched stand-in, not the real thing).
void PulseShapeCompare(int run, int nEach = 5, int subrunScanMax = 40, int plotWindow = 60,
                       int windowMode = 0,
                       double promptLo = 4.2, double promptHi = 4.7,
                       double delayedLo = -1, double delayedHi = -1) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char run_str[100]; sprintf(run_str, "%06d", run);

    if (windowMode == 0) {
        promptLo = 4.2; promptHi = 4.7;
        SetChannel(CH_NGD);
        delayedLo = S2_E_MIN_MEV; delayedHi = S2_E_MAX_MEV;
    }
    // windowMode == 1: use promptLo/promptHi/delayedLo/delayedHi as given.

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

    std::vector<std::vector<double>> promptWf, delayedWf;   // aligned, pedestal-subtracted, NPE-normalized

    for (int f = 0; f < nScan && (int)promptWf.size() < nEach || (int)delayedWf.size() < nEach; ++f) {
        if (f >= nScan) break;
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
            if ((int)promptWf.size() >= nEach && (int)delayedWf.size() >= nEach) break;
            chain->GetEntry(i);

            double qsum[2] = {0, 0};
            std::vector<double> aligned[2];
            bool ok = true;
            for (int ch = 0; ch < 2; ch++) {
                if (Fbit[ch] == 0 || !FFwaveform[ch]) { ok = false; break; }
                auto ped = calcPedestal(*FFwaveform[ch], PEDESTAL_RANGE);
                auto [thrADC, thrTime] = GetBinAbove(FFwaveform[ch], 0, timeWindow, ped.mean, Fthr[ch]);
                if (thrTime < 0) { ok = false; break; }
                int sIdx = std::max(0, (int)thrTime - 10);
                int eIdx = std::min((int)FFwaveform[ch]->size(), (int)thrTime + 240);
                double integral = GetQsum(FFwaveform[ch], sIdx, eIdx, ped.mean);
                double charge_pC = DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE;
                qsum[ch] = (charge_pC / CHARGE_TO_NPE_LOCAL) / _NPE_MEV;   // MeV, this channel only

                // pedestal-subtracted, threshold-aligned waveform for plotting
                for (int k = 0; k < plotWindow; k++) {
                    int idx = (int)thrTime + k;
                    double v = (idx < (int)FFwaveform[ch]->size()) ? FFwaveform[ch]->at(idx) - ped.mean : 0.0;
                    aligned[ch].push_back(v);
                }
            }
            if (!ok) continue;
            double eTot = qsum[0] + qsum[1];
            // combine channels for display: simple sum, pedestal already removed
            std::vector<double> combined(plotWindow, 0.0);
            for (int k = 0; k < plotWindow; k++) combined[k] = aligned[0][k] + aligned[1][k];

            if (eTot >= promptLo && eTot <= promptHi && (int)promptWf.size() < nEach) {
                promptWf.push_back(combined);
            } else if (eTot >= delayedLo && eTot <= delayedHi && (int)delayedWf.size() < nEach) {
                delayedWf.push_back(combined);
            }
        }
        delete chain;
    }

    std::cout << "[INFO] collected " << promptWf.size() << " prompt (~4.44 MeV) and "
              << delayedWf.size() << " delayed (~" << delayedLo << "-" << delayedHi << " MeV) waveforms\n";
    if (promptWf.empty() && delayedWf.empty()) { std::cout << "[ERROR] found none of either -- try a larger subrunScanMax.\n"; return; }

    TCanvas *c = new TCanvas("cPulse", "PulseShapeCompare", 1100, 550);
    c->Divide(2, 1);

    auto drawSet = [&](std::vector<std::vector<double>>& wfs, const char* title, Color_t col, int pad) {
        c->cd(pad);
        TLegend *lg = new TLegend(0.55, 0.60, 0.90, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.035);
        double ymax = 0;
        for (auto& wf : wfs) for (double v : wf) ymax = std::max(ymax, v);
        bool first = true;
        for (size_t i = 0; i < wfs.size(); i++) {
            TH1D *h = new TH1D(Form("%s_%zu", title, i), Form("%s;Sample (2 ns);ADC - pedestal", title),
                               plotWindow, 0, plotWindow * DT_NS);
            for (int k = 0; k < plotWindow; k++) h->SetBinContent(k+1, wfs[i][k]);
            h->SetLineColor(col - 9 + (int)i);
            h->SetLineWidth(2);
            h->SetMaximum(ymax * 1.15);
            h->SetMinimum(-50);
            h->Draw(first ? "HIST" : "HIST SAME");
            lg->AddEntry(h, Form("event %zu", i+1), "l");
            first = false;
        }
        lg->Draw();
    };

    drawSet(promptWf,  Form("Prompt (~4.44 MeV) Run %s", run_str),  kRed,  1);
    drawSet(delayedWf, Form("Delayed (~8 MeV) Run %s", run_str),    kBlue, 2);

    TString outPdf = ResultDir() + Form("PulseShapeCompare_Run%s.pdf", run_str);
    c->SaveAs(outPdf);
    std::cout << "[OUTPUT] " << outPdf << "\n";
}

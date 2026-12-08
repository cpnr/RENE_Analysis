// GainRatioCheck.C
// CHECK ONLY -- measures the NPE_B/NPE_A ratio peak per run to see whether
// the gain ratio found with the Na-22 source at the target centre in Run
// 3985 (peak = 1.462) still holds for the physics/calibration runs.
//
// AnalysisStep1.C converts BOTH channels with the same constant
// (CHARGE_TO_NPE = 1.6*0.7), so any per-channel gain difference survives
// straight into q0/q1 and therefore into _pe_sum = q0+q1. If the ratio has
// drifted between runs, the energy scale is not comparable across runs.
//
// This macro does NOT modify any data or apply any correction.
//
// Usage:  root -l -b -q 'GainRatioCheck.C+(4237)'
//         root -l -b -q 'GainRatioCheck.C+(4237, 20)'   // subrun sampling

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

void GainRatioCheck(int run, int subrunStride = 20, double veto_cut_us = 150.0,
                    double qMinNPE = 100.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);

    // ---- sample Step2 part files ----
    TString partDir = Form(SAMPLE_DIR "Step2/parts");
    TSystemDirectory d("d", partDir);
    TList *files = d.GetListOfFiles();
    std::vector<TString> parts;
    TString pref = Form("step2_Run%s_sub", run_str);
    TString suf  = Form("_veto%.0f.root", veto_cut_us);
    if (files) {
        TIter next(files); TSystemFile *sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(suf)) parts.push_back(nm);
        }
    }
    std::sort(parts.begin(), parts.end());

    TChain *t = new TChain("T_Event");
    if (parts.empty()) {
        // Some runs (e.g. 4221) only have the single merged Step2 file, no parts.
        TString single = Form(SAMPLE_DIR "Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us);
        if (t->Add(single) == 0) {
            std::cout << "[ERROR] no Step2 parts and no merged file for Run " << run_str << "\n";
            delete t; return;
        }
        std::cout << "[INFO] Run " << run_str << ": no parts, using merged Step2 file (no sampling)\n";
    } else {
        int nAdded = 0;
        for (size_t k = 0; k < parts.size(); k += subrunStride) { t->Add(partDir + "/" + parts[k]); nAdded++; }
        std::cout << "[INFO] Run " << run_str << ": sampling " << nAdded << " / " << parts.size()
                  << " Step2 files (stride=" << subrunStride << ")\n";
    }

    // Step2 exists in two on-disk formats (see Step2Reader.h):
    //   slim   : scalar branches q0, q1        (newer runs, e.g. 4237/4238)
    //   legacy : EventID structs ch0, ch1      (older runs, e.g. 4221)
    const bool slim = (t->GetBranch("q0") != nullptr);
    Float_t q0 = 0, q1 = 0;
    EventID ch0, ch1;
    if (slim) {
        t->SetBranchAddress("q0", &q0);
        t->SetBranchAddress("q1", &q1);
    } else {
        t->SetBranchAddress("ch0", &ch0);
        t->SetBranchAddress("ch1", &ch1);
    }
    std::cout << "[INFO] Step2 format: " << (slim ? "slim (q0/q1)" : "legacy (ch0/ch1)") << "\n";
    Long64_t n = t->GetEntries();
    std::cout << "[INFO] " << n << " events in sample\n";

    TH1D *hR = new TH1D("hR", Form("Run %s;Ratio (NPE_{B}/NPE_{A});Entries", run_str), 300, 0, 3);
    hR->SetDirectory(0);
    // 2D correlation, same view as the Run 3985 study
    TH2D *h2 = new TH2D("h2", Form("Run %s;NPE_{A};NPE_{B}", run_str), 300, 0, 6000, 300, 0, 6000);
    h2->SetDirectory(0);

    Long64_t nUsed = 0;
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        double a = slim ? (double)q0 : ch0._qsum;
        double b = slim ? (double)q1 : ch1._qsum;
        h2->Fill(a, b);
        // require both channels well above noise so the ratio is meaningful
        if (a < qMinNPE || b < qMinNPE) continue;
        hR->Fill(b / a);
        nUsed++;
        if ((i & 0xFFFFF) == 0) printProgress(Form("GainRatio %s", run_str), i, n);
    }
    delete t;

    // ---- Gaussian fit around the peak ----
    int bMax = hR->GetMaximumBin();
    double xMax = hR->GetBinCenter(bMax);
    double rms  = hR->GetRMS();
    TF1 *fg = new TF1("fg", "gaus", std::max(0.0, xMax - 1.5*rms), xMax + 1.5*rms);
    hR->Fit(fg, "RQ0");
    double peak = fg->GetParameter(1);
    double sig  = fg->GetParameter(2);

    printf("\n=====================================================\n");
    printf("  GainRatioCheck  Run %s   (CHECK ONLY, no correction)\n", run_str);
    printf("-----------------------------------------------------\n");
    printf("  events sampled       : %lld\n", n);
    printf("  events used (both>%.0f NPE) : %lld\n", qMinNPE, nUsed);
    printf("  histogram max at     : %.4f\n", xMax);
    printf("  Gaussian peak        : %.4f  +- %.4f (sigma)\n", peak, sig);
    printf("-----------------------------------------------------\n");
    printf("  Run 3985 (Na-22, centre) reference : 1.462\n");
    printf("  deviation from reference           : %+.2f %%\n", 100.0*(peak-1.462)/1.462);
    printf("=====================================================\n\n");

    TCanvas *c = new TCanvas("cGain", "GainRatioCheck", 1100, 500);
    c->Divide(2, 1);
    c->cd(1);
    hR->SetLineColor(kBlue+1); hR->SetLineWidth(2);
    hR->Draw("HIST");
    fg->SetLineColor(kRed); fg->SetLineWidth(2); fg->Draw("SAME");
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.038);
    tx.DrawLatex(0.50, 0.80, Form("Peak Ratio = %.3f", peak));
    tx.SetTextColor(kGray+2);
    tx.DrawLatex(0.50, 0.74, Form("Run 3985 ref = 1.462"));
    tx.SetTextColor(kRed+1);
    tx.DrawLatex(0.50, 0.68, Form("dev = %+.2f%%", 100.0*(peak-1.462)/1.462));

    c->cd(2);
    gPad->SetLogz(); gPad->SetRightMargin(0.13);
    h2->Draw("COLZ");

    c->SaveAs(Form(RESULT_DIR "GainRatioCheck_Run%s.pdf", run_str));
    std::cout << "[OUTPUT] GainRatioCheck_Run" << run_str << ".pdf\n";
}

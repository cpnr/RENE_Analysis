// RateOverTime.C
// Investigate whether Run 4238's anomalously low singles/pair rate (42x
// lower than Run 4237 despite IDENTICAL DAQ threshold settings) is due to
// a time-dependent effect (e.g. detector warm-up / HV settling right after
// being turned on) rather than a genuine steady-state difference.
//
// Reads Step2 clean singles per-subrun, bins by subrun start time (from
// Step1 T_LiveTime), and plots the S1-window singles rate vs elapsed time
// since the run started.
//
// Usage:  root -l -b -q 'RateOverTime.C+(4238)'

#include <iostream>
#include <vector>
#include <map>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

void RateOverTime(int run, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);

    // ---- per-subrun start time & duration, from Step1 T_LiveTime ----
    TFile *f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str));
    if (!f1 || f1->IsZombie()) { std::cout << "[ERROR] step1 merged file missing.\n"; return; }
    TTree *tL = (TTree*)f1->Get("T_LiveTime");
    Int_t sid; Double_t startT, endT, dur;
    tL->SetBranchAddress("subrun_id", &sid);
    tL->SetBranchAddress("start_time", &startT);
    tL->SetBranchAddress("end_time", &endT);
    tL->SetBranchAddress("duration_sec", &dur);

    std::map<int, double> subrunStart, subrunDur;
    double globalStart = 1e18;
    Long64_t nSub = tL->GetEntries();
    for (Long64_t i = 0; i < nSub; i++) {
        tL->GetEntry(i);
        subrunStart[sid] = startT;
        subrunDur[sid] = dur;
        if (startT < globalStart) globalStart = startT;
    }
    f1->Close();
    std::cout << "[INFO] " << nSub << " subruns, run start = " << globalStart << " (ns)" << std::endl;

    // ---- count S1-window singles per subrun (Step2 slim tree) ----
    std::map<int, Long64_t> nS1PerSubrun;
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
    for (auto& kv : subrunStart) {
        int subId = kv.first;
        TString part = Form(SAMPLE_DIR "Step2/parts/step2_Run%s_sub%05d%s.root", run_str, subId, vtag.Data());
        TFile *f2 = TFile::Open(part);
        if (!f2 || f2->IsZombie()) { if (f2) f2->Close(); continue; }
        TTree *t2 = (TTree*)f2->Get("T_Event");
        if (!t2) { f2->Close(); continue; }
        Float_t q0, q1;
        t2->SetBranchAddress("q0", &q0);
        t2->SetBranchAddress("q1", &q1);
        Long64_t n2 = t2->GetEntries();
        Long64_t nS1 = 0;
        for (Long64_t i = 0; i < n2; i++) {
            t2->GetEntry(i);
            double pe = q0 + q1;
            if (pe >= S1_MIN_NPE && pe <= S1_MAX_NPE) nS1++;
        }
        nS1PerSubrun[subId] = nS1;
        f2->Close();
    }

    // ---- build rate-vs-elapsed-time graph ----
    TH1D *hRate = new TH1D("hRate", Form("Run %s;Elapsed time since run start [min];S1 singles rate [Hz]", run_str),
                            (int)subrunStart.size(), 0, subrunStart.size());
    hRate->SetDirectory(0);
    int bin = 1;
    for (auto& kv : subrunStart) {
        int subId = kv.first;
        double t_min = (kv.second - globalStart) / 1e9 / 60.0;
        double d = subrunDur[subId];
        Long64_t n = nS1PerSubrun.count(subId) ? nS1PerSubrun[subId] : 0;
        double rate = (d > 0) ? n / d : 0;
        hRate->SetBinContent(bin, rate);
        hRate->GetXaxis()->SetBinLabel(bin, Form("%.0f", t_min));
        if ((bin % 20) == 0) printf("  subrun %d: t=%.1f min, dur=%.1f s, N_S1=%lld, rate=%.2f Hz\n",
                                     subId, t_min, d, n, rate);
        bin++;
    }

    TCanvas *c = new TCanvas("cRateTime", "RateOverTime", 1000, 600);
    hRate->SetLineColor(kBlue+1); hRate->SetLineWidth(2);
    hRate->GetXaxis()->SetNdivisions(510);
    hRate->Draw("HIST");
    c->SaveAs(Form(RESULT_DIR "RateOverTime_Run%s.pdf", run_str));
    std::cout << "[OUTPUT] RateOverTime_Run" << run_str << ".pdf" << std::endl;
}

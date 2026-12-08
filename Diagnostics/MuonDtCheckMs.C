// MuonDtCheckMs.C
// Extend MuonDtCheck.C to millisecond timescale to test the cosmogenic
// 9Li/8He hypothesis for the anomalous bump in the Prompt (S1) spectrum.
// 9Li  half-life 178 ms -> mean lifetime tau = 178/ln2 = 256.8 ms
// 8He  half-life 119 ms -> mean lifetime tau = 119/ln2 = 171.7 ms
// If the bump-energy S1 events cluster at short time-since-last-muon and
// their dt distribution follows an exponential with tau in that range
// (rather than being flat, as accidental/unrelated events would be),
// that's direct evidence for muon-spallation-induced background.
//
// Usage:  root -l -b -q 'MuonDtCheckMs.C+(4237, CH_NGD, 8.0, 11.0)'
//         root -l -b -q 'MuonDtCheckMs.C+(4237, CH_NH, 5.5, 6.5)'

#include <iostream>
#include <vector>
#include <unordered_map>
#include <set>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

static long long Key(int sub, int evt) { return (long long)sub * 10000000LL + evt; }

void MuonDtCheckMs(int run, int channel = CH_NGD, double bumpLo = 8.0, double bumpHi = 11.0,
        double veto_cut_us = 150.0, bool useStep4 = true, double dtMaxMs = 500.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);

    TString stepFile = Form(SAMPLE_DIR "Step3/%s_Run%s%s%s.root",
                             useStep4 ? "step4" : "step3", run_str, chTag.Data(), vtag.Data());
    TFile *fS = TFile::Open(stepFile);
    if (!fS || fS->IsZombie()) { std::cout << "[ERROR] " << stepFile << " missing." << std::endl; return; }
    TTree *tPair = (TTree*)fS->Get(useStep4 ? "T_IBD" : "T_Paired");
    if (!tPair) { std::cout << "[ERROR] pair tree missing." << std::endl; return; }

    IBD_Pair p;
    tPair->SetBranchAddress("pair", &p);
    Long64_t nPair = tPair->GetEntries();

    std::unordered_map<long long, double> energyOf;
    std::vector<long long> keys;
    std::set<int> subruns;
    keys.reserve(nPair);
    for (Long64_t i = 0; i < nPair; i++) {
        tPair->GetEntry(i);
        long long k = Key(p._s1_subrun, p._s1_evt_num);
        energyOf[k] = p._s1_energy / _NPE_MEV;
        keys.push_back(k);
        subruns.insert(p._s1_subrun);
    }
    fS->Close();
    std::cout << "[INFO] Loaded " << nPair << " S1 candidates (" << (useStep4 ? "Step4" : "Step3")
               << ") spanning " << subruns.size() << " subruns." << std::endl;

    TChain *t1 = new TChain("T_Event");
    for (int sid : subruns) {
        TString part = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, sid);
        t1->Add(part);
    }
    if (t1->GetEntries() == 0) { std::cout << "[ERROR] Step1 parts missing." << std::endl; return; }

    EventID ch0, ch1;
    t1->SetBranchAddress("ch0", &ch0);
    t1->SetBranchAddress("ch1", &ch1);
    Long64_t n1 = t1->GetEntries();
    std::cout << "[INFO] Scanning " << n1 << " Step1 events across " << subruns.size() << " subrun part files." << std::endl;

    std::unordered_map<long long, double> dtOf;   // us
    dtOf.reserve(nPair * 2);
    for (Long64_t i = 0; i < n1; i++) {
        t1->GetEntry(i);
        long long k = Key(ch0._subrun_id, ch0._event_num);
        auto it = energyOf.find(k);
        if (it != energyOf.end()) dtOf[k] = ch0._dt;
        if ((i & 0xFFFF) == 0) printProgress("Scan Step1 subruns for muon-dt", i, n1);
    }
    delete t1;
    std::cout << "[INFO] Matched " << dtOf.size() << " / " << energyOf.size() << " S1 events to Step1 dt." << std::endl;

    double dtMaxUs = dtMaxMs * 1000.0;
    int nBins = 100;
    TH2D *h2 = new TH2D("h2", Form("Run %s %s;Prompt Energy [MeV];Time since last muon [ms]", run_str, chTag.Data()),
                         120, 0, 12, nBins, 0, dtMaxMs);
    TH1D *hDtPeak = new TH1D("hDtPeak", Form("S1 in [%.1f,%.1f] MeV;Time since last muon [ms];Entries", bumpLo, bumpHi),
                              nBins, 0, dtMaxMs);
    TH1D *hDtRest = new TH1D("hDtRest", Form("S1 outside [%.1f,%.1f] MeV;Time since last muon [ms];Entries", bumpLo, bumpHi),
                              nBins, 0, dtMaxMs);
    hDtPeak->SetDirectory(0); hDtRest->SetDirectory(0);

    Long64_t nPeak = 0, nRest = 0, nNoMatch = 0;
    for (auto& k : keys) {
        auto it = dtOf.find(k);
        if (it == dtOf.end()) { nNoMatch++; continue; }
        double e  = energyOf[k];
        double dtMs = it->second / 1000.0;   // us -> ms
        if (dtMs < 0 || dtMs > dtMaxMs) continue;   // no preceding muon in range, or out of window
        h2->Fill(e, dtMs);
        if (e >= bumpLo && e <= bumpHi) { hDtPeak->Fill(dtMs); nPeak++; }
        else                            { hDtRest->Fill(dtMs); nRest++; }
    }
    std::cout << "[INFO] S1 in bump [" << bumpLo << "," << bumpHi << "] MeV: " << nPeak
              << ", outside: " << nRest << ", unmatched/out-of-range: " << nNoMatch << std::endl;

    // Exponential fit on the bump-energy dt distribution: N0*exp(-t/tau) + const(accidental floor)
    TF1 *fExp = new TF1("fExp", "[0]*exp(-x/[1])+[2]", 0, dtMaxMs);
    fExp->SetParameters(hDtPeak->GetMaximum(), 200.0, hDtPeak->GetMinimum() + 1);
    fExp->SetParNames("N0", "tau_ms", "floor");
    hDtPeak->Fit(fExp, "QR");
    double tauFit = fExp->GetParameter(1), tauErr = fExp->GetParError(1);

    const double tau_9Li = 178.0 / TMath::Log(2);   // ms
    const double tau_8He = 119.0 / TMath::Log(2);   // ms

    std::cout << "\n==========================================================\n";
    std::cout << "  MuonDtCheckMs  Run " << run_str << "  " << chTag.Data()
               << "  bump=[" << bumpLo << "," << bumpHi << "] MeV\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  Fitted tau        : %.1f +/- %.1f ms\n", tauFit, tauErr);
    std::cout << Form("  9Li  mean lifetime: %.1f ms (half-life 178 ms)\n", tau_9Li);
    std::cout << Form("  8He  mean lifetime: %.1f ms (half-life 119 ms)\n", tau_8He);
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cMuonDtMs", "MuonDtCheckMs", 1300, 550);
    c->Divide(2, 1);
    c->cd(1);
    gPad->SetLogz();
    h2->Draw("COLZ");
    TLine *l1 = new TLine(bumpLo, 0, bumpLo, dtMaxMs); l1->SetLineColor(kRed); l1->SetLineStyle(2); l1->Draw();
    TLine *l2 = new TLine(bumpHi, 0, bumpHi, dtMaxMs); l2->SetLineColor(kRed); l2->SetLineStyle(2); l2->Draw();

    c->cd(2);
    gPad->SetLogy();
    hDtRest->SetLineColor(kBlack); hDtRest->SetLineWidth(2);
    hDtPeak->SetLineColor(kRed);   hDtPeak->SetMarkerColor(kRed); hDtPeak->SetMarkerStyle(20); hDtPeak->SetMarkerSize(0.6);
    if (hDtRest->Integral() > 0) hDtRest->Scale(1.0 / hDtRest->Integral());
    hDtRest->GetYaxis()->SetTitle("Normalized (rest) / Entries (bump)");
    hDtRest->Draw("HIST");
    hDtPeak->Draw("PE SAME");
    fExp->SetLineColor(kBlue+1); fExp->SetLineWidth(2);
    fExp->Draw("SAME");

    TLegend *lg = new TLegend(0.42, 0.68, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hDtRest, "S1 outside bump (normalized)", "l");
    lg->AddEntry(hDtPeak, "S1 in bump", "p");
    lg->AddEntry(fExp,    Form("Fit: #tau=%.0f#pm%.0f ms", tauFit, tauErr), "l");
    lg->Draw();

    TLatex lat; lat.SetNDC(); lat.SetTextSize(0.035);
    lat.DrawLatex(0.42, 0.60, Form("9Li #tau=%.0f ms, 8He #tau=%.0f ms", tau_9Li, tau_8He));

    c->SaveAs(Form(RESULT_DIR "MuonDtCheckMs_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] MuonDtCheckMs_Run" << run_str << chTag.Data() << ".pdf" << std::endl;
}

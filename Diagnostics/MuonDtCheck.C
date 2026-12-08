// MuonDtCheck.C
//
// Usage:  root -l -b -q 'MuonDtCheck.C(4237, CH_NGD)'

#include <iostream>
#include <vector>
#include <unordered_map>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLine.h"
#include "TLegend.h"
#include <set>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

static long long Key(int sub, int evt) { return (long long)sub * 10000000LL + evt; }

void MuonDtCheck(int run, int channel = CH_NGD, double veto_cut_us = 150.0, bool useStep4 = true) {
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

    // Only open the specific subrun part files our S1 candidates live in --
    // avoids scanning the entire run's raw Step1 stream.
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

    std::unordered_map<long long, double> dtOf;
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

    TH2D *h2 = new TH2D("h2", Form("Run %s %s;Prompt Energy [MeV];Time since last muon [#mus]", run_str, chTag.Data()),
                         120, 0, 12, 100, 0, 2000);
    TH1D *hDtPeak = new TH1D("hDtPeak", "S1 in [8,11] MeV;Time since last muon [#mus];Entries", 100, 0, 2000);
    TH1D *hDtRest = new TH1D("hDtRest", "S1 outside [8,11] MeV;Time since last muon [#mus];Entries", 100, 0, 2000);

    Long64_t nPeak = 0, nRest = 0, nNoMatch = 0;
    for (auto& k : keys) {
        auto it = dtOf.find(k);
        if (it == dtOf.end()) { nNoMatch++; continue; }
        double e  = energyOf[k];
        double dt = it->second;
        h2->Fill(e, dt);
        if (e >= 8.0 && e <= 11.0) { hDtPeak->Fill(dt); nPeak++; }
        else                       { hDtRest->Fill(dt); nRest++; }
    }
    std::cout << "[INFO] S1 in [8,11] MeV: " << nPeak << ", outside: " << nRest
              << ", unmatched: " << nNoMatch << std::endl;

    TCanvas *c = new TCanvas("cMuonDt", "MuonDtCheck", 1300, 550);
    c->Divide(2, 1);
    c->cd(1);
    gPad->SetLogz();
    h2->Draw("COLZ");
    TLine *l1 = new TLine(8.0, 0, 8.0, 2000); l1->SetLineColor(kRed); l1->SetLineStyle(2); l1->Draw();
    TLine *l2 = new TLine(11.0, 0, 11.0, 2000); l2->SetLineColor(kRed); l2->SetLineStyle(2); l2->Draw();

    c->cd(2);
    gPad->SetLogy();
    hDtRest->SetLineColor(kBlack); hDtRest->SetLineWidth(2);
    hDtPeak->SetLineColor(kRed);   hDtPeak->SetLineWidth(2);
    if (hDtRest->Integral() > 0) hDtRest->Scale(1.0 / hDtRest->Integral());
    if (hDtPeak->Integral() > 0) hDtPeak->Scale(1.0 / hDtPeak->Integral());
    hDtRest->GetYaxis()->SetTitle("Normalized");
    hDtRest->Draw("HIST");
    hDtPeak->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.5, 0.7, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hDtRest, "S1 outside [8,11] MeV", "l");
    lg->AddEntry(hDtPeak, "S1 in [8,11] MeV (bump)", "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "MuonDtCheck_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] MuonDtCheck_Run" << run_str << chTag.Data() << ".pdf" << std::endl;
}

// Source/SourceSpectra.C
//   Charge spectra of one run from the current Step2 output, as rate (Hz/bin).
//   Input for Source/SourceBkgSubtraction.C.
//
// Usage:   root -l -b -q 'Source/SourceSpectra.C(4221)'
// Output:  <SAMPLE_DIR>Results_Step2/Result_Run<run>.root
//            Main_Q_ch0, Main_Q_ch1, hTotQ              after the muon veto
//            Main_Q_raw_ch0, Main_Q_raw_ch1, hTotQ_raw  before the muon veto

#include <cstdio>
#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

void SourceSpectra(int run, double veto_cut_us = MUON_VETO_US) {
    const int NBIN = 800; const double QMAX = 8000;   // NPE, same binning as the stored source results
    TString rs = Form("%06d", run);
    TChain* t = OpenStep2Clean(rs.Data(), veto_cut_us);
    if (!t || t->GetEntries() == 0) { printf("[ERROR] no Step2 events for run %s\n", rs.Data()); return; }
    double live = 0, dead = MuonVetoDeadSec(rs.Data(), veto_cut_us, &live);
    if (live <= 0) { printf("[ERROR] no live time for run %s (run AnalysisStep1/2 first)\n", rs.Data()); return; }

    const bool slim = t->GetBranch("q0") != nullptr;
    Float_t q0 = 0, q1 = 0; Double_t dtmu = -1; EventID c0, c1;
    if (slim) { t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("dt_mu", &dtmu); }
    else      { t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1); }

    TH1D* hQ[2]; TH1D* hQraw[2];
    for (int i = 0; i < 2; i++) {
        hQ[i]    = new TH1D(Form("Main_Q_ch%d", i),     Form("Charge PMT %c;NPE;Rate (Hz/bin)", 'A' + i), NBIN / 2, 0, QMAX / 2);
        hQraw[i] = new TH1D(Form("Main_Q_raw_ch%d", i), Form("Charge PMT %c;NPE;Rate (Hz/bin)", 'A' + i), NBIN / 2, 0, QMAX / 2);
        hQ[i]->Sumw2(); hQraw[i]->Sumw2();
    }
    TH1D* hTot    = new TH1D("hTotQ",     "Total charge;NPE;Rate (Hz/bin)", NBIN, 0, QMAX); hTot->Sumw2();
    TH1D* hTotRaw = new TH1D("hTotQ_raw", "Total charge;NPE;Rate (Hz/bin)", NBIN, 0, QMAX); hTotRaw->Sumw2();

    Long64_t n = t->GetEntries(), nPass = 0;
    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        double a = slim ? q0 : c0._qsum, b = slim ? q1 : c1._qsum, dt = slim ? dtmu : c0._dt;
        hQraw[0]->Fill(a); hQraw[1]->Fill(b); hTotRaw->Fill(a + b);
        if (dt >= 0 && dt <= veto_cut_us) continue;   // inside the muon veto window
        hQ[0]->Fill(a); hQ[1]->Fill(b); hTot->Fill(a + b); nPass++;
    }
    for (int i = 0; i < 2; i++) { hQ[i]->Scale(1.0 / (live - dead)); hQraw[i]->Scale(1.0 / live); }
    hTot->Scale(1.0 / (live - dead)); hTotRaw->Scale(1.0 / live);

    TString outDir = SAMPLE_DIR "Results_Step2/"; gSystem->mkdir(outDir, true);
    TFile fo(outDir + Form("Result_Run%s.root", rs.Data()), "RECREATE");
    for (int i = 0; i < 2; i++) { hQ[i]->Write(); hQraw[i]->Write(); }
    hTot->Write(); hTotRaw->Write(); fo.Close();
    printf("Run %s: %lld events, %lld after veto, live %.1f s, veto dead %.1f s, rate %.2f Hz -> %sResult_Run%s.root\n",
           rs.Data(), n, nPass, live, dead, nPass / (live - dead), outDir.Data(), rs.Data());
}

// MultiplicityDiag.C
// Diagnose the Step4 multiplicity (isolation) cut: for every Step3 pair
// (T_Paired, BEFORE the multiplicity cut), look at how close the nearest
// preceding/following neighbor event is, and how many pairs actually get
// rejected by the ISO_PRE_US / ISO_POST_US windows.
//
// Usage:  root -l -b -q 'MultiplicityDiag.C+(4237, CH_NGD)'
//         root -l -b -q 'MultiplicityDiag.C+("004237+004238", CH_NGD)'   (merged runs, no "Run" prefix)

#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"

static void MultiplicityDiagImpl(TString run_str, int channel, double veto_cut_us) {
    gStyle->SetOptStat(0);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);

    TFile *f = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", run_str.Data(), chTag.Data(), vtag.Data()));
    if (!f || f->IsZombie()) { std::cout << "[ERROR] step3 file missing.\n"; return; }
    TTree *t = (TTree*)f->Get("T_Paired");
    if (!t) { std::cout << "[ERROR] T_Paired missing.\n"; return; }

    IBD_Pair p;
    t->SetBranchAddress("pair", &p);
    Long64_t n = t->GetEntries();

    double preMaxUs  = ISO_PRE_US  * 3;
    double postMaxUs = ISO_POST_US * 3;
    TH1D *hPre  = new TH1D("hPre",  Form("Run %s %s;S1 #minus prev event time [#mus];Pairs", run_str.Data(), chTag.Data()),
                            60, 0, preMaxUs);
    TH1D *hPost = new TH1D("hPost", Form("Run %s %s;Next event #minus S2 time [#mus];Pairs", run_str.Data(), chTag.Data()),
                            60, 0, postMaxUs);
    hPre->SetDirectory(0); hPost->SetDirectory(0);

    Long64_t nPreHasNeighbor = 0, nPostHasNeighbor = 0;
    Long64_t nRejPre = 0, nRejPost = 0, nRejEither = 0, nPass = 0;

    for (Long64_t i = 0; i < n; i++) {
        t->GetEntry(i);
        bool preActive  = (p._prev_energy >= LOWER_LIMIT);
        bool postActive = (p._next_energy >= LOWER_LIMIT);

        double dtPre  = p._s1_abs_time - p._prev_t_us;
        double dtPost = p._next_t_us   - p._s2_abs_time;

        if (preActive)  { hPre->Fill(dtPre);  nPreHasNeighbor++; }
        if (postActive) { hPost->Fill(dtPost); nPostHasNeighbor++; }

        bool rejPre  = preActive  && (dtPre  < ISO_PRE_US);
        bool rejPost = postActive && (dtPost < ISO_POST_US);
        if (rejPre)  nRejPre++;
        if (rejPost) nRejPost++;
        if (rejPre || rejPost) nRejEither++; else nPass++;
    }
    f->Close();

    std::cout << "\n==========================================================\n";
    std::cout << "  MultiplicityDiag  Run " << run_str.Data() << "  " << chTag.Data() << "\n";
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  Total pairs (T_Paired)          : %lld\n", n);
    std::cout << Form("  ISO_PRE_US / ISO_POST_US        : %.0f / %.0f us\n", ISO_PRE_US, ISO_POST_US);
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  Pairs with active prev neighbor  : %lld  (%.1f%%)\n", nPreHasNeighbor,  100.0*nPreHasNeighbor/n);
    std::cout << Form("  Pairs with active next neighbor  : %lld  (%.1f%%)\n", nPostHasNeighbor, 100.0*nPostHasNeighbor/n);
    std::cout << "----------------------------------------------------------\n";
    std::cout << Form("  Rejected by PRE  window          : %lld  (%.1f%%)\n", nRejPre,  100.0*nRejPre/n);
    std::cout << Form("  Rejected by POST window          : %lld  (%.1f%%)\n", nRejPost, 100.0*nRejPost/n);
    std::cout << Form("  Rejected by EITHER (Step4 loss)  : %lld  (%.1f%%)\n", nRejEither, 100.0*nRejEither/n);
    std::cout << Form("  Passed multiplicity cut          : %lld  (%.1f%%)\n", nPass, 100.0*nPass/n);
    std::cout << "==========================================================\n\n";

    TCanvas *c = new TCanvas("cMultDiag", "MultiplicityDiag", 1200, 550);
    c->Divide(2, 1);

    c->cd(1);
    hPre->SetLineColor(kBlack); hPre->SetLineWidth(2);
    hPre->Draw("HIST");
    TLine *l1 = new TLine(ISO_PRE_US, 0, ISO_PRE_US, hPre->GetMaximum()*1.05);
    l1->SetLineColor(kRed); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
    TLegend *lg1 = new TLegend(0.4, 0.78, 0.88, 0.88);
    lg1->SetBorderSize(0); lg1->SetFillStyle(0);
    lg1->AddEntry(l1, Form("ISO_PRE_US = %.0f #mus", ISO_PRE_US), "l");
    lg1->Draw();

    c->cd(2);
    hPost->SetLineColor(kBlack); hPost->SetLineWidth(2);
    hPost->Draw("HIST");
    TLine *l2 = new TLine(ISO_POST_US, 0, ISO_POST_US, hPost->GetMaximum()*1.05);
    l2->SetLineColor(kRed); l2->SetLineStyle(2); l2->SetLineWidth(2); l2->Draw();
    TLegend *lg2 = new TLegend(0.4, 0.78, 0.88, 0.88);
    lg2->SetBorderSize(0); lg2->SetFillStyle(0);
    lg2->AddEntry(l2, Form("ISO_POST_US = %.0f #mus", ISO_POST_US), "l");
    lg2->Draw();

    c->SaveAs(Form(RESULT_DIR "MultiplicityDiag_Run%s%s.pdf", run_str.Data(), chTag.Data()));
    std::cout << "[OUTPUT] MultiplicityDiag_Run" << run_str.Data() << chTag.Data() << ".pdf" << std::endl;
}

void MultiplicityDiag(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    MultiplicityDiagImpl(run_str, channel, veto_cut_us);
}

void MultiplicityDiag(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0) {
    MultiplicityDiagImpl(runTag, channel, veto_cut_us);
}

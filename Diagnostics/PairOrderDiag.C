// PairOrderDiag.C
// Usage:  root -l -b -q 'PairOrderDiag.C(4221, CH_NGD)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void PairOrderDiag(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    auto isS1 = [](const S1S2_Candidate& e){ return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e){ return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };
    auto inWin = [](double dt){ return dt >= DT_MIN_US && dt <= DT_MAX_US; };

    int nb = 40;
    TH1D *hA = new TH1D("hA", Form("dt-binned pair count  Run %s %s;#Deltat [#mus];Pairs", run_str, chTag.Data()),
                         nb, DT_MIN_US, DT_MAX_US);
    TH1D *hC = new TH1D("hC", "", nb, DT_MIN_US, DT_MAX_US);
    TH1D *hMult = new TH1D("hMult", Form("S2-per-S1 multiplicity (all-pairs)  %s;# S2 matches for this S1;S1 count", chTag.Data()),
                            10, 0, 10);

    // (A) consecutive
    for (size_t i = 1; i + 2 < ev.size(); ) {
        const auto& s1 = ev[i];
        const auto& s2 = ev[i+1];
        if (isS1(s1) && isS2(s2) && inWin(s2._t_us - s1._t_us)) { hA->Fill(s2._t_us - s1._t_us); i += 3; }
        else i += 1;
    }

    // (C) all-pairs, + per-S1 multiplicity
    Long64_t nS1Total = 0, nS1WithMatch = 0;
    for (size_t i = 0; i < ev.size(); ++i) {
        const auto& s1 = ev[i];
        if (!isS1(s1)) continue;
        nS1Total++;
        int nMatch = 0;
        for (size_t j = i + 1; j < ev.size(); ++j) {
            double dt = ev[j]._t_us - s1._t_us;
            if (dt > DT_MAX_US) break;
            if (dt < DT_MIN_US) continue;
            if (isS2(ev[j])) { hC->Fill(dt); nMatch++; }
        }
        if (nMatch > 0) { nS1WithMatch++; hMult->Fill(std::min(nMatch, 9)); }
    }

    printf("\n==========================================================\n");
    printf("  S1 with >=1 all-pairs match : %lld / %lld total S1  (%.2f%%)\n",
           nS1WithMatch, nS1Total, 100.0*nS1WithMatch/nS1Total);
    for (int b = 1; b <= hMult->GetNbinsX(); ++b) {
        if (hMult->GetBinContent(b) > 0)
            printf("    S1 matched to %d S2's : %.0f S1's\n", b-1, hMult->GetBinContent(b));
    }
    printf("==========================================================\n\n");

    TCanvas *c = new TCanvas("cDiag", "PairOrderDiag", 1300, 550);
    c->Divide(2, 1);
    c->cd(1);
    gPad->SetLogy();
    hA->SetLineColor(kBlack); hA->SetLineWidth(2);
    hC->SetLineColor(kBlue+1); hC->SetLineWidth(2);
    hC->Draw("HIST");
    hA->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.55, 0.75, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hA, "(A) consecutive", "l");
    lg->AddEntry(hC, "(C) all-pairs", "l");
    lg->Draw();

    c->cd(2);
    gPad->SetLogy();
    hMult->SetLineColor(kRed+1); hMult->SetLineWidth(2);
    hMult->Draw("HIST");

    c->SaveAs(Form(RESULT_DIR "PairOrderDiag_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] PairOrderDiag_Run" << run_str << chTag.Data() << ".pdf\n";
}

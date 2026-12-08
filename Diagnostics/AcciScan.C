// Scan the accidental (off-window) START position to check the random floor is flat.
// Each window has the SAME width as the coincidence window (DT_MAX_US), only the
// start time slides outward.  A flat N vs start = well-defined accidental floor.
//
// Usage:  root -l -b -q 'AcciScan.C(4221, CH_NGD)'
//         root -l -b -q 'AcciScan.C(4221, CH_NH)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TLatex.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void AcciScan(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "");

    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    double W = DT_MAX_US;   // window width = coincidence width

    std::vector<double> starts;
    for (double m = 3; m <= 14; m += 1.0) starts.push_back(m * W);   
    int nS = starts.size();

    double scanMax = starts.back() + W + W; 
    int nb = (int)(scanMax / W) + 1;
    TH1D *hDt = new TH1D("hDt", Form("dT  Run %s %s;#Deltat [#mus];Events / %.0f #mus", run_str, chTag.Data(), W),
            nb, 0, nb * W);
    TH1D *hDtMult = new TH1D("hDtMult", "", nb, 0, nb * W);   // dT after multiplicity (x1.0) cut

    std::vector<Long64_t> nAcciCons(nS, 0);      // consecutive (next-event-only) method
    std::vector<Long64_t> nAcciAll(nS, 0);   // all-pairs (intermediate events ignored)
    Long64_t nCoinc = 0;
    /*
    // --- (1) consecutive method: only adjacent pair (i, i+1) ---
    for (size_t i = 1; i + 1 < ev.size(); ) {
    const auto& s1 = ev[i];
    const auto& s2 = ev[i+1];
    bool pass = (s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE &&
    s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE);
    double dt = s2._t_us - s1._t_us;
    if (pass && dt > 0 && dt < scanMax) {
    hDt->Fill(dt);
    if (dt >= DT_MIN_US && dt <= DT_MAX_US) nCoinc++;
    for (int k = 0; k < nS; ++k)
    if (dt >= starts[k] && dt < starts[k] + W) nAcciCons[k]++;
    i += 2;
    } else i += 1;
    }
    */

    const int nEbin = 48; const double eLo = 0, eHi = 12;   // 0.25 MeV/bin
    std::vector<TH1D*> hP(nS), hD(nS);
    int cols[] = { kBlack, kRed+1, kBlue+1, kGreen+2, kMagenta+1, kOrange+7, kCyan+2, kSpring+4,
        kViolet+1, kAzure+1, kPink+7, kTeal+2 };
    for (int k = 0; k < nS; ++k) {
        hP[k] = new TH1D(Form("hPacc%d", k), Form("Prompt (Accidental)  %s;Energy [MeV];Events / 0.25 MeV", chTag.Data()), nEbin, eLo, eHi);
        hD[k] = new TH1D(Form("hDacc%d", k), Form("Delayed (Accidental)  %s;Energy [MeV];Events / 0.25 MeV", chTag.Data()), nEbin, eLo, eHi);
        hP[k]->SetLineColor(cols[k % 12]); hP[k]->SetLineWidth(2);
        hD[k]->SetLineColor(cols[k % 12]); hD[k]->SetLineWidth(2);
    }

    for (size_t i = 1; i < ev.size(); ++i) {
        const auto& s1 = ev[i];
        if (!(s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE)) continue;
        const auto& prev = ev[i-1];
        for (size_t j = i + 1; j < ev.size(); ++j) {
            double dt = ev[j]._t_us - s1._t_us;
            if (dt >= scanMax) break;
            const auto& s2 = ev[j];
            if (!(s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE)) continue;
            const auto& next = (j + 1 < ev.size()) ? ev[j+1] : ev[j];

            hDt->Fill(dt);   // raw candidates, no multiplicity (reference curve only)

            // --- multiplicity (isolation) cut at fixed scale x1.0 ---
            bool pass = true;
            if (prev._pe_sum >= LOWER_LIMIT && s1._t_us - prev._t_us < ISO_PRE_US)  pass = false;
            if (next._pe_sum >= LOWER_LIMIT && next._t_us - s2._t_us < ISO_POST_US) pass = false;
            if (!pass) continue;

            // --- everything below is AFTER multiplicity ---
            hDtMult->Fill(dt);
            if (dt >= DT_MIN_US && dt <= DT_MAX_US) nCoinc++;
            for (int k = 0; k < nS; ++k)
                if (dt >= starts[k] && dt < starts[k] + W) nAcciAll[k]++;

            for (int k = 0; k < nS; ++k) {
                if (dt >= starts[k] && dt < starts[k] + W) {
                    hP[k]->Fill(s1._pe_sum / _NPE_MEV);
                    hD[k]->Fill(s2._pe_sum / _NPE_MEV);
                }
            }
        }
    }

    double sum = 0;    for (auto v : nAcciCons)    sum += v;
    double sumA = 0;   for (auto v : nAcciAll) sumA += v;
    double meanAcciCons    = nS > 0 ? sum  / nS : 0;
    double meanAcciAll = nS > 0 ? sumA / nS : 0;

    printf("\n=====================================================\n");
    printf("  Accidental window scan  Run %s  %s   (width = %.0f us)\n", run_str, chTag.Data(), W);
    printf("-----------------------------------------------------\n");
    printf("  (all counts below are AFTER multiplicity x1.0 cut)\n");
    printf("  Coincidence [%.0f,%.0f] us : %lld\n", DT_MIN_US, DT_MAX_US, nCoinc);
    printf("  %10s %14s %14s\n", "start[us]", "consecutive", "all-pairs");
    for (int k = 0; k < nS; ++k)
        printf("  %10.0f %14lld %14lld\n", starts[k], nAcciCons[k], nAcciAll[k]);
    printf("  mean: consecutive = %.1f (dev %.1f%%) | all-pairs = %.1f (dev %.1f%%)\n",
            meanAcciCons, 100.0*(nAcciCons.back()-nAcciCons.front())/(meanAcciCons>0?meanAcciCons:1),
            meanAcciAll, 100.0*(nAcciAll.back()-nAcciAll.front())/(meanAcciAll>0?meanAcciAll:1));
    printf("=====================================================\n\n");

    // ---- Canvas: dT | floor stability (top) ; Prompt | Delayed spectra per window (bottom) ----
    TCanvas *c = new TCanvas("cScan", "AcciScan", 1300, 1100);
    c->Divide(2, 2);

    // pad 1: dT distribution, coincidence + all off-windows shaded
    c->cd(1);
    gPad->SetLogy(); gPad->SetLeftMargin(0.14);
    hDt->SetLineColor(kBlack); hDt->SetLineWidth(2);
    hDt->SetMinimum(0.5);
    hDt->GetXaxis()->SetRangeUser(0, scanMax);
    hDt->SetMaximum(hDt->GetMaximum() * 30);
    hDt->Draw("HIST");

    // coincidence / accidental shading is drawn on hDtMult (AFTER multiplicity cut)
    TH1D *hC = (TH1D*)hDtMult->Clone("hC");
    for (int b = 1; b <= hDtMult->GetNbinsX(); ++b)
        if (!(hDtMult->GetBinCenter(b) >= DT_MIN_US && hDtMult->GetBinCenter(b) <= DT_MAX_US)) hC->SetBinContent(b, 0);
    hC->SetFillColorAlpha(kGreen+2, 0.45); hC->SetLineWidth(0); hC->Draw("HIST SAME");

    for (int k = 0; k < nS; ++k) {
        TH1D *hO = (TH1D*)hDtMult->Clone(Form("hO%d", k));
        for (int b = 1; b <= hDtMult->GetNbinsX(); ++b) {
            double xc = hDtMult->GetBinCenter(b);
            if (!(xc >= starts[k] && xc < starts[k] + W)) hO->SetBinContent(b, 0);
        }
        hO->SetFillColorAlpha(kOrange+7, (k % 2) ? 0.35 : 0.6); hO->SetLineWidth(0);
        hO->Draw("HIST SAME");
    }
    hDt->Draw("HIST SAME");

    hDtMult->SetLineColor(kBlue+1); hDtMult->SetLineWidth(2);
    hDtMult->Draw("HIST SAME");

    TLegend *lg = new TLegend(0.45, 0.72, 0.92, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.04);
    lg->AddEntry(hDt,"IBD Candidates", "l");
    lg->AddEntry(hDtMult, "Multiplicity cut (#times1.0)", "l");
    lg->AddEntry(hC, "Coincidence", "f");
    lg->AddEntry((TObject*)nullptr,"#DeltaT", "f");
    lg->Draw();

    // pad 2: N_acci vs start position -- consecutive vs all-pairs
    c->cd(2);
    gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.13); gPad->SetGridy();
    //  TGraph *gC = new TGraph(nS);   // consecutive (orange)
    TGraph *gA = new TGraph(nS);   // all-pairs   (blue)
    for (int k = 0; k < nS; ++k) {/* gC->SetPoint(k, starts[k], nAcciCons[k]);*/ gA->SetPoint(k, starts[k], nAcciAll[k]); }

    double yHi = std::max(meanAcciCons, meanAcciAll) * 1.6;
    gA->SetTitle(Form("Number of Accidental%s;#DeltaT [#mus];N_{acci} / %.0f #mus", chTag.Data(), W));
    gA->SetMarkerStyle(21); gA->SetMarkerSize(1.3); gA->SetMarkerColor(kBlue+1);
    gA->SetLineColor(kBlue+1); gA->SetLineWidth(2);
    //gA->SetMinimum(0); gA->SetMaximum(yHi);
    gA->Draw("APL");
    gA->GetYaxis()->SetTitleOffset(1.6);

    //gC->SetMarkerStyle(20); gC->SetMarkerSize(1.3); gC->SetMarkerColor(kOrange+7);
    //gC->SetLineColor(kOrange+7); gC->SetLineWidth(2);
    //gC->Draw("PL SAME");

    TLine *lmA = new TLine(starts.front(), meanAcciAll, starts.back(), meanAcciAll);
    lmA->SetLineColor(kBlue+1); lmA->SetLineStyle(2); lmA->SetLineWidth(2); //lmA->Draw();

    TLegend *lg2 = new TLegend(0.60, 0.70, 0.92, 0.86);
    lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextFont(132); lg2->SetTextSize(0.04);
    lg2->AddEntry(gA, "Accidental events", "pl");
    //lg2->AddEntry(gC, "consecutive (biased)", "pl");
    lg2->Draw();

    c->cd(3);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.1);
    double pMax = 0; for (auto h : hP) pMax = std::max(pMax, h->GetMaximum());
    hP[0]->SetMaximum(pMax * 1.35);
    hP[0]->SetTitle(Form("Prompt energy %s;Energy [MeV];Events / 0.25 MeV", chTag.Data()));
    hP[0]->Draw("HIST");
    
    for (int k = 1; k < nS; ++k) hP[k]->Draw("HIST SAME");
    TLegend *lgP = new TLegend(0.60, 0.55, 0.92, 0.90);
    lgP->SetBorderSize(0); lgP->SetFillStyle(0); lgP->SetTextFont(132); lgP->SetTextSize(0.03);
    for (int k = 0; k < nS; ++k) lgP->AddEntry(hP[k], Form("#DeltaT %.0f #mus", starts[k]), "l");
    lgP->Draw();

    c->cd(4);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.1);
    double dMax = 0; for (auto h : hD) dMax = std::max(dMax, h->GetMaximum());
    hD[0]->SetMaximum(dMax * 1.35);
    hD[0]->SetTitle(Form("Delayed energy %s;Energy [MeV];Events / 0.25 MeV", chTag.Data()));
    hD[0]->Draw("HIST");
    if(channel == CH_NGD) hD[0]->GetXaxis()->SetRangeUser(7, 11);
    else hD[0]->GetXaxis()->SetRangeUser(1,4);
    for (int k = 1; k < nS; ++k) hD[k]->Draw("HIST SAME");
    //for (double x : {S2_E_MIN_MEV, S2_E_MAX_MEV}) {
    //    TLine *l = new TLine(x, 0, x, dMax * 1.35); l->SetLineColor(kGray+2);
     //   l->SetLineStyle(2); l->Draw();
    //}
    TLegend *lgD = new TLegend(0.60, 0.55, 0.92, 0.86);
    lgD->SetBorderSize(0); lgD->SetFillStyle(0); lgD->SetTextFont(132); lgD->SetTextSize(0.03);
    for (int k = 0; k < nS; ++k) lgD->AddEntry(hD[k], Form("#DeltaT %.0f #mus", starts[k]), "l");
    lgD->Draw();

    c->SaveAs(Form(RESULT_DIR "AcciScan_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] AcciScan_Run" << run_str << chTag.Data() << ".pdf\n";
}

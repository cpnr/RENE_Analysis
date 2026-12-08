// Usage:  root -l -b -q 'SpecVsCut.C(4221, CH_NGD)'   // AmBe signal
//         root -l -b -q 'SpecVsCut.C(4237, CH_NH)'    // BKG

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TGraph.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TColor.h"
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

void SpecVsCut(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    // Multiplicity STRENGTH scan: scale both ISO_PRE and ISO_POST by these
    // factors relative to the channel default (1.0). 0 = multiplicity OFF.
    std::vector<double> isoList = { 0, 0.5, 1.0, 1.5, 2.0 };

    gStyle->SetOptStat(0);
    // Times New Roman (ROOT font 132) for all text
    gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "XYZ");   // axis titles
    gStyle->SetLabelFont(132, "XYZ");   // axis labels
    gStyle->SetTitleFont(132, "");      // pad/histogram title
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    double basePre  = ISO_PRE_US;    // channel-default isolation windows (= scale 1.0)
    double basePost = ISO_POST_US;

    TChain *t = OpenStep2Clean(run_str, veto_cut_us);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    const int nb = 48; const double eLo = 0, eHi = 12;   // 0.25 MeV/bin
    double dLo = (channel == CH_NH) ? 1.0 : 4.0, dHi = (channel == CH_NH) ? 5.0 : 12.0;

    int nCuts = isoList.size();
    std::vector<TH1D*> hD(nCuts), hP(nCuts);
    std::vector<Long64_t> nCoincMult(nCuts, 0);
    int cols[] = { kBlack, kRed+1, kBlue+1, kGreen+2, kMagenta+1, kOrange+7 };

    TString yT = Form("Events / %.2f MeV", (eHi - eLo) / nb);   // = Events / 0.25 MeV
    for (int k = 0; k < nCuts; ++k) {
        hD[k] = new TH1D(Form("hD%d",k), Form("Delayed S2  Run %s %s;Energy [MeV];%s", run_str, chTag.Data(), yT.Data()), nb, eLo, eHi);
        hP[k] = new TH1D(Form("hP%d",k), Form("Prompt S1  Run %s %s;Energy [MeV];%s", run_str, chTag.Data(), yT.Data()), nb, eLo, eHi);
        hD[k]->SetLineColor(cols[k%6]); hD[k]->SetLineWidth(2);
        hP[k]->SetLineColor(cols[k%6]); hP[k]->SetLineWidth(2);
    }

    for (int k = 0; k < nCuts; ++k) {
        ISO_PRE_US  = basePre  * isoList[k];   // scale both windows together
        ISO_POST_US = basePost * isoList[k];
        for (size_t i = 1; i + 2 < ev.size(); ) {
            const auto& prev = ev[i-1];
            const auto& s1   = ev[i];
            const auto& s2   = ev[i+1];
            const auto& next = ev[i+2];
            bool ok = (s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE &&
                    s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE);
            double dt = s2._t_us - s1._t_us;
            if (ok && dt >= DT_MIN_US && dt <= DT_MAX_US) {
                bool pass = true;
                if (isoList[k] > 0) {   // multiplicity (0 = off)
                    if (prev._pe_sum >= LOWER_LIMIT && s1._t_us - prev._t_us < ISO_PRE_US)  pass = false;
                    if (next._pe_sum >= LOWER_LIMIT && next._t_us - s2._t_us < ISO_POST_US) pass = false;
                }
                if (pass) {
                    hP[k]->Fill(s1._pe_sum / _NPE_MEV);
                    hD[k]->Fill(s2._pe_sum / _NPE_MEV);
                    nCoincMult[k]++;
                }
                i += 3;
            } else i += 1;
        }
    }

    // ==========================================================
    //  ACCIDENTAL background vs same multiplicity strengths.
    //  Collect all-pairs off-window accidentals ONCE (expensive),
    //  storing each pair's isolation info, then apply every strength.
    // ==========================================================
    struct AccPair { double prevE, prevGap, nextE, nextGap; };
    std::vector<AccPair> accPairs;
    double accLo = DT_ACCI_US, accHi = DT_ACCI_US + DT_MAX_US;
    for (size_t i = 1; i < ev.size(); ++i) {
        const auto& s1 = ev[i];
        if (!(s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE)) continue;
        for (size_t j = i + 1; j < ev.size(); ++j) {
            double dt = ev[j]._t_us - s1._t_us;
            if (dt > accHi) break;
            if (dt < accLo) continue;
            const auto& s2 = ev[j];
            if (!(s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE)) continue;
            const auto& prev = ev[i-1];
            const auto& next = (j + 1 < ev.size()) ? ev[j+1] : ev[j];
            accPairs.push_back({ prev._pe_sum, s1._t_us - prev._t_us,
                    next._pe_sum, next._t_us - s2._t_us });
        }
    }

    // accidental count after each multiplicity strength
    std::vector<Long64_t> nAcciMult(nCuts, 0);
    for (int k = 0; k < nCuts; ++k) {
        double isoPre = basePre * isoList[k], isoPost = basePost * isoList[k];
        for (const auto& a : accPairs) {
            bool pass = true;
            if (isoList[k] > 0) {
                if (a.prevE >= LOWER_LIMIT && a.prevGap < isoPre)  pass = false;
                if (a.nextE >= LOWER_LIMIT && a.nextGap < isoPost) pass = false;
            }
            if (pass) nAcciMult[k]++;
        }
    }

    // Signal (accidental-subtracted), efficiency and FOM per strength.
    //   S[k] = coincidence - accidental ;  B[k] = accidental
    //   eps_S = S[k]/S[0] ;  FOM = eps_S / sqrt(B)  (shown relative to no-cut)
    std::vector<double> S(nCuts), B(nCuts), epsS(nCuts), fom(nCuts);
    for (int k = 0; k < nCuts; ++k) {
        S[k]    = (double)nCoincMult[k] - (double)nAcciMult[k];
        B[k]    = (double)nAcciMult[k];
        epsS[k] = S[0] > 0 ? S[k] / S[0] : 0.0;
        fom[k]  = B[k] > 0 ? epsS[k] / std::sqrt(B[k]) : 0.0;
    }
    double fom0 = fom[0] > 0 ? fom[0] : 1.0;                  // normalize to no-cut
    int kBest = 0; for (int k = 1; k < nCuts; ++k) if (fom[k] > fom[kBest]) kBest = k;

    printf("\n=====================================================\n");
    printf("  Cut efficiency vs Mult. strength  Run %s  %s   (S2 [%.2f,%.2f] MeV, DT [%.0f,%.0f] us, base ISO pre/post=%.0f/%.0f us)\n",
            run_str, chTag.Data(), S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, basePre, basePost);
    printf("-----------------------------------------------------\n");
    printf("  %6s %11s %11s %11s %9s %9s\n", "scale", "pre/post", "Signal", "Acci(B)", "eps_S[%]", "FOM/FOM0");
    for (int k = 0; k < nCuts; ++k)
        printf("  %6.1f %5.0f/%-5.0f %11.0f %11.0f %8.1f%% %8.2f%s\n",
                isoList[k], basePre*isoList[k], basePost*isoList[k], S[k], B[k],
                100.0*epsS[k], fom[k]/fom0, k == kBest ? "  <== best" : "");
    printf("=====================================================\n\n");

    TCanvas *c = new TCanvas("cSV", "Spectrum vs cut", 1900, 600);
    c->Divide(3,1);

    // pad 1: Prompt (S1)
    c->cd(1);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
    hP[0]->Draw("HIST");
    for (int k = 1; k < nCuts; ++k) hP[k]->Draw("HIST SAME");
    TLegend *lg = new TLegend(0.55, 0.66, 0.90, 0.90);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.038); lg->SetTextFont(132);
    for (int k = 0; k < nCuts; ++k)
        lg->AddEntry(hP[k], isoList[k] == 0
                ? "No mult."
                : Form("#times%.1f (effi._{S}=%.0f%%)", isoList[k], 100.0*epsS[k]), "l");
    lg->Draw();

    // pad 2: Delayed (S2)
    c->cd(2);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.1);
    hD[0]->GetXaxis()->SetRangeUser(dLo, dHi);
    hD[0]->Draw("HIST");
    for (int k = 1; k < nCuts; ++k) hD[k]->Draw("HIST SAME");
    for (double x : {S2_E_MIN_MEV, S2_E_MAX_MEV}) {
        TLine *l = new TLine(x, 0, x, hD[0]->GetMaximum()); l->SetLineColor(kGray+2);
        l->SetLineStyle(2); l->Draw();
    }

    // pad 3: signal efficiency, accidental (relative), and FOM vs strength
    c->cd(3);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.12); gPad->SetGridy();
    TGraph *gEps = new TGraph(nCuts), *gB = new TGraph(nCuts), *gFom = new TGraph(nCuts);
    for (int k = 0; k < nCuts; ++k) {
        gEps->SetPoint(k, isoList[k], epsS[k]);                 // 0..1
        gB  ->SetPoint(k, isoList[k], B[0] > 0 ? B[k]/B[0] : 0); // 0..1 (relative accidental)
        gFom->SetPoint(k, isoList[k], fom[k]/fom0);              // relative FOM
    }
    gEps->SetTitle(Form("Cut efficiency  %s;Mult. strength (#times);ratio / FOM", chTag.Data()));
    gEps->SetLineColor(kBlue+1);  gEps->SetMarkerColor(kBlue+1);  gEps->SetMarkerStyle(20); gEps->SetLineWidth(2);
    gB  ->SetLineColor(kRed+1);   gB  ->SetMarkerColor(kRed+1);   gB  ->SetMarkerStyle(21); gB  ->SetLineWidth(2);
    gFom->SetLineColor(kGreen+2); gFom->SetMarkerColor(kGreen+2); gFom->SetMarkerStyle(22); gFom->SetLineWidth(2);
    double ymax = 1.2; for (int k=0;k<nCuts;++k) ymax = std::max(ymax, fom[k]/fom0*1.1);
    gEps->GetYaxis()->SetRangeUser(0, ymax);
    gEps->Draw("APL"); gB->Draw("PL SAME"); gFom->Draw("PL SAME");
    TLegend *lg3 = new TLegend(0.18, 0.74, 0.62, 0.90);
    lg3->SetBorderSize(0); lg3->SetFillStyle(0); lg3->SetTextFont(132); lg3->SetTextSize(0.04);
    lg3->AddEntry(gEps, "effi._{S} (signal kept)", "pl");
    lg3->AddEntry(gB,   "Accidental (rel.)", "pl");
    lg3->AddEntry(gFom, "FOM / FOM_{0}", "pl");
    lg3->Draw();
    TLatex tb; tb.SetTextFont(132); tb.SetTextSize(0.045); tb.SetTextColor(kGreen+2);
    tb.DrawLatex(isoList[kBest], fom[kBest]/fom0 + 0.05, Form("best #times%.1f", isoList[kBest]));

    c->SaveAs(Form(RESULT_DIR "SpecVsCut_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] SpecVsCut_Run" << run_str << chTag.Data() << ".pdf\n";
}

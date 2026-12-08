// Usage:  root -l -b -q 'AcciDt.C(4237, CH_NGD)'
//         root -l -b -q 'AcciDt.C(4221, CH_NH)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TBox.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

// subrunStride > 1 samples every Nth Step2 part FILE (whole-file sampling,
// same trick as MuonRecoveryRate.C) instead of reading the full run -- for
// a quick look at the control-sample (off-window) shape, full statistics
// aren't needed.
static TChain* OpenStep2Sampled(const char* run_str, double veto_cut_us, int subrunStride) {
    if (subrunStride <= 1) return OpenStep2Clean(run_str, veto_cut_us);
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
    TChain *ch = new TChain("T_Event");
    int nAdded = 0;
    for (size_t k = 0; k < parts.size(); k += subrunStride) { ch->Add(partDir + "/" + parts[k]); nAdded++; }
    std::cout << "[INFO] Sampled " << nAdded << " / " << parts.size()
              << " Step2 subrun files (stride=" << subrunStride << ")" << std::endl;
    return ch;
}

void AcciDt(int run, int channel = CH_NGD, double veto_cut_us = 150.0, int subrunStride = 1) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "");

    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    TChain *t = OpenStep2Sampled(run_str, veto_cut_us, subrunStride);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing for Run " << run_str << std::endl; return; }
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, "Load Step2");
    delete t;
    std::sort(ev.begin(), ev.end());

    double scanMax = DT_ACCI_US + DT_MAX_US + 0.2 * DT_ACCI_US;
    double binW = DT_MAX_US;
    int nb = (int)(scanMax / binW) + 1;
    TH1D *hDt = new TH1D("hDt", Form("dT  Run %s %s;#Deltat [#mus];Events / %.0f #mus", run_str, chTag.Data(), binW),
            nb, 0, nb * binW);

    // Energy spectra: coincidence vs off-window
    const int nEbin = 48; const double eLo = 0, eHi = 12;  // 0.25 MeV/bin
    TH1D *hP_coinc = new TH1D("hP_coinc", Form("Prompt  Run %s %s;Energy [MeV];Events / 0.25 MeV", run_str, chTag.Data()), nEbin, eLo, eHi);
    TH1D *hP_off   = new TH1D("hP_off",   "", nEbin, eLo, eHi);
    TH1D *hD_coinc = new TH1D("hD_coinc", Form("Delayed  Run %s %s;Energy [MeV];Events / 0.25 MeV", run_str, chTag.Data()), nEbin, eLo, eHi);
    TH1D *hD_off   = new TH1D("hD_off",   "", nEbin, eLo, eHi);

    // ALL-PAIRS: for each S1, count EVERY S2 in the window (ignore events between).
    // Small-dt (coincidence) all-pairs ~= consecutive; off-window becomes the true floor.
    Long64_t nCoinc = 0, nAcci = 0;
    for (size_t i = 0; i < ev.size(); ++i) {
        const auto& s1 = ev[i];
        if (!(s1._pe_sum >= S1_MIN_NPE && s1._pe_sum <= S1_MAX_NPE)) continue;
        for (size_t j = i + 1; j < ev.size(); ++j) {
            double dt = ev[j]._t_us - s1._t_us;
            if (dt >= scanMax) break;                // sorted -> no farther pairs matter
            const auto& s2 = ev[j];
            if (!(s2._pe_sum >= S2_MIN_NPE && s2._pe_sum <= S2_MAX_NPE)) continue;
            hDt->Fill(dt);
            double eP = s1._pe_sum / _NPE_MEV;
            double eD = s2._pe_sum / _NPE_MEV;
            if (dt >= DT_MIN_US  && dt <= DT_MAX_US) {
                nCoinc++;
                hP_coinc->Fill(eP); hD_coinc->Fill(eD);
            }
            if (dt >= DT_ACCI_US && dt <= DT_ACCI_US + DT_MAX_US) {
                nAcci++;
                hP_off->Fill(eP); hD_off->Fill(eD);
            }
        }
    }

    printf("\n=====================================================\n");
    printf("  dT distribution  Run %s  %s\n", run_str, chTag.Data());
    printf("-----------------------------------------------------\n");
    printf("  coincidence [%.0f,%.0f] us : %lld pairs\n", DT_MIN_US, DT_MAX_US, nCoinc);
    printf("  off-window  [%.0f,%.0f] us : %lld pairs (accidental est.)\n",
            DT_ACCI_US, DT_ACCI_US + DT_MAX_US, nAcci);
    printf("  signal (coinc - off)       : %lld\n", nCoinc - nAcci);
    printf("  accidental fraction        : %.2f%%\n", nCoinc > 0 ? 100.0*nAcci/nCoinc : 0.0);
    printf("=====================================================\n\n");

    // ---- Canvas: 2x2 (dT | info | Prompt | Delayed) ----
    TCanvas *c = new TCanvas("cDt", "AcciDt", 1200, 900);
    c->Divide(2, 2);

    // --- pad 1: dT distribution ---
    c->cd(1);
    gPad->SetLogy(); gPad->SetLeftMargin(0.14);
    hDt->SetLineColor(kBlack); hDt->SetLineWidth(2);
    hDt->SetMinimum(0.5);
    hDt->GetXaxis()->SetRangeUser(0, scanMax);          // only show the scanned range
    hDt->SetMaximum(hDt->GetMaximum() * 30);            // headroom so legend clears the curve
    hDt->Draw("HIST");

    // shade under the curve within each window (follows histogram shape)
    TH1D *hDt_c = (TH1D*)hDt->Clone("hDt_c");
    TH1D *hDt_o = (TH1D*)hDt->Clone("hDt_o");
    for (int b = 1; b <= hDt->GetNbinsX(); ++b) {
        double xc = hDt->GetBinCenter(b);
        if (!(xc >= DT_MIN_US  && xc <= DT_MAX_US))            hDt_c->SetBinContent(b, 0);
        if (!(xc >= DT_ACCI_US && xc <= DT_ACCI_US+DT_MAX_US)) hDt_o->SetBinContent(b, 0);
    }
    hDt_c->SetFillColorAlpha(kBlue+2, 0.45); hDt_c->SetLineWidth(0); hDt_c->Draw("HIST SAME");
    hDt_o->SetFillColorAlpha(kRed, 0.55); hDt_o->SetLineWidth(0); hDt_o->Draw("HIST SAME");
    hDt->Draw("HIST SAME");

    TLegend *lg0 = new TLegend(0.45, 0.76, 0.92, 0.88);
    lg0->SetBorderSize(0); lg0->SetFillStyle(0); lg0->SetTextFont(132); lg0->SetTextSize(0.04);
    lg0->AddEntry(hDt_c, "Candidates", "f");
    lg0->AddEntry(hDt_o, "Accidental window", "f");
    lg0->Draw();

    // --- pad 2: summary info ---
    c->cd(2);
    TLatex info; info.SetNDC(); info.SetTextFont(132); info.SetTextSize(0.055);
    info.DrawLatex(0.12, 0.80, Form("Run %s  %s", run_str, chTag.Data()));
    info.DrawLatex(0.12, 0.65, Form("Candidates  N = %lld", nCoinc));
    info.DrawLatex(0.12, 0.52, Form("Accidental N = %lld", nAcci));
    info.DrawLatex(0.12, 0.39, Form("Signal  = %lld", nCoinc - nAcci));
    info.SetTextColor(kRed+1);
    info.DrawLatex(0.12, 0.26, Form("Acci fraction = %.2f%%", nCoinc > 0 ? 100.0*nAcci/nCoinc : 0.0));

    auto drawSpec = [&](TH1D* hC, TH1D* hO, double xLo, double xHi, const char* insetName) {
        hC->SetLineColor(kBlue+2); hC->SetLineWidth(2);
        hO->SetLineColor(kRed); hO->SetLineWidth(2); hO->SetLineStyle(2);
        bool hasC = hC->GetMaximum() > 0;
        TH1D* hMain = hasC ? hC : hO;
        hMain->GetXaxis()->SetRangeUser(xLo, xHi);
        // widen Y so the inset + legend have headroom
        hMain->SetMaximum(hMain->GetMaximum() * 1.6);
        hMain->SetMinimum(0);
        hMain->Draw("HIST");
        if (hasC) hO->Draw("HIST SAME");

        TLegend *lg = new TLegend(0.16, 0.80, 0.55, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.04);
        lg->AddEntry(hC, "Coincidence", "l");
        lg->AddEntry(hO, "Accidental window", "l");
        lg->Draw();

        // log-scale inset (top-right), full energy range
        TPad *ins = new TPad(insetName, "", 0.52, 0.55, 0.92, 0.90);
        ins->SetFillStyle(0); ins->SetLogy();
        ins->SetLeftMargin(0.18); ins->SetRightMargin(0.04);
        ins->SetTopMargin(0.06); ins->SetBottomMargin(0.20);
        ins->Draw();
        ins->cd();
        TH1D* hCi = (TH1D*)hC->Clone(Form("%s_ci", insetName));
        TH1D* hOi = (TH1D*)hO->Clone(Form("%s_oi", insetName));
        hCi->GetXaxis()->SetRangeUser(eLo, eHi);
        hCi->SetMinimum(0.5);
        hCi->SetTitle(";Energy [MeV];");
        hCi->GetXaxis()->SetLabelSize(0.09); hCi->GetYaxis()->SetLabelSize(0.09);
        hCi->GetXaxis()->SetTitleSize(0.10); hCi->GetXaxis()->SetTitleOffset(0.85);
        hCi->GetXaxis()->SetNdivisions(505);
        hCi->Draw("HIST");
        hOi->Draw("HIST SAME");
    };

    // --- pad 3: Prompt energy ---
    c->cd(3);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.12);
    drawSpec(hP_coinc, hP_off, S1_E_MIN_MEV - 0.5, S1_E_MAX_MEV + 0.5, "insP");

    // --- pad 4: Delayed energy ---
    c->cd(4);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.12);
    drawSpec(hD_coinc, hD_off, S2_E_MIN_MEV - 0.5, S2_E_MAX_MEV + 0.5, "insD");

    TString stag = (subrunStride > 1) ? Form("_sample%d", subrunStride) : "";
    c->SaveAs(Form(RESULT_DIR "AcciDt_Run%s%s%s.pdf", run_str, chTag.Data(), stag.Data()));
    std::cout << "[OUTPUT] AcciDt_Run" << run_str << chTag.Data() << stag << ".pdf\n";
}

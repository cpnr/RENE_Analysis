#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TGaxis.h"
#include "TF1.h"
#include "TLegend.h"
#include "TLine.h"
#include "./src/AnalysisCondition.h"
#include <iostream>

static void simplestyle(TH1 *h) {
    if (!h) return;
    h->SetTitleFont(132, "t"); h->SetTitleSize(0.055, "t");
    h->GetXaxis()->SetLabelSize(0.048); h->GetYaxis()->SetLabelSize(0.048);
    h->GetXaxis()->SetTitleSize(0.050); h->GetYaxis()->SetTitleSize(0.050);
    h->GetXaxis()->SetTitleFont(132);   h->GetYaxis()->SetTitleFont(132);
    h->GetXaxis()->SetLabelFont(132);   h->GetYaxis()->SetLabelFont(132);
    h->SetLineWidth(2); h->SetStats(0);
}

void DrawStep_All_v2(int run) {
    gStyle->SetOptStat(0);
    gStyle->SetFrameLineWidth(2);

    char run_str[100]; sprintf(run_str, "%06d", run);

    TFile *f3 = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step3/step3_Run%s.root", run_str));
    TFile *f4 = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step3/step4_Run%s.root", run_str));

    if (!f3 || f3->IsZombie()) { std::cout << "[ERROR] step3 file missing." << std::endl; return; }
    if (!f4 || f4->IsZombie()) { std::cout << "[ERROR] step4 file missing." << std::endl; return; }

    TTree *tPaired     = (TTree*)f3->Get("T_Paired");
    TTree *tPairedAcci = (TTree*)f3->Get("T_Paired_Acci");
    TTree *tIBD        = (TTree*)f4->Get("T_IBD");
    TTree *tIBDAcci    = (TTree*)f4->Get("T_IBD_Acci");

    if (!tPaired)  { std::cout << "[ERROR] T_Paired missing."   << std::endl; return; }
    if (!tIBD)     { std::cout << "[ERROR] T_IBD missing."      << std::endl; return; }
    if (!tIBDAcci) { std::cout << "[ERROR] T_IBD_Acci missing."  << std::endl; return; }

    const int    dtN  = (int)(DT_MAX_US - DT_MIN_US);
    const double eMax = 13.0;
    const int    eN   = 500;
    TString yE = "Entries";

    // dT
    TH1D *h_dt_all  = new TH1D("h_dt_all",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    TH1D *h_dt_on   = new TH1D("h_dt_on",   ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    TH1D *h_dt_acci = new TH1D("h_dt_acci", ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    TH1D *h_dt_sub  = new TH1D("h_dt_sub",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);

    // Prompt
    TH1D *h_ep_all  = new TH1D("h_ep_all",  ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ep_on   = new TH1D("h_ep_on",   ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ep_acci = new TH1D("h_ep_acci", ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ep_sub  = new TH1D("h_ep_sub",  ";Energy [MeV];" + yE, eN, 0, eMax);

    // Delayed
    TH1D *h_ed_all  = new TH1D("h_ed_all",  ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ed_on   = new TH1D("h_ed_on",   ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ed_acci = new TH1D("h_ed_acci", ";Energy [MeV];" + yE, eN, 0, eMax);
    TH1D *h_ed_sub  = new TH1D("h_ed_sub",  ";Energy [MeV];" + yE, eN, 0, eMax);

    // -------------------------------------------------------------------------
    // 이벤트 루프
    // -------------------------------------------------------------------------
    IBD_Pair p;

    // Step3: 전체 IBD pairing
    tPaired->SetBranchAddress("pair", &p);
    Long64_t nAll = tPaired->GetEntries();
    for (Long64_t i = 0; i < nAll; i++) {
        tPaired->GetEntry(i);
        h_dt_all->Fill(p._dt_coinc);
        h_ep_all->Fill(p._s1_energy / _NPE_MEV);
        h_ed_all->Fill(p._s2_energy / _NPE_MEV);
    }

    Long64_t nPairedAcci = tPairedAcci ? tPairedAcci->GetEntries() : 0;

    // Step4: On-Time (Multiplicity 적용)
    tIBD->SetBranchAddress("pair", &p);
    Long64_t nOn = tIBD->GetEntries();
    for (Long64_t i = 0; i < nOn; i++) {
        tIBD->GetEntry(i);
        h_dt_on->Fill(p._dt_coinc);
        h_ep_on->Fill(p._s1_energy / _NPE_MEV);
        h_ed_on->Fill(p._s2_energy / _NPE_MEV);
    }

    // Step4: Accidental (시간 오프셋 보정)
    tIBDAcci->SetBranchAddress("pair", &p);
    Long64_t nAcci = tIBDAcci->GetEntries();
    for (Long64_t i = 0; i < nAcci; i++) {
        tIBDAcci->GetEntry(i);
        double shifted = p._dt_coinc - (DT_ACCI_US - DT_MIN_US);
        h_dt_acci->Fill(shifted);
        h_ep_acci->Fill(p._s1_energy / _NPE_MEV);
        h_ed_acci->Fill(p._s2_energy / _NPE_MEV);
    }

    // 차감
    h_dt_sub->Add(h_dt_on, h_dt_acci, 1.0, -1.0);
    h_ep_sub->Add(h_ep_on, h_ep_acci, 1.0, -1.0);
    h_ed_sub->Add(h_ed_on, h_ed_acci, 1.0, -1.0);

    Long64_t nMult = nAll - nOn;

    // -- 지수 감쇠 피팅: A*exp(-t/tau), 범위 [2, DT_MAX] (첫 bin 왜곡 제외) --
    TF1 *fFit = new TF1("fFit", "[0]*exp(-x/[1])", 2.0, DT_MAX_US);
    fFit->SetParameters(h_dt_sub->GetMaximum(), 30.0);
    fFit->SetParNames("Amplitude", "Capture Time (tau)");
    fFit->SetLineColor(kMagenta+1); fFit->SetLineWidth(3);
    h_dt_sub->Fit(fFit, "RQ0");
    double fit_tau     = fFit->GetParameter(1);
    double fit_tau_err = fFit->GetParError(1);
    double fit_chi2    = fFit->GetChisquare();
    int    fit_ndf     = fFit->GetNDF();

    // -------------------------------------------------------------------------
    // 스타일
    // -------------------------------------------------------------------------
    TH1D *hlist[] = {h_dt_all, h_dt_on, h_dt_acci, h_dt_sub,
                     h_ep_all, h_ep_on, h_ep_acci, h_ep_sub,
                     h_ed_all, h_ed_on, h_ed_acci, h_ed_sub};
    for (auto *h : hlist) simplestyle(h);

    // 색상: 검정(All) / 파랑(On-Time) / 오렌지(Accidental) / 빨강(Subtracted)
    auto setColor = [](TH1D *h, Color_t col, Style_t fill = 0) {
        h->SetLineColor(col);
        if (fill) { h->SetFillColor(col); h->SetFillStyle(fill); }
    };
    setColor(h_dt_all,  kBlack,    0);
    setColor(h_dt_on,   kBlue+1,   0);
    setColor(h_dt_acci, kOrange+1, 3002);
    setColor(h_dt_sub,  kRed+1,    0);

    setColor(h_ep_all,  kBlack,    0);
    setColor(h_ep_on,   kBlue+1,   0);
    setColor(h_ep_acci, kOrange+1, 3002);
    setColor(h_ep_sub,  kRed+1,    0);

    setColor(h_ed_all,  kBlack,    0);
    setColor(h_ed_on,   kBlue+1,   0);
    setColor(h_ed_acci, kOrange+1, 3002);
    setColor(h_ed_sub,  kRed+1,    0);

    // -------------------------------------------------------------------------
    // 단일 캔버스 (2x2)
    // -------------------------------------------------------------------------
    TCanvas *c = new TCanvas("cAll", Form("Run %s  |  All Components Overlay", run_str), 1600, 1200);
    c->Divide(2, 2);

    // 공통 레전드 생성 함수
    auto makeLeg = [&](double x1, double y1, double x2, double y2) {
        TLegend *leg = new TLegend(x1, y1, x2, y2);
        leg->SetTextFont(132); leg->SetTextSize(0.042);
        leg->SetBorderSize(0); leg->SetFillStyle(0);
        leg->AddEntry(h_dt_all,  Form("Step3 All Pairs  (N=%lld)",  nAll),  "l");
        leg->AddEntry(h_dt_on,   Form("Step4 On-Time    (N=%lld)",  nOn),   "l");
        leg->AddEntry(h_dt_acci, Form("Step4 Accidental (N=%lld)",  nAcci), "lf");
        leg->AddEntry(h_dt_sub,  Form("Bkg Subtracted   (N=%.0f)", h_dt_sub->Integral()), "l");
        return leg;
    };

    // 에너지 컷 세로선 그리기 함수
    auto drawECutLines = [](double lo, double hi, double ymax, Color_t col) {
        for (double x : {lo, hi}) {
            TLine *ln = new TLine(x, 0, x, ymax * 0.95);
            ln->SetLineColor(col); ln->SetLineStyle(2); ln->SetLineWidth(2);
            ln->Draw();
        }
    };

    // --- pad 1: dT Overlay ---
    c->cd(1); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.12); gPad->SetTopMargin(0.06);

    // 최대값 맞춰서 Y 범위 설정
    double dtYmax = std::max({h_dt_all->GetMaximum(), h_dt_on->GetMaximum(),
                               h_dt_acci->GetMaximum(), h_dt_sub->GetMaximum()}) * 1.25;
    h_dt_all->SetMaximum(dtYmax);
    h_dt_all->SetTitle(Form("Run %s  |  Time Interval  #Deltat", run_str));
    h_dt_all->Draw("HIST");
    h_dt_on->Draw("HIST SAME");
    h_dt_acci->Draw("HIST SAME");
    h_dt_sub->Draw("HIST SAME");
    fFit->Draw("SAME");
    {
        TLegend *legf = makeLeg(0.42, 0.58, 0.94, 0.93);
        legf->AddEntry(fFit, Form("Fit: #tau = %.2f #pm %.2f #mus", fit_tau, fit_tau_err), "l");
        legf->Draw();
    }

    // --- pad 2: Prompt Energy Overlay ---
    c->cd(2); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.12); gPad->SetTopMargin(0.06);

    double epYmax = std::max({h_ep_all->GetMaximum(), h_ep_on->GetMaximum(),
                               h_ep_acci->GetMaximum(), h_ep_sub->GetMaximum()}) * 1.25;
    h_ep_all->SetMaximum(epYmax);
    h_ep_all->SetTitle("Prompt Energy (S1)");
    h_ep_all->Draw("HIST");
    h_ep_on->Draw("HIST SAME");
    h_ep_acci->Draw("HIST SAME");
    h_ep_sub->Draw("HIST SAME");
    drawECutLines(S1_E_MIN_MEV, S1_E_MAX_MEV, epYmax, kGreen+2);
    {
        TLegend *leg = new TLegend(0.42, 0.60, 0.94, 0.93);
        leg->SetTextFont(132); leg->SetTextSize(0.042);
        leg->SetBorderSize(0); leg->SetFillStyle(0);
        leg->AddEntry(h_ep_all,  Form("Step3 All Pairs  (N=%lld)",  nAll),  "l");
        leg->AddEntry(h_ep_on,   Form("Step4 On-Time    (N=%lld)",  nOn),   "l");
        leg->AddEntry(h_ep_acci, Form("Step4 Accidental (N=%lld)",  nAcci), "lf");
        leg->AddEntry(h_ep_sub,  Form("Bkg Subtracted   (N=%.0f)", h_ep_sub->Integral()), "l");
        leg->AddEntry((TObject*)nullptr, Form("Cut: %.1f ~ %.1f MeV", S1_E_MIN_MEV, S1_E_MAX_MEV), "");
        leg->Draw();
    }

    // --- pad 3: Delayed Energy Overlay ---
    c->cd(3); gPad->SetGrid(); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.12); gPad->SetTopMargin(0.06);

    double edYmax = std::max({h_ed_all->GetMaximum(), h_ed_on->GetMaximum(),
                               h_ed_acci->GetMaximum(), h_ed_sub->GetMaximum()}) * 1.25;
    h_ed_all->SetMaximum(edYmax);
    h_ed_all->SetTitle("Delayed Energy (S2)");
    h_ed_all->Draw("HIST");
    h_ed_on->Draw("HIST SAME");
    h_ed_acci->Draw("HIST SAME");
    h_ed_sub->Draw("HIST SAME");
    drawECutLines(S2_E_MIN_MEV, S2_E_MAX_MEV, edYmax, kGreen+2);
    {
        TLegend *leg = new TLegend(0.42, 0.60, 0.94, 0.93);
        leg->SetTextFont(132); leg->SetTextSize(0.042);
        leg->SetBorderSize(0); leg->SetFillStyle(0);
        leg->AddEntry(h_ed_all,  Form("Step3 All Pairs  (N=%lld)",  nAll),  "l");
        leg->AddEntry(h_ed_on,   Form("Step4 On-Time    (N=%lld)",  nOn),   "l");
        leg->AddEntry(h_ed_acci, Form("Step4 Accidental (N=%lld)",  nAcci), "lf");
        leg->AddEntry(h_ed_sub,  Form("Bkg Subtracted   (N=%.0f)", h_ed_sub->Integral()), "l");
        leg->AddEntry((TObject*)nullptr, Form("Cut: %.1f ~ %.1f MeV", S2_E_MIN_MEV, S2_E_MAX_MEV), "");
        leg->Draw();
    }

    // --- pad 4: 통계 요약 ---
    c->cd(4);
    gPad->SetLeftMargin(0.05); gPad->SetRightMargin(0.05);
    {
        TLatex l; l.SetNDC(); l.SetTextFont(132);
        double x = 0.08, dy = 0.088;
        double y = 0.93;
        l.SetTextSize(0.065); l.DrawLatex(x, y, Form("Run %s  Summary", run_str)); y -= dy * 1.2;
        l.SetTextSize(0.055);
        l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
        l.DrawLatex(x, y, Form("Step3 All IBD Pairs  : %lld",  nAll));       y -= dy;
        l.DrawLatex(x, y, Form("Step3 Acci Pairs     : %lld",  nPairedAcci)); y -= dy;
        l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
        l.DrawLatex(x, y, Form("Mult. Rejected       : %lld  (%.1f%%)",
                                nMult, nAll > 0 ? 100.0*nMult/nAll : 0.0)); y -= dy;
        l.DrawLatex(x, y, Form("Step4 On-Time        : %lld",  nOn));        y -= dy;
        l.DrawLatex(x, y, Form("Step4 Accidental     : %lld",  nAcci));      y -= dy;
        l.DrawLatex(x, y, Form("Acci / On-Time       : %.4f",
                                nOn > 0 ? (double)nAcci/nOn : 0.0));         y -= dy;
        l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
        l.DrawLatex(x, y, Form("Net dT integral      : %.0f",  h_dt_sub->Integral())); y -= dy;
        l.DrawLatex(x, y, Form("Net Prompt integral  : %.0f",  h_ep_sub->Integral())); y -= dy;
        l.DrawLatex(x, y, Form("Net Delayed integral : %.0f",  h_ed_sub->Integral())); y -= dy;
        l.DrawLatex(x, y, "--------------------------------------"); y -= dy;
        l.SetTextColor(kMagenta+1);
        l.DrawLatex(x, y, Form("Capture #tau = %.2f #pm %.2f #mus", fit_tau, fit_tau_err)); y -= dy;
        l.DrawLatex(x, y, Form("Fit #chi^{2}/ndf = %.1f / %d", fit_chi2, fit_ndf));
    }

    c->SaveAs(Form("v2_AllOverlay_Run%s.png", run_str));

    // -------------------------------------------------------------------------
    // 터미널 출력
    // -------------------------------------------------------------------------
    std::cout << "\n============================================================" << std::endl;
    std::cout << "  DrawStep_All_v2  |  Run " << run_str << std::endl;
    std::cout << "------------------------------------------------------------" << std::endl;
    std::cout << "  Step3 All IBD Pairs        : " << nAll         << std::endl;
    std::cout << "  Step3 Accidental Pairs     : " << nPairedAcci  << std::endl;
    std::cout << "------------------------------------------------------------" << std::endl;
    std::cout << "  Multiplicity Rejected      : " << nMult
              << Form("  (%.1f%%)", nAll > 0 ? 100.0*nMult/nAll : 0.0) << std::endl;
    std::cout << "  Step4 On-Time Pairs        : " << nOn          << std::endl;
    std::cout << "  Step4 Accidental Pairs     : " << nAcci        << std::endl;
    std::cout << "  Acci / On-Time Ratio       : "
              << Form("%.4f", nOn > 0 ? (double)nAcci/nOn : 0.0)  << std::endl;
    std::cout << "------------------------------------------------------------" << std::endl;
    std::cout << "  Net dT integral            : " << h_dt_sub->Integral() << std::endl;
    std::cout << "  Net Prompt integral        : " << h_ep_sub->Integral() << std::endl;
    std::cout << "  Net Delayed integral       : " << h_ed_sub->Integral() << std::endl;
    std::cout << "  Capture tau                : " << Form("%.2f +/- %.2f us", fit_tau, fit_tau_err) << std::endl;
    std::cout << "  Fit chi2/NDF               : " << Form("%.1f / %d", fit_chi2, fit_ndf) << std::endl;
    std::cout << "------------------------------------------------------------" << std::endl;
    std::cout << "  Saved: v2_AllOverlay_Run" << run_str << ".png" << std::endl;
    std::cout << "============================================================\n" << std::endl;
}

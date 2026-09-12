// DrawCompare.C
// 두 런을 rate(이벤트/초)로 정규화하여 비교
// Usage: .L DrawCompare.C+
//        DrawCompare(4224, 4067)   // src run, bkg run

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "./essential/AnalysisCondition.h"
#include <iostream>

// T_Event의 첫/마지막 timestamp로 livetime(초) 계산
static double getLivetime(const char *step1_path) {
    TFile *f = TFile::Open(step1_path);
    if (!f || f->IsZombie()) return -1.0;
    TTree *t = (TTree*)f->Get("T_Event");
    if (!t || t->GetEntries() < 2) { f->Close(); return -1.0; }

    EventID ch0, ch1;
    t->SetBranchAddress("ch0", &ch0);
    t->SetBranchAddress("ch1", &ch1);

    t->GetEntry(0);
    double t0 = ch0._timestamp;
    t->GetEntry(t->GetEntries() - 1);
    double t1 = ch0._timestamp;

    t->ResetBranchAddresses();
    f->Close();
    return (t1 - t0) * 1e-9;  // ns → s
}

static void styleH(TH1D *h) {
    h->SetStats(0); h->SetLineWidth(2);
    h->GetXaxis()->SetTitleFont(132); h->GetYaxis()->SetTitleFont(132);
    h->GetXaxis()->SetLabelFont(132); h->GetYaxis()->SetLabelFont(132);
    h->GetXaxis()->SetTitleSize(0.048); h->GetYaxis()->SetTitleSize(0.048);
    h->GetXaxis()->SetLabelSize(0.042); h->GetYaxis()->SetLabelSize(0.042);
}

void DrawCompare(int runSrc, int runBkg, TString pdf = "") {
    gStyle->SetOptStat(0);
    gStyle->SetFrameLineWidth(2);

    char src_str[100], bkg_str[100];
    sprintf(src_str, "%06d", runSrc);
    sprintf(bkg_str, "%06d", runBkg);
    TString dir = "/scratch/junkyo/SampleFiles/";

    // livetime
    double ltSrc = getLivetime(Form("%sStep1/step1_Run%s.root", dir.Data(), src_str));
    double ltBkg = getLivetime(Form("%sStep1/step1_Run%s.root", dir.Data(), bkg_str));
    if (ltSrc < 0 || ltBkg < 0) { std::cout << "[ERROR] livetime 계산 실패" << std::endl; return; }
    std::cout << Form("[INFO] Livetime  Src(Run%s): %.1f s  |  Bkg(Run%s): %.1f s",
        src_str, ltSrc, bkg_str, ltBkg) << std::endl;

    // step4 파일
    TFile *fSrc = TFile::Open(Form("%sStep3/step4_Run%s.root", dir.Data(), src_str));
    TFile *fBkg = TFile::Open(Form("%sStep3/step4_Run%s.root", dir.Data(), bkg_str));
    if (!fSrc || fSrc->IsZombie()) { std::cout << "[ERROR] src step4 missing" << std::endl; return; }
    if (!fBkg || fBkg->IsZombie()) { std::cout << "[ERROR] bkg step4 missing" << std::endl; return; }

    auto getTree = [](TFile *f, const char *name) -> TTree* {
        TTree *t = (TTree*)f->Get(name);
        if (!t) std::cout << "[WARN] tree " << name << " missing" << std::endl;
        return t;
    };

    TTree *tSrcIBD   = getTree(fSrc, "T_IBD");
    TTree *tSrcAcci  = getTree(fSrc, "T_IBD_Acci");
    TTree *tBkgIBD   = getTree(fBkg, "T_IBD");
    TTree *tBkgAcci  = getTree(fBkg, "T_IBD_Acci");

    // histograms
    const int dtN = (int)(DT_MAX_US - DT_MIN_US);
    const int eNP = (int)((S1_E_MAX_MEV + 1.0) / 0.25);
    const int eND = (int)((S2_E_MAX_MEV + 0.5) / 0.25);
    TString yDT = ";#Deltat [#mus];Rate [pairs/s/bin]";
    TString yEP = ";Energy [MeV];Rate [pairs/s/0.25 MeV]";
    TString yED = ";Energy [MeV];Rate [pairs/s/0.25 MeV]";

    // src: on / acci / sub
    TH1D *hSrc_dt   = new TH1D("hSrc_dt",   yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hSrc_dtA  = new TH1D("hSrc_dtA",  yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hSrc_dtS  = new TH1D("hSrc_dtS",  yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hSrc_ep   = new TH1D("hSrc_ep",   yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hSrc_epA  = new TH1D("hSrc_epA",  yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hSrc_epS  = new TH1D("hSrc_epS",  yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hSrc_ed   = new TH1D("hSrc_ed",   yED, eND, 0, S2_E_MAX_MEV + 0.5);
    TH1D *hSrc_edA  = new TH1D("hSrc_edA",  yED, eND, 0, S2_E_MAX_MEV + 0.5);
    TH1D *hSrc_edS  = new TH1D("hSrc_edS",  yED, eND, 0, S2_E_MAX_MEV + 0.5);

    // bkg: on / acci / sub
    TH1D *hBkg_dt   = new TH1D("hBkg_dt",   yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hBkg_dtA  = new TH1D("hBkg_dtA",  yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hBkg_dtS  = new TH1D("hBkg_dtS",  yDT, dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hBkg_ep   = new TH1D("hBkg_ep",   yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hBkg_epA  = new TH1D("hBkg_epA",  yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hBkg_epS  = new TH1D("hBkg_epS",  yEP, eNP, 0, S1_E_MAX_MEV + 1.0);
    TH1D *hBkg_ed   = new TH1D("hBkg_ed",   yED, eND, 0, S2_E_MAX_MEV + 0.5);
    TH1D *hBkg_edA  = new TH1D("hBkg_edA",  yED, eND, 0, S2_E_MAX_MEV + 0.5);
    TH1D *hBkg_edS  = new TH1D("hBkg_edS",  yED, eND, 0, S2_E_MAX_MEV + 0.5);

    for (TH1D *h : {hSrc_dt,hSrc_dtA,hSrc_dtS,hSrc_ep,hSrc_epA,hSrc_epS,
                    hSrc_ed,hSrc_edA,hSrc_edS,hBkg_dt,hBkg_dtA,hBkg_dtS,
                    hBkg_ep,hBkg_epA,hBkg_epS,hBkg_ed,hBkg_edA,hBkg_edS})
        h->Sumw2();

    IBD_Pair p;
    auto fillTree = [&](TTree *t, TH1D *hdt, TH1D *hep, TH1D *hed, double offset=0) {
        if (!t) return;
        t->SetBranchAddress("pair", &p);
        Long64_t n = t->GetEntries();
        for (Long64_t i = 0; i < n; i++) {
            t->GetEntry(i);
            hdt->Fill(p._dt_coinc - offset);
            hep->Fill(p._s1_energy / _NPE_MEV);
            hed->Fill(p._s2_energy / _NPE_MEV);
        }
        t->ResetBranchAddresses();
    };

    double acciOffset = DT_ACCI_US - DT_MIN_US;
    fillTree(tSrcIBD,  hSrc_dt,  hSrc_ep,  hSrc_ed);
    fillTree(tSrcAcci, hSrc_dtA, hSrc_epA, hSrc_edA, acciOffset);
    fillTree(tBkgIBD,  hBkg_dt,  hBkg_ep,  hBkg_ed);
    fillTree(tBkgAcci, hBkg_dtA, hBkg_epA, hBkg_edA, acciOffset);

    // subtraction
    hSrc_dtS->Add(hSrc_dt, hSrc_dtA, 1.0, -1.0);
    hSrc_epS->Add(hSrc_ep, hSrc_epA, 1.0, -1.0);
    hSrc_edS->Add(hSrc_ed, hSrc_edA, 1.0, -1.0);
    hBkg_dtS->Add(hBkg_dt, hBkg_dtA, 1.0, -1.0);
    hBkg_epS->Add(hBkg_ep, hBkg_epA, 1.0, -1.0);
    hBkg_edS->Add(hBkg_ed, hBkg_edA, 1.0, -1.0);

    // livetime 정규화 (이벤트 수 → rate [/s])
    for (TH1D *h : {hSrc_dt,hSrc_dtA,hSrc_dtS,hSrc_ep,hSrc_epA,hSrc_epS,hSrc_ed,hSrc_edA,hSrc_edS})
        h->Scale(1.0 / ltSrc);
    for (TH1D *h : {hBkg_dt,hBkg_dtA,hBkg_dtS,hBkg_ep,hBkg_epA,hBkg_epS,hBkg_ed,hBkg_edA,hBkg_edS})
        h->Scale(1.0 / ltBkg);

    // colors: src=red, bkg=blue
    for (TH1D *h : {hSrc_dt,hSrc_ep,hSrc_ed})   { styleH(h); h->SetLineColor(kRed+1);  }
    for (TH1D *h : {hBkg_dt,hBkg_ep,hBkg_ed})   { styleH(h); h->SetLineColor(kBlue+1); }
    for (TH1D *h : {hSrc_dtS,hSrc_epS,hSrc_edS}){ styleH(h); h->SetLineColor(kRed+1);  h->SetMarkerColor(kRed+1);  h->SetMarkerStyle(20); h->SetMarkerSize(0.4); }
    for (TH1D *h : {hBkg_dtS,hBkg_epS,hBkg_edS}){ styleH(h); h->SetLineColor(kBlue+1); h->SetMarkerColor(kBlue+1); h->SetMarkerStyle(24); h->SetMarkerSize(0.4); }

    TCanvas *c = new TCanvas("cComp", Form("Run %s vs %s  |  Rate Comparison", src_str, bkg_str), 1600, 1200);
    c->Divide(2, 2);

    auto mkLeg = [](double x1,double y1,double x2,double y2) {
        TLegend *l = new TLegend(x1,y1,x2,y2);
        l->SetTextFont(132); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.040);
        return l;
    };

    // Pad1: dT (IBD-Acci only, rate)
    c->cd(1); gPad->SetLogy(); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
    double dtYmax = std::max(hSrc_dtS->GetMaximum(), hBkg_dtS->GetMaximum()) * 2.0;
    double dtYmin = 1e10;
    for (int ib=1; ib<=hBkg_dtS->GetNbinsX(); ib++) { double v=hBkg_dtS->GetBinContent(ib); if(v>0&&v<dtYmin) dtYmin=v; }
    dtYmin = (dtYmin<1e10) ? dtYmin*0.3 : 1e-4;
    hSrc_dtS->SetTitle(Form("Run %s vs %s  |  #Deltat (IBD #minus Accidental)", src_str, bkg_str));
    hSrc_dtS->SetMaximum(dtYmax); hSrc_dtS->SetMinimum(dtYmin);
    hSrc_dtS->Draw("E1 P");
    hBkg_dtS->Draw("E1 P SAME");
    { auto *leg = mkLeg(0.45,0.65,0.92,0.88);
      leg->AddEntry(hSrc_dtS, Form("Run %s (Src, %.0fs)", src_str, ltSrc), "lp");
      leg->AddEntry(hBkg_dtS, Form("Run %s (Bkg, %.0fs)", bkg_str, ltBkg), "lp");
      leg->Draw(); }

    // Pad2: Prompt S1 (IBD-Acci, rate)
    c->cd(2); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.13);
    double epYmax = std::max(hSrc_epS->GetMaximum(), hBkg_epS->GetMaximum()) * 1.3;
    hSrc_epS->SetTitle("Prompt Energy S1 (IBD #minus Accidental)");
    hSrc_epS->SetMaximum(epYmax);
    hSrc_epS->Draw("E1 P");
    hBkg_epS->Draw("E1 P SAME");
    { auto *leg = mkLeg(0.45,0.65,0.92,0.88);
      leg->AddEntry(hSrc_epS, Form("Run %s (Src)", src_str), "lp");
      leg->AddEntry(hBkg_epS, Form("Run %s (Bkg)", bkg_str), "lp");
      leg->Draw(); }

    // Pad3: Delayed S2 (IBD-Acci, rate)
    c->cd(3); gPad->SetTickx(1); gPad->SetTicky(1);
    gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.13);
    double edYmax = std::max(hSrc_edS->GetMaximum(), hBkg_edS->GetMaximum()) * 1.3;
    hSrc_edS->SetTitle("Delayed Energy S2 (IBD #minus Accidental)");
    hSrc_edS->SetMaximum(edYmax);
    hSrc_edS->Draw("E1 P");
    hBkg_edS->Draw("E1 P SAME");
    { auto *leg = mkLeg(0.18,0.65,0.65,0.88);
      leg->AddEntry(hSrc_edS, Form("Run %s (Src)", src_str), "lp");
      leg->AddEntry(hBkg_edS, Form("Run %s (Bkg)", bkg_str), "lp");
      leg->Draw(); }

    // Pad4: Summary text
    c->cd(4); gPad->SetLeftMargin(0.05); gPad->SetRightMargin(0.05);
    TLatex l; l.SetTextFont(132); l.SetNDC();
    double x=0.10, y=0.88, dy=0.072;
    l.SetTextSize(0.055); l.SetTextColor(kBlack);
    l.DrawLatex(x, y, Form("Run %s vs Run %s  |  Rate Comparison", src_str, bkg_str)); y-=dy*1.3;
    l.DrawLatex(x, y, "----------------------------------------"); y-=dy;

    l.SetTextColor(kRed+1);
    l.DrawLatex(x, y, Form("Run %s (Source, AmBe)", src_str)); y-=dy*0.8;
    l.SetTextColor(kBlack); l.SetTextSize(0.048);
    l.DrawLatex(x, y, Form("  Livetime      : %.1f s", ltSrc)); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  IBD Candidate : %.0f", (double)tSrcIBD->GetEntries())); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  Accidental    : %.0f  (%.1f%%)",
        (double)tSrcAcci->GetEntries(), 100.0*tSrcAcci->GetEntries()/tSrcIBD->GetEntries())); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  IBD rate      : %.3f /s", hSrc_dtS->Integral())); y-=dy*1.2;

    l.SetTextColor(kBlue+1); l.SetTextSize(0.048);
    l.DrawLatex(x, y, Form("Run %s (Background)", bkg_str)); y-=dy*0.8;
    l.SetTextColor(kBlack);
    l.DrawLatex(x, y, Form("  Livetime      : %.1f s", ltBkg)); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  IBD Candidate : %.0f", (double)tBkgIBD->GetEntries())); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  Accidental    : %.0f  (%.1f%%)",
        (double)tBkgAcci->GetEntries(), 100.0*tBkgAcci->GetEntries()/tBkgIBD->GetEntries())); y-=dy*0.8;
    l.DrawLatex(x, y, Form("  IBD rate      : %.3f /s", hBkg_dtS->Integral())); y-=dy*1.2;

    l.SetTextColor(kBlack); l.SetTextSize(0.048);
    l.DrawLatex(x, y, "----------------------------------------"); y-=dy*0.8;
    double srcRate = hSrc_dtS->Integral();
    double bkgRate = hBkg_dtS->Integral();
    l.DrawLatex(x, y, Form("  Signal rate   : %.4f /s", srcRate - bkgRate));

    TString outpdf = Form("Compare_Run%s_vs_%s.pdf", src_str, bkg_str);
    if (pdf == "") c->SaveAs(outpdf);
    else           c->Print(pdf);

    std::cout << Form("\n  [DrawCompare] Saved: %s", outpdf.Data()) << std::endl;
    std::cout << Form("  Src(%.0fs)  IBD rate: %.4f /s", ltSrc, srcRate) << std::endl;
    std::cout << Form("  Bkg(%.0fs)  IBD rate: %.4f /s", ltBkg, bkgRate) << std::endl;
    std::cout << Form("  Signal rate (Src-Bkg): %.4f /s\n", srcRate - bkgRate) << std::endl;

    fSrc->Close(); fBkg->Close();
}

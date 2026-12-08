// Diagnostic: overlay Clean / Muon-tagged / After-Muon-window spectra for
// Channel A and Channel B separately, colour-coded with a legend in both the
// main pad and the inset, to investigate why Channel A's "Data" curve stays
// high out past 15 MeV while Channel B rolls over there.
//
// Reads a fixed number of raw Step2 PART files (not the merged file) so the
// sample size is controlled directly, instead of reading the whole run.
//
// Usage:  root -l -b -q 'AB_MuonCheck.C+(4237, 500)'
#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include "TObjString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"
#include "../Essential/StepProfiler.h"

static void FillFrom(TChain* ch, TH1D* hA, TH1D* hB, double veto_cut_us, TH1D* hSum = nullptr) {
    const bool slim = (ch->GetBranch("q0") != nullptr);
    Float_t q0f = 0, q1f = 0;
    EventID e0, e1;
    if (slim) { ch->SetBranchAddress("q0", &q0f); ch->SetBranchAddress("q1", &q1f); }
    else      { ch->SetBranchAddress("ch0", &e0);  ch->SetBranchAddress("ch1", &e1); }
    Long64_t n = ch->GetEntries();
    for (Long64_t i = 0; i < n; i++) {
        ch->GetEntry(i);
        double a = slim ? (double)q0f : e0._qsum;
        double b = slim ? (double)q1f : e1._qsum;
        if (a < 0 || b < 0) continue;   // -999 sentinel: no FADC signal
        hA->Fill(a); hB->Fill(b);
        if (hSum) hSum->Fill(a + b);
    }
}

static void DrawOverlay(TVirtualPad* pad, TH1D* hClean, TH1D* hMuon, TH1D* hAfter, double xMaxMeV) {
    pad->cd();
    pad->SetLeftMargin(0.14); pad->SetTopMargin(0.08); pad->SetBottomMargin(0.15); pad->SetRightMargin(0.04);

    double ymax = std::max({hClean->GetMaximum(), hMuon->GetMaximum(), hAfter->GetMaximum()});
    hClean->SetMaximum(ymax * 1.5);
    hClean->GetXaxis()->SetRangeUser(0, xMaxMeV);
    hClean->SetLineColor(kRed + 1);  hClean->SetLineWidth(2);
    hMuon->SetLineColor(kBlue + 1);  hMuon->SetLineWidth(2);
    hAfter->SetLineColor(kGreen + 2); hAfter->SetLineWidth(2);
    for (TH1D* h : {hClean, hMuon, hAfter}) {
        h->GetXaxis()->SetTitleSize(0.06); h->GetXaxis()->SetLabelSize(0.052);
        h->GetYaxis()->SetTitleSize(0.06); h->GetYaxis()->SetLabelSize(0.052);
        h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
        h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
    }
    hClean->Draw("HIST");
    hMuon->Draw("HIST SAME");
    hAfter->Draw("HIST SAME");

    TLegend *lg = new TLegend(0.42, 0.78, 0.75, 0.90);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.040);
    lg->AddEntry(hClean, "Clean (After Muon Veto)", "l");
    lg->AddEntry(hMuon,  "Muon-tagged", "l");
    lg->AddEntry(hAfter, "In veto window (150us)", "l");
    lg->Draw();

    if (hClean->GetEntries() > 0 || hMuon->GetEntries() > 0) {
        TPad *inset = new TPad(Form("%s_inset", hClean->GetName()), "", 0.45, 0.42, 0.93, 0.78);
        inset->SetLogy();
        inset->SetLeftMargin(0.18); inset->SetTopMargin(0.05);
        inset->SetBottomMargin(0.18); inset->SetRightMargin(0.06);
        inset->Draw(); inset->cd();
        TH1D *hi1 = (TH1D*)hClean->Clone(Form("%s_i1", hClean->GetName()));
        TH1D *hi2 = (TH1D*)hMuon->Clone(Form("%s_i2", hMuon->GetName()));
        TH1D *hi3 = (TH1D*)hAfter->Clone(Form("%s_i3", hAfter->GetName()));
        hi1->SetTitle(""); hi1->SetMaximum(-1111); hi1->SetMinimum(-1111);
        hi1->GetXaxis()->SetRangeUser(0, xMaxMeV);
        hi2->GetXaxis()->SetRangeUser(0, xMaxMeV);
        hi3->GetXaxis()->SetRangeUser(0, xMaxMeV);
        for (TH1D* h : {hi1, hi2, hi3}) {
            h->GetXaxis()->SetTitleSize(0.075); h->GetXaxis()->SetLabelSize(0.065);
            h->GetYaxis()->SetTitleSize(0.075); h->GetYaxis()->SetLabelSize(0.065);
            h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
            h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
        }
        hi1->Draw("HIST"); hi2->Draw("HIST SAME"); hi3->Draw("HIST SAME");
        pad->cd();
    }
}

static void AB_MuonCheckCore(TString runTag, TChain* cClean, TChain* cMuon, TChain* cAfter,
                              int nAdded, double veto_cut_us, double wideMaxNpe);

void AB_MuonCheck(int run, int nSubrun = 500, double veto_cut_us = 150.0, double wideMaxNpe = 60000) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char run_str[16]; sprintf(run_str, "%06d", run);
    TString dir = Form(SAMPLE_DIR "Step2/parts");

    TChain *cClean = new TChain("T_Event");
    TChain *cMuon  = new TChain("T_Muon");
    TChain *cAfter = new TChain("T_AfterMuon");
    int nAdded = 0;
    for (int s = 0; s < 100000 && nAdded < nSubrun; ++s) {
        TString f = Form("%s/step2_Run%s_sub%05d_veto%.0f.root", dir.Data(), run_str, s, veto_cut_us);
        if (gSystem->AccessPathName(f)) continue;
        cClean->Add(f); cMuon->Add(f); cAfter->Add(f);
        ++nAdded;
    }
    std::cout << "[INFO] Run " << run_str << ": using " << nAdded << " subrun part files\n";
    AB_MuonCheckCore(run_str, cClean, cMuon, cAfter, nAdded, veto_cut_us, wideMaxNpe);
}

// Merges several runs (runTag like "004237+004238+004239+004240") -- real
// TChain merge over each run's Step2 parts, capped at nSubrunPerRun each.
void AB_MuonCheck(TString runTag, int nSubrunPerRun = 500, double veto_cut_us = 150.0, double wideMaxNpe = 60000) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    TString dir = Form(SAMPLE_DIR "Step2/parts");

    TChain *cClean = new TChain("T_Event");
    TChain *cMuon  = new TChain("T_Muon");
    TChain *cAfter = new TChain("T_AfterMuon");
    int nAdded = 0;
    TObjArray *parts = runTag.Tokenize("+");
    for (int p = 0; p < parts->GetEntries(); ++p) {
        TString run_str = ((TObjString*)parts->At(p))->String();
        int nThis = 0;
        for (int s = 0; s < 100000 && nThis < nSubrunPerRun; ++s) {
            TString f = Form("%s/step2_Run%s_sub%05d_veto%.0f.root", dir.Data(), run_str.Data(), s, veto_cut_us);
            if (gSystem->AccessPathName(f)) continue;
            cClean->Add(f); cMuon->Add(f); cAfter->Add(f);
            ++nThis; ++nAdded;
        }
        std::cout << "[INFO] Run " << run_str << ": using " << nThis << " subrun part files\n";
    }
    delete parts;
    AB_MuonCheckCore(runTag, cClean, cMuon, cAfter, nAdded, veto_cut_us, wideMaxNpe);
}

static void AB_MuonCheckCore(TString runTag, TChain* cClean, TChain* cMuon, TChain* cAfter,
                              int nAdded, double veto_cut_us, double wideMaxNpe) {
    TString run_str = runTag;
    std::cout << "[INFO] clean=" << cClean->GetEntries() << "  muon=" << cMuon->GetEntries()
              << "  afterMuon=" << cAfter->GetEntries() << "\n";

    double xMax = MeVToNpe(20.0);
    TH1D *hA_c = new TH1D("hA_c", Form("Run %s  Channel A;Energy [MeV];Entries", run_str.Data()), 300, 0, xMax);
    TH1D *hB_c = new TH1D("hB_c", Form("Run %s  Channel B;Energy [MeV];Entries", run_str.Data()), 300, 0, xMax);
    TH1D *hA_m = new TH1D("hA_m", "", 300, 0, xMax);
    TH1D *hB_m = new TH1D("hB_m", "", 300, 0, xMax);
    TH1D *hA_a = new TH1D("hA_a", "", 300, 0, xMax);
    TH1D *hB_a = new TH1D("hB_a", "", 300, 0, xMax);
    TH1D *hS_c = new TH1D("hS_c", Form("Run %s  Total (A+B);Energy [MeV];Entries", run_str.Data()), 300, 0, xMax);
    TH1D *hS_m = new TH1D("hS_m", "", 300, 0, xMax);
    TH1D *hS_a = new TH1D("hS_a", "", 300, 0, xMax);

    FillFrom(cClean, hA_c, hB_c, veto_cut_us, hS_c);
    FillFrom(cMuon,  hA_m, hB_m, veto_cut_us, hS_m);
    FillFrom(cAfter, hA_a, hB_a, veto_cut_us, hS_a);
    std::cout << "[INFO] valid-FADC entries: A(clean/muon/after) = " << hA_c->GetEntries() << "/"
              << hA_m->GetEntries() << "/" << hA_a->GetEntries()
              << "   B(clean/muon/after) = " << hB_c->GetEntries() << "/"
              << hB_m->GetEntries() << "/" << hB_a->GetEntries() << "\n";

    auto RemapToMeV = [](TH1D* h, const char* nm) {
        int n = h->GetNbinsX();
        std::vector<double> edges(n + 1);
        for (int b = 1; b <= n + 1; ++b) edges[b-1] = NpeToMeV(h->GetBinLowEdge(b));
        TH1D *out = new TH1D(nm, "", n, edges.data());
        out->SetDirectory(nullptr);
        for (int b = 1; b <= n; ++b) out->SetBinContent(b, h->GetBinContent(b));
        return out;
    };
    TH1D *hA_c_m = RemapToMeV(hA_c, "hA_c_m"); hA_c_m->SetTitle(Form("Run %s  Channel A;Energy [MeV];Entries", run_str.Data()));
    TH1D *hA_m_m = RemapToMeV(hA_m, "hA_m_m");
    TH1D *hA_a_m = RemapToMeV(hA_a, "hA_a_m");
    TH1D *hB_c_m = RemapToMeV(hB_c, "hB_c_m"); hB_c_m->SetTitle(Form("Run %s  Channel B;Energy [MeV];Entries", run_str.Data()));
    TH1D *hB_m_m = RemapToMeV(hB_m, "hB_m_m");
    TH1D *hB_a_m = RemapToMeV(hB_a, "hB_a_m");
    TH1D *hS_c_m = RemapToMeV(hS_c, "hS_c_m"); hS_c_m->SetTitle(Form("Run %s  Total (A+B);Energy [MeV];Entries", run_str.Data()));
    TH1D *hS_m_m = RemapToMeV(hS_m, "hS_m_m");
    TH1D *hS_a_m = RemapToMeV(hS_a, "hS_a_m");

    TCanvas *c = new TCanvas("cAB", "AB_MuonCheck", 1900, 700);
    c->Divide(3, 1);
    c->cd(1); DrawOverlay(gPad, hA_c_m, hA_m_m, hA_a_m, 20.0);
    c->cd(2); DrawOverlay(gPad, hB_c_m, hB_m_m, hB_a_m, 20.0);
    c->cd(3); DrawOverlay(gPad, hS_c_m, hS_m_m, hS_a_m, 20.0);

    TString out = Form(RESULT_DIR "AB_MuonCheck_Run%s.pdf", run_str.Data());
    c->Print(out + "(", "pdf");

    // ---- page 2: full-range NPE view (no MeV cap) for A, B, and A+B,
    // muon-tagged only -- this is the category whose tail matters, and NPE
    // avoids NpeToMeV's hardcoded 30 MeV ceiling clipping the real extent.
    TH1D *hA_wide = new TH1D("hA_wide", Form("Run %s  Muon-tagged, full range;NPE;Entries", run_str.Data()), 300, 0, wideMaxNpe);
    TH1D *hB_wide = new TH1D("hB_wide", "", 300, 0, wideMaxNpe);
    TH1D *hS_wide = new TH1D("hS_wide", "", 300, 0, wideMaxNpe);
    FillFrom(cMuon, hA_wide, hB_wide, veto_cut_us, hS_wide);

    TCanvas *c2 = new TCanvas("cWide", "AB_MuonCheck wide", 900, 700);
    c2->SetLeftMargin(0.13); c2->SetBottomMargin(0.13); c2->SetLogy();
    double ymax2 = std::max({hA_wide->GetMaximum(), hB_wide->GetMaximum(), hS_wide->GetMaximum()});
    hA_wide->SetMaximum(ymax2 * 3);
    hA_wide->SetMinimum(0.5);
    hA_wide->SetLineColor(kBlue + 1); hA_wide->SetLineWidth(2);
    hB_wide->SetLineColor(kMagenta + 1); hB_wide->SetLineWidth(2);
    hS_wide->SetLineColor(kBlack); hS_wide->SetLineWidth(2);
    for (TH1D* h : {hA_wide, hB_wide, hS_wide}) {
        h->GetXaxis()->SetTitleSize(0.045); h->GetXaxis()->SetLabelSize(0.04);
        h->GetYaxis()->SetTitleSize(0.045); h->GetYaxis()->SetLabelSize(0.04);
        h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
        h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
    }
    hA_wide->Draw("HIST");
    hB_wide->Draw("HIST SAME");
    hS_wide->Draw("HIST SAME");
    TLegend *lg2 = new TLegend(0.55, 0.72, 0.90, 0.88);
    lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextFont(132); lg2->SetTextSize(0.035);
    lg2->AddEntry(hA_wide, "Channel A", "l");
    lg2->AddEntry(hB_wide, "Channel B", "l");
    lg2->AddEntry(hS_wide, "A + B", "l");
    lg2->Draw();
    std::cout << "[INFO] muon-tagged max NPE seen: A=" << hA_wide->GetBinLowEdge(hA_wide->FindLastBinAbove(0) + 1)
              << "  B=" << hB_wide->GetBinLowEdge(hB_wide->FindLastBinAbove(0) + 1)
              << "  A+B=" << hS_wide->GetBinLowEdge(hS_wide->FindLastBinAbove(0) + 1) << "\n";
    c2->Print(out + ")", "pdf");

    std::cout << "[OUTPUT] " << out << "  (page 1 = clean/muon/after by channel, page 2 = full-range muon-tagged)\n";
}

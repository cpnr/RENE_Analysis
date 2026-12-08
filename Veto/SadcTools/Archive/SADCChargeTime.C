// SADC Charge & Time diagnostic report -- self-contained reimplementation of
// VetoStep1.C + ReadVeto1.C's core plots (those two do not run as-is: their
// includes point at a different, no-longer-present project layout --
// "./structure/veto_structure.h", "../analysis/src/*.cc", checked against
// an older VETO_study copy which has the same broken pair, nothing newer).
// Sadc/SpeakTime are plain per-channel scalars already on the merged Event
// tree (no waveform decoding needed), so this reads raw PRD directly.
//
// v2: linear main pad + log-scale inset (matches DrawStep2.C style),
// "PMT <id>" labels instead of "PID <id>", larger/less-crowded axis labels,
// thinner lines, and an auto-ranged exponential fit on the panel dT spectra
// (skips the near-zero afterpulsing/dead-time bins, fits out to where the
// tail runs out of statistics).
//
// Usage:  root -l -b -q 'SADCChargeTime.C+(4237)'
//         root -l -b -q 'SADCChargeTime.C+(4237, 0, 500)'                       // quick look, subset
//         root -l -b -q 'SADCChargeTime.C+("004237+004238+004239+004240")'      // merged
#include <vector>
#include <map>
#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TStyle.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "../../../Essential/HelperFunctions.cc"
#include "../../../Essential/PathCondition.h"
#include "../../../Essential/StepProfiler.h"

// Draw h linearly in the main pad, with a log-scale inset over the same
// range. Style: PMT-labeled title (caller passes it in), bigger/less-crowded
// axis text, thin lines.
static void DrawLinLogInset(TVirtualPad* pad, TH1D* h) {
    pad->cd();
    pad->SetLeftMargin(0.16); pad->SetRightMargin(0.04);
    pad->SetTopMargin(0.10); pad->SetBottomMargin(0.16);
    h->SetLineColor(kBlue+1); h->SetLineWidth(1);
    h->GetXaxis()->SetTitleSize(0.055); h->GetXaxis()->SetLabelSize(0.05);
    h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetLabelSize(0.05);
    h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
    h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
    h->GetXaxis()->SetTitleOffset(1.15); h->GetYaxis()->SetTitleOffset(1.2);
    h->GetXaxis()->SetNdivisions(505);
    h->Draw("HIST");

    if (h->GetEntries() > 0) {
        TPad *inset = new TPad(Form("%s_inset", h->GetName()), "", 0.42, 0.40, 0.92, 0.88);
        inset->SetLogy();
        inset->SetLeftMargin(0.18); inset->SetTopMargin(0.05);
        inset->SetBottomMargin(0.18); inset->SetRightMargin(0.06);
        inset->Draw();
        inset->cd();
        TH1D *hi = (TH1D*)h->Clone(Form("%s_i", h->GetName()));
        hi->SetTitle("");
        hi->SetLineWidth(1);
        hi->GetXaxis()->SetTitleSize(0.065); hi->GetXaxis()->SetLabelSize(0.06);
        hi->GetYaxis()->SetTitleSize(0.065); hi->GetYaxis()->SetLabelSize(0.06);
        hi->GetXaxis()->SetTitleFont(132); hi->GetXaxis()->SetLabelFont(132);
        hi->GetYaxis()->SetTitleFont(132); hi->GetYaxis()->SetLabelFont(132);
        hi->GetYaxis()->SetTitleOffset(1.1);
        hi->GetXaxis()->SetNdivisions(504);
        hi->Draw("HIST");
        pad->cd();
    }
}

// Auto-ranged exponential fit for a dT spectrum: skip the near-zero
// dead-time/afterpulsing region (start at the peak bin, not bin 1 -- panel
// retrigger dead time suppresses the first few bins), fit out to where the
// tail drops to ~1% of the peak or statistics run out (<3 counts/bin).
static double FitExpoAutoRange(TH1D* h, double* tauOut = nullptr) {
    if (!h || h->GetEntries() < 100) { if (tauOut) *tauOut = 0; return 0; }
    int nb = h->GetNbinsX();
    int bmax = h->GetMaximumBin();
    double peak = h->GetBinContent(bmax);
    if (peak <= 0) { if (tauOut) *tauOut = 0; return 0; }

    int bHi = bmax;
    for (int b = bmax; b <= nb; ++b) {
        if (h->GetBinContent(b) < std::max(3.0, 0.01 * peak)) { bHi = b; break; }
        bHi = b;
    }
    double xlo = h->GetBinLowEdge(bmax);
    double xhi = h->GetBinLowEdge(bHi) + h->GetBinWidth(bHi);
    if (xhi <= xlo) { if (tauOut) *tauOut = 0; return 0; }

    TF1 f(Form("fexp_%s", h->GetName()), "expo", xlo, xhi);
    h->Fit(&f, "RQ0");
    double slope = f.GetParameter(1);
    double tau = (slope < 0) ? -1.0 / slope : 0;
    if (tauOut) *tauOut = tau;

    TF1 *fDraw = (TF1*)f.Clone();
    fDraw->SetLineColor(kRed+1); fDraw->SetLineWidth(2);
    fDraw->Draw("SAME");
    return tau;
}

struct RunAgg {
    TChain *ch = new TChain("Event");
    int pid[30] = {0}, thr[30] = {0};
    bool gotPid = false;
};

static void SADCChargeTimeCore(TString tag, TChain* ch) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char tagc[200]; sprintf(tagc, "%s", tag.Data());

    Long64_t n = ch->GetEntries();
    if (n == 0) { std::cout << "[ERROR] no entries for tag " << tag << "\n"; return; }
    std::cout << "[INFO] " << tag << ": " << n << " entries\n";

    setbranch(ch);

    TH1D *hPanelQ[15], *hPmtQ[30], *hPanelDt[15];
    int pid[30] = {0}, thr[30] = {0};
    for (int i = 0; i < 15; i++)
        hPanelQ[i] = new TH1D(Form("hPanelQ%d", i), Form("Panel %d;Charge [ADC counts];Entries", i), 200, 0, 50000);
    for (int i = 0; i < 30; i++)
        hPmtQ[i] = new TH1D(Form("hPmtQ%d", i), Form("ch%d;Charge [ADC counts];Entries", i), 200, 0, 25000);
    for (int i = 0; i < 15; i++)
        hPanelDt[i] = new TH1D(Form("hPanelDt%d", i), Form("Panel %d;dT [ns];Entries", i), 300, 0, 5e8);

    TH1D *hMult = new TH1D("hMult", "Fired-PMT multiplicity per event;# PMTs fired;Entries", 31, -0.5, 30.5);
    TH1D *hPanelQAll = new TH1D("hPanelQAll", "All-panel SADC charge sum (veto tags only);Charge [ADC counts];Entries", 300, 0, 50000);

    double MuonTime_panels[15] = {0};
    double timeConst = 0, prevTrig = 0, currentGlobal = 0;
    bool gotPid = false;

    for (Long64_t i = 0; i < n; i++) {
        ch->GetEntry(i);
        if (!gotPid) { for (int c = 0; c < 30; c++) { pid[c] = Spid[c]; thr[c] = Sthr[c]; } gotPid = true; }

        if (i == 0) timeConst -= tcbtrgTime;
        if (tcbtrgTime < prevTrig) timeConst += prevTrig;
        prevTrig = tcbtrgTime;
        currentGlobal = tcbtrgTime + timeConst;

        int firedCount = 0;
        for (int c = 0; c < 30; c++) {
            if (Sbit[c]) { firedCount++; hPmtQ[c]->Fill(Sadc[c]); }
        }
        hMult->Fill(firedCount);

        for (int p = 0; p < 15; p++) {
            if (Sbit[2*p] && Sbit[2*p+1]) {
                double q = Sadc[2*p] + Sadc[2*p+1];
                hPanelQ[p]->Fill(q);
                hPanelQAll->Fill(q);
                if (MuonTime_panels[p] > 0) hPanelDt[p]->Fill(currentGlobal - MuonTime_panels[p]);
                MuonTime_panels[p] = currentGlobal;
            }
        }
        if ((i & 0xFFFFFF) == 0) printProgress(Form("SADCChargeTime %s", tagc), i, n);
    }

    TString pdfName = Form(RESULT_DIR "SADC_ChargeTime_Run%s.pdf", tagc);

    // Page 1: panel charge, 5x3, linear + log inset, "PMT" labels
    TCanvas *c1 = new TCanvas("c1", "Panel SADC charge", 2200, 1300);
    c1->Divide(5, 3);
    for (int p = 0; p < 15; p++) {
        hPanelQ[p]->SetTitle(Form("Panel %d (PMT%d/PMT%d);Charge [ADC counts];Entries", p, pid[2*p], pid[2*p+1]));
        c1->cd(p + 1);
        DrawLinLogInset(gPad, hPanelQ[p]);
    }
    c1->Print(pdfName + "(", "pdf");

    // Page 2: per-PMT charge, 6x5
    TCanvas *c2 = new TCanvas("c2", "Per-PMT SADC charge", 2200, 1600);
    c2->Divide(6, 5);
    for (int c = 0; c < 30; c++) {
        hPmtQ[c]->SetTitle(Form("PMT%d (THR%d);Charge [ADC counts];Entries", pid[c], thr[c]));
        c2->cd(c + 1);
        DrawLinLogInset(gPad, hPmtQ[c]);
    }
    c2->Print(pdfName, "pdf");

    // Page 3: panel dT, 5x3, with auto-ranged expo fit
    TCanvas *c3 = new TCanvas("c3", "Panel dT", 2200, 1300);
    c3->Divide(5, 3);
    for (int p = 0; p < 15; p++) {
        hPanelDt[p]->SetTitle(Form("Panel %d dT;dT [ns];Entries", p));
        c3->cd(p + 1);
        gPad->SetLogy();
        gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.16); gPad->SetTopMargin(0.10); gPad->SetRightMargin(0.04);
        hPanelDt[p]->SetLineColor(kAzure+1); hPanelDt[p]->SetLineWidth(1);
        hPanelDt[p]->GetXaxis()->SetTitleSize(0.055); hPanelDt[p]->GetXaxis()->SetLabelSize(0.05);
        hPanelDt[p]->GetYaxis()->SetTitleSize(0.055); hPanelDt[p]->GetYaxis()->SetLabelSize(0.05);
        hPanelDt[p]->GetXaxis()->SetTitleFont(132); hPanelDt[p]->GetXaxis()->SetLabelFont(132);
        hPanelDt[p]->GetYaxis()->SetTitleFont(132); hPanelDt[p]->GetYaxis()->SetLabelFont(132);
        hPanelDt[p]->GetXaxis()->SetTitleOffset(1.15);
        hPanelDt[p]->GetXaxis()->SetNdivisions(505);
        hPanelDt[p]->Draw("HIST");
        double tau = 0;
        FitExpoAutoRange(hPanelDt[p], &tau);
        if (tau > 0) {
            TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.06); tx.SetTextColor(kRed+1);
            tx.DrawLatex(0.35, 0.85, Form("#tau = %.2e ns", tau));
        }
    }
    c3->Print(pdfName, "pdf");

    // Page 4: misc
    TCanvas *c4 = new TCanvas("c4", "Misc", 1800, 800);
    c4->Divide(2, 1);
    c4->cd(1); DrawLinLogInset(gPad, hPanelQAll);
    c4->cd(2); DrawLinLogInset(gPad, hMult);
    c4->Print(pdfName + ")", "pdf");

    std::cout << "[OUTPUT] " << pdfName << "\n";
}

void SADCChargeTime(int run, int startSubrun = 0, int endSubrun = -1) {
    char run_str[16]; sprintf(run_str, "%06d", run);
    TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
    TChain *ch = new TChain("Event");
    if (endSubrun < 0) ch->Add(dirPath + "/PRD_" + run_str + ".*.root");
    else for (int s = startSubrun; s <= endSubrun; ++s)
        ch->Add(Form("%s/PRD_%s.%05d.root", dirPath.Data(), run_str, s));
    SADCChargeTimeCore(run_str, ch);
}

void SADCChargeTime(TString runTag) {
    TObjArray *parts = runTag.Tokenize("+");
    TChain *ch = new TChain("Event");
    for (int i = 0; i < parts->GetEntries(); ++i) {
        TString run_str = ((TObjString*)parts->At(i))->String();
        TString dirPath = Form(RAW_DIR "%s/PRD", run_str.Data());
        int n = ch->Add(dirPath + "/PRD_" + run_str + ".*.root");
        if (n == 0) std::cout << "[WARN] no PRD files found for Run " << run_str << "\n";
    }
    delete parts;
    SADCChargeTimeCore(runTag, ch);
}

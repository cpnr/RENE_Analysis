// Raw-PRD scan for SADC Charge/Time/Coincidence/Response diagnostics -- fills
// all histograms once and saves them to a ROOT file. Separated from drawing
// (SADCDraw.C) so style/layout tweaks don't require re-reading raw data
// (slow, NFS-bound).
//
// Panel-layout caveat: this environment has no confirmed physical
// top-to-bottom ordering for the 15 production panels (the VETO-test-stand
// slides used a specific 9-panel "A type" layout table that does not apply
// here). Panel axes below are in raw panel-index order (0-14, = PMT pairs
// (2p, 2p+1) per essential/AnalysisCondition.h's channel map), NOT a
// confirmed physical position order.
//
// Usage:  root -l -b -q 'SADCScan.C+(4237)'
//         root -l -b -q 'SADCScan.C+(4237, 0, 500)'                      // quick look, subset
//         root -l -b -q 'SADCScan.C+("004237+004238+004239+004240")'     // merged
#include <iostream>
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TFile.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TVectorD.h"
#include "./essential/helper_functions.cc"
#include "./essential/PathCondition.h"
#include "./essential/StepProfiler.h"

static void SADCScanCore(TString tag, TChain* ch) {
    char tagc[200]; sprintf(tagc, "%s", tag.Data());
    Long64_t n = ch->GetEntries();
    if (n == 0) { std::cout << "[ERROR] no entries for tag " << tag << "\n"; return; }
    std::cout << "[INFO] " << tag << ": " << n << " entries\n";

    setbranch(ch);

    TH1D *hPanelQ[15], *hPmtQ[30], *hPanelDt[15], *hPmtDt[30];
    int pid[30] = {0}, thr[30] = {0};
    // Finer binning than before: the draw step zooms to ~MPV*6, which at the
    // old 300-bin/full-range binning left only ~20-60 bins visible in the
    // zoomed view. bin width now 50 ADC counts either way (1000 bins/50000,
    // 500 bins/25000), so the zoomed region keeps good resolution regardless
    // of where the peak actually sits.
    for (int i = 0; i < 15; i++)
        hPanelQ[i] = new TH1D(Form("hPanelQ%d", i), Form("Panel %d;SADC Counts;Entries", i), 1000, 0, 50000);
    for (int i = 0; i < 30; i++)
        hPmtQ[i] = new TH1D(Form("hPmtQ%d", i), Form("ch%d;SADC Counts;Entries", i), 500, 0, 25000);
    // dT in microseconds now (was ns) -- 0 to 500 ms range still, just relabeled units.
    for (int i = 0; i < 15; i++)
        hPanelDt[i] = new TH1D(Form("hPanelDt%d", i), Form("Panel %d;dT [#mus];Entries", i), 300, 0, 5e5);
    for (int i = 0; i < 30; i++)
        hPmtDt[i] = new TH1D(Form("hPmtDt%d", i), Form("PMT ch%d;dT [#mus];Entries", i), 300, 0, 5e5);

    TH1D *hMult = new TH1D("hMult", "Fired-PMT multiplicity per event;# PMTs fired;Entries", 31, -0.5, 30.5);
    TH1D *hPanelQAll = new TH1D("hPanelQAll", "All-panel SADC charge sum (veto tags only);SADC Counts;Entries", 300, 0, 50000);

    // 2D panel-panel coincidence (>=2 panels firing in the same event), same
    // logic as the original VetoStep1.C h_coincidence.
    TH2D *hCoinc = new TH2D("hCoinc", "Panel-Panel Coincidence;Panel index;Panel index", 15, 0.5, 15.5, 15, 0.5, 15.5);
    TH2D *hCoincPmt = new TH2D("hCoincPmt", "PMT-PMT Coincidence;PMT channel index;PMT channel index", 30, 0.5, 30.5, 30, 0.5, 30.5);

    // Panel response / dropout: for each panel, when the pair does NOT form
    // a full AND (i.e. not both PMTs fired), tally which side is missing.
    // 0=left missing(right only), 1=both missing(neither), 2=right missing(left only).
    TH1D *hMissingPerPanel = new TH1D("hMissingPerPanel", "Missing events per panel;Panel index;Counts", 15, -0.5, 14.5);
    TH2D *hDropoutCause = new TH2D("hDropoutCause", "Dropout cause vs panel;Cause (0=L miss,1=both miss,2=R miss);Panel index", 3, -0.5, 2.5, 15, -0.5, 14.5);
    long veto_counts[15] = {0};

    double MuonTime_panels[15] = {0};
    double MuonTime_pmts[30] = {0};
    double timeConst = 0, prevTrig = 0, currentGlobal = 0;
    double tFirst = -1, tLast = 0;
    bool gotPid = false;

    for (Long64_t i = 0; i < n; i++) {
        ch->GetEntry(i);
        if (!gotPid) { for (int c = 0; c < 30; c++) { pid[c] = Spid[c]; thr[c] = Sthr[c]; } gotPid = true; }

        if (i == 0) timeConst -= tcbtrgTime;
        if (tcbtrgTime < prevTrig) timeConst += prevTrig;
        prevTrig = tcbtrgTime;
        currentGlobal = tcbtrgTime + timeConst;
        if (tFirst < 0) tFirst = currentGlobal;
        tLast = currentGlobal;

        int firedCount = 0;
        std::vector<int> firedPmts;
        for (int c = 0; c < 30; c++) {
            if (Sbit[c]) {
                firedCount++;
                firedPmts.push_back(c);
                hPmtQ[c]->Fill(Sadc[c]);
                if (MuonTime_pmts[c] > 0) hPmtDt[c]->Fill((currentGlobal - MuonTime_pmts[c]) / 1000.0);
                MuonTime_pmts[c] = currentGlobal;
            }
        }
        hMult->Fill(firedCount);
        if (firedPmts.size() > 1) {
            for (size_t a = 0; a < firedPmts.size(); ++a)
                for (size_t b = a; b < firedPmts.size(); ++b) {
                    hCoincPmt->Fill(firedPmts[a] + 1, firedPmts[b] + 1);
                    if (a != b) hCoincPmt->Fill(firedPmts[b] + 1, firedPmts[a] + 1);
                }
        }

        std::vector<int> firedPanels;
        for (int p = 0; p < 15; p++) {
            bool L = Sbit[2*p], R = Sbit[2*p+1];
            if (L && R) {
                firedPanels.push_back(p);
                veto_counts[p]++;
                double q = Sadc[2*p] + Sadc[2*p+1];
                hPanelQ[p]->Fill(q);
                hPanelQAll->Fill(q);
                if (MuonTime_panels[p] > 0) hPanelDt[p]->Fill((currentGlobal - MuonTime_panels[p]) / 1000.0);
                MuonTime_panels[p] = currentGlobal;
            } else {
                hMissingPerPanel->Fill(p);
                if (!L && R)       hDropoutCause->Fill(0.0, (double)p);
                else if (!L && !R) hDropoutCause->Fill(1.0, (double)p);
                else               hDropoutCause->Fill(2.0, (double)p);
            }
        }
        if (firedPanels.size() > 1) {
            for (size_t a = 0; a < firedPanels.size(); ++a)
                for (size_t b = a; b < firedPanels.size(); ++b) {
                    hCoinc->Fill(firedPanels[a] + 1, firedPanels[b] + 1);
                    if (a != b) hCoinc->Fill(firedPanels[b] + 1, firedPanels[a] + 1);
                }
        }
        if ((i & 0xFFFFFF) == 0) printProgress(Form("SADCScan %s", tagc), i, n);
    }

    double liveSec = (tLast > tFirst) ? (tLast - tFirst) / 1e9 : 0;
    TH1D *hPanelRate = new TH1D("hPanelRate", "Panel VETO rate;Panel index;Rate [Hz]", 15, -0.5, 14.5);
    for (int p = 0; p < 15; p++) {
        if (liveSec > 0) {
            hPanelRate->SetBinContent(p + 1, veto_counts[p] / liveSec);
            hPanelRate->SetBinError(p + 1, sqrt((double)veto_counts[p]) / liveSec);
        }
    }
    std::cout << "[INFO] approx livetime (first-to-last trigger span) = " << liveSec << " s\n";

    TString outName = Form("/scratch/junkyo/SampleFiles/Monitor/SADC_hists_Run%s.root", tagc);
    TFile fOut(outName, "RECREATE");
    for (int p = 0; p < 15; p++) hPanelQ[p]->Write();
    for (int c = 0; c < 30; c++) hPmtQ[c]->Write();
    for (int p = 0; p < 15; p++) hPanelDt[p]->Write();
    for (int c = 0; c < 30; c++) hPmtDt[c]->Write();
    hMult->Write();
    hPanelQAll->Write();
    hCoinc->Write();
    hCoincPmt->Write();
    hMissingPerPanel->Write();
    hDropoutCause->Write();
    hPanelRate->Write();
    TVectorD vPid(30), vThr(30), vLive(1);
    for (int c = 0; c < 30; c++) { vPid[c] = pid[c]; vThr[c] = thr[c]; }
    vLive[0] = liveSec;
    vPid.Write("vPid"); vThr.Write("vThr"); vLive.Write("vLive");
    fOut.Close();
    std::cout << "[OUTPUT] " << outName << "\n";
}

void SADCScan(int run, int startSubrun = 0, int endSubrun = -1) {
    char run_str[16]; sprintf(run_str, "%06d", run);
    TString dirPath = Form("/scratch/RAW/%s/PRD", run_str);
    TChain *ch = new TChain("Event");
    if (endSubrun < 0) ch->Add(dirPath + "/PRD_" + run_str + ".*.root");
    else for (int s = startSubrun; s <= endSubrun; ++s)
        ch->Add(Form("%s/PRD_%s.%05d.root", dirPath.Data(), run_str, s));
    SADCScanCore(run_str, ch);
}

// perRunSubrunCap < 0 means take every subrun of every run in the tag;
// otherwise each run in the "+"-joined tag contributes only its first
// perRunSubrunCap subruns, for a fast representative sample instead of a
// full-run read.
void SADCScan(TString runTag, int perRunSubrunCap = -1) {
    TObjArray *parts = runTag.Tokenize("+");
    TChain *ch = new TChain("Event");
    for (int i = 0; i < parts->GetEntries(); ++i) {
        TString run_str = ((TObjString*)parts->At(i))->String();
        TString dirPath = Form("/scratch/RAW/%s/PRD", run_str.Data());
        int n = 0;
        if (perRunSubrunCap < 0) {
            n = ch->Add(dirPath + "/PRD_" + run_str + ".*.root");
        } else {
            for (int s = 0; s <= perRunSubrunCap; ++s) {
                TString f = Form("%s/PRD_%s.%05d.root", dirPath.Data(), run_str.Data(), s);
                if (!gSystem->AccessPathName(f)) { ch->Add(f); ++n; }
            }
        }
        if (n == 0) std::cout << "[WARN] no PRD files found for Run " << run_str << "\n";
    }
    delete parts;
    SADCScanCore(runTag, ch);
}

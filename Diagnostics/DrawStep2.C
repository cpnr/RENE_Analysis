// DrawStep2.C
// Raw (pre-pairing) Step2 spectra: NPE_A / NPE_B / NPE_Total plus a run-info
// panel, on both a MeV and an NPE axis, with an optional accidental-subtracted
// page.
//
// Reads BOTH on-disk Step2 formats:
//   legacy (older runs, e.g. 4221/4231): EventID structs "ch0"/"ch1"
//   slim   (current runs, e.g. 4237+)  : scalar branches "q0"/"q1"
// and resolves the files through OpenStep2Clean(), which also handles the
// current parts/ layout (step2_Run<run>_sub<NNNNN>.root).
//
// The TString overload takes a run TAG ("004237+004238+004239+004240") so a
// merged raw spectrum across an IBD run set can be compared against per-run
// spectra without hadd'ing the (large) Step2 files.
//
// Usage:  root -l -b -q 'Diagnostics/DrawStep2.C+(4221)'
//         root -l -b -q 'Diagnostics/DrawStep2.C+(4237)'
//         root -l -b -q 'Diagnostics/DrawStep2.C+("004237+004238+004239+004240")'

#include <iostream>
#include <vector>
#include <cmath>
#include "TFile.h"
#include "TChain.h"
#include "TChainElement.h"
#include "TLegend.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TVirtualPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

// Simple Gaussian peak fit around the histogram's max bin. Returns
// {peak, peakErr, sigma} or {0,0,0} if the histogram is empty.
struct PeakFit { double peak, peakErr, sigma; };
static PeakFit fitPeak(TH1D* h) {
    if (!h || h->GetEntries() == 0) return {0, 0, 0};
    int bmax = h->GetMaximumBin();
    double x0 = h->GetBinCenter(bmax);
    double rms = h->GetRMS();
    if (rms <= 0) rms = h->GetBinWidth(1) * 10;
    TF1 f("f", "gaus", x0 - 1.2 * rms, x0 + 1.2 * rms);
    h->Fit(&f, "RQ0");
    return {f.GetParameter(1), f.GetParError(1), f.GetParameter(2)};
}

// AnalysisCondition.h's NpeToMeV() hard-caps at 30 MeV, so it silently clips
// anything above that to exactly 30. The Total (A+B) panel reaches further than
// either channel alone and needs more headroom, so this takes a configurable
// ceiling. At the default 30 MeV it defers to NpeToMeV(), which is table-backed;
// only a raised ceiling pays for the bisection, and then only on bin edges.
static double NpeToMeVExt(double npe, double hi = 30.0) {
    if (npe <= 0) return 0.0;
    if (hi == 30.0) return NpeToMeV(npe);
    double lo = 1e-3;
    if (npe >= MeVToNpe(hi)) return hi;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        if (MeVToNpe(mid) < npe) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Bin-edge remap NPE->MeV, content-preserving (same approach as
// ConvertHistToMeV.C -- no per-event refill available/needed here since we
// still have the original per-event fill loop, but this keeps both axes
// derived from the exact same fixed-width NPE histogram for consistency).
// hiCap raises the 30 MeV conversion ceiling for the wider Total (A+B) axis;
// this used to be a second, otherwise identical copy of the function.
static TH1D* RemapToMeV(const TH1D* hNpe, const char* newName, double hiCap = 30.0) {
    int n = hNpe->GetNbinsX();
    std::vector<double> edges(n + 1);
    for (int b = 1; b <= n + 1; ++b) edges[b - 1] = NpeToMeVExt(hNpe->GetBinLowEdge(b), hiCap);
    TH1D *hMeV = new TH1D(newName, "", n, edges.data());
    hMeV->SetDirectory(nullptr);
    for (int b = 1; b <= n; ++b) hMeV->SetBinContent(b, hNpe->GetBinContent(b));
    return hMeV;
}

// Loads the Delta-t > 1 ms accidental-control cache built by
// AcciControlBuild() (AcciControlCompare.C) -- raw, unnormalised Prompt
// Energy [MeV] counts, 0.2 MeV/bin over [0,12] MeV. Returns nullptr (with a
// message telling the caller how to build it) if the cache doesn't exist
// yet; never triggers the (NFS-heavy) build itself.
static TH1D* LoadAccidentalCache(TString runTag, int channel) {
    TString chTag = ChannelTag((Channel)channel);
    TString cache = Form("%sMonitor/AcciControl_Run%s%s.root", SAMPLE_DIR, runTag.Data(), chTag.Data());
    if (gSystem->AccessPathName(cache)) {
        std::cout << "[WARN] no accidental-control cache at " << cache
                  << " -- run AcciControlBuild(\"" << runTag.Data() << "\", " << chTag
                  << ") first. Skipping the accidental-subtracted page.\n";
        return nullptr;
    }
    TFile fIn(cache, "READ");
    TH1D *h0 = (TH1D*)fIn.Get("h0");   // index 0 = kOffsUs[0] = 1000us = Delta-t > 1 ms
    if (!h0) { std::cout << "[WARN] cache " << cache << " has no h0 histogram.\n"; return nullptr; }
    h0 = (TH1D*)h0->Clone("hAcciRaw");
    h0->SetDirectory(nullptr);
    fIn.Close();
    return h0;
}

// Total(A+B) filled directly in fixed-width MeV bins (0.2 MeV, [0,12]) via
// per-event NpeToMeV(a+b) -- unlike hT_MeV (a bin-EDGE remap of the NPE
// histogram, so its MeV bins are non-uniform width), this lines up bin-for-
// bin with the accidental cache so the two can be compared/subtracted
// directly without rebinning.
static void DrawAccidentalSubtracted(TString runTag, int channel, TChain* t2,
        TH1D* hT_uniform, TH1D* hT_all_uniform, TString pdfName) {
    TH1D *hAcc = LoadAccidentalCache(runTag, channel);
    if (!hAcc) return;

    if (hAcc->GetNbinsX() != hT_uniform->GetNbinsX()
            || std::abs(hAcc->GetXaxis()->GetXmax() - hT_uniform->GetXaxis()->GetXmax()) > 1e-6) {
        std::cout << "[WARN] accidental cache binning (" << hAcc->GetNbinsX() << " bins, 0-"
                  << hAcc->GetXaxis()->GetXmax() << " MeV) doesn't match the Total-panel binning ("
                  << hT_uniform->GetNbinsX() << " bins, 0-" << hT_uniform->GetXaxis()->GetXmax()
                  << " MeV) -- skipping the accidental-subtracted page.\n";
        return;
    }

    // Best-fit scale for hAcc against the clean ("After Muon Veto") spectrum,
    // minimizing chi-square under Poisson errors: for D = data, A = model,
    // chi2(s) = sum (D_i - s*A_i)^2 / D_i  is minimized (closed form, exact)
    // at s = sum(A_i) / sum(A_i^2 / D_i), i.e. the standard weighted-least-
    // -squares solution -- only bins where both D_i and A_i are non-empty
    // contribute (empty-data bins would otherwise divide by zero).
    double num = 0, den = 0;
    int nb = hT_uniform->GetNbinsX();
    for (int b = 1; b <= nb; ++b) {
        double D = hT_uniform->GetBinContent(b), A = hAcc->GetBinContent(b);
        if (D <= 0 || A <= 0) continue;
        num += A;
        den += A * A / D;
    }
    double scale = (den > 0) ? num / den : 0.0;

    TH1D *hAccScaled = (TH1D*)hAcc->Clone("hAccScaled");
    hAccScaled->Scale(scale);

    // Both hT_uniform (Sumw2'd above) and hAcc (Sumw2'd in AcciControlBuild)
    // carry proper per-bin variances, so Add() combines them in quadrature
    // automatically -- no separate Poisson approximation needed.
    TH1D *hSub = (TH1D*)hT_uniform->Clone("hSub");
    hSub->Add(hAccScaled, -1.0);

    // Residual: bin content / bin error of the Sumw2-propagated subtraction
    // itself, i.e. the per-bin pull -- flat and near zero if the scale is a
    // good fit.
    TH1D *hRes = (TH1D*)hSub->Clone("hRes");
    double chi2 = 0; int ndf = 0;
    for (int b = 1; b <= nb; ++b) {
        double diff = hSub->GetBinContent(b), err = hSub->GetBinError(b);
        double pull = (err > 0) ? diff / err : 0.0;
        hRes->SetBinContent(b, pull);
        hRes->SetBinError(b, 0);
        if (hT_uniform->GetBinContent(b) > 0) { chi2 += pull * pull; ndf++; }
    }
    printf("\n[Accidental subtraction] Run %s  scale = %.4f  (from Delta-t > 1 ms control sample)\n",
           runTag.Data(), scale);
    printf("  chi2/ndf = %.1f / %d\n\n", chi2, ndf);

    gStyle->SetOptStat(0);
    TCanvas *cAcc = new TCanvas("cAcciSub", "Accidental-subtracted Total (A+B)", 900, 750);
    TPad *pTop = new TPad("pAccTop", "", 0.0, 0.30, 1.0, 1.0);
    pTop->SetLeftMargin(0.13); pTop->SetRightMargin(0.04); pTop->SetTopMargin(0.10); pTop->SetBottomMargin(0.02);
    pTop->Draw();
    TPad *pBot = new TPad("pAccBot", "", 0.0, 0.0, 1.0, 0.30);
    pBot->SetLeftMargin(0.13); pBot->SetRightMargin(0.04); pBot->SetTopMargin(0.02); pBot->SetBottomMargin(0.32);
    pBot->Draw();

    pTop->cd();
    // Narrowed to the accidental cache's own range (0-12 MeV, where the
    // control sample is actually defined) rather than the full 0-50 MeV
    // Total panel -- past ~6 MeV it's all zero anyway (see the reference
    // control-sample plot).
    hT_uniform->SetTitle(Form("Run %s  Total (A+B), accidental-subtracted;;Entries / 0.2 MeV", runTag.Data()));
    hT_uniform->GetXaxis()->SetRangeUser(0, 12.0);
    hT_uniform->SetLineColor(kBlack); hT_uniform->SetLineWidth(2);
    hT_all_uniform->GetXaxis()->SetRangeUser(0, 12.0);
    hT_all_uniform->SetLineColor(kGray + 1); hT_all_uniform->SetLineWidth(1);
    hAccScaled->SetLineColor(kOrange + 1); hAccScaled->SetLineWidth(2);
    hSub->SetLineColor(kRed); hSub->SetLineWidth(2);
    double yMax = std::max({hT_all_uniform->GetMaximum(), hT_uniform->GetMaximum()}) * 1.4;
    for (TH1D* h : {hT_uniform, hT_all_uniform, hAccScaled, hSub}) {
        h->GetXaxis()->SetLabelSize(0); h->GetXaxis()->SetTitleSize(0);
        h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetLabelSize(0.048);
        h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
        h->SetMaximum(yMax); h->SetMinimum(0);
    }
    hT_all_uniform->Draw("HIST");
    hT_uniform->Draw("HIST SAME");
    hAccScaled->Draw("HIST SAME");
    hSub->Draw("HIST SAME");
    TLegend *lgAcc = new TLegend(0.55, 0.62, 0.94, 0.88);
    lgAcc->SetBorderSize(0); lgAcc->SetFillStyle(0); lgAcc->SetTextFont(132); lgAcc->SetTextSize(0.038);
    lgAcc->AddEntry(hT_all_uniform, "Data", "l");
    lgAcc->AddEntry(hT_uniform, "After Muon Veto", "l");
    lgAcc->AddEntry(hAccScaled, Form("Accidental (#Deltat>1ms) #times %.3f", scale), "l");
    lgAcc->AddEntry(hSub, "After Muon Veto #minus Accidental", "l");
    lgAcc->Draw();

    // Log-scale inset, same four curves, full 0-12 MeV range.
    TPad *insAcc = new TPad("insAcc", "", 0.45, 0.40, 0.93, 0.88);
    insAcc->SetFillStyle(0); insAcc->SetLogy();
    insAcc->SetLeftMargin(0.18); insAcc->SetRightMargin(0.06);
    insAcc->SetTopMargin(0.05); insAcc->SetBottomMargin(0.18);
    insAcc->Draw();
    insAcc->cd();
    TH1D *hDataI = (TH1D*)hT_all_uniform->Clone("hDataI");
    TH1D *hCleanI = (TH1D*)hT_uniform->Clone("hCleanI");
    TH1D *hAccI = (TH1D*)hAccScaled->Clone("hAccI");
    TH1D *hSubI = (TH1D*)hSub->Clone("hSubI");
    hDataI->SetTitle(";Energy [MeV];");
    hDataI->SetMinimum(0.5); hDataI->SetMaximum(-1111);
    hDataI->GetXaxis()->SetLabelSize(0.09); hDataI->GetXaxis()->SetTitleSize(0.10);
    hDataI->GetYaxis()->SetLabelSize(0.09);
    hDataI->GetXaxis()->SetTitleFont(132); hDataI->GetXaxis()->SetLabelFont(132);
    hDataI->GetYaxis()->SetLabelFont(132);
    hDataI->GetXaxis()->SetTitleOffset(0.85); hDataI->GetXaxis()->SetNdivisions(505);
    hDataI->Draw("HIST");
    hCleanI->Draw("HIST SAME");
    hAccI->Draw("HIST SAME");
    hSubI->Draw("HIST SAME");
    pTop->cd();

    pBot->cd();
    pBot->SetGridy();
    hRes->SetTitle(";Energy [MeV];pull (#sigma)");
    hRes->GetXaxis()->SetRangeUser(0, 12.0);
    hRes->SetMarkerStyle(20); hRes->SetMarkerSize(0.6); hRes->SetLineColor(kRed);
    hRes->GetYaxis()->SetRangeUser(-5, 5);
    hRes->GetXaxis()->SetTitleSize(0.10); hRes->GetXaxis()->SetLabelSize(0.09);
    hRes->GetYaxis()->SetTitleSize(0.10); hRes->GetYaxis()->SetLabelSize(0.09);
    hRes->GetYaxis()->SetTitleOffset(0.5);
    hRes->GetXaxis()->SetTitleFont(132); hRes->GetXaxis()->SetLabelFont(132);
    hRes->GetYaxis()->SetTitleFont(132); hRes->GetYaxis()->SetLabelFont(132);
    hRes->Draw("P");
    TLine *zero = new TLine(0, 0, 12.0, 0);
    zero->SetLineStyle(2); zero->SetLineWidth(2); zero->Draw();

    cAcc->cd();
    cAcc->Print(pdfName, "pdf");
    std::cout << "[OUTPUT] Accidental-subtracted page added (scale=" << scale << ").\n";
}

static void DrawStep2Core(TString runTag, TChain* t2, Long64_t nRaw, double Tlive, int channel = 0) {
    char tagc[200]; sprintf(tagc, "%s", runTag.Data());

    const bool slim = (t2->GetBranch("q0") != nullptr);
    std::cout << "[INFO] Run " << runTag << ": Step2 format = " << (slim ? "SLIM (q0/q1)" : "LEGACY (ch0/ch1)") << "\n";

    Float_t q0f = 0, q1f = 0;
    EventID c0, c1;
    if (slim) { t2->SetBranchAddress("q0", &q0f); t2->SetBranchAddress("q1", &q1f); }
    else      { t2->SetBranchAddress("ch0", &c0);  t2->SetBranchAddress("ch1", &c1); }

    Long64_t nClean = t2->GetEntries();

    // Underlying histograms now cover 30 MeV (was 20) so the inset -- which
    // shows the full range while the main pad stays zoomed to 20 -- actually
    // has something beyond the main pad's window to show.
    double xMax = MeVToNpe(30.0);
    // Total (A+B) reaches further than either channel alone, so it gets its
    // own wider range (50 MeV, matching CutFlowSpectrum's Total panel) --
    // same NPE bin width as A/B, just more bins to cover the extra span.
    const double eMaxTotalMeV = 50.0;
    double xMaxT = MeVToNpe(eMaxTotalMeV);
    int nBinsT = (int)std::lround(300.0 * xMaxT / xMax);
    TH1D *hA = new TH1D("hA", Form("Run %s  Channel A;NPE;Entries", tagc), 300, 0, xMax);
    TH1D *hB = new TH1D("hB", Form("Run %s  Channel B;NPE;Entries", tagc), 300, 0, xMax);
    TH1D *hT = new TH1D("hT", Form("Run %s  Total (A+B);NPE;Entries", tagc), nBinsT, 0, xMaxT);
    // "All" = everything Step2 saw, i.e. clean + the two categories it cuts
    // (muon-tagged events, and events inside the post-muon veto window).
    // Both rejected categories are kept as their own trees in the same Step2
    // file, so overlaying them costs no extra pass over raw data.
    TH1D *hA_all = new TH1D("hA_all", "", 300, 0, xMax);
    TH1D *hB_all = new TH1D("hB_all", "", 300, 0, xMax);
    TH1D *hT_all = new TH1D("hT_all", "", nBinsT, 0, xMaxT);

    // Total(A+B) in fixed 0.2 MeV/bin MeV units, matching AcciControlBuild's
    // Prompt Energy binning exactly -- for the accidental-subtraction page
    // only, kept separate from hT/hT_MeV (whose MeV bins are a non-uniform
    // remap of the NPE binning, see RemapToMeV above).
    const double accMaxMeV = 12.0;
    const int accBins = (int)std::lround(accMaxMeV / 0.2);
    TH1D *hT_accU = new TH1D("hT_accU", "", accBins, 0, accMaxMeV);
    TH1D *hT_all_accU = new TH1D("hT_all_accU", "", accBins, 0, accMaxMeV);
    hT_accU->Sumw2(); hT_all_accU->Sumw2();

    for (Long64_t i = 0; i < nClean; i++) {
        t2->GetEntry(i);
        double a = slim ? (double)q0f : c0._qsum;
        double b = slim ? (double)q1f : c1._qsum;
        const double tot = a + b;
        const double totMeV = NpeToMeV(tot);   // converted once, used twice below
        hA->Fill(a); hB->Fill(b); hT->Fill(tot);
        hA_all->Fill(a); hB_all->Fill(b); hT_all->Fill(tot);
        hT_accU->Fill(totMeV); hT_all_accU->Fill(totMeV);
        if ((i & 0xFFFFFF) == 0) printProgress(Form("DrawStep2 %s", tagc), i, nClean);
    }

    // Add the events Step2 cuts (muon-tagged, and in-veto-window) into the
    // "Data" histograms only.
    //
    // _qsum == -999 entries are skipped. That sentinel does NOT mean "charge
    // was not computed for this category": AnalysisStep1.C only integrates a
    // channel when Fbit[ch] != 0 (line ~95), so -999 means the FADC channel
    // never fired -- the event simply has no inner-detector energy to plot.
    // It dominates T_Muon (~99.8%) precisely because most muon tags are
    // SADC-only triggers with no FADC signal at all.
    //
    // So "Data" = every event with a real FADC charge, whatever category it
    // landed in; "After Muon Veto" = the clean subset that survives into
    // pairing. (Saturated events are the one gap: Step2 counts them but does
    // not store them in any tree.)
    Long64_t nRejected = 0, nSkipped = 0;
    for (const char* tn : {"T_Muon", "T_AfterMuon"}) {
        TChain *tc = new TChain(tn);
        TObjArray *fl = t2->GetListOfFiles();
        for (int i = 0; i < fl->GetEntries(); ++i)
            tc->Add(((TChainElement*)fl->At(i))->GetTitle());
        Long64_t n = tc->GetEntries();
        if (n == 0) { delete tc; continue; }

        const bool slim2 = (tc->GetBranch("q0") != nullptr);
        Float_t r0 = 0, r1 = 0; EventID e0, e1;
        if (slim2) { tc->SetBranchAddress("q0", &r0); tc->SetBranchAddress("q1", &r1); }
        else       { tc->SetBranchAddress("ch0", &e0); tc->SetBranchAddress("ch1", &e1); }

        for (Long64_t i = 0; i < n; i++) {
            tc->GetEntry(i);
            double a = slim2 ? (double)r0 : e0._qsum;
            double b = slim2 ? (double)r1 : e1._qsum;
            if (a < 0 || b < 0) { nSkipped++; continue; }   // -999 sentinel
            hA_all->Fill(a); hB_all->Fill(b); hT_all->Fill(a + b);
            hT_all_accU->Fill(NpeToMeV(a + b));
            nRejected++;
            if ((i & 0xFFFFFF) == 0) printProgress(Form("%s %s", tn, tagc), i, n);
        }
        delete tc;
    }
    printf("[INFO] clean = %lld,  cut events with FADC signal added = %lld,"
           "  skipped (no FADC signal, qsum=-999) = %lld,  Data total = %lld\n",
           nClean, nRejected, nSkipped, nClean + nRejected);

    PeakFit pA = fitPeak(hA), pB = fitPeak(hB), pT = fitPeak(hT);

    double effPct = (nRaw > 0) ? 100.0 * nClean / nRaw : -1;
    double rateHz = (Tlive > 0) ? nClean / Tlive : -1;

    printf("\n=====================================================\n");
    printf("  DrawStep2  Run %s  (format=%s)\n", tagc, slim ? "SLIM" : "LEGACY");
    printf("-----------------------------------------------------\n");
    printf("  Live time      : %.1f s\n", Tlive);
    printf("  Raw events     : %lld\n", nRaw);
    printf("  Clean events   : %lld", nClean);
    if (effPct >= 0) printf("  (eff = %.1f%%)", effPct);
    printf("\n");
    if (rateHz >= 0) printf("  Clean rate     : %.2f Hz\n", rateHz);
    printf("  Peak A         : %.1f +- %.1f NPE  (%.3f MeV)\n", pA.peak, pA.peakErr, NpeToMeV(pA.peak));
    printf("  Peak B         : %.1f +- %.1f NPE  (%.3f MeV)\n", pB.peak, pB.peakErr, NpeToMeV(pB.peak));
    printf("  Peak Total     : %.1f +- %.1f NPE  (%.3f MeV)\n", pT.peak, pT.peakErr, NpeToMeV(pT.peak));
    printf("=====================================================\n\n");

    // MeV-axis versions (bin-edge remap, same counts).
    TH1D *hA_MeV = RemapToMeV(hA, "hA_MeV"); hA_MeV->SetTitle(Form("Run %s  Channel A;Energy [MeV];Entries", tagc));
    TH1D *hB_MeV = RemapToMeV(hB, "hB_MeV"); hB_MeV->SetTitle(Form("Run %s  Channel B;Energy [MeV];Entries", tagc));
    TH1D *hT_MeV = RemapToMeV(hT, "hT_MeV", eMaxTotalMeV);
    hT_MeV->SetTitle(Form("Run %s  Total (A+B);Energy [MeV];Entries", tagc));
    TH1D *hA_all_MeV = RemapToMeV(hA_all, "hA_all_MeV");
    TH1D *hB_all_MeV = RemapToMeV(hB_all, "hB_all_MeV");
    TH1D *hT_all_MeV = RemapToMeV(hT_all, "hT_all_MeV", eMaxTotalMeV);

    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");

    TCanvas *c = new TCanvas("cStep2New", "DrawStep2", 1300, 700);
    c->Divide(2, 2);

    // hData = everything Step2 saw before the muon veto cut (black);
    // hClean = after the muon veto cut, i.e. what actually goes into pairing
    // (red). Saturate-cut events are excluded from both (Step2 doesn't keep
    // them in a tree, only a count -- see the printed [INFO] line).
    auto drawSpec = [](TVirtualPad* pad, TH1D* hClean, bool showMeV, TH1D* hData = nullptr, double insetMax = 30.0) {
        pad->cd();
        pad->SetLeftMargin(0.14); pad->SetTopMargin(0.08); pad->SetBottomMargin(0.15); pad->SetRightMargin(0.04);
        hClean->SetLineColor(kRed + 1); hClean->SetLineWidth(2);
        // Lower edge cut at 0.3 MeV: MeVToNpe() is only valid above ~0.28 MeV
        // (it returns negative NPE below that), so NpeToMeV()'s inverse search
        // has no real answer down there either -- every low-NPE bin gets
        // squeezed into a pile-up right at ~0.28 MeV instead of a smooth
        // approach to zero. That band is calibration artifact, not signal.
        const double eMinMeV = 0.3;
        double xLoNpe = MeVToNpe(eMinMeV);
        hClean->GetXaxis()->SetRangeUser(showMeV ? eMinMeV : xLoNpe, showMeV ? 20.0 : MeVToNpe(20.0));
        // Generous headroom above the tallest curve so the inset (placed in
        // the upper-right, where these spectra are already falling) never
        // sits on top of real data.
        if (hData) hClean->SetMaximum(std::max(hData->GetMaximum(), hClean->GetMaximum()) * 1.45);
        hClean->GetXaxis()->SetTitleSize(0.065); hClean->GetXaxis()->SetLabelSize(0.058);
        hClean->GetYaxis()->SetTitleSize(0.065); hClean->GetYaxis()->SetLabelSize(0.058);
        hClean->GetXaxis()->SetTitleFont(132); hClean->GetXaxis()->SetLabelFont(132);
        hClean->GetYaxis()->SetTitleFont(132); hClean->GetYaxis()->SetLabelFont(132);
        hClean->GetXaxis()->SetTitleOffset(1.0); hClean->GetYaxis()->SetTitleOffset(1.0);
        hClean->Draw("HIST");
        if (hData) {
            hData->SetLineColor(kBlack); hData->SetLineWidth(2);
            hData->Draw("HIST SAME");
            hClean->Draw("HIST SAME");      // keep the clean curve on top
            // Sits in the headroom above both curves (SetMaximum*1.45 above),
            // spanning the top strip so it clears the inset entirely (inset
            // Upper-LEFT of the frame, in the headroom created by
            // SetMaximum*1.45, so it sits beside the inset (x>=0.45) rather
            // than under it.
            TLegend *lg = new TLegend(0.17, 0.74, 0.42, 0.89);
            lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.045);
            lg->AddEntry(hData,  "Data", "l");
            lg->AddEntry(hClean, "After Muon Veto", "l");
            lg->Draw();
        }

        // Log-scale inset, full range, no legend of its own (the main pad's
        // legend already identifies the two curves).
        if (hClean->GetEntries() > 0) {
            TPad *inset = new TPad(Form("%s_inset", hClean->GetName()), "", 0.45, 0.47, 0.93, 0.90);
            inset->SetLogy();
            inset->SetLeftMargin(0.18); inset->SetTopMargin(0.05);
            inset->SetBottomMargin(0.18); inset->SetRightMargin(0.06);
            inset->Draw();
            inset->cd();
            TH1D *hiClean = (TH1D*)hClean->Clone(Form("%s_i", hClean->GetName()));
            hiClean->SetTitle("");
            hiClean->SetLineWidth(1);
            // -1111 is ROOT's sentinel for "un-set, go back to auto range" --
            // plain 0 instead pins the axis at a real max/min of zero, which
            // is degenerate on a log scale and renders as garbage.
            hiClean->SetMaximum(-1111); hiClean->SetMinimum(-1111);
            // Full range in the inset (main pad stays zoomed to 20; Total
            // gets insetMax=50, A/B get 30) -- Clone() carries the main
            // pad's 20 MeV zoom over, so it has to be widened back out here.
            double insetMaxNpe = showMeV ? insetMax : MeVToNpe(insetMax);
            hiClean->GetXaxis()->SetRangeUser(showMeV ? eMinMeV : xLoNpe, insetMaxNpe);
            hiClean->GetXaxis()->SetTitleSize(0.095); hiClean->GetXaxis()->SetLabelSize(0.085);
            hiClean->GetYaxis()->SetTitleSize(0.095); hiClean->GetYaxis()->SetLabelSize(0.085);
            hiClean->GetXaxis()->SetTitleFont(132); hiClean->GetXaxis()->SetLabelFont(132);
            hiClean->GetYaxis()->SetTitleFont(132); hiClean->GetYaxis()->SetLabelFont(132);
            hiClean->GetYaxis()->SetTitleOffset(0.65);
            hiClean->GetXaxis()->SetNdivisions(505);
            hiClean->Draw("HIST");
            if (hData) {
                TH1D *hiData = (TH1D*)hData->Clone(Form("%s_di", hData->GetName()));
                hiData->SetLineWidth(1);
                hiData->GetXaxis()->SetRangeUser(showMeV ? eMinMeV : xLoNpe, insetMaxNpe);
                hiData->Draw("HIST SAME");
                hiClean->Draw("HIST SAME");
            }
            pad->cd();
        }
    };
    // Run-info panel, repeated on both the MeV and NPE pages so either page
    // stands alone.
    auto drawInfo = [&](const char* unitNote) {
        TLatex info; info.SetNDC(); info.SetTextFont(132); info.SetTextSize(0.06);
        info.DrawLatex(0.10, 0.88, Form("Run %s", tagc));
        info.DrawLatex(0.10, 0.76, Form("#color[2]{%s}", unitNote));
        info.DrawLatex(0.10, 0.64, Form("Format: %s", slim ? "SLIM (q0/q1)" : "LEGACY (ch0/ch1)"));
        info.DrawLatex(0.10, 0.52, Form("Live Time: %.1f s", Tlive));
        if (nRaw >= 0) info.DrawLatex(0.10, 0.40, Form("Raw Events: %lld", nRaw));
        info.DrawLatex(0.10, 0.28, Form("Clean Events: %lld", nClean));
        if (effPct >= 0) info.DrawLatex(0.10, 0.16, Form("Efficiency: %.1f%%", effPct));
        if (rateHz >= 0) info.DrawLatex(0.10, 0.04, Form("Clean Rate: %.2f Hz", rateHz));
    };

    TString pdfName = Form(RESULT_DIR "DrawStep2_Run%s.pdf", tagc);

    // ---- page 1: MeV axis ----
    c->cd(1); drawSpec(gPad, hA_MeV, true, hA_all_MeV, 30.0);
    c->cd(2); drawSpec(gPad, hB_MeV, true, hB_all_MeV, 30.0);
    c->cd(3); drawSpec(gPad, hT_MeV, true, hT_all_MeV, eMaxTotalMeV);
    c->cd(4); drawInfo("x-axis: Energy [MeV]");
    c->Print(pdfName + "(", "pdf");

    // ---- page 1b: Total(A+B), accidental (Delta-t > 1 ms) subtracted ----
    // Skips itself (no page emitted) if the AcciControl cache isn't built.
    DrawAccidentalSubtracted(runTag, channel, t2, hT_accU, hT_all_accU, pdfName);

    // ---- page 2: raw NPE axis (same histograms before the MeV remap) ----
    hA->SetTitle(Form("Run %s  Channel A;NPE;Entries", tagc));
    hB->SetTitle(Form("Run %s  Channel B;NPE;Entries", tagc));
    hT->SetTitle(Form("Run %s  Total (A+B);NPE;Entries", tagc));
    TCanvas *cN = new TCanvas("cStep2NPE", "DrawStep2 NPE", 1300, 700);
    cN->Divide(2, 2);
    cN->cd(1); drawSpec(gPad, hA, false, hA_all, 30.0);
    cN->cd(2); drawSpec(gPad, hB, false, hB_all, 30.0);
    cN->cd(3); drawSpec(gPad, hT, false, hT_all, eMaxTotalMeV);
    cN->cd(4); drawInfo("x-axis: NPE (raw, no calibration)");
    cN->Print(pdfName + ")", "pdf");

    std::cout << "[OUTPUT] " << pdfName << "  (page 1 = MeV, page 2 = NPE)\n";
}

// ---- single-run entry point (original interface, unchanged behavior) ----
void DrawStep2(int run, double veto_cut_us = 150.0, int channel = CH_NGD) {
    char run_str[16]; sprintf(run_str, "%06d", run);

    TFile *f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str));
    if (!f1 || f1->IsZombie()) { std::cout << "[ERROR] Step1 merged file missing for Run " << run_str << "\n"; return; }
    TTree *tLive = (TTree*)f1->Get("T_LiveTime");
    double Tlive = 0;
    if (tLive) {
        Double_t dur; tLive->SetBranchAddress("duration_sec", &dur);
        for (Long64_t i = 0; i < tLive->GetEntries(); i++) { tLive->GetEntry(i); Tlive += dur; }
    }
    TTree *tRaw = (TTree*)f1->Get("T_Event");
    Long64_t nRaw = tRaw ? tRaw->GetEntries() : -1;
    f1->Close();

    // Use OpenStep2Clean() rather than building the legacy merged filename by
    // hand: current Step2 output lives in parts/ (step2_Run<run>_sub<NNNNN>.root)
    // and the single merged step2_Run<run>_veto150.root does not exist any more.
    // The old code also tested t2->Add()'s return value, which is 1 for a
    // non-existent name (TChain only queues it), so the guard never fired and
    // this script silently drew EMPTY spectra for every current run.
    TChain *t2 = OpenStep2Clean(run_str, veto_cut_us);
    if (!t2 || t2->GetEntries() == 0) {
        std::cout << "[ERROR] No Step2 data for Run " << run_str << "\n";
        return;
    }
    DrawStep2Core(run_str, t2, nRaw, Tlive, channel);
}

// ---- merged multi-run entry point: runTag like "004237+004238+004239+004240" ----
void DrawStep2(TString runTag, double veto_cut_us = 150.0, int channel = CH_NGD) {
    TObjArray *parts = runTag.Tokenize("+");
    Long64_t nRaw = 0; double Tlive = 0;
    TChain *t2 = new TChain("T_Event");
    for (int i = 0; i < parts->GetEntries(); ++i) {
        TString run_str = ((TObjString*)parts->At(i))->String();

        TFile *f1 = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str.Data()));
        if (f1 && !f1->IsZombie()) {
            TTree *tLive = (TTree*)f1->Get("T_LiveTime");
            if (tLive) {
                Double_t dur; tLive->SetBranchAddress("duration_sec", &dur);
                for (Long64_t i2 = 0; i2 < tLive->GetEntries(); i2++) { tLive->GetEntry(i2); Tlive += dur; }
            }
            TTree *tRaw = (TTree*)f1->Get("T_Event");
            if (tRaw) nRaw += tRaw->GetEntries();
            f1->Close();
        }

        // Same fix as the single-run entry point: resolve this run's Step2 files
        // through OpenStep2Clean(), then fold them into the shared chain.
        TChain *one = OpenStep2Clean(run_str.Data(), veto_cut_us);
        if (!one || one->GetEntries() == 0) {
            std::cout << "[WARN] missing Step2 for Run " << run_str << ", skipping it in the merge\n";
            delete one;
            continue;
        }
        TObjArray *fl = one->GetListOfFiles();
        for (int k = 0; k < fl->GetEntries(); ++k)
            t2->Add(((TChainElement*)fl->At(k))->GetTitle());
        delete one;
    }
    delete parts;
    if (t2->GetEntries() == 0) { std::cout << "[ERROR] no Step2 data found for tag " << runTag << "\n"; return; }
    DrawStep2Core(runTag, t2, nRaw, Tlive, channel);
}

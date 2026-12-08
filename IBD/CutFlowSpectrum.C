// Single Step1 pass -> Raw / Saturation / Muon-tagged / After-Muon-window /
// Clean (survives all cuts) spectra, overlaid, for Channel A, Channel B, and
// Total (A+B). One pass over Step1 parts (not Step2) so Saturation -- which
// Step2 drops and never stores -- is actually available to plot.
//
// Usage:  root -l -b -q 'IBD/CutFlowSpectrum.C+(4237, 30)'
#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TString.h"
#include "TObjString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// AnalysisCondition.h's NpeToMeV() hard-caps its search at 30 MeV (used
// everywhere else for prompt/delayed windows, which never go past that), so
// it silently clips anything above 30 to exactly 30 -- fine normally, but it
// means the Total (A+B) panel here couldn't actually show a 50 MeV extent.
// Same binary search, just with a higher ceiling, kept local to this script
// rather than changing the shared function's cap.
static double NpeToMeVExt(double npe, double hi) {
    if (npe <= 0) return 0.0;
    double lo = 1e-3;
    if (npe >= MeVToNpe(hi)) return hi;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        if (MeVToNpe(mid) < npe) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static void CutFlowSpectrumCore(TString runTag, TChain* ch, int nAdded, double veto_cut_us);

void CutFlowSpectrum(int run, int nSubrun = 30, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char run_str[16]; sprintf(run_str, "%06d", run);

    TChain *ch = new TChain("T_Event");
    int nAdded = 0;
    for (int s = 0; s < 100000 && nAdded < nSubrun; ++s) {
        TString f = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, s);
        if (gSystem->AccessPathName(f)) continue;
        ch->Add(f); ++nAdded;
    }
    std::cout << "[INFO] Run " << run_str << ": using " << nAdded << " subrun part files\n";
    CutFlowSpectrumCore(run_str, ch, nAdded, veto_cut_us);
}

// Merges several runs (runTag like "004237+004238+004239+004240") into one
// TChain over each run's Step1 parts, real merge (not a pre-hadd'd file).
void CutFlowSpectrum(TString runTag, int nSubrunPerRun = 30, double veto_cut_us = 150.0) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");

    TChain *ch = new TChain("T_Event");
    int nAdded = 0;
    TObjArray *parts = runTag.Tokenize("+");
    for (int p = 0; p < parts->GetEntries(); ++p) {
        TString run_str = ((TObjString*)parts->At(p))->String();
        int nThis = 0;
        for (int s = 0; s < 100000 && nThis < nSubrunPerRun; ++s) {
            TString f = Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str.Data(), s);
            if (gSystem->AccessPathName(f)) continue;
            ch->Add(f); ++nThis; ++nAdded;
        }
        std::cout << "[INFO] Run " << run_str << ": using " << nThis << " subrun part files\n";
    }
    delete parts;
    CutFlowSpectrumCore(runTag, ch, nAdded, veto_cut_us);
}

static void CutFlowSpectrumCore(TString runTag, TChain* ch, int nAdded, double veto_cut_us) {
    TString run_str = runTag;

    EventID e0, e1;
    ch->SetBranchAddress("ch0", &e0);
    ch->SetBranchAddress("ch1", &e1);
    Long64_t n = ch->GetEntries();
    std::cout << "[INFO] entries = " << n << "\n";

    // Fill directly in MeV (via NpeToMeV per event), uniform 0.2 MeV/bin --
    // same binning DrawIBD.C uses -- rather than binning in NPE and remapping
    // bin edges afterward (which gives non-uniform MeV bins).
    // Total (A+B) gets a wider range (50 MeV, via the local extended
    // conversion above) since the sum reaches further than either channel
    // alone; A and B individually stay at the standard 30 MeV cap.
    const double eMaxMeV = 30.0, eMaxTotalMeV = 50.0;
    const int nBins = (int)(eMaxMeV / 0.2), nBinsTotal = (int)(eMaxTotalMeV / 0.2);
    auto mk  = [&](const char* nm) { TH1D* h = new TH1D(nm, "", nBins, 0, eMaxMeV); return h; };
    auto mkT = [&](const char* nm) { TH1D* h = new TH1D(nm, "", nBinsTotal, 0, eMaxTotalMeV); return h; };
    TH1D *rA = mk("rA"), *rB = mk("rB"), *rT = mkT("rT");   // Raw (any valid qsum)
    // Saturation split by which channel actually tripped -- the combined OR
    // version put a lot of low-energy entries in Channel A's "Saturation"
    // curve that were really B saturating while A itself had little signal
    // for that same event (event-level flag, plotted per channel).
    TH1D *saA = mk("saA"), *saB = mk("saB"), *saT = mkT("saT");   // A saturated (B did not)
    TH1D *sbA = mk("sbA"), *sbB = mk("sbB"), *sbT = mkT("sbT");   // B saturated (A did not)
    TH1D *sxA = mk("sxA"), *sxB = mk("sxB"), *sxT = mkT("sxT");   // both saturated
    TH1D *mA = mk("mA"), *mB = mk("mB"), *mT = mkT("mT");   // Muon-tagged
    TH1D *vA = mk("vA"), *vB = mk("vB"), *vT = mkT("vT");   // After-muon veto window
    TH1D *cA = mk("cA"), *cB = mk("cB"), *cT = mkT("cT");   // Clean (survives all cuts)

    for (Long64_t i = 0; i < n; i++) {
        ch->GetEntry(i);
        double a0 = e0._qsum, b0 = e1._qsum;
        if (a0 < 0 || b0 < 0) continue;   // no FADC signal at all
        double a = NpeToMeV(a0), b = NpeToMeV(b0), sum = NpeToMeVExt(a0 + b0, eMaxTotalMeV);
        rA->Fill(a); rB->Fill(b); rT->Fill(sum);

        bool satA = e0._saturate, satB = e1._saturate;
        bool sat = satA || satB;
        bool muon = e0._is_muon;   // same flag on both channels (isVeto is event-level)
        bool inWindow = !muon && !sat && e0._dt >= 0 && e0._dt < veto_cut_us;
        bool clean = !muon && !sat && !inWindow;

        if (satA && satB)   { sxA->Fill(a); sxB->Fill(b); sxT->Fill(sum); }
        else if (satA)      { saA->Fill(a); saB->Fill(b); saT->Fill(sum); }
        else if (satB)      { sbA->Fill(a); sbB->Fill(b); sbT->Fill(sum); }
        else if (muon)      { mA->Fill(a); mB->Fill(b); mT->Fill(sum); }
        else if (inWindow)  { vA->Fill(a); vB->Fill(b); vT->Fill(sum); }
        else if (clean)     { cA->Fill(a); cB->Fill(b); cT->Fill(sum); }
    }
    std::cout << "[INFO] Raw=" << rA->GetEntries()
              << "  SatA-only=" << saA->GetEntries() << "  SatB-only=" << sbA->GetEntries()
              << "  SatBoth=" << sxA->GetEntries()
              << "  Muon=" << mA->GetEntries() << "  AfterMuonWindow=" << vA->GetEntries()
              << "  Clean=" << cA->GetEntries() << "\n";

    auto drawPanel = [&](TVirtualPad* pad, const char* title, double eMax,
                         TH1D* rm, TH1D* sam, TH1D* sbm, TH1D* sxm, TH1D* mm, TH1D* vm, TH1D* cm) {
        pad->cd();
        pad->SetLeftMargin(0.14); pad->SetTopMargin(0.09); pad->SetBottomMargin(0.14); pad->SetRightMargin(0.03);
        pad->SetLogy();
        // Line only, no fill: with several decades between the biggest
        // (Data) and smallest categories, any fill -- solid or THStack --
        // buries the small ones under the big ones. Unfilled lines on a
        // log-y axis stay visible regardless of which one is on top.
        rm->SetLineColor(kBlack);      rm->SetLineWidth(1);  rm->SetFillStyle(0);
        sam->SetLineColor(kGray+2);    sam->SetLineWidth(1); sam->SetFillStyle(0);
        sbm->SetLineColor(kOrange+7);  sbm->SetLineWidth(1); sbm->SetFillStyle(0);
        sxm->SetLineColor(kMagenta+2); sxm->SetLineWidth(1); sxm->SetFillStyle(0);
        mm->SetLineColor(kBlue+1);     mm->SetLineWidth(1);  mm->SetFillStyle(0);
        vm->SetLineColor(kGreen+2);    vm->SetLineWidth(1);  vm->SetFillStyle(0);
        // The events we actually use downstream -- drawn last (on top of
        // everything else) and in red so it never gets buried under the
        // other curves, which otherwise sit very close to it in the low-
        // energy region and are easy to confuse it with.
        cm->SetLineColor(kRed);        cm->SetLineWidth(2);  cm->SetFillStyle(0);
        // Styling applied to all (not just rm), since whichever ends up
        // drawn first (by entry count, below) is the one that actually
        // establishes the frame/axes.
        std::vector<TH1D*> all = {rm, sam, sbm, sxm, mm, vm, cm};
        for (TH1D* h : all) {
            h->SetTitle(Form("%s;Energy [MeV];Entries / 0.2 MeV", title));
            h->GetXaxis()->SetRangeUser(0, eMax);
            h->SetMinimum(0.5);
            h->GetXaxis()->SetTitleSize(0.055); h->GetXaxis()->SetLabelSize(0.048);
            h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetLabelSize(0.048);
            h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
            h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
        }
        // Draw largest-entries first (as the frame), then the rest in
        // descending entry order, so the smallest (least populated) curves
        // land on top instead of being buried under bigger fills. cm (the
        // events we actually use downstream) is excluded from that sort and
        // always drawn dead last, on top of everything -- entry-count order
        // alone doesn't guarantee it stays visible since several of the cut
        // categories sit right on top of it in the low-energy region.
        std::vector<TH1D*> order = {rm, sam, sbm, sxm, mm, vm};
        std::sort(order.begin(), order.end(),
                  [](TH1D* a, TH1D* b) { return a->GetEntries() > b->GetEntries(); });
        order[0]->Draw("HIST");
        for (size_t k = 1; k < order.size(); ++k) order[k]->Draw("HIST SAME");
        cm->Draw("HIST SAME");

        TLegend *lg = new TLegend(0.46, 0.60, 0.96, 0.90);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.032);
        lg->AddEntry(rm,  "Data", "l");
        lg->AddEntry(sam, "Saturation (A only)", "l");
        lg->AddEntry(sbm, "Saturation (B only)", "l");
        lg->AddEntry(sxm, "Saturation (both)", "l");
        lg->AddEntry(mm,  "Muon-tagged", "l");
        lg->AddEntry(vm,  "After Muon (150us)", "l");
        lg->AddEntry(cm,  "Subtracted all cuts", "l");
        lg->Draw();
    };

    TCanvas *c = new TCanvas("cCutFlow", "CutFlowSpectrum", 1900, 650);
    c->Divide(3, 1);
    drawPanel(c->GetPad(1), Form("Run %s  Channel A", run_str.Data()), eMaxMeV,
              rA, saA, sbA, sxA, mA, vA, cA);
    drawPanel(c->GetPad(2), Form("Run %s  Channel B", run_str.Data()), eMaxMeV,
              rB, saB, sbB, sxB, mB, vB, cB);
    drawPanel(c->GetPad(3), Form("Run %s  Total (A+B)", run_str.Data()), eMaxTotalMeV,
              rT, saT, sbT, sxT, mT, vT, cT);

    TString out = Form(RESULT_DIR "CutFlowSpectrum_Run%s.pdf", run_str.Data());
    c->SaveAs(out);
    std::cout << "[OUTPUT] " << out << "\n";
}

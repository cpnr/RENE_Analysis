// PromptDelayed2D_NoECut.C
// Reproduces the "before full selection criteria" style 2D Ep-vs-Ed plot
// (e.g. RENO/similar papers' Fig. "prompt vs delayed energy"): pairs events
// using ONLY the time-coincidence window (delayed-first, nearest-preceding
// prompt), with NO S1/S2 energy prefilter -- unlike RunBothChannels.C, whose
// isS1()/isS2() already restrict candidates to the final analysis windows
// before pairing even happens, so its output can never show the broad
// accidental band or the full n-H/n-Gd capture stripes the way a paper
// figure does.
//
// The pairing window is fixed at [2, 400] us (the n-H window) rather than
// whatever DT_MAX_US a channel's SetChannel() would leave active, so the
// n-Gd (~30 us) and n-H (~100-200 us) capture bands both come through fully
// in the same pass -- using the n-Gd-only 100 us window would silently cut
// off the slow n-H tail.
//
// "n-Gd" / "n-H" text labels are drawn near their bands (not a cut box --
// nothing here is actually restricted to either window).
//
// Usage:  root -l -b -q 'IBD/PromptDelayed2D_NoECut.C+(4237)'
//         root -l -b -q 'IBD/PromptDelayed2D_NoECut.C+("004237+004238+004239+004240")'
#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const double kDtMinUs = 2.0;
static const double kDtMaxUs = 400.0;      // wide enough for n-H's slow capture tail
static const double kThreshMeV = 1.2;      // candidate inclusion floor (analysis threshold)

static void PromptDelayed2DCore(TString runTag, std::vector<S1S2_Candidate>& ev,
        double epMax, double edMax) {
    std::sort(ev.begin(), ev.end());
    std::cout << "[INFO] " << ev.size() << " singles above " << kThreshMeV << " MeV\n";

    // A 47-run "+"-joined tag is ~330 chars. It used to go through a
    // char[200] + sprintf, which overflowed the stack and corrupted both the
    // title and the output filename; and it is far too long to read on a plot
    // anyway. Collapse it to <first>to<last> up front and use it everywhere.
    TString shortTag(runTag);
    if (shortTag.Length() > 40) {
        TObjArray *pp = shortTag.Tokenize("+");
        if (pp && pp->GetEntries() > 1)
            shortTag = ((TObjString*)pp->First())->String() + " - "
                     + ((TObjString*)pp->Last())->String();
        delete pp;
    }
    TH2D *h2 = new TH2D("h2", Form("Run %s  (time-coincidence only, no S1/S2 energy cut);Prompt Energy [MeV];Delayed Energy [MeV]",
                         shortTag.Data()), 200, 0, epMax, 200, 0, edMax);

    Long64_t nEv = (Long64_t)ev.size(), nPairs = 0;
    for (Long64_t i2 = 0; i2 < nEv; ++i2) {
        if ((i2 & 0xFFFFF) == 0) printProgress("Pair (no Ecut)", i2, nEv);
        const auto& s2 = ev[i2];
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = s2._t_us - ev[i1]._t_us;
            if (dt > kDtMaxUs) break;
            if (dt < kDtMinUs) continue;
            double ep = NpeToMeV(ev[i1]._pe_sum);
            double ed = NpeToMeV(s2._pe_sum);
            h2->Fill(ep, ed);
            nPairs++;
            break;   // one prompt per delayed, same convention as RunBothChannels
        }
    }
    std::cout << "\n[INFO] " << nPairs << " time-coincidence pairs (Delta t in ["
              << kDtMinUs << "," << kDtMaxUs << "] us), no energy prefilter\n";

    gStyle->SetOptStat(0);
    gStyle->SetPalette(kRainBow);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");

    TCanvas *c = new TCanvas("c2D", "PromptDelayed2D_NoECut", 900, 800);
    c->SetLogz();
    c->SetRightMargin(0.14); c->SetLeftMargin(0.12); c->SetBottomMargin(0.11);
    h2->GetXaxis()->SetTitleSize(0.04); h2->GetYaxis()->SetTitleSize(0.04);
    h2->Draw("COLZ");

    // Band labels, not a cut box -- placed just above each capture stripe's
    // typical energy (n-Gd ~8 MeV, n-H ~2.2 MeV), right side of the frame
    // where the bands run flat and clear of the accidental pile-up.
    TLatex lbl; lbl.SetTextFont(132); lbl.SetTextColor(kRed + 1); lbl.SetTextSize(0.05); lbl.SetTextAlign(22);
    // Sit them over the populated part of each stripe (prompt ~ 8-9 MeV); the
    // old 0.72*epMax = 10.8 MeV put both labels out in the sparse corner where
    // there is no band under them to name.
    lbl.DrawLatex(epMax * 0.60, 8.8, "n-Gd");
    lbl.DrawLatex(epMax * 0.60, 3.0, "n-H");

    TString fileTag(shortTag); fileTag.ReplaceAll(" - ", "to");
    TString pdf = Form(RESULT_DIR "PromptDelayed2D_NoECut_Run%s.pdf", fileTag.Data());
    c->SaveAs(pdf);

    // Loading 47 runs of singles costs ~1.75 h, almost all of it I/O, so keep
    // the filled histogram: restyling the plot afterwards is then a few seconds
    // instead of another full pass over 610M singles.
    TString rootOut = Form(RESULT_DIR "PromptDelayed2D_NoECut_Run%s.root", fileTag.Data());
    TFile fo(rootOut, "RECREATE"); h2->Write("h2_prompt_delayed"); fo.Close();

    std::cout << "[OUTPUT] " << pdf << "\n[OUTPUT] " << rootOut << "\n";
}

// ---- single-run entry point ----
void PromptDelayed2D_NoECut(int run, double veto_cut_us = 150.0, double epMax = 15.0, double edMax = 13.0) {
    char run_str[16]; sprintf(run_str, "%06d", run);
    TChain *tIn = OpenStep2Clean(run_str, veto_cut_us);
    if (!tIn || tIn->GetEntries() == 0) { std::cout << "[ERROR] Step2 events missing for Run " << run_str << "\n"; return; }
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, MeVToNpe(kThreshMeV), Form("Load %s (no E cut)", run_str), veto_cut_us);
    delete tIn;
    PromptDelayed2DCore(run_str, ev, epMax, edMax);
}

// ---- merged multi-run entry point: runTag like "004237+004238+004239+004240" ----
void PromptDelayed2D_NoECut(TString runTag, double veto_cut_us = 150.0, double epMax = 15.0, double edMax = 13.0) {
    TObjArray *parts = runTag.Tokenize("+");
    std::vector<S1S2_Candidate> ev;

    // _t_us restarts near zero in every run (measured: 4237 min 5171, 4302 min
    // 2767, 4334 min 1849), so concatenating runs and sorting by time would
    // interleave all of them into one fake stream -- inventing cross-run
    // coincidences and blowing up the pair density by ~N_run. Push each run past
    // the end of the previous one, with a gap far wider than the coincidence
    // window so no pair can ever straddle a run boundary.
    const double kRunGapUs = 10.0 * kDtMaxUs;
    double offset = 0.0;

    for (int i = 0; i < parts->GetEntries(); ++i) {
        TString run_str = ((TObjString*)parts->At(i))->String();
        TChain *tIn = OpenStep2Clean(run_str.Data(), veto_cut_us);
        if (!tIn || tIn->GetEntries() == 0) { std::cout << "[WARN] Step2 missing for Run " << run_str << ", skipping\n"; continue; }
        std::vector<S1S2_Candidate> part = LoadCleanSingles(tIn, MeVToNpe(kThreshMeV), Form("Load %s (no E cut)", run_str.Data()), veto_cut_us);
        delete tIn;
        if (part.empty()) continue;

        std::sort(part.begin(), part.end());              // sort WITHIN the run
        double tMin = part.front()._t_us, tMax = part.back()._t_us;
        for (auto& e : part) e._t_us += offset - tMin;    // rebase this run to `offset`
        offset += (tMax - tMin) + kRunGapUs;

        ev.insert(ev.end(), part.begin(), part.end());
    }
    delete parts;
    if (ev.empty()) { std::cout << "[ERROR] no singles loaded for tag " << runTag << "\n"; return; }
    PromptDelayed2DCore(runTag, ev, epMax, edMax);
}

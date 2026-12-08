// PromptCutFlowFig.C
// Reproduce the RENO-thesis-style Figure 6.5: 4 CUMULATIVE cut stages on the
// PROMPT energy spectrum, with NO prompt-energy window applied at any stage
// (so the low-energy "ambient gamma" background below ~3.5 MeV is visible):
//
//   (1) No cut     : every reconstructed Step1 event (incl. muon-tagged)
//   (2) Muon Veto   : Step2 clean singles (muon + post-muon-veto-window +
//                     saturated events already removed)
//   (3) IBD pairing : nearest-neighbor time-coincidence with a valid S2
//                     (S2 energy window + DT window, channel-specific) --
//                     but NO S1 energy window applied (unlike our normal
//                     Step3, which pre-filters S1 by S1_MIN/MAX_NPE)
//   (4) Trig. Veto  : (3) + isolation/multiplicity cut (same as Step4:
//                     no neighbor >= LOWER_LIMIT within ISO_PRE/POST)
//
// Usage:  root -l -b -q 'PromptCutFlowFig.C+(4237, CH_NGD)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step1Reader.h"
#include "../Essential/Step2Reader.h"

void PromptCutFlowFig(int run, int channel = CH_NGD, double veto_cut_us = 150.0, double eMaxMeV = 12.0,
        int subrunStride = 10) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);

    int nBins = (int)(eMaxMeV / 0.1);
    TH1D *hNoCut = new TH1D("hNoCut", "No cut", nBins, 0, eMaxMeV);
    TH1D *hVeto  = new TH1D("hVeto",  "Muon Veto", nBins, 0, eMaxMeV);
    TH1D *hPair  = new TH1D("hPair",  "IBD pairing", nBins, 0, eMaxMeV);
    TH1D *hTrig  = new TH1D("hTrig",  "Trig. Veto", nBins, 0, eMaxMeV);
    for (TH1D* h : {hNoCut, hVeto, hPair, hTrig}) h->SetDirectory(0);

    // ---- (1) No cut: every Step1 event, any energy, muon-tagged included ----
    // Sample only 1-in-subrunStride SUBRUN FILES (not individual events) so
    // whole compressed baskets are skipped -> real I/O savings, not just
    // fewer GetEntry() calls. Result is scaled back up to full statistics.
    {
        TString partDir = Form(SAMPLE_DIR "Step1/parts");
        TSystemDirectory d("d", partDir);
        TList *files = d.GetListOfFiles();
        std::vector<TString> parts;
        TString pref = Form("step1_Run%s_sub", run_str);
        if (files) {
            TIter next(files); TSystemFile *sf;
            while ((sf = (TSystemFile*)next())) {
                TString nm = sf->GetName();
                if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root")) parts.push_back(nm);
            }
        }
        std::sort(parts.begin(), parts.end());
        if (parts.empty()) { std::cout << "[ERROR] Step1 parts missing.\n"; return; }

        TChain *t1 = new TChain("T_Event");
        int nAdded = 0;
        for (size_t k = 0; k < parts.size(); k += subrunStride) {
            t1->Add(partDir + "/" + parts[k]);
            nAdded++;
        }
        std::cout << "[INFO] (1) No cut: sampling " << nAdded << " / " << parts.size()
                   << " subrun files (stride=" << subrunStride << ")" << std::endl;

        EventID ch0, ch1;
        t1->SetBranchAddress("ch0", &ch0);
        t1->SetBranchAddress("ch1", &ch1);
        Long64_t n = t1->GetEntries();
        for (Long64_t i = 0; i < n; i++) {
            t1->GetEntry(i);
            if (ch0._qsum < -900 || ch1._qsum < -900) continue;  // no reconstructed signal at all
            double e = (ch0._qsum + ch1._qsum) / _NPE_MEV;
            hNoCut->Fill(e);
            if ((i & 0xFFFFF) == 0) printProgress("(1) No cut: scan sampled Step1", i, n);
        }
        delete t1;
        hNoCut->Scale(subrunStride);   // extrapolate sampled subruns back to full-run statistics
        std::cout << "\n[INFO] (1) No cut entries (scaled x" << subrunStride << "): "
                   << hNoCut->Integral() << std::endl;
    }

    // ---- (2)(3)(4): load Step2 clean singles once ----
    std::vector<S1S2_Candidate> ev;
    {
        TChain *t2 = OpenStep2Clean(run_str, veto_cut_us);
        if (!t2 || t2->GetEntries() == 0) { std::cout << "[ERROR] Step2 missing.\n"; return; }
        // Deliberately NOT LOWER_LIMIT: this plot wants the raw spectrum down
        // to the noise floor, independent of the isolation-neighbor floor
        // (which now tracks the 1.2 MeV Step3 load threshold).
        double thr = 0.8 * _NPE_MEV;   // keep everything above the noise floor, no S1/S2 window yet
        ev = LoadCleanSingles(t2, thr, "(2) Load Step2");
        delete t2;
        std::sort(ev.begin(), ev.end());
        for (auto& e : ev) hVeto->Fill(e._pe_sum / _NPE_MEV);
        std::cout << "[INFO] (2) Muon Veto entries: " << hVeto->GetEntries() << std::endl;
    }

    // ---- (3) IBD pairing: timing coincidence with the VERY NEXT event, no energy
    // requirement on either S1 or S2 (matches the thesis: energy requirement is
    // applied AFTER this stage, per Fig 6.5's caption/text). Every clean single
    // is a "prompt candidate"; its partner is simply the next event in time, and
    // the pair survives if that gap falls in the coincidence window.
    struct PairIdx { size_t i1, i2; };
    std::vector<PairIdx> pairs;
    for (size_t i1 = 0; i1 + 1 < ev.size(); ++i1) {
        const auto& s1 = ev[i1];
        const auto& s2 = ev[i1 + 1];
        double dt = s2._t_us - s1._t_us;
        if (dt >= DT_MIN_US && dt <= DT_MAX_US) {
            hPair->Fill(s1._pe_sum / _NPE_MEV);
            pairs.push_back({i1, i1 + 1});
        }
    }
    std::cout << "[INFO] (3) IBD pairing entries: " << hPair->GetEntries() << std::endl;

    // ---- (4) Trig. Veto: + isolation (same rule as Step4, prev/next in ev[]) ----
    for (const auto& pr : pairs) {
        const auto& s1 = ev[pr.i1];
        const auto& s2 = ev[pr.i2];
        bool pass = true;
        if (pr.i1 > 0) {
            const auto& prev = ev[pr.i1 - 1];
            if (prev._pe_sum >= LOWER_LIMIT && s1._t_us - prev._t_us < ISO_PRE_US) pass = false;
        }
        if (pass && pr.i2 + 1 < ev.size()) {
            const auto& next = ev[pr.i2 + 1];
            if (next._pe_sum >= LOWER_LIMIT && next._t_us - s2._t_us < ISO_POST_US) pass = false;
        }
        if (pass) hTrig->Fill(s1._pe_sum / _NPE_MEV);
    }
    std::cout << "[INFO] (4) Trig. Veto entries: " << hTrig->GetEntries() << std::endl;

    // ---- draw ----
    TCanvas *c = new TCanvas("cCutFlow", "PromptCutFlowFig", 900, 650);
    gPad->SetLogy();
    hNoCut->SetLineColor(kBlack);   hNoCut->SetLineWidth(2);
    hVeto->SetLineColor(kRed+1);    hVeto->SetLineWidth(2);
    hPair->SetLineColor(kBlue+1);   hPair->SetLineWidth(2);
    hTrig->SetLineColor(kMagenta+1);hTrig->SetLineWidth(2);
    hNoCut->SetTitle(Form("Run %s %s  Prompt candidate energy: cumulative cuts (no S1 energy window applied);Prompt Energy [MeV];Events / 0.1 MeV",
                           run_str, chTag.Data()));
    hNoCut->Draw("HIST");
    hVeto->Draw("HIST SAME");
    hPair->Draw("HIST SAME");
    hTrig->Draw("HIST SAME");

    TLegend *lg = new TLegend(0.55, 0.68, 0.88, 0.88);
    lg->SetBorderSize(0); lg->SetFillStyle(0);
    lg->AddEntry(hNoCut, "No cut", "l");
    lg->AddEntry(hVeto,  "Muon Veto", "l");
    lg->AddEntry(hPair,  "IBD pairing", "l");
    lg->AddEntry(hTrig,  "Trig. Veto", "l");
    lg->Draw();

    c->SaveAs(Form(RESULT_DIR "PromptCutFlowFig_Run%s%s.pdf", run_str, chTag.Data()));
    std::cout << "[OUTPUT] PromptCutFlowFig_Run" << run_str << chTag.Data() << ".pdf" << std::endl;
}

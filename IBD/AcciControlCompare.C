// Usage: root -l -b -q 'IBD/AcciControlCompare.C(4237, CH_NGD)'                       // build (if needed) + draw
//        root -l -b -q 'IBD/AcciControlCompare.C("004237+004238+004239+004240", CH_NGD)'
//        root -l -b -q 'AcciControlBuild.C("004237+...", CH_NGD)'                 // scan only, force with force=true
//        root -l -b -q 'AcciControlDraw.C("004237+...", CH_NGD)'                  // (re)draw only, from cache
#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLine.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

// Off-window start offsets in microseconds -- shared by Build and Draw so
// the two can never drift apart.
static const double kOffsUs[]  = {1000., 2000., 3000., 5000., 10000.};
static const char*  kOffLbls[] = {"#Deltat > 1 ms", "#Deltat > 2 ms", "#Deltat > 3 ms",
                                   "#Deltat > 5 ms", "#Deltat > 10 ms"};
static const int    kOffCols[] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1};
static const int    kNOff      = 5;
static const double kEPMin = 0.0, kEPMax = 12.0;

static TString CacheName(TString runTag, TString chTag) {
    return Form("%sMonitor/AcciControl_Run%s%s.root", SAMPLE_DIR, runTag.Data(), chTag.Data());
}

// ---------------------------------------------------------------------------
// Build: scan raw Step2 singles once, fill the 5 off-window histograms
// (unnormalised, raw pair counts), and save them to the cache file. This is
// the only function that touches Step2 -- everything downstream reads back
// the cache.
// ---------------------------------------------------------------------------
void AcciControlBuild(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0, bool force = false) {
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    TString cache = CacheName(runTag, chTag);

    if (!force && !gSystem->AccessPathName(cache)) {
        std::cout << "[SKIP] cache already exists: " << cache << "  (force=true to rebuild)" << std::endl;
        return;
    }

    // Merged run tags come as "004237+004238+...", single runs as "004237".
    std::vector<TString> runs;
    {
        TObjArray *a = runTag.Tokenize("+");
        for (int i = 0; i < a->GetEntries(); ++i)
            runs.push_back(((TObjString*)a->At(i))->GetString());
        delete a;
    }

    std::vector<S1S2_Candidate> ev;
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    for (auto &r : runs) {
        TChain *t = OpenStep2Clean(r.Data(), veto_cut_us);
        if (!t || t->GetEntries() == 0) { std::cout << "[WARN] Step2 missing: " << r << std::endl; continue; }
        std::vector<S1S2_Candidate> part = LoadCleanSingles(t, thr, Form("Load %s", r.Data()), veto_cut_us);
        delete t;
        ev.insert(ev.end(), part.begin(), part.end());
    }
    if (ev.empty()) { std::cout << "[ERROR] no singles loaded" << std::endl; return; }
    std::sort(ev.begin(), ev.end());
    std::cout << "[INFO] " << ev.size() << " clean singles" << std::endl;

    const int eNP = (int)((kEPMax - kEPMin) / 0.2);
    TH1D *h[kNOff];
    Long64_t nPair[kNOff] = {0};
    for (int k = 0; k < kNOff; ++k) {
        h[k] = new TH1D(Form("hAcc%d", k), ";Prompt Energy [MeV];pairs / 0.2 MeV", eNP, kEPMin, kEPMax);
        h[k]->SetDirectory(nullptr);
        h[k]->Sumw2();
    }

    auto isS1 = [](const S1S2_Candidate& e) { return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e) { return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };

    Long64_t nEv = (Long64_t)ev.size();
    for (int k = 0; k < kNOff; ++k) {
        double accLo = kOffsUs[k];
        double accHi = kOffsUs[k] + DT_MAX_US;
        for (Long64_t j = 0; j < nEv; ++j) {
            if ((j & 0xFFFF) == 0) printProgress(Form("off %.0fms", kOffsUs[k] / 1000.), j, nEv);
            const auto& s2 = ev[j];
            if (!isS2(s2)) continue;
            for (Long64_t i = j - 1; i >= 0; --i) {
                double dt = s2._t_us - ev[i]._t_us;
                if (dt > accHi) break;
                if (dt < accLo) continue;
                if (!isS1(ev[i])) continue;
                h[k]->Fill(NpeToMeV(ev[i]._pe_sum));
                nPair[k]++;
                break;   // one prompt per delayed, same rule as the on-time branch
            }
        }
        printf("\n  [%s] pairs = %lld\n", kOffLbls[k], nPair[k]);
    }

    gSystem->mkdir(Form("%sMonitor", SAMPLE_DIR), kTRUE);
    TFile fOut(cache, "RECREATE");
    for (int k = 0; k < kNOff; ++k) h[k]->Write(Form("h%d", k));
    TH1D meta("meta", "", kNOff, 0, kNOff);
    for (int k = 0; k < kNOff; ++k) meta.SetBinContent(k + 1, (double)nPair[k]);
    meta.Write();
    fOut.Close();
    std::cout << "[BUILT] " << cache << std::endl;
}

// ---------------------------------------------------------------------------
// Draw: read the cache back and make the PDF. No Step2 access -- runs in
// seconds regardless of how many events went into the histograms, so style
// changes (inset, range, colors, ...) iterate fast.
// ---------------------------------------------------------------------------
void AcciControlDraw(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0) {
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    TString cache = CacheName(runTag, chTag);

    if (gSystem->AccessPathName(cache)) {
        std::cout << "[ERROR] no cache -- run AcciControlBuild.C first: " << cache << std::endl;
        return;
    }
    TFile fIn(cache, "READ");
    TH1D *h[kNOff];
    Long64_t nPair[kNOff];
    TH1D *meta = (TH1D*)fIn.Get("meta");
    for (int k = 0; k < kNOff; ++k) {
        h[k] = (TH1D*)fIn.Get(Form("h%d", k));
        h[k]->SetDirectory(nullptr);
        h[k]->SetLineColor(kOffCols[k]);
        h[k]->SetLineWidth(2);
        nPair[k] = meta ? (Long64_t)meta->GetBinContent(k + 1) : (Long64_t)h[k]->GetEntries();
    }
    fIn.Close();

    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    gStyle->SetLegendFont(132); gStyle->SetFrameLineWidth(2);

    // Normalise to unit area so only the SHAPE is compared.
    for (int k = 0; k < kNOff; ++k)
        if (h[k]->Integral() > 0) h[k]->Scale(1.0 / h[k]->Integral());

    TCanvas *c = new TCanvas("cAcc", "Accidental control sample", 1100, 800);
    c->SetLeftMargin(0.13); c->SetBottomMargin(0.12);
    double yMax = 0;
    for (int k = 0; k < kNOff; ++k) yMax = std::max(yMax, h[k]->GetMaximum());
    for (int k = 0; k < kNOff; ++k) {
        h[k]->SetMaximum(yMax * 1.35);
        h[k]->SetMinimum(0);
        h[k]->SetTitle(Form("Run %s%s - accidental control: prompt spectrum vs off-window start",
                            runTag.Data(), chTag.Data()));
        h[k]->Draw(k == 0 ? "HIST" : "HIST SAME");
    }
    TLegend *lg = new TLegend(0.60, 0.62, 0.88, 0.87);
    lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    for (int k = 0; k < kNOff; ++k) lg->AddEntry(h[k], kOffLbls[k], "l");
    lg->Draw();

    // Log-scale inset, same histograms -- the low-statistics tail (where a
    // residual correlated component would show up first) is invisible on
    // the linear main pad but shows clearly once compressed into log-y.
    TPad *pInset = new TPad("pInset", "", 0.14, 0.60, 0.52, 0.90);
    pInset->SetLeftMargin(0.18); pInset->SetBottomMargin(0.18);
    pInset->SetTopMargin(0.06); pInset->SetRightMargin(0.04);
    pInset->SetLogy();
    pInset->Draw();
    pInset->cd();
    for (int k = 0; k < kNOff; ++k) {
        TH1D *hi = (TH1D*)h[k]->Clone(Form("hInset%d", k));
        hi->SetDirectory(nullptr);
        hi->SetTitle("");
        hi->GetXaxis()->SetLabelSize(0.075); hi->GetXaxis()->SetTitleSize(0.085);
        hi->GetYaxis()->SetLabelSize(0.075); hi->GetYaxis()->SetTitleSize(0.085);
        hi->GetXaxis()->SetTitleOffset(0.95); hi->GetYaxis()->SetTitleOffset(1.05);
        hi->GetXaxis()->SetTitle("Prompt Energy [MeV]");
        hi->GetYaxis()->SetTitle("norm. (log)");
        double lo = 1e10;
        for (int b = 1; b <= hi->GetNbinsX(); ++b) { double v = hi->GetBinContent(b); if (v > 0 && v < lo) lo = v; }
        hi->SetMinimum(lo > 0 ? lo * 0.5 : 1e-5);
        hi->SetMaximum(yMax * 3.0);
        hi->Draw(k == 0 ? "HIST" : "HIST SAME");
    }
    c->cd();

    TString out = Form(RESULT_DIR "AcciControl_Run%s%s.pdf", runTag.Data(), chTag.Data());
    c->Print(out + "(");

    // Ratio to the 1 ms curve -- the actual justification: flat at 1 means the
    // 1 ms sample already has the same shape as the far-out ones.
    TCanvas *c2 = new TCanvas("cAccR", "ratio to 1ms", 1100, 800);
    c2->SetLeftMargin(0.13); c2->SetBottomMargin(0.12);
    bool first = true;
    for (int k = 1; k < kNOff; ++k) {
        TH1D *r = (TH1D*)h[k]->Clone(Form("r%d", k));
        r->Divide(h[0]);
        r->SetTitle("ratio to #Deltat > 1 ms;Prompt Energy [MeV];ratio");
        r->GetYaxis()->SetRangeUser(0.0, 2.0);
        r->SetMarkerStyle(20); r->SetMarkerSize(0.6); r->SetMarkerColor(kOffCols[k]);
        r->Draw(first ? "PE" : "PE SAME");
        first = false;
    }
    TLine *one = new TLine(kEPMin, 1.0, kEPMax, 1.0);
    one->SetLineStyle(2); one->SetLineWidth(2); one->Draw();
    TLegend *lg2 = new TLegend(0.60, 0.70, 0.88, 0.88);
    lg2->SetBorderSize(0); lg2->SetFillStyle(0); lg2->SetTextSize(0.035);
    for (int k = 1; k < kNOff; ++k) lg2->AddEntry(h[k], kOffLbls[k], "p");
    lg2->Draw();
    c2->Print(out + ")");

    printf("\n[OUTPUT] %s\n", out.Data());
    printf("  pair counts:");
    for (int k = 0; k < kNOff; ++k) printf("  %s=%lld", kOffLbls[k], nPair[k]);
    printf("\n");
}

void AcciControlCompare(int run, int channel = CH_NGD, double veto_cut_us = 150.0) {
    TString runTag = Form("%06d", run);
    AcciControlBuild(runTag, channel, veto_cut_us, false);
    AcciControlDraw(runTag, channel, veto_cut_us);
}
void AcciControlCompare(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0) {
    AcciControlBuild(runTag, channel, veto_cut_us, false);
    AcciControlDraw(runTag, channel, veto_cut_us);
}

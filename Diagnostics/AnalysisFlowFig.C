// AnalysisFlowFig.C
// One figure telling the whole analysis story for a run+channel, with every
// stage expressed as a RATE so the panels are directly comparable:
//
//   (1) RAW singles          - Step1, no cuts at all
//   (2) After muon veto      - Step2 clean singles (muon rate quoted)
//   (3) IBD Candidate        - S1/S2 energy + dT window (T_Paired)
//   (4) Multiplicity         - before vs after the isolation cut, overlaid
//   (5) Accidental           - off-window control sample (T_IBD_Acci)
//   (6) Signal               - (4) minus (5), Prompt and Delayed separately
//
// Stages 1-2 are singles spectra (no S1 window); stages 3-6 are pair
// spectra, plotted as the PROMPT energy unless noted.
//
// All histograms are divided by live time, so the y axis is Hz / bin
// everywhere and a stage's height can be read directly as a rate.
//
// Usage:  root -l -b -q 'AnalysisFlowFig.C+("004237+004238", CH_NGD)'
//         root -l -b -q 'AnalysisFlowFig.C+(4237, CH_NH, 150.0, 20)'
//         (runTag|run, channel, veto_cut_us, subrunStride for the raw scan)

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step1Reader.h"
#include "../Essential/Step2Reader.h"

// A merged tag like "004237+004238" is not a single run on disk: live time
// and the raw/clean singles have to be summed over its components, while the
// Step3/4 pair files already exist pre-merged under that tag.
static std::vector<TString> splitTag(TString tag) {
    std::vector<TString> out;
    int start = 0;
    while (true) {
        int p = tag.Index("+", start);
        if (p < 0) { out.push_back(tag(start, tag.Length() - start)); break; }
        out.push_back(tag(start, p - start));
        start = p + 1;
    }
    return out;
}

static double liveTimeOf(TString run_str) {
    TFile *f = TFile::Open(Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str.Data()));
    if (!f || f->IsZombie()) { if (f) f->Close(); return 0; }
    TTree *tL = (TTree*)f->Get("T_LiveTime");
    double T = 0;
    if (tL) {
        Double_t dur; tL->SetBranchAddress("duration_sec", &dur);
        for (Long64_t i = 0; i < tL->GetEntries(); i++) { tL->GetEntry(i); T += dur; }
    }
    f->Close();
    return T;
}

static void styleH(TH1D* h, Color_t c, int lw = 2) {
    h->SetLineColor(c); h->SetLineWidth(lw); h->SetStats(0);
}

static void AnalysisFlowFigImpl(TString runTag, int channel, double veto_cut_us,
                                int subrunStride) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    std::vector<TString> runs = splitTag(runTag);

    // ---- live time (sum over components) ----
    double Tlive = 0;
    for (auto& r : runs) Tlive += liveTimeOf(r);
    if (Tlive <= 0) { std::cout << "[ERROR] no live time for " << runTag << "\n"; return; }
    std::cout << "[INFO] " << runTag << " " << chTag << " : T_live = " << Tlive << " s\n";

    const double eLo = 0, eHi = 20;              // 0.2 MeV bins out to 20 MeV
    const int nB = (int)((eHi - eLo) / 0.2);
    const char* yTit = "Events / 0.2 MeV";
    TH1D *hRaw   = new TH1D("hRaw",   Form("Singles;Energy [MeV];%s", yTit),               nB, eLo, eHi);
    TH1D *hClean = new TH1D("hClean", Form("After muon veto;Energy [MeV];%s", yTit),       nB, eLo, eHi);
    TH1D *hCand  = new TH1D("hCand",  Form("IBD Candidate;Prompt Energy [MeV];%s", yTit),  nB, eLo, eHi);
    TH1D *hMult  = new TH1D("hMult",  Form("After Multiplicity;Prompt Energy [MeV];%s", yTit), nB, eLo, eHi);
    TH1D *hAcci  = new TH1D("hAcci",  Form("Accidental;Prompt Energy [MeV];%s", yTit),     nB, eLo, eHi);
    TH1D *hSigP  = new TH1D("hSigP",  Form("Signal;Energy [MeV];%s", yTit),                nB, eLo, eHi);
    TH1D *hAcciD = new TH1D("hAcciD", "Accidental delayed", nB, eLo, eHi);
    TH1D *hMultD = new TH1D("hMultD", "After Mult delayed", nB, eLo, eHi);
    TH1D *hSigD  = new TH1D("hSigD",  Form("Signal Delayed;Delayed Energy [MeV];%s", yTit), nB, eLo, eHi);
    for (TH1D* h : {hRaw,hClean,hCand,hMult,hAcci,hSigP,hAcciD,hMultD,hSigD}) h->SetDirectory(0);

    // ---- (1) RAW singles, and the muon rate, from Step1 ----
    // Sampled: this is a shape+scale plot, not a precision number, and a full
    // Step1 scan is 10^8-10^9 events. Scale the sampled counts back up.
    Long64_t nMuonSampled = 0, nRawSampled = 0;
    double sampleScale = (subrunStride > 1) ? (double)subrunStride : 1.0;
    for (auto& r : runs) {
        TChain *t1 = OpenStep1EventsSampled(r, subrunStride);
        if (!t1 || t1->GetEntries() == 0) { delete t1; continue; }
        EventID ch0, ch1;
        t1->SetBranchAddress("ch0", &ch0);
        t1->SetBranchAddress("ch1", &ch1);
        Long64_t n = t1->GetEntries();
        for (Long64_t i = 0; i < n; i++) {
            t1->GetEntry(i);
            nRawSampled++;
            if (ch0._is_muon) nMuonSampled++;
            // Muon-tagged events are kept in the RAW spectrum on purpose:
            // stage (1) is "no cut at all". Note the RAW->clean drop is NOT
            // the muon veto alone -- Step2 also drops saturated events and
            // the in-veto-window events that follow a muon within
            // veto_cut_us, so the gap between the two curves is the whole
            // Step2 selection, not just the muon tag.
            hRaw->Fill((ch0._qsum + ch1._qsum) / _NPE_MEV);
            if ((i & 0xFFFFF) == 0) printProgress(Form("(1) RAW %s", r.Data()), i, n);
        }
        delete t1;
    }
    // Histograms stay in COUNTS (Events / 0.2 MeV); only the sampled RAW
    // stage is scaled back up so its bin heights match the other stages,
    // which were built from the full statistics. Rates are still computed
    // below and quoted as text.
    hRaw->Scale(sampleScale);
    double rateRaw  = nRawSampled  * sampleScale / Tlive;
    double rateMuon = nMuonSampled * sampleScale / Tlive;

    // ---- (2) clean singles after muon veto, from Step2 ----
    Long64_t nCleanSampled = 0;
    for (auto& r : runs) {
        TChain *t2 = OpenStep2Clean(r, veto_cut_us);
        if (!t2 || t2->GetEntries() == 0) { delete t2; continue; }
        // Load with NO energy threshold. The pairing code uses
        // thr = min(S1_MIN, S2_MIN) = 1.2 MeV, but using that here would cut
        // the clean spectrum off at 1.2 MeV and the RAW-vs-clean overlay would
        // show a cliff that looks like the muon veto removing everything below
        // 1.2 MeV, when it is only the load threshold.
        std::vector<S1S2_Candidate> ev = LoadCleanSingles(t2, 0.0, Form("(2) Step2 %s", r.Data()));
        delete t2;
        for (const auto& e : ev) { hClean->Fill(e._pe_sum / _NPE_MEV); nCleanSampled++; }
    }
    double rateClean = nCleanSampled / Tlive;

    // ---- (3)(4)(5) pair-level stages from the Step3/Step4 files ----
    TString vtag = (veto_cut_us == 150.0) ? "" : Form("_veto%.0f", veto_cut_us);
    TFile *f3 = TFile::Open(Form(SAMPLE_DIR "Step3/step3_Run%s%s%s.root", runTag.Data(), chTag.Data(), vtag.Data()));
    TFile *f4 = TFile::Open(Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", runTag.Data(), chTag.Data(), vtag.Data()));
    if (!f3 || f3->IsZombie() || !f4 || f4->IsZombie()) {
        std::cout << "[ERROR] Step3/Step4 files missing for " << runTag << chTag << "\n"; return;
    }
    IBD_Pair p;
    Long64_t nCand = 0, nMult = 0, nAcci = 0;

    if (TTree *t = (TTree*)f3->Get("T_Paired")) {
        t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); hCand->Fill(p._s1_energy / _NPE_MEV); nCand++; }
    }
    if (TTree *t = (TTree*)f4->Get("T_IBD")) {
        t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); hMult->Fill(p._s1_energy / _NPE_MEV); hMultD->Fill(p._s2_energy / _NPE_MEV); nMult++;
        }
    }
    if (TTree *t = (TTree*)f4->Get("T_IBD_Acci")) {
        t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); hAcci->Fill(p._s1_energy / _NPE_MEV); hAcciD->Fill(p._s2_energy / _NPE_MEV); nAcci++;
        }
    }
    f3->Close(); f4->Close();


    // ---- (6) signal = after-multiplicity minus accidental ----
    // On-window width is DT_MAX-DT_MIN, the off-window is DT_MAX wide, so the
    // accidental sample is scaled by their ratio before subtracting.
    double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    hSigP->Add(hMult,  hAcci,  1.0, -acciScale);
    hSigD->Add(hMultD, hAcciD, 1.0, -acciScale);

    double rateCand = nCand / Tlive;
    double rateMult = nMult / Tlive;
    double rateAcci = nAcci / Tlive;
    double rateSig  = (nMult - acciScale * nAcci) / Tlive;

    printf("\n==========================================================\n");
    printf("  AnalysisFlowFig  %s  %s\n", runTag.Data(), chTag.Data());
    printf("  S2 [%.2f,%.2f] MeV  dT [%.0f,%.0f] us  acci@%.0f  ISO %.0f/%.0f\n",
           S2_E_MIN_MEV, S2_E_MAX_MEV, DT_MIN_US, DT_MAX_US, DT_ACCI_US, ISO_PRE_US, ISO_POST_US);
    printf("----------------------------------------------------------\n");
    printf("  T_live                 : %.1f s (%.2f d)\n", Tlive, Tlive / 86400.0);
    printf("  (1) Single event rate (FADC, no cut) : %10.3f Hz\n", rateRaw);
    printf("      Muon tagging rate (SADC veto)    : %10.3f Hz   <- different detector\n", rateMuon);
    printf("  (2) Single event rate after muon veto: %10.3f Hz\n", rateClean);
    printf("  (3) IBD Candidate      : %10.5f Hz   (%.2f /day)\n", rateCand, rateCand * 86400);
    printf("  (4) After Multiplicity : %10.5f Hz   (%.2f /day)\n", rateMult, rateMult * 86400);
    printf("  (5) Accidental         : %10.5f Hz   (%.2f /day)\n", rateAcci, rateAcci * 86400);
    printf("  (6) Signal = (4)-(5)   : %10.5f Hz   (%.2f /day)\n", rateSig,  rateSig  * 86400);
    printf("==========================================================\n\n");

    // ---------------- draw ----------------
    TCanvas *c = new TCanvas("cFlow", "AnalysisFlowFig", 1500, 900);
    c->Divide(3, 2);
    auto pad = [&](int i){ c->cd(i); gPad->SetLogy(); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); };
    auto note = [&](double x, double y, const char* s, Color_t col = kBlack) {
        TLatex *tx = new TLatex(); tx->SetNDC(); tx->SetTextFont(132);
        tx->SetTextSize(0.045); tx->SetTextColor(col); tx->DrawLatex(x, y, s);
    };

    // Two DIFFERENT detectors are quoted here, so the labels say which:
    //   "Single event rate (FADC)" = inner 20-inch PMTs, the physics signal
    //   "Muon tagging rate (SADC)" = outer veto panels saying a muon crossed
    // They are not comparable to each other and must never be subtracted.
    // (1) cumulative cut flow: every stage on one axis, so the drop at each
    // step is a single visual comparison. Counts, log y.
    pad(1);
    styleH(hRaw, kBlack); styleH(hClean, kBlue+1);
    styleH(hCand, kGreen+2); styleH(hMult, kMagenta+1);
    hRaw->SetTitle(Form("Cut flow (%s);Energy [MeV];%s", chTag.Data(), yTit));
    hRaw->SetMinimum(0.5);
    hRaw->Draw("HIST");
    hClean->Draw("HIST SAME");
    hCand->Draw("HIST SAME");
    hMult->Draw("HIST SAME");
    {
        TLegend *lg = new TLegend(0.42, 0.62, 0.95, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.038);
        lg->AddEntry(hRaw,   "RAW (no cut)", "l");
        lg->AddEntry(hClean, "after muon veto", "l");
        lg->AddEntry(hCand,  "IBD Candidate", "l");
        lg->AddEntry(hMult,  "After Multiplicity", "l");
        lg->Draw();
    }

    // (2) the singles stages on their own, with the rates spelled out.
    pad(2);
    hRaw->Draw("HIST"); hClean->Draw("HIST SAME");
    {
        TLegend *lg = new TLegend(0.33, 0.72, 0.95, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.038);
        lg->AddEntry(hRaw,   Form("RAW  %.0f Hz", rateRaw), "l");
        lg->AddEntry(hClean, Form("after muon veto  %.1f Hz", rateClean), "l");
        lg->Draw();
        // The veto rate is measured by the OUTER panels (SADC), a different
        // detector from the inner PMTs whose spectrum is drawn here.
        note(0.33, 0.66, Form("Veto tagging (SADC)  %.0f Hz", rateMuon), kRed+1);
    }

    pad(3);
    hCand->SetMinimum(0.5); hCand->Draw("HIST");
    note(0.40, 0.85, "IBD Candidate", kGreen+2);
    note(0.40, 0.79, Form("%.2f /day", rateCand * 86400), kGreen+2);

    // (4) multiplicity: shapes before/after only -- no per-event rates here.
    pad(4);
    hCand->Draw("HIST"); hMult->Draw("HIST SAME");
    {
        TLegend *lg = new TLegend(0.38, 0.76, 0.95, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.040);
        lg->AddEntry(hCand, "IBD Candidate", "l");
        lg->AddEntry(hMult, "After Multiplicity", "l");
        lg->Draw();
    }

    pad(5);
    styleH(hAcci, kOrange+7); hAcci->SetMinimum(0.5); hAcci->Draw("HIST");
    note(0.40, 0.85, "Accidental", kOrange+7);
    note(0.40, 0.79, Form("%.2f /day", rateAcci * 86400), kOrange+7);

    pad(6);
    gPad->SetLogy(0);
    styleH(hSigP, kRed+1); styleH(hSigD, kGreen+2);
    hSigP->SetTitle(Form("Signal = After Mult. #minus Accidental (%s);Energy [MeV];%s", chTag.Data(), yTit));
    hSigP->Draw("HIST"); hSigD->Draw("HIST SAME");
    {
        TLegend *lg = new TLegend(0.42, 0.78, 0.95, 0.89);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.040);
        lg->AddEntry(hSigP, "Prompt (S1)", "l");
        lg->AddEntry(hSigD, "Delayed (S2)", "l");
        lg->Draw();
        TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextSize(0.040);
        double y = 0.72;
        t.DrawLatex(0.42, y, Form("T_{live} = %.2f d", Tlive/86400.0)); y -= 0.06;
        t.DrawLatex(0.42, y, Form("Cand.  %.2f /day", rateCand*86400)); y -= 0.06;
        t.DrawLatex(0.42, y, Form("Mult.  %.2f /day", rateMult*86400)); y -= 0.06;
        t.SetTextColor(kOrange+7);
        t.DrawLatex(0.42, y, Form("Acci.  %.2f /day", rateAcci*86400)); y -= 0.06;
        t.SetTextColor(kRed+1);
        t.DrawLatex(0.42, y, Form("Signal %.2f /day", rateSig*86400));
    }

    TString outPdf = ResultDir() + Form("AnalysisFlow_Run%s%s.pdf", runTag.Data(), chTag.Data());
    c->SaveAs(outPdf);
    std::cout << "[OUTPUT] " << outPdf << "\n";
}

void AnalysisFlowFig(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0,
                     int subrunStride = 20) {
    AnalysisFlowFigImpl(runTag, channel, veto_cut_us, subrunStride);
}
void AnalysisFlowFig(int run, int channel = CH_NGD, double veto_cut_us = 150.0,
                     int subrunStride = 20) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    AnalysisFlowFigImpl(run_str, channel, veto_cut_us, subrunStride);
}

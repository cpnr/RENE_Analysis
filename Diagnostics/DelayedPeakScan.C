// DelayedPeakScan.C
// Where is the neutron-capture peak in the PHYSICS run itself?
//
// The S2 windows in AnalysisCondition.h were fitted on the AmBe run (4221).
// But 4221 and 4237/4238 were taken with different PMT gain settings
// (NPE_B/NPE_A peaks at 1.378 vs ~1.00), while _NPE_MEV is a single global
// constant -- so the same physical energy can land at a different NPE, and an
// AmBe-derived window may simply be sitting in the wrong place for the IBD
// runs.
//
// This macro removes the assumption entirely: it pairs S1 with EVERY delayed
// event in the dT window with NO S2 energy requirement, does the same in the
// off-window, and subtracts. Whatever real capture population exists then
// shows up as a peak at its own energy, wherever that is. The fitted S2
// window is only drawn as reference lines, never applied.
//
// Usage:  root -l -b -q 'DelayedPeakScan.C+("004237+004238", CH_NGD)'
//         root -l -b -q 'DelayedPeakScan.C+(4221, CH_NGD)'   // sanity: AmBe
//         (runTag|run, channel, veto_cut_us, subrunStride)

#include <iostream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static std::vector<TString> splitTag2(TString tag) {
    std::vector<TString> out; int start = 0;
    while (true) {
        int p = tag.Index("+", start);
        if (p < 0) { out.push_back(tag(start, tag.Length() - start)); break; }
        out.push_back(tag(start, p - start)); start = p + 1;
    }
    return out;
}

static TChain* openStep2Any(const char* run_str, double veto_cut_us, int stride) {
    TString partDir = Form(SAMPLE_DIR "Step2/parts");
    TSystemDirectory d("d", partDir);
    TList *files = d.GetListOfFiles();
    std::vector<TString> parts;
    TString pref = Form("step2_Run%s_sub", run_str);
    TString suf  = Form("_veto%.0f.root", veto_cut_us);
    if (files) {
        TIter next(files); TSystemFile *sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(suf)) parts.push_back(nm);
        }
    }
    std::sort(parts.begin(), parts.end());
    TChain *ch = new TChain("T_Event");
    if (parts.empty()) {
        ch->Add(Form(SAMPLE_DIR "Step2/step2_Run%s_veto%.0f.root", run_str, veto_cut_us));
        std::cout << "[INFO] " << run_str << ": merged Step2 file (no parts)\n";
    } else if (stride <= 1) {
        for (auto& p : parts) ch->Add(partDir + "/" + p);
        std::cout << "[INFO] " << run_str << ": all " << parts.size() << " parts\n";
    } else {
        int n = 0;
        for (size_t k = 0; k < parts.size(); k += stride) { ch->Add(partDir + "/" + parts[k]); n++; }
        std::cout << "[INFO] " << run_str << ": " << n << " / " << parts.size()
                  << " parts (stride=" << stride << ")\n";
    }
    return ch;
}

static void DelayedPeakScanImpl(TString runTag, int channel, double veto_cut_us, int stride,
                                bool subtract, double searchLo) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    SetChannel((Channel)channel);
    TString chTag = ChannelTag((Channel)channel);
    std::vector<TString> runs = splitTag2(runTag);

    const double eLo = 0, eHi = 16;
    const int nB = (int)((eHi - eLo) / 0.1);      // 0.1 MeV bins
    TH1D *hOn  = new TH1D("hOn",  Form("Run %s %s;Delayed Energy [MeV];Events / 0.1 MeV", runTag.Data(), chTag.Data()), nB, eLo, eHi);
    TH1D *hOff = new TH1D("hOff", "off-window", nB, eLo, eHi);
    hOn->SetDirectory(0); hOff->SetDirectory(0);

    auto isS1 = [](const S1S2_Candidate& e){ return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };

    double accLo = DT_ACCI_US, accHi = DT_ACCI_US + DT_MAX_US;
    Long64_t nOn = 0, nOff = 0;

    for (auto& r : runs) {
        TChain *t = openStep2Any(r, veto_cut_us, stride);
        if (!t || t->GetEntries() == 0) { delete t; continue; }
        double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
        std::vector<S1S2_Candidate> ev = LoadCleanSingles(t, thr, Form("Load %s", r.Data()));
        delete t;
        std::sort(ev.begin(), ev.end());
        Long64_t nEv = (Long64_t)ev.size();

        for (Long64_t i1 = 0; i1 < nEv; ++i1) {
            if ((i1 & 0xFFFFF) == 0) printProgress(Form("PeakScan %s", r.Data()), i1, nEv);
            const auto& s1 = ev[i1];
            if (!isS1(s1)) continue;

            // Same fixed veto window as the production multiplicity cut, so
            // this scan sees the same isolated topology the analysis keeps.
            Long64_t wEnd = i1;
            double tLim = s1._t_us + DT_MAX_US;
            while (wEnd + 1 < nEv && ev[wEnd + 1]._t_us <= tLim) ++wEnd;

            bool preBad = (i1 > 0) && (ev[i1-1]._pe_sum >= LOWER_LIMIT)
                          && (s1._t_us - ev[i1-1]._t_us < ISO_PRE_US);
            if (preBad) continue;

            // ---- on-time: every delayed event, NO energy window ----
            for (Long64_t i2 = i1 + 1; i2 < nEv; ++i2) {
                double dt = ev[i2]._t_us - s1._t_us;
                if (dt > DT_MAX_US) break;
                if (dt < DT_MIN_US) continue;
                if ((wEnd - i1) - 1 > 0) continue;            // veto-window occupancy
                if (i2 + 1 < nEv && ev[i2+1]._pe_sum >= LOWER_LIMIT
                    && ev[i2+1]._t_us - ev[i2]._t_us < ISO_POST_US) continue;
                hOn->Fill(ev[i2]._pe_sum / _NPE_MEV); nOn++;
            }
            // ---- off-window control sample, identical treatment ----
            for (Long64_t j = i1 + 1; j < nEv; ++j) {
                double dt = ev[j]._t_us - s1._t_us;
                if (dt > accHi) break;
                if (dt < accLo) continue;
                if ((wEnd - i1) > 0) continue;                // same window length
                if (j + 1 < nEv && ev[j+1]._pe_sum >= LOWER_LIMIT
                    && ev[j+1]._t_us - ev[j]._t_us < ISO_POST_US) continue;
                hOff->Fill(ev[j]._pe_sum / _NPE_MEV); nOff++;
            }
        }
    }

    double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TH1D *hSub = (TH1D*)hOn->Clone("hSub");
    hSub->SetDirectory(0);
    // With subtract=false the "sub" histogram is just the raw on-time
    // spectrum: when the off-window sample is nearly as large as the on-time
    // one (it is, in the physics runs) the difference is mostly noise and the
    // underlying shape is easier to read before subtracting.
    if (subtract) hSub->Add(hOff, -acciScale);

    // Where does the spectrum actually peak above searchLo? Reported without
    // assuming the fitted window. Keep searchLo low enough that the answer is
    // not just the search boundary itself.
    int bBest = 0; double vBest = -1e30;
    for (int b = 1; b <= nB; b++) {
        if (hSub->GetBinCenter(b) < searchLo) continue;
        if (hSub->GetBinContent(b) > vBest) { vBest = hSub->GetBinContent(b); bBest = b; }
    }

    printf("\n==========================================================\n");
    printf("  DelayedPeakScan  %s  %s   (NO S2 energy window applied)\n", runTag.Data(), chTag.Data());
    printf("----------------------------------------------------------\n");
    printf("  on-time delayed entries  : %lld\n", nOn);
    printf("  off-window entries       : %lld\n", nOff);
    printf("  subtracted integral      : %.1f\n", hSub->Integral());
    printf("----------------------------------------------------------\n");
    printf("  fitted S2 window (AmBe)  : [%.2f, %.2f] MeV\n", S2_E_MIN_MEV, S2_E_MAX_MEV);
    printf("  mode                     : %s\n", subtract ? "on-time MINUS accidental" : "on-time RAW (no subtraction)");
    printf("  peak > %.2f MeV           : %.2f MeV  (%.1f entries/bin)\n", searchLo,
           bBest ? hSub->GetBinCenter(bBest) : -1, vBest);
    if (bBest && fabs(hSub->GetBinCenter(bBest) - searchLo) < 0.15)
        printf("  [WARN] peak sits at the search boundary -- the real maximum is below %.2f MeV\n", searchLo);
    printf("==========================================================\n\n");

    TCanvas *c = new TCanvas("cPeak", "DelayedPeakScan", 1200, 500);
    c->Divide(2, 1);

    c->cd(1); gPad->SetLogy(); gPad->SetLeftMargin(0.14);
    hOn->SetLineColor(kBlack);  hOn->SetLineWidth(2);
    hOff->SetLineColor(kOrange+7); hOff->SetLineWidth(2); hOff->SetLineStyle(2);
    hOn->SetMinimum(0.5); hOn->Draw("HIST"); hOff->Draw("HIST SAME");
    {
        TLegend *lg = new TLegend(0.45, 0.74, 0.92, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132); lg->SetTextSize(0.042);
        lg->AddEntry(hOn,  "on-time (all delayed)", "l");
        lg->AddEntry(hOff, "off-window (accidental)", "l");
        lg->Draw();
    }

    c->cd(2); gPad->SetLeftMargin(0.14);
    hSub->SetLineColor(kRed+1); hSub->SetLineWidth(2);
    hSub->SetTitle(Form("Run %s %s  %s;Delayed Energy [MeV];Events / 0.1 MeV",
                        runTag.Data(), chTag.Data(),
                        subtract ? "on-time #minus accidental" : "on-time (no subtraction)"));
    hSub->Draw("HIST");
    double yLo = hSub->GetMinimum(), yHi = hSub->GetMaximum() * 1.15;
    for (double x : {S2_E_MIN_MEV, S2_E_MAX_MEV}) {
        TLine *l = new TLine(x, yLo, x, yHi);
        l->SetLineColor(kBlue+1); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
    }
    {
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.042);
        tx.SetTextColor(kBlue+1);
        tx.DrawLatex(0.45, 0.86, Form("AmBe window [%.2f, %.2f]", S2_E_MIN_MEV, S2_E_MAX_MEV));
        tx.SetTextColor(kRed+1);
        if (bBest) tx.DrawLatex(0.45, 0.80, Form("observed peak %.2f MeV", hSub->GetBinCenter(bBest)));
    }

    TString outPdf = ResultDir() + Form("DelayedPeakScan_Run%s%s%s.pdf", runTag.Data(), chTag.Data(),
                                        subtract ? "" : "_raw");
    c->SaveAs(outPdf);
    std::cout << "[OUTPUT] " << outPdf << "\n";
}

void DelayedPeakScan(TString runTag, int channel = CH_NGD, double veto_cut_us = 150.0,
                     int stride = 1, bool subtract = true, double searchLo = 1.0) {
    DelayedPeakScanImpl(runTag, channel, veto_cut_us, stride, subtract, searchLo);
}
void DelayedPeakScan(int run, int channel = CH_NGD, double veto_cut_us = 150.0,
                     int stride = 1, bool subtract = true, double searchLo = 1.0) {
    char run_str[100]; sprintf(run_str, "%06d", run);
    DelayedPeakScanImpl(run_str, channel, veto_cut_us, stride, subtract, searchLo);
}

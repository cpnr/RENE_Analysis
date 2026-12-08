// AccidentalMultiplicityJustification.C
// Three pages of evidence for why the accidental-window offset and the
// multiplicity isolation windows are set where they are (not just picked by
// eye): (1) the actual Delta t distribution with the accidental window drawn
// on top, so its placement relative to the real on-time decay curve is
// visible; (2) a scan of the isolation-window width showing where the
// estimated signal (clean - accidental) stops changing -- the "plateau" that
// justifies the chosen width instead of an arbitrary pick; (3) same kind of
// scan but for the accidental-window offset itself.
//
// Usage:  root -l -b -q 'IBD/AccidentalMultiplicityJustification.C+(4237, CH_NGD)'
#include <iostream>
#include <vector>
#include <algorithm>
#include "TH1D.h"
#include "TChain.h"
#include "TChainElement.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TF1.h"
#include "TLine.h"
#include "TBox.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TString.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static std::vector<S1S2_Candidate> gEv;
static int gRun; static Channel gCh;

// Same pairing core as RunBothChannels.C's on-time branch, but returns
// counts for arbitrary ISO_PRE/POST and DT_ACCI so they can be scanned.
struct ScanResult { Long64_t clean, acci; };
static ScanResult PairScan(double isoPre, double isoPost, double dtAcci,
                            TH1D* hS2clean = nullptr, TH1D* hS2acci = nullptr,
                            TH1D* hS1clean = nullptr, TH1D* hS1acci = nullptr) {
    Long64_t nEv = (Long64_t)gEv.size();
    auto isS1 = [](const S1S2_Candidate& e) { return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [](const S1S2_Candidate& e) { return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) {
        Long64_t w = i1; double tLimit = gEv[i1]._t_us + DT_MAX_US;
        while (w + 1 < nEv && gEv[w + 1]._t_us <= tLimit) ++w;
        return w;
    };
    auto passMult = [&](double s1t, double prevE, double prevT, double s2t, double nextE, double nextT, double vetoExtra) {
        if (prevE >= LOWER_LIMIT && s1t - prevT < isoPre)  return false;
        if (nextE >= LOWER_LIMIT && nextT - s2t < isoPost) return false;
        if (vetoExtra > 0) return false;
        return true;
    };
    Long64_t nClean = 0, nAcci = 0;
    for (Long64_t i2 = 0; i2 < nEv; ++i2) {
        const auto& s2 = gEv[i2];
        if (!isS2(s2)) continue;
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = s2._t_us - gEv[i1]._t_us;
            if (dt > DT_MAX_US) break;
            if (dt < DT_MIN_US) continue;
            const auto& s1 = gEv[i1];
            if (!isS1(s1)) continue;
            const Long64_t wEnd = windowEnd(i1);
            const auto& prev = (i1 > 0) ? gEv[i1 - 1] : s1;
            const auto& next = (i2 + 1 < nEv) ? gEv[i2 + 1] : s2;
            double vetoExtra = (double)(wEnd - i1) - ((i2 <= wEnd) ? 1.0 : 0.0);
            if (passMult(s1._t_us, prev._pe_sum, prev._t_us, s2._t_us, next._pe_sum, next._t_us, vetoExtra)) {
                nClean++;
                if (hS2clean) hS2clean->Fill(NpeToMeV(s2._pe_sum));
                if (hS1clean) hS1clean->Fill(NpeToMeV(s1._pe_sum));
            }
            break;
        }
    }
    double accLo = dtAcci, accHi = dtAcci + DT_MAX_US;
    for (Long64_t j = 0; j < nEv; ++j) {
        const auto& s2 = gEv[j];
        if (!isS2(s2)) continue;
        for (Long64_t i = j - 1; i >= 1; --i) {
            double dt = s2._t_us - gEv[i]._t_us;
            if (dt > accHi) break;
            if (dt < accLo) continue;
            const auto& s1 = gEv[i];
            if (!isS1(s1)) continue;
            const Long64_t wEnd = windowEnd(i);
            const auto& prev = gEv[i - 1];
            const auto& next = (j + 1 < nEv) ? gEv[j + 1] : gEv[j];
            double vetoExtra = (double)(wEnd - i) - ((j <= wEnd) ? 1.0 : 0.0);
            if (passMult(s1._t_us, prev._pe_sum, prev._t_us, s2._t_us, next._pe_sum, next._t_us, vetoExtra)) {
                nAcci++;
                if (hS2acci) hS2acci->Fill(NpeToMeV(s2._pe_sum));
                if (hS1acci) hS1acci->Fill(NpeToMeV(s1._pe_sum));
            }
            break;
        }
    }
    return {nClean, nAcci};
}

void AccidentalMultiplicityJustification(int run, Channel ch, double veto_cut_us = 150.0, int nSubrunCap = 90) {
    gRun = run; gCh = ch;
    SetChannel(ch);
    char run_str[16]; sprintf(run_str, "%06d", run);

    // nSubrunCap is a scan-time cost cap, not a correctness knob, so it's
    // applied by capping the TChain's parts rather than by hand-building
    // the legacy filename here -- OpenStep2Clean() already knows whether
    // this run is on the current (untagged, dt_mu-tagged) or legacy
    // (_veto<v>-tagged, pre-cut) layout.
    TChain *tAll = OpenStep2Clean(run_str, veto_cut_us);
    TChain *tIn = new TChain("T_Event");
    int nAdded = 0;
    {
        TObjArray *elems = tAll->GetListOfFiles();
        for (int i = 0; i < elems->GetEntries() && nAdded < nSubrunCap; ++i) {
            tIn->Add(((TChainElement*)elems->At(i))->GetTitle());
            ++nAdded;
        }
    }
    delete tAll;
    std::cout << "[INFO] loaded " << nAdded << " subrun parts\n";
    double thr = std::min(S1_MIN_NPE, S2_MIN_NPE);
    gEv = LoadCleanSingles(tIn, thr, "Load", veto_cut_us);
    delete tIn;
    std::sort(gEv.begin(), gEv.end());
    std::cout << "[INFO] " << gEv.size() << " singles loaded\n";

    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    TString pdf = Form(RESULT_DIR "AccMultJustify_Run%s%s.pdf", run_str, ChannelTag(ch).Data());

    // ---- Page 1: Delta t distribution with accidental window marked ----
    {
        Long64_t nEv = (Long64_t)gEv.size();
        auto isS1 = [](const S1S2_Candidate& e) { return e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE; };
        auto isS2 = [](const S1S2_Candidate& e) { return e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE; };
        double dtMaxPlot = DT_ACCI_US + DT_MAX_US + DT_MAX_US * 0.5;
        TH1D *hdt = new TH1D("hdt", ";#Delta t [#mus];Pairs / bin", 200, 0, dtMaxPlot);
        for (Long64_t i2 = 0; i2 < nEv; ++i2) {
            const auto& s2 = gEv[i2];
            if (!isS2(s2)) continue;
            for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
                double dt = s2._t_us - gEv[i1]._t_us;
                if (dt > dtMaxPlot) break;
                if (isS1(gEv[i1])) { hdt->Fill(dt); break; }
            }
        }
        TCanvas *c1 = new TCanvas("c1", "dt", 900, 650);
        c1->SetLogy(); c1->SetLeftMargin(0.12); c1->SetBottomMargin(0.12);
        hdt->SetLineColor(kBlack); hdt->SetLineWidth(2);
        hdt->SetTitle(Form("Run %s%s  #Delta t (S1#rightarrowS2)", run_str, ChannelTag(ch).Data()));
        hdt->Draw("HIST");
        double ymax = hdt->GetMaximum();
        TBox *onbox = new TBox(DT_MIN_US, 0.5, DT_MAX_US, ymax * 1.3);
        onbox->SetFillColorAlpha(kGreen + 2, 0.15); onbox->SetLineColor(kGreen + 2); onbox->SetLineWidth(2);
        onbox->Draw();
        TBox *accbox = new TBox(DT_ACCI_US, 0.5, DT_ACCI_US + DT_MAX_US, ymax * 1.3);
        accbox->SetFillColorAlpha(kOrange + 7, 0.15); accbox->SetLineColor(kOrange + 7); accbox->SetLineWidth(2);
        accbox->Draw();
        TLatex tl; tl.SetTextFont(132); tl.SetTextSize(0.035);
        tl.SetTextColor(kGreen + 2);  tl.DrawLatex(DT_MIN_US, ymax * 1.5, Form("On-time [%.0f,%.0f]#mus", DT_MIN_US, DT_MAX_US));
        tl.SetTextColor(kOrange + 7); tl.DrawLatex(DT_ACCI_US, ymax * 1.5, Form("Accidental [%.0f,%.0f]#mus", DT_ACCI_US, DT_ACCI_US + DT_MAX_US));
        hdt->Draw("HIST SAME");
        c1->Print(pdf + "(");
    }

    // ---- Page 2: isolation-window plateau scan ----
    {
        std::vector<double> pres, sig, sigErr;
        double basePost = ISO_POST_US;
        std::vector<double> scales = {0.1,0.25,0.5,0.75,1.0,1.5,2.0,3.0,4.0};
        for (double sc : scales) {
            double pre = ISO_PRE_US * sc, post = basePost * sc;
            ScanResult r = PairScan(pre, post, DT_ACCI_US);
            double s = r.clean - r.acci;
            pres.push_back(pre);
            sig.push_back(s);
            sigErr.push_back(std::sqrt((double)r.clean + (double)r.acci));
            std::cout << "[ISO scan] pre=" << pre << " post=" << post
                      << "  clean=" << r.clean << " acci=" << r.acci << " signal=" << s << "\n";
        }
        TCanvas *c2 = new TCanvas("c2", "iso scan", 900, 650);
        c2->SetLeftMargin(0.14); c2->SetBottomMargin(0.12); c2->SetGridy();
        TGraph *g = new TGraphErrors((int)pres.size(), pres.data(), sig.data(), nullptr, sigErr.data());
        g->SetTitle(Form("Run %s%s  Isolation-window scan;ISO_PRE [#mus] (ISO_POST scaled together);Signal (clean-acci)",
                    run_str, ChannelTag(ch).Data()));
        g->SetMarkerStyle(20); g->SetMarkerColor(kBlue+1); g->SetLineColor(kBlue+1); g->SetLineWidth(2);
        g->Draw("ALP");
        TLine *cur = new TLine(ISO_PRE_US, g->GetYaxis()->GetXmin(), ISO_PRE_US, g->GetYaxis()->GetXmax());
        cur->SetLineColor(kRed); cur->SetLineStyle(2); cur->SetLineWidth(2); cur->Draw();
        TLatex tl2; tl2.SetTextFont(132); tl2.SetTextColor(kRed); tl2.SetTextSize(0.035);
        tl2.DrawLatex(ISO_PRE_US, g->GetHistogram()->GetMaximum(), Form(" current = %.0f #mus", ISO_PRE_US));
        c2->Print(pdf);
    }

    // ---- Page 3: accidental-window offset scan ----
    {
        std::vector<double> offs, sig, sigErr;
        std::vector<double> mults = {0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0};
        for (double m : mults) {
            double off = DT_ACCI_US * m;
            ScanResult r = PairScan(ISO_PRE_US, ISO_POST_US, off);
            double s = r.clean - r.acci;
            offs.push_back(off);
            sig.push_back(s);
            sigErr.push_back(std::sqrt((double)r.clean + (double)r.acci));
            std::cout << "[ACCI scan] offset=" << off << "  clean=" << r.clean << " acci=" << r.acci << " signal=" << s << "\n";
        }
        TCanvas *c3 = new TCanvas("c3", "acci scan", 900, 650);
        c3->SetLeftMargin(0.14); c3->SetBottomMargin(0.12); c3->SetGridy();
        TGraph *g = new TGraphErrors((int)offs.size(), offs.data(), sig.data(), nullptr, sigErr.data());
        g->SetTitle(Form("Run %s%s  Accidental-window offset scan;DT_ACCI_US offset [#mus];Signal (clean-acci)",
                    run_str, ChannelTag(ch).Data()));
        g->SetMarkerStyle(20); g->SetMarkerColor(kOrange+7); g->SetLineColor(kOrange+7); g->SetLineWidth(2);
        g->Draw("ALP");
        TLine *cur = new TLine(DT_ACCI_US, g->GetYaxis()->GetXmin(), DT_ACCI_US, g->GetYaxis()->GetXmax());
        cur->SetLineColor(kRed); cur->SetLineStyle(2); cur->SetLineWidth(2); cur->Draw();
        TLatex tl3; tl3.SetTextFont(132); tl3.SetTextColor(kRed); tl3.SetTextSize(0.035);
        tl3.DrawLatex(DT_ACCI_US, g->GetHistogram()->GetMaximum(), Form(" current = %.0f #mus", DT_ACCI_US));
        c3->Print(pdf);
    }

    // ---- Page 4: S2 (delayed) energy shape vs multiplicity-window choice,
    // each normalized to unit area so shape (not just yield) is compared ----
    {
        std::vector<double> scales = {0.5, 1.0, 2.0, 4.0};
        int colors[] = {kBlue+1, kBlack, kRed+1, kGreen+2};
        TCanvas *c4 = new TCanvas("c4", "iso shape", 900, 650);
        c4->SetLeftMargin(0.12); c4->SetBottomMargin(0.12);
        TLegend *leg = new TLegend(0.65, 0.65, 0.89, 0.89);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(132); leg->SetTextSize(0.03);
        bool first = true;
        for (size_t k = 0; k < scales.size(); ++k) {
            double pre = ISO_PRE_US * scales[k], post = ISO_POST_US * scales[k];
            TH1D *h = new TH1D(Form("hshape_iso_%zu", k), ";Delayed Energy [MeV];Normalized", 40, S2_E_MIN_MEV - 1, S2_E_MAX_MEV + 1);
            ScanResult r = PairScan(pre, post, DT_ACCI_US, h, nullptr);
            if (h->Integral() > 0) h->Scale(1.0 / h->Integral());
            h->SetLineColor(colors[k % 4]); h->SetLineWidth(2);
            h->SetTitle(Form("Run %s%s  S2 shape vs ISO window (normalized)", run_str, ChannelTag(ch).Data()));
            h->SetMaximum(h->GetMaximum() * 1.4);
            h->Draw(first ? "HIST" : "HIST SAME");
            leg->AddEntry(h, Form("%.0f%% (%.0f/%.0f #mus, n=%lld)", scales[k]*100, pre, post, r.clean), "l");
            first = false;
        }
        leg->Draw();
        c4->Print(pdf);
    }

    // ---- Page 5: Prompt (S1) shape of the ACCIDENTAL sample vs offset choice
    // -- matches the reference (Fig 7.2/7.3): the quantity that matters for
    // background subtraction is the accidental sample's PROMPT spectrum,
    // since that's what gets subtracted from the real IBD prompt spectrum. ----
    {
        std::vector<double> mults = {0.5, 1.0, 2.0, 4.0};
        int colors[] = {kOrange+7, kBlack, kMagenta+1, kCyan+2};
        TCanvas *c5 = new TCanvas("c5", "acci shape", 900, 650);
        c5->SetLeftMargin(0.12); c5->SetBottomMargin(0.12);
        TLegend *leg = new TLegend(0.55, 0.65, 0.89, 0.89);
        leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(132); leg->SetTextSize(0.03);
        bool first = true;
        for (size_t k = 0; k < mults.size(); ++k) {
            double off = DT_ACCI_US * mults[k];
            TH1D *h = new TH1D(Form("hshape_acc_%zu", k), ";Prompt Energy [MeV];Normalized", 60, 0, 12);
            ScanResult r = PairScan(ISO_PRE_US, ISO_POST_US, off, nullptr, nullptr, nullptr, h);
            if (h->Integral() > 0) h->Scale(1.0 / h->Integral());
            h->SetLineColor(colors[k % 4]); h->SetLineWidth(2);
            h->SetTitle(Form("Run %s%s  Accidental-sample Prompt (S1) shape vs offset (normalized)", run_str, ChannelTag(ch).Data()));
            h->SetMaximum(h->GetMaximum() * 1.4);
            h->Draw(first ? "HIST" : "HIST SAME");
            leg->AddEntry(h, Form("offset=%.0f #mus (n=%lld)", off, r.acci), "l");
            first = false;
        }
        leg->Draw();
        c5->Print(pdf + ")");
    }

    std::cout << "[OUTPUT] " << pdf << "\n";
}

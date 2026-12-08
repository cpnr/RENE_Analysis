// AcciSlowScan.C
//   nGd IBD: correlated pairs beyond the 100 us coincidence window.
//   The same delayed-first pairing rule is applied in 100 us windows [off, off+100) for off = 0 (= [2,100)), 100, ..., 900 us,
//   and in far windows (3000, 5000, 10000 us) whose mean is the flat accidental reference.
//   Done with the step4 isolation (200/400 us + nothing else in the prompt window) and with isolation off.
//
// Usage:   root -l -b -q 'IBD/AcciSlowScan.C+(4237, "outdir")'   one run -> outdir/slow_Run<run>.root
//          root -l -b -q 'IBD/AcciSlowScan.C+(0, "outdir")'      sum the runs, fit, draw
// Output:  results/ibd_background/AcciSlowScan_nGd.pdf

#include <cstdio>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const int NW = 13, NNEAR = 10;
static const double OFF[NW] = {0, 100, 200, 300, 400, 500, 600, 700, 800, 900, 3000, 5000, 10000};
static const int NB = 10;   // 10 us bins inside each 100 us window
static const int NM = 4;    // isolation on, off, on with delayed 6.0-7.5 MeV, on with delayed 7.5-9.0 MeV

static void processRun(int run, TString outDir) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US);
    if (!tIn || tIn->GetEntries() == 0) { printf("[ERROR] no Step2 for run %d\n", run); return; }
    double liveSec = 0, deadSec = MuonVetoDeadSec(rs, MUON_VETO_US, &liveSec);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, std::min(S1_MIN_NPE, S2_MIN_NPE), "Load Step2", MUON_VETO_US);
    delete tIn;
    std::sort(ev.begin(), ev.end());
    // DAQ re-trigger echoes, as in RunBothChannels
    { std::vector<S1S2_Candidate> k; k.reserve(ev.size());
      for (const auto& e : ev) {
          if (!k.empty()) { double d = e._t_us - k.back()._t_us;
              if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * k.back()._pe_sum) continue; }
          k.push_back(e);
      }
      ev.swap(k); }

    const Long64_t n = ev.size();
    auto isS1 = [&](Long64_t i) { return ev[i]._pe_sum >= S1_MIN_NPE && ev[i]._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [&](Long64_t i) { return ev[i]._pe_sum >= S2_MIN_NPE && ev[i]._pe_sum <= S2_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1]._t_us <= ev[i1]._t_us + DT_MAX_US) ++w; return w; };
    // multiplicity, same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1]._pe_sum >= LOWER_LIMIT && ev[i1]._t_us - ev[i1 - 1]._t_us < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1]._pe_sum >= LOWER_LIMIT && ev[i2 + 1]._t_us - ev[i2]._t_us < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    // delayed-first, nearest preceding prompt in [lo, hi); returns its index, or -1
    auto prompt = [&](Long64_t i2, double lo, double hi) -> Long64_t {
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2]._t_us - ev[i1]._t_us;
            if (dt > hi) break;
            if (dt >= lo && isS1(i1)) return i1;
        }
        return -1;
    };

    TFile fo(Form("%s/slow_Run%s.root", outDir.Data(), rs), "RECREATE");
    TH1D* h[NM][NW];   // [mode][window], dT - off
    for (int m = 0; m < NM; m++) for (int k = 0; k < NW; k++) h[m][k] = new TH1D(Form("h%d_%d", m, k), "", NB, 0, 100);
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (!isS2(i2)) continue;
        for (int k = 0; k < NW; k++) {
            Long64_t i1 = prompt(i2, k == 0 ? DT_MIN_US : OFF[k], OFF[k] + DT_MAX_US); if (i1 < 0) continue;
            double x = ev[i2]._t_us - ev[i1]._t_us - OFF[k];
            h[1][k]->Fill(x); if (!pass(i1, i2)) continue;
            h[0][k]->Fill(x);
            double ed = NpeToMeV(ev[i2]._pe_sum); if (ed < 7.5) h[2][k]->Fill(x); else if (ed < 9.0) h[3][k]->Fill(x);
        }
    }
    for (int m = 0; m < NM; m++) for (int k = 0; k < NW; k++) h[m][k]->Write();
    TParameter<double>("live", liveSec - deadSec).Write();
    fo.Close();
    printf("[DONE] run %d: window 0 iso %.0f / no iso %.0f\n", run, h[0][0]->GetEntries(), h[1][0]->GetEntries());
}

static void draw(TString inDir) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    TH1D* h[NM][NW]; double live = 0; int nr = 0;
    for (int m = 0; m < NM; m++) for (int k = 0; k < NW; k++) { h[m][k] = new TH1D(Form("H%d_%d", m, k), "", NB, 0, 100); h[m][k]->Sumw2(); }
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form("%s/slow_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); nr++; live += ((TParameter<double>*)f.Get("live"))->GetVal();
        for (int m = 0; m < NM; m++) for (int k = 0; k < NW; k++) h[m][k]->Add((TH1D*)f.Get(Form("h%d_%d", m, k)));
    }
    double day = live / 86400;
    const char* mname[NM] = {"isolation on (step4)", "isolation off", "isolation on, delayed 6.0-7.5 MeV", "isolation on, delayed 7.5-9.0 MeV"};
    TH1D* net[NM]; TGraphErrors* gx[NM]; TF1* fit[NM];
    FILE* tx = fopen(Form("%s/slow_summary.txt", inDir.Data()), "w");
    printf("%d runs, live %.2f d\n", nr, day);
    for (int m = 0; m < NM; m++) {
        // flat reference per 10 us bin: mean of the far windows
        TH1D* ref = new TH1D(Form("ref%d", m), "", NB, 0, 100); ref->Sumw2();
        for (int k = NNEAR; k < NW; k++) ref->Add(h[m][k]); ref->Scale(1.0 / (NW - NNEAR));
        double refAll = ref->Integral();
        printf("\n[%s] far reference %.2f /day per 100 us (3000/5000/10000: %.2f %.2f %.2f)\n", mname[m], refAll / day,
               h[m][10]->Integral() / day, h[m][11]->Integral() / day, h[m][12]->Integral() / day);
        printf("%8s %10s %16s\n", "window", "pairs/day", "excess/day");
        fprintf(tx, "# %s: window_start pairs_per_day excess_per_day err\n", mname[m]);
        // stitched dT out to 1000 us, reference subtracted (first bin covers 2-10 us only)
        net[m] = new TH1D(Form("net%d", m), "", NNEAR * NB, 0, 1000); net[m]->Sumw2();
        gx[m] = new TGraphErrors;
        for (int k = 0; k < NNEAR; k++) {
            double c = h[m][k]->Integral(), rf = refAll * (k == 0 ? 0.98 : 1.0);
            double ex = (c - rf) / day, eex = sqrt(c + pow(k == 0 ? 0.98 : 1.0, 2) * refAll / (NW - NNEAR)) / day;   // var of the mean of the far windows
            printf("%5.0f-%-4.0f %8.2f %9.2f+-%.2f\n", k == 0 ? DT_MIN_US : OFF[k], OFF[k] + 100, c / day, ex, eex);
            fprintf(tx, "%.0f %.3f %.3f %.3f\n", OFF[k], c / day, ex, eex);
            if (k > 0) { gx[m]->SetPoint(gx[m]->GetN(), OFF[k] + 50, ex); gx[m]->SetPointError(gx[m]->GetN() - 1, 0, eex); }
            for (int b = 1; b <= NB; b++) {
                double w = (k == 0 && b == 1) ? 0.8 : 1.0;
                double v = h[m][k]->GetBinContent(b) - w * ref->GetBinContent(b), e = sqrt(pow(h[m][k]->GetBinError(b), 2) + pow(w * ref->GetBinError(b), 2));
                net[m]->SetBinContent(k * NB + b, v / day); net[m]->SetBinError(k * NB + b, e / day);
            }
        }
        // fast (Gd capture) + slow exponential, 10-1000 us; integrals in /day
        fit[m] = new TF1(Form("fit%d", m), "[0]*exp(-x/[1])+[2]*exp(-x/[3])", 10, 1000);
        fit[m]->SetParameters(net[m]->GetBinContent(2) * 1.4, 28, net[m]->GetBinContent(12) + 0.05, 200);
        fit[m]->SetParLimits(1, 5, 80); fit[m]->SetParLimits(3, 80, 5000);
        net[m]->Fit(fit[m], "QRN0");
        double A1 = fit[m]->GetParameter(0), t1 = fit[m]->GetParameter(1), A2 = fit[m]->GetParameter(2), t2 = fit[m]->GetParameter(3);
        auto I = [](double A, double t, double a, double b) { return A * t * (exp(-a / t) - exp(-b / t)) / 10.0; };
        double s2in = I(A2, t2, 2, 100), s2out = I(A2, t2, 100, 1e5), s1in = I(A1, t1, 2, 100);
        printf("fit 10-1000 us: tau_fast %.1f+-%.1f us, tau_slow %.0f+-%.0f us, chi2/ndf %.1f/%d\n", t1, fit[m]->GetParError(1), t2, fit[m]->GetParError(3), fit[m]->GetChisquare(), fit[m]->GetNDF());
        printf("  in [2,100): fast %.1f /day, slow %.1f /day (slow fraction %.2f); slow beyond 100 us %.1f /day\n", s1in, s2in, s2in / (s1in + s2in), s2out);
        printf("  slow level in [2,100): %.3f /day per 5 us bin (mean)\n", s2in / 98.0 * 5);
        fprintf(tx, "# fit: tau_fast %.2f %.2f tau_slow %.1f %.1f chi2 %.1f ndf %d fast_in %.2f slow_in %.2f slow_out %.2f\n", t1, fit[m]->GetParError(1), t2, fit[m]->GetParError(3),
                fit[m]->GetChisquare(), fit[m]->GetNDF(), s1in, s2in, s2out);
    }
    fclose(tx);

    TCanvas* cv = new TCanvas("cSS", "", 1800, 750); cv->Divide(2, 1, 0.004, 0.004);
    const int col[2] = {kBlack, kRed + 1};
    cv->cd(1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05); gPad->SetLogy();
    for (int m = 0; m < 2; m++) {
        net[m]->SetLineColor(col[m]); net[m]->SetMarkerColor(col[m]); net[m]->SetLineWidth(1);
        fit[m]->SetLineColor(col[m]); fit[m]->SetLineStyle(2); fit[m]->SetLineWidth(2);
    }
    net[0]->GetXaxis()->SetTitle("#Deltat (prompt-delayed) [#mus]"); net[0]->GetYaxis()->SetTitle("pairs #minus far-window reference [/day / 10 #mus]");
    net[0]->GetYaxis()->SetTitleOffset(1.3);
    net[0]->SetMinimum(0.05); net[0]->SetMaximum(std::max(net[0]->GetMaximum(), net[1]->GetMaximum()) * 20);
    net[0]->Draw("hist e"); net[1]->Draw("hist e same"); fit[0]->Draw("same"); fit[1]->Draw("same");
    TLegend* lg = new TLegend(0.36, 0.77, 0.96, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    for (int m = 0; m < 2; m++) lg->AddEntry(net[m], Form("%s, #tau_{slow} = %.0f #pm %.0f #mus", mname[m], fit[m]->GetParameter(3), fit[m]->GetParError(3)), "le");
    lg->AddEntry(fit[0], "fast + slow exponential fit (10-1000 #mus)", "l");
    lg->Draw();

    cv->cd(2); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
    double lo = 0, hi = 0; for (int m = 0; m < 2; m++) for (int i = 0; i < gx[m]->GetN(); i++) { lo = std::min(lo, gx[m]->GetY()[i] - gx[m]->GetEY()[i]); hi = std::max(hi, gx[m]->GetY()[i] + gx[m]->GetEY()[i]); }
    TH1D* fr = new TH1D("frSS", ";accidental window [#mus];excess over far reference [/day per 100 #mus]", 10, 100, 1000);
    fr->SetMinimum(lo - 0.15 * (hi - lo)); fr->SetMaximum(hi + 0.45 * (hi - lo)); fr->GetYaxis()->SetTitleOffset(1.3); fr->Draw();
    TLine* z = new TLine(100, 0, 1000, 0); z->SetLineStyle(3); z->Draw();
    for (int m = 0; m < 2; m++) {
        for (int i = 0; i < gx[m]->GetN(); i++) gx[m]->SetPoint(i, gx[m]->GetX()[i] + (m ? 8 : -8), gx[m]->GetY()[i]);
        gx[m]->SetMarkerStyle(m ? 24 : 20); gx[m]->SetMarkerSize(1.5); gx[m]->SetMarkerColor(col[m]); gx[m]->SetLineColor(col[m]); gx[m]->SetLineWidth(2); gx[m]->Draw("P same");
    }
    TLegend* l2 = new TLegend(0.45, 0.80, 0.96, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.042);
    for (int m = 0; m < 2; m++) l2->AddEntry(gx[m], mname[m], "pe");
    l2->Draw();

    TString svg = "results/ibd_background/AcciSlowScan_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/AcciSlowScan_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/AcciSlowScan_nGd.pdf\n");
}

void AcciSlowScan(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/Step2Reader.h"
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include "TFile.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cmath>

// Position response of the (q0+q1) energy estimator, measured from our own data.
//
// First attempt (posdep_correction.C) filled the delayed spectrum with no
// accidental subtraction. The n-Gd capture line came out clean and clearly
// moving with A, but the n-H line was buried under the ambient-gamma continuum,
// which falls monotonically from the threshold -- so the local-max search that
// seeds the fit ran to the window edge and every central bin pegged at the
// lower bound (900.0 +/- 0.0). Fixed here two ways:
//
//   1. OFF-TIME SUBTRACTION. An event is filled into the on-time spectrum if
//      SOME earlier single sits 1-400 us back, and into the off-time spectrum
//      if one sits 1000-1400 us back (same 400 us width). "Some earlier single"
//      rather than "the nearest" on both sides, so the two samples are selected
//      by the same rule and the difference is exactly the correlated excess --
//      the genuine captures. The nearest-neighbour convention would instead
//      make the off-time sample mean "and nothing in between", a quieter class
//      of event, and bias the subtraction.
//   2. WIDER FIT WINDOWS. The old n-Gd window started at 3200 NPE, but the peak
//      moves BELOW that at large |A| (the charge sum falls off-axis), so the fit
//      pegged at the bound in every off-centre bin.
//
// Both capture lines are monoenergetic, so g(A) = peak(A)/peak(A~0) is the
// position response. Measuring it twice, from two lines 4x apart in energy, is
// the cross-check: if they agree, it is a detector response, not an artefact of
// one line's environment.

static const int NA = 20;
static const double ALO = -1.0, AHI = 1.0;

int PositionResponseFromData(TString runList = "4237,4238,4239,4240", double vetoUs = 150.0) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz");
    gStyle->SetLegendFont(132);

    TH1D *hOn[NA], *hOff[NA];
    for (int i = 0; i < NA; ++i) {
        hOn [i] = new TH1D(Form("on%d",  i), "", 500, 0, 10000); hOn [i]->SetDirectory(0); hOn [i]->Sumw2();
        hOff[i] = new TH1D(Form("off%d", i), "", 500, 0, 10000); hOff[i]->SetDirectory(0); hOff[i]->Sumw2();
    }
    auto binOf = [&](double A) {
        int b = (int)std::floor((A - ALO) / (AHI - ALO) * NA);
        if (b < 0) b = 0; if (b >= NA) b = NA - 1;
        return b;
    };

    struct Ev { double t; float q0, q1; };
    long nOnTot = 0, nOffTot = 0;

    TObjArray* rl = runList.Tokenize(",");
    for (int ir = 0; ir < rl->GetEntries(); ++ir) {
        TString rs = ((TObjString*)rl->At(ir))->String();
        char run_str[16]; sprintf(run_str, "%06d", rs.Atoi());
        TChain* t = OpenStep2Clean(run_str, -1.0);
        if (!t || t->GetEntries() == 0) { printf("[WARN] no Step2 for %s\n", run_str); delete t; continue; }

        Double_t t_us = 0, dtmu = -1; Float_t q0 = 0, q1 = 0;
        t->SetBranchAddress("t_us", &t_us); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
        bool hasMu = t->GetBranch("dt_mu"); if (hasMu) t->SetBranchAddress("dt_mu", &dtmu);

        Long64_t n = t->GetEntries();
        std::vector<Ev> ev; ev.reserve(n / 2);
        for (Long64_t i = 0; i < n; ++i) {
            t->GetEntry(i);
            if (q0 < 5.0 && q1 < 5.0) continue;
            if (hasMu && dtmu >= 0 && dtmu < vetoUs) continue;
            ev.push_back({t_us, q0, q1});
        }
        delete t;
        std::sort(ev.begin(), ev.end(), [](const Ev& a, const Ev& b) { return a.t < b.t; });

        long m = (long)ev.size(), nOn = 0, nOff = 0;
        for (long i = 0; i < m; ++i) {
            double sum = (double)ev[i].q0 + (double)ev[i].q1;
            if (sum <= 0) continue;
            int b = binOf(((double)ev[i].q0 - (double)ev[i].q1) / sum);
            bool on = false, off = false;
            for (long j = i - 1; j >= 0; --j) {
                double dt = ev[i].t - ev[j].t;
                if (dt > 1400.0) break;
                if (dt >= 1.0    && dt <= 400.0)  on  = true;
                if (dt >= 1000.0 && dt <= 1400.0) off = true;
                if (on && off) break;
            }
            if (on)  { hOn [b]->Fill(sum); nOn++;  }
            if (off) { hOff[b]->Fill(sum); nOff++; }
        }
        nOnTot += nOn; nOffTot += nOff;
        printf("  [%s] %ld singles -> on-time %ld, off-time %ld\n", run_str, m, nOn, nOff);
        fflush(stdout);
    }
    printf("[INFO] total on-time %ld, off-time %ld\n\n", nOnTot, nOffTot);

    // Fit a line on the accidental-subtracted spectrum. Seeded at the expected
    // position rather than at a local max, which is what let the old version
    // walk to the window edge.
    auto fitLine = [](TH1D* h, double lo, double hi, double seed, double& mu, double& err) -> bool {
        int b1 = h->FindBin(lo), b2 = h->FindBin(hi);
        double integ = h->Integral(b1, b2);
        if (integ < 200) return false;
        int bm = h->FindBin(seed); double vm = h->GetBinContent(bm);
        for (int b = std::max(b1, bm - 12); b <= std::min(b2, bm + 12); ++b)
            if (h->GetBinContent(b) > vm) { vm = h->GetBinContent(b); bm = b; }
        double x0 = h->GetBinCenter(bm);
        if (vm <= 0) return false;
        TF1 f("f", "gaus(0)+pol1(3)", lo, hi);
        f.SetParameters(vm, x0, 0.12 * x0, 0, 0);
        f.SetParLimits(0, 0, 1e9);
        f.SetParLimits(1, lo, hi);
        f.SetParLimits(2, 0.03 * x0, 0.30 * x0);
        if (h->Fit(&f, "QN0R") != 0) return false;
        mu = f.GetParameter(1); err = f.GetParError(1);
        // reject fits that ran to a bound or returned a meaningless error
        if (!(err > 0) || err > 0.25 * mu) return false;
        if (mu < lo + 0.02 * (hi - lo) || mu > hi - 0.02 * (hi - lo)) return false;
        return true;
    };

    std::vector<double> aC, muH, errH, muG, errG;
    TH1D* net[NA];
    printf("%-14s %12s | %-22s | %-22s | %s\n", "A-bin", "net", "n-H peak [NPE]", "n-Gd peak [NPE]", "Gd/H");
    for (int i = 0; i < NA; ++i) {
        net[i] = (TH1D*)hOn[i]->Clone(Form("net%d", i)); net[i]->SetDirectory(0);
        net[i]->Add(hOff[i], -1.0);                      // equal window widths -> scale 1
        double aLo = ALO + i * (AHI - ALO) / NA, aHi = aLo + (AHI - ALO) / NA;
        double mH, eH, mG, eG;
        bool okH = fitLine(net[i],  800, 2200, 1314, mH, eH);   // n-H 2.223 MeV ~ 1314 NPE
        bool okG = fitLine(net[i], 2500, 7500, 4843, mG, eG);   // n-Gd ~8 MeV  ~ 4843 NPE
        printf("%+.2f/%+.2f %12.0f | ", aLo, aHi, net[i]->Integral());
        if (okH) printf("%8.1f +/- %-8.1f | ", mH, eH); else printf("%22s | ", "--");
        if (okG) printf("%8.1f +/- %-8.1f | ", mG, eG); else printf("%22s | ", "--");
        if (okH && okG) printf("%.3f\n", mG / mH); else printf("--\n");
        if (okH && okG) {
            aC.push_back(0.5 * (aLo + aHi));
            muH.push_back(mH); errH.push_back(eH);
            muG.push_back(mG); errG.push_back(eG);
        }
    }
    if (aC.size() < 3) {
        printf("\n[ERROR] only %zu A-bins fit both lines -- cannot build a response curve.\n", aC.size());
    } else {
        size_t i0 = 0; double best = 1e9;
        for (size_t i = 0; i < aC.size(); ++i) if (std::fabs(aC[i]) < best) { best = std::fabs(aC[i]); i0 = i; }
        double H0 = muH[i0], G0 = muG[i0];
        printf("\n[INFO] normalised at A=%.2f  (n-H %.1f NPE, n-Gd %.1f NPE)\n", aC[i0], H0, G0);
        printf("\n%-8s %10s %10s %12s\n", "A", "g_H(A)", "g_Gd(A)", "|difference|");
        TGraphErrors *gH = new TGraphErrors(), *gG = new TGraphErrors();
        double maxDiff = 0;
        for (size_t i = 0; i < aC.size(); ++i) {
            double gh = muH[i] / H0, gg = muG[i] / G0;
            gH->SetPoint(i, aC[i], gh); gH->SetPointError(i, 0, errH[i] / H0);
            gG->SetPoint(i, aC[i], gg); gG->SetPointError(i, 0, errG[i] / G0);
            printf("%-8.2f %10.4f %10.4f %12.4f\n", aC[i], gh, gg, std::fabs(gh - gg));
            maxDiff = std::max(maxDiff, std::fabs(gh - gg));
        }
        printf("\n[RESULT] max |g_H - g_Gd| = %.4f -> %s\n", maxDiff,
               maxDiff < 0.05 ? "the two lines AGREE: this is a real detector position response"
                              : "the two lines DISAGREE: not yet a usable correction");

        TCanvas* c = new TCanvas("c", "", 950, 650);
        gH->SetMarkerStyle(20); gH->SetMarkerColor(kAzure+2); gH->SetLineColor(kAzure+2); gH->SetLineWidth(2);
        gG->SetMarkerStyle(21); gG->SetMarkerColor(kOrange+7); gG->SetLineColor(kOrange+7); gG->SetLineWidth(2);
        gH->SetTitle("Position response from two capture lines (accidental-subtracted);A = (q_{0}#minusq_{1})/(q_{0}+q_{1});g(A) = peak(A)/peak(A#approx0)");
        gH->GetXaxis()->SetTitleFont(132); gH->GetYaxis()->SetTitleFont(132);
        gH->Draw("APL"); gG->Draw("PL SAME");
        TLegend* lg = new TLegend(0.15, 0.74, 0.55, 0.88);
        lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132);
        lg->AddEntry(gH, "n-H capture (2.223 MeV)", "lp");
        lg->AddEntry(gG, "n-Gd capture (#approx8 MeV)", "lp");
        lg->Draw();
        c->SaveAs("/home/ojk/analysis3/results/PositionResponse_v2.pdf");
        c->SaveAs("/home/ojk/analysis3/results/PositionResponse_v2.png");
        TFile fo("/home/ojk/analysis3/results/PositionResponse_v2.root", "RECREATE");
        gH->Write("g_nH"); gG->Write("g_nGd");
        for (int i = 0; i < NA; ++i) { hOn[i]->Write(); hOff[i]->Write(); net[i]->Write(); }
        fo.Close();
        printf("saved results/PositionResponse_v2.pdf/.png/.root\n");
    }
    return 0;
}

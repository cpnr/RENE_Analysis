// Reproduces the "Calibration data" panel style, one PNG per source run:
// Rate[Hz/bin] vs NPE, zoomed near the peak(s), dotted Gaussian fit(s) +
// text box, with a log-scale full-range inset (Raw/BKG/Subtracted). Reuses
// the same fit machinery/config (SourceFitRange.dat) as BkgSubtraction2.C.
//
// Usage:  root -l -b -q 'diagnostics/CalibrationDataPanel.C+(4084)'
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TString.h>
#include <TF1.h>
#include <TLine.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TFitResult.h>
#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <numeric>
#include <cmath>
#include <map>
#include <string>
#include "../essential/PathCondition.h"
#include "../essential/AnalysisCondition.h"

// Display-only remap: fit stays in NPE (correct, uniform-bin space); this
// only relabels bin edges to MeV for plotting, same approach as
// AB_MuonCheck.C's RemapToMeV.
static TH1D* RemapToMeV(TH1D* h, const char* nm) {
    int n = h->GetNbinsX();
    std::vector<double> edges(n + 1);
    for (int b = 1; b <= n + 1; ++b) edges[b - 1] = NpeToMeV(h->GetBinLowEdge(b));
    TH1D* out = new TH1D(nm, "", n, edges.data());
    for (int b = 1; b <= n; ++b) { out->SetBinContent(b, h->GetBinContent(b)); out->SetBinError(b, h->GetBinError(b)); }
    return out;
}

struct FitRange { double hqLow, hqHigh; };
struct GaussFitResult {
    double amplitude; double mean; double sigma;
    double chi2; double ndf; double error; double sys_error;
    double sigmaErr; bool success;
};
std::map<std::string, FitRange> gFitRangeMap;

static void LoadFitRangeConfig(const char* filename) {
    std::ifstream infile(filename);
    if (!infile.is_open()) { std::cerr << "[ERROR] Config file not found: " << filename << std::endl; return; }
    std::string line;
    while (std::getline(infile, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::string source; double a,b,c,d,e,f,g,h,i,j,k;
        FitRange r;
        if (iss >> source >> r.hqLow >> r.hqHigh >> a >> b >> c >> d >> e >> f >> g >> h >> i)
            gFitRangeMap[source] = r;
    }
}

static double CalcSystematicError(TH1D* hist, double mean, double sigma, double xLow, double xHigh) {
    std::vector<double> range_means;
    std::vector<double> scale_factors = {0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2};
    for (double scale : scale_factors) {
        double fitMin = std::max(xLow, mean - 1.2 * scale * sigma);
        double fitMax = std::min(xHigh, mean + 2.4 * scale * sigma);
        if (fitMin >= fitMax) continue;
        TF1* f_test = new TF1("f_range_test", "gaus", fitMin, fitMax);
        f_test->SetParameters(hist->GetBinContent(hist->FindBin(mean)), mean, sigma);
        f_test->SetParLimits(1, xLow, xHigh);
        TFitResultPtr r_test = hist->Fit(f_test, "RQS0N");
        if (r_test.Get() && r_test->Status() == 0) {
            double val = f_test->GetParameter(1);
            if (std::abs(val - mean) > 1e-6) range_means.push_back(val);
        }
        delete f_test;
    }
    if (range_means.empty()) {
        int bin = hist->FindBin(mean);
        double stat_err = hist->GetBinError(bin);
        return (stat_err > 0) ? stat_err * 0.5 : 0.01;
    }
    double sum = std::accumulate(range_means.begin(), range_means.end(), 0.0);
    double m = sum / range_means.size();
    double sq_sum = 0; for (double v : range_means) sq_sum += (v - m) * (v - m);
    return std::sqrt(sq_sum / range_means.size());
}

static GaussFitResult FinalFit(TH1D* hist, double xLow, double xHigh) {
    GaussFitResult result{0,0,0,0,0,0,0,0,false};
    if (!hist || hist->GetEntries() < 10) return result;
    int maxBin = hist->GetXaxis()->FindBin((xLow + xHigh) / 2.0);
    double yMax = hist->GetBinContent(maxBin);
    TF1* f_pre = new TF1("f_pre", "gaus", xLow, xHigh);
    f_pre->SetParameter(1, (xLow + xHigh) / 2.0);
    hist->Fit(f_pre, "RQ0N");
    double mean_pre = f_pre->GetParameter(1), sigma_pre = f_pre->GetParameter(2);
    delete f_pre;
    double fitMin = std::max(xLow, mean_pre - 1.2 * sigma_pre);
    double fitMax = std::min(xHigh, mean_pre + 2.4 * sigma_pre);
    TF1* f_final = new TF1("f_final", "gaus", fitMin, fitMax);
    f_final->SetParameters(yMax, mean_pre, sigma_pre);
    f_final->SetParLimits(1, xLow, xHigh);
    TFitResultPtr r_final = hist->Fit(f_final, "RQNS+");
    result.amplitude = f_final->GetParameter(0);
    result.mean = f_final->GetParameter(1); result.error = f_final->GetParError(1);
    result.sigma = f_final->GetParameter(2); result.sigmaErr = f_final->GetParError(2);
    result.chi2 = f_final->GetChisquare(); result.ndf = f_final->GetNDF();
    result.success = (r_final.Get() && r_final->Status() == 0);
    result.sys_error = result.success ? CalcSystematicError(hist, result.mean, result.sigma, xLow, xHigh) : 0.0;
    delete f_final;
    return result;
}

struct RunDef { const char* label; const char* tag; int run; std::vector<std::string> sources; double xMax; };

void CalibrationDataPanel(int bkgRun = 4084) {
    gStyle->SetOptStat(0); gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "xyz"); gStyle->SetLabelFont(132, "xyz");
    LoadFitRangeConfig("./SourceFitRange.dat");

    TString inputDir = "/scratch/junkyo/SampleFiles/Results_Step2/";
    TFile *fBkg = TFile::Open(inputDir + Form("Result_Run%06d.root", bkgRun), "READ");
    if (!fBkg || fBkg->IsZombie()) { std::cerr << "[ERROR] bkg file missing\n"; return; }
    TH1D *hBkgTot = (TH1D*)fBkg->Get("hTotQ_raw");

    std::vector<RunDef> runs = {
        { "^{137}Cs", "Cs137", 3917, {"^{137}Cs"}, 1500 },
        { "^{65}Zn",  "Zn65",  3930, {"^{65}Zn"},  2500 },
        { "^{22}Na",  "Na22",  3981, {"^{22}Na(1.27)", "^{22}Na(Sum)"}, 3000 },
        { "^{60}Co",  "Co60",  3943, {"^{60}Co"},  6000 },
        { "^{252}Cf", "Cf252", 3969, {"n-H", "^{252}Cf(n-Gd)"}, 8000 },
    };

    int fitColors[] = { kRed, kMagenta };

    for (size_t i = 0; i < runs.size(); ++i) {
        const RunDef& rd = runs[i];
        TFile *fSrc = TFile::Open(inputDir + Form("Result_Run%06d.root", rd.run), "READ");
        if (!fSrc || fSrc->IsZombie()) { std::cout << "[WARN] missing run " << rd.run << "\n"; continue; }
        TH1D *hSrc = (TH1D*)fSrc->Get("hTotQ_raw");
        if (!hSrc) { std::cout << "[WARN] no hTotQ_raw for run " << rd.run << "\n"; continue; }

        // Fit stays in NPE (uniform bins -- the physically correct space for
        // a Gaussian fit, see the earlier MeVFitZ5mm discussion). Only the
        // display (axes, histograms, drawn fit curves) is converted to MeV.
        TH1D *hSig = (TH1D*)hSrc->Clone(Form("hSig_%zu", i));
        hSig->Add(hBkgTot, -1.0);

        double xMaxMeV = NpeToMeV(rd.xMax);

        TH1D *hSigMeV = RemapToMeV(hSig, Form("hSigMeV_%zu", i));
        hSigMeV->SetLineColor(kBlack); hSigMeV->SetLineWidth(1);
        hSigMeV->SetTitle(";Energy [MeV];Rate [Hz/bin]");
        hSigMeV->GetXaxis()->SetRangeUser(0, xMaxMeV);
        hSigMeV->GetYaxis()->SetRangeUser(0, hSigMeV->GetMaximum() * 1.35);

        TCanvas *c = new TCanvas(Form("c_%zu", i), rd.label, 520, 500);
        c->SetLeftMargin(0.16); c->SetBottomMargin(0.15); c->SetRightMargin(0.05); c->SetTopMargin(0.08);
        hSigMeV->Draw("HIST");

        double y_off = 0.0;
        for (size_t k = 0; k < rd.sources.size(); ++k) {
            const std::string& src = rd.sources[k];
            if (!gFitRangeMap.count(src)) continue;
            FitRange r = gFitRangeMap[src];
            GaussFitResult res = FinalFit(hSig, r.hqLow, r.hqHigh);   // fit in NPE
            if (!res.success) continue;

            // Convert fit result to MeV for display only.
            double meanMeV  = NpeToMeV(res.mean);
            double sigMeV   = 0.5 * (NpeToMeV(res.mean + res.sigma) - NpeToMeV(res.mean - res.sigma));
            double errMeV   = NpeToMeV(res.mean + res.error) - meanMeV;
            double sysMeV   = NpeToMeV(res.mean + res.sys_error) - meanMeV;
            double ampMeV   = res.amplitude * (res.sigma / sigMeV);   // preserve integral under the Gaussian

            int col = fitColors[k % 2];
            TF1 *fDraw = new TF1(Form("fd_%zu_%zu", i, k), "gaus", meanMeV - 4*sigMeV, meanMeV + 4*sigMeV);
            fDraw->SetParameters(ampMeV, meanMeV, sigMeV);
            fDraw->SetLineColor(col); fDraw->SetLineStyle(2); fDraw->SetLineWidth(2);
            fDraw->Draw("SAME");
            double chi2ndf = (res.ndf > 0) ? res.chi2 / res.ndf : 0.0;
            TLatex lat; lat.SetNDC(); lat.SetTextFont(132); lat.SetTextSize(0.040); lat.SetTextColor(col);
            lat.DrawLatex(0.20, 0.90 - y_off, Form("%s: %.4f +/- %.4f(stat) +/- %.4f(sys) MeV", src.c_str(), meanMeV, std::abs(errMeV), std::abs(sysMeV)));
            lat.DrawLatex(0.20, 0.855 - y_off, Form("#chi^{2}/ndf = %.1f", chi2ndf));
            y_off += 0.12;

            printf("%-16s  run=%d  mean(MeV)=%.4f+-%.4f(stat)+-%.4f(sys)  sigma(MeV)=%.4f  chi2/ndf=%.1f\n",
                   src.c_str(), rd.run, meanMeV, std::abs(errMeV), std::abs(sysMeV), sigMeV, chi2ndf);
        }

        // Log-scale full-range inset: Raw / BKG / Subtracted
        TPad *pInset = new TPad(Form("pInset_%zu", i), "", 0.42, 0.32, 0.92, 0.80);
        pInset->SetTopMargin(0.05); pInset->SetBottomMargin(0.18);
        pInset->SetLeftMargin(0.18); pInset->SetRightMargin(0.05);
        pInset->SetLogy();
        pInset->Draw(); pInset->cd();

        TH1D *hSrcIn = RemapToMeV(hSrc, Form("hSrcIn_%zu", i));
        TH1D *hBkgIn = RemapToMeV(hBkgTot, Form("hBkgIn_%zu", i));
        TH1D *hSigIn = RemapToMeV(hSig, Form("hSigIn_%zu", i));
        double logMin = 0.1;
        for (int b = 1; b <= hSrcIn->GetNbinsX(); ++b) {
            if (hSrcIn->GetBinContent(b) < logMin) hSrcIn->SetBinContent(b, logMin);
            if (hBkgIn->GetBinContent(b) < logMin) hBkgIn->SetBinContent(b, logMin);
            if (hSigIn->GetBinContent(b) < logMin) hSigIn->SetBinContent(b, logMin);
        }
        hSrcIn->SetLineColor(kBlack);    hSrcIn->SetLineWidth(1);
        hBkgIn->SetLineColor(kOrange+7); hBkgIn->SetLineWidth(1);
        hSigIn->SetLineColor(kBlue);     hSigIn->SetLineWidth(1);
        hSrcIn->GetXaxis()->SetRangeUser(0, xMaxMeV);
        hSrcIn->SetMinimum(logMin); hSrcIn->SetMaximum(hSrcIn->GetMaximum() * 50.0);
        hSrcIn->SetTitle(";Energy [MeV];Rate [Hz/bin]");
        hSrcIn->GetXaxis()->SetLabelSize(0.06); hSrcIn->GetYaxis()->SetLabelSize(0.06);
        hSrcIn->GetXaxis()->SetTitleSize(0.07); hSrcIn->GetYaxis()->SetTitleSize(0.07);
        hSrcIn->Draw("HIST");
        hBkgIn->Draw("HIST SAME");
        hSigIn->Draw("HIST SAME");
        for (size_t k = 0; k < rd.sources.size(); ++k) {
            const std::string& src = rd.sources[k];
            if (!gFitRangeMap.count(src)) continue;
            FitRange r = gFitRangeMap[src];
            GaussFitResult res = FinalFit(hSig, r.hqLow, r.hqHigh);   // fit in NPE
            if (!res.success) continue;
            double meanMeV = NpeToMeV(res.mean);
            double sigMeV  = 0.5 * (NpeToMeV(res.mean + res.sigma) - NpeToMeV(res.mean - res.sigma));
            double ampMeV  = res.amplitude * (res.sigma / sigMeV);
            int col = fitColors[k % 2];
            TF1 *fDraw2 = new TF1(Form("fd2_%zu_%zu", i, k), "gaus", meanMeV - 4*sigMeV, meanMeV + 4*sigMeV);
            fDraw2->SetParameters(ampMeV, meanMeV, sigMeV);
            fDraw2->SetLineColor(col); fDraw2->SetLineWidth(2);
            fDraw2->Draw("SAME");
        }
        TLegend *legIn = new TLegend(0.45, 0.68, 0.95, 0.93);
        legIn->SetBorderSize(0); legIn->SetFillStyle(0); legIn->SetTextFont(132); legIn->SetTextSize(0.065);
        legIn->AddEntry(hSrcIn, rd.label, "l");
        legIn->AddEntry(hBkgIn, Form("BKG (%d)", bkgRun), "l");
        legIn->AddEntry(hSigIn, "Subtracted", "l");
        legIn->Draw();

        c->cd();
        c->SaveAs(RESULT_DIR + TString(Form("CalibrationData_%s_Run%d.png", rd.tag, rd.run)));
        fSrc->Close();
    }

    std::cout << "[OUTPUT] " << RESULT_DIR << "CalibrationData_*.png\n";
}

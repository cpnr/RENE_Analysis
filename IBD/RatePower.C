// Net nGd IBD-candidate rate vs reactor thermal power / time / VETO configuration.
// Reads results/misc/ibd_status/run_power_table.csv (per-run counts, live time, KHNP power).
// Usage: root -l -b -q RatePower.C
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGaxis.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TDatime.h"
#include "TMath.h"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>

struct RunRow { int run; double t, live, rate, err, P; std::string grp; };

static std::vector<RunRow> ReadTable(const char* fn) {
    std::vector<RunRow> v; std::ifstream in(fn); std::string line; std::getline(in, line);
    while (std::getline(in, line)) {
        std::stringstream ss(line); std::string c[14]; for (auto& s : c) std::getline(ss, s, ',');
        RunRow r; r.run = std::stoi(c[0]);
        TDatime d((c[1] + ":00").c_str()); r.t = d.Convert();
        r.live = std::stod(c[3]); r.rate = std::stod(c[7]); r.err = std::stod(c[8]);
        r.P = (c[9] == "NA") ? -1 : std::stod(c[9]); r.grp = c[13]; v.push_back(r);
    }
    return v;
}

static void WeightedMean(const std::vector<RunRow>& v, const char* sel, const char* label) {
    double sw = 0, swx = 0, live = 0; int n = 0;
    for (auto& r : v) { if (r.live < 0.1 || r.err <= 0) continue; if (sel[0] && r.grp != sel) continue; double w = 1 / (r.err * r.err); sw += w; swx += w * r.rate; live += r.live; n++; }
    printf("[RatePower] %-8s n=%2d live=%6.1f d  rate = %.2f +- %.2f /day\n", label, n, live, swx / sw, 1 / std::sqrt(sw));
}

void RatePower() {
    gStyle->SetOptStat(0); gStyle->SetOptFit(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    auto v = ReadTable("results/misc/ibd_status/run_power_table.csv");

    // runs shorter than 0.1 live day carry no statistical weight and are left out of the fits
    TGraphErrors *gT = new TGraphErrors(), *gP = new TGraphErrors(), *gPw = new TGraphErrors();
    double tmin = 1e300, tmax = 0, liveTot = 0;
    for (auto& r : v) {
        liveTot += r.live; if (r.live < 0.1) continue;
        double tc = r.t + 0.5 * r.live * 86400;
        int i = gT->GetN(); gT->SetPoint(i, tc, r.rate); gT->SetPointError(i, 0.5 * r.live * 86400, r.err);
        tmin = std::min(tmin, r.t); tmax = std::max(tmax, r.t + r.live * 86400);
        if (r.P > 0) { int j = gP->GetN(); gP->SetPoint(j, r.P, r.rate); gP->SetPointError(j, 0, r.err); }
    }
    printf("[RatePower] %zu runs, %.1f live days, %d runs with live >= 0.1 d, %d runs with KHNP power\n", v.size(), liveTot, gT->GetN(), gP->GetN());

    // rate vs time: constant and linear (drift) fits
    double t0 = tmin;
    TF1* fc = new TF1("fc", "[0]", tmin, tmax); gT->Fit(fc, "Q0");
    TF1* fl = new TF1("fl", Form("[0]+[1]*(x-%f)/86400", t0), tmin, tmax); gT->Fit(fl, "Q0");
    printf("[RatePower] rate vs time: const %.2f +- %.2f /day (chi2/ndf %.1f/%d);  linear a=%.2f+-%.2f  drift b=%.3f +- %.3f /day per day (chi2/ndf %.1f/%d)\n",
           fc->GetParameter(0), fc->GetParError(0), fc->GetChisquare(), fc->GetNDF(), fl->GetParameter(0), fl->GetParError(0), fl->GetParameter(1), fl->GetParError(1), fl->GetChisquare(), fl->GetNDF());
    WeightedMean(v, "", "all"); WeightedMean(v, "C1", "C1"); WeightedMean(v, "C2-C4", "C2-C4"); WeightedMean(v, "C5", "C5");

    // rate vs power: linear fit only meaningful if the power actually varied
    double Pmin = 1e9, Pmax = -1e9; for (int i = 0; i < gP->GetN(); i++) { Pmin = std::min(Pmin, gP->GetX()[i]); Pmax = std::max(Pmax, gP->GetX()[i]); }
    // closed-form weighted least squares (Minuit is unreliable on a near-zero lever arm)
    int n = gP->GetN(); double Sw = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    for (int i = 0; i < n; i++) {
        double x = gP->GetX()[i], y = gP->GetY()[i], w = 1 / (gP->GetEY()[i] * gP->GetEY()[i]);
        Sw += w; Sx += w * x; Sy += w * y; Sxx += w * x * x; Sxy += w * x * y; sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y;
    }
    double D = Sw * Sxx - Sx * Sx, b = (Sw * Sxy - Sx * Sy) / D, a = (Sxx * Sy - Sx * Sxy) / D, eb = std::sqrt(Sw / D), ea = std::sqrt(Sxx / D);
    double chi2 = 0; for (int i = 0; i < n; i++) { double d = (gP->GetY()[i] - a - b * gP->GetX()[i]) / gP->GetEY()[i]; chi2 += d * d; }
    double cov = sxy / n - sx / n * sy / n, vx = sxx / n - sx * sx / n / n, vy = syy / n - sy * sy / n / n;
    double rho = (vx > 0 && vy > 0) ? cov / std::sqrt(vx * vy) : 0;
    TF1* fp0 = new TF1("fp0", "[0]", 0, 20); if (n > 1) gP->Fit(fp0, "Q0");
    printf("[RatePower] rate vs power: %d runs, P range %.3f-%.3f GW_th (spread %.3f), Pearson r = %.3f\n", n, Pmin, Pmax, Pmax - Pmin, rho);
    printf("[RatePower]   weighted LSQ: a=%.0f+-%.0f  b=%.0f +- %.0f /day per GW_th (chi2/ndf %.1f/%d);  const %.2f +- %.2f /day\n", a, ea, b, eb, chi2, n - 2, fp0->GetParameter(0), fp0->GetParError(0));

    // ---- figure ----
    TCanvas* cv = new TCanvas("cRP", "", 1800, 750); cv->Divide(2, 1, 0.001, 0.001);
    cv->cd(1); gPad->SetLeftMargin(0.10); gPad->SetRightMargin(0.11); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.04);
    double x1 = tmin - 2 * 86400, x2 = tmax + 2 * 86400;
    TH1D* frT = new TH1D("frT", ";Run date (2026);Net IBD candidates / day", 1, x1, x2); frT->SetMinimum(0); frT->SetMaximum(125);
    frT->GetXaxis()->SetTimeDisplay(1); frT->GetXaxis()->SetTimeFormat("%m-%d"); frT->GetXaxis()->SetTimeOffset(0, "local"); frT->GetXaxis()->SetNdivisions(508);
    frT->GetXaxis()->SetTitleSize(0.05); frT->GetYaxis()->SetTitleSize(0.05); frT->GetXaxis()->SetLabelSize(0.045); frT->GetYaxis()->SetLabelSize(0.045); frT->GetYaxis()->SetTitleOffset(0.95); frT->Draw();
    // KHNP thermal power on the right axis (0-15 GW_th mapped to 0-100)
    const double Psc = 100. / 15.;
    for (auto& r : v) if (r.P > 0 && r.live >= 0.1) { int i = gPw->GetN(); gPw->SetPoint(i, r.t + 0.5 * r.live * 86400, r.P * Psc); gPw->SetPointError(i, 0.5 * r.live * 86400, 0); }
    gPw->SetLineColor(kRed + 1); gPw->SetLineWidth(3); gPw->Draw("Z SAME");
    gT->SetMarkerStyle(20); gT->SetMarkerSize(0.9); gT->SetMarkerColor(kAzure + 2); gT->SetLineColor(kAzure + 2); gT->Draw("P SAME");
    fl->SetLineColor(kGray + 2); fl->SetLineStyle(2); fl->SetLineWidth(2); fl->Draw("SAME");
    TGaxis* ax = new TGaxis(x2, 0, x2, 100, 0, 15, 505, "+L"); ax->SetLineColor(kRed + 1); ax->SetLabelColor(kRed + 1); ax->SetTitleColor(kRed + 1);
    ax->SetTitle("Hanbit thermal power [GW_{th}]"); ax->SetTitleFont(132); ax->SetLabelFont(132); ax->SetTitleSize(0.05); ax->SetLabelSize(0.045); ax->SetTitleOffset(0.9); ax->Draw();
    TLegend* lgT = new TLegend(0.12, 0.80, 0.60, 0.95); lgT->SetBorderSize(0); lgT->SetFillStyle(0); lgT->SetTextSize(0.038);
    lgT->AddEntry(gT, "net rate per run (cand #minus 0.98 acci)", "pe");
    lgT->AddEntry(fl, Form("linear: %.1f + (%.3f #pm %.3f)/day #times t", fl->GetParameter(0), fl->GetParameter(1), fl->GetParError(1)), "l");
    lgT->AddEntry(gPw, "KHNP thermal power (sheet, from 09-15)", "l"); lgT->Draw(); gPad->RedrawAxis();

    cv->cd(2); gPad->SetLeftMargin(0.10); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.04);
    TH1D* frP = new TH1D("frP", ";Mean thermal power during run [GW_{th}];Net IBD candidates / day", 1, 10.0, 11.5); frP->SetMinimum(0); frP->SetMaximum(125);
    frP->GetXaxis()->SetTitleSize(0.05); frP->GetYaxis()->SetTitleSize(0.05); frP->GetXaxis()->SetLabelSize(0.045); frP->GetYaxis()->SetLabelSize(0.045); frP->GetYaxis()->SetTitleOffset(0.95); frP->GetXaxis()->SetNdivisions(506); frP->Draw();
    gP->SetMarkerStyle(20); gP->SetMarkerSize(1.0); gP->SetMarkerColor(kAzure + 2); gP->SetLineColor(kAzure + 2); gP->Draw("P SAME");
    fp0->SetLineColor(kGray + 2); fp0->SetLineStyle(2); fp0->SetLineWidth(2); fp0->SetRange(10.0, 11.5); fp0->Draw("SAME");
    TLegend* lgP = new TLegend(0.12, 0.80, 0.70, 0.95); lgP->SetBorderSize(0); lgP->SetFillStyle(0); lgP->SetTextSize(0.038);
    lgP->AddEntry(gP, Form("runs with KHNP power (%d runs, 09-15 to 09-30)", n), "pe");
    lgP->AddEntry(fp0, Form("mean %.1f #pm %.1f /day", fp0->GetParameter(0), fp0->GetParError(0)), "l"); lgP->Draw();
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.038);
    tx.DrawLatex(0.12, 0.72, Form("P spread %.3f GW_{th} (units 3-6 at 100%%, 1-2 off)", Pmax - Pmin));
    tx.DrawLatex(0.12, 0.66, Form("slope b = %.0f #pm %.0f /day per GW_{th}: no lever arm", b, eb));
    tx.DrawLatex(0.12, 0.60, "expected IBD at this P: 0.35 /day (0.20 in window)");
    gPad->RedrawAxis();

    gSystem->Exec("mkdir -p results/ibd_background");
    TString svg = "results/ibd_background/RatePower_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/RatePower_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

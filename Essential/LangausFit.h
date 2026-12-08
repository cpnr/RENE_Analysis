#ifndef LANGAUSFIT_H
#define LANGAUSFIT_H
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include <algorithm>

// Landau convolved with a Gaussian: [0] Landau width, [1] most probable value, [2] area, [3] Gaussian sigma
static Double_t langaufun(Double_t* x, Double_t* par) {
    const Double_t invsq2pi = 0.3989422804014, mpshift = -0.22278298, np = 100.0, sc = 5.0;
    Double_t mpc = par[1] - mpshift * par[0], xlow = x[0] - sc * par[3], xupp = x[0] + sc * par[3], step = (xupp - xlow) / np, sum = 0;
    for (Double_t i = 1.0; i <= np / 2; i++) {
        Double_t xx = xlow + (i - .5) * step; sum += TMath::Landau(xx, mpc, par[0]) / par[0] * TMath::Gaus(x[0], xx, par[3]);
        xx = xupp - (i - .5) * step;          sum += TMath::Landau(xx, mpc, par[0]) / par[0] * TMath::Gaus(x[0], xx, par[3]);
    }
    return par[2] * step * sum * invsq2pi / par[3];
}

struct LGFit { bool ok = false; double mpv = 0, emp = 0, w = 0, g = 0, chi2 = 0; int ndf = 0; TF1* f = nullptr; };

// VETO PMT spectrum fit: Landau seed, then Landau(x)Gauss in [0.6, 4] x MPV; falls back to the Landau peak when the fit cannot work
static LGFit langausFit(TH1D* h, const char* name) {
    LGFit r; if (!h || h->GetEntries() < 100) return r;
    // peak seed on a coarse (200 ADC) copy above 150 ADC
    TH1D* hc = (TH1D*)h->Clone(Form("%s_c", name)); hc->Rebin(std::max(1, (int)(200.0 / h->GetBinWidth(1))));
    int mb = 0; double mx = 0;
    for (int b = 1; b <= hc->GetNbinsX(); b++) if (hc->GetBinLowEdge(b) >= 150 && hc->GetBinContent(b) > mx) { mx = hc->GetBinContent(b); mb = b; }
    double pk = hc->GetBinCenter(mb); delete hc;
    TF1* fl = new TF1(Form("fl_%s", name), "[0]*TMath::Landau(x,[1],[2])", pk * 0.6, pk * 4);
    fl->SetParameters(h->GetBinContent(h->FindBin(pk)), pk, pk * 0.2); fl->SetParLimits(1, pk * 0.3, pk * 3); fl->SetParLimits(2, pk * 0.02, pk * 2);
    h->Fit(fl, "QRN");
    double m1 = fl->GetParameter(1); fl->SetRange(m1 * 0.6, m1 * 4); fl->SetParLimits(1, m1 * 0.5, m1 * 2); h->Fit(fl, "QRN");
    double p0 = fl->GetParameter(1) - 0.22278 * fl->GetParameter(2), w0 = fl->GetParameter(2);
    TF1* fg = new TF1(Form("fg_%s", name), langaufun, std::max(p0 * 0.6, 100.), p0 * 4, 4);
    fg->SetParameters(w0 * 0.7, p0, h->Integral() * h->GetBinWidth(1), p0 * 0.1);
    fg->SetParLimits(0, p0 * 0.05, p0 * 2); fg->SetParLimits(1, p0 * 0.3, p0 * 3); fg->SetParLimits(3, p0 * 0.005, p0 * 0.3);
    h->Fit(fg, "QRN"); double m2 = fg->GetParameter(1); fg->SetRange(std::max(m2 * 0.6, 100.), m2 * 4); h->Fit(fg, "QRN");
    // no fit range left (peak below threshold) or MPV stuck at a limit: fall back to the Landau peak
    if (fg->GetNDF() <= 0 || m2 < p0 * 0.31 || m2 > p0 * 2.9) {
        r.mpv = p0; r.emp = fl->GetParError(1); r.w = w0; r.chi2 = fl->GetChisquare(); r.ndf = fl->GetNDF(); r.f = fl; r.ok = true; delete fg; return r;
    }
    delete fl;
    r.mpv = fg->GetParameter(1); r.emp = fg->GetParError(1); r.w = fg->GetParameter(0); r.g = fg->GetParameter(3); r.chi2 = fg->GetChisquare(); r.ndf = fg->GetNDF(); r.f = fg; r.ok = true;
    return r;
}
// First peak only (surface Type B stacks show two peaks): past the falling low-ADC edge, first local maximum holding >= 20% of the highest bin,
// then Landau(x)Gauss from 0.6 x peak up to the valley after it (at most 2 x peak)
static LGFit firstPeakFit(TH1D* h, const char* name, bool skipEdge, double xmin = 150) {
    LGFit r; if (!h || h->GetEntries() < 100) return r;
    TH1D* hc = (TH1D*)h->Clone(Form("%s_fp", name)); hc->Rebin(std::max(1, (int)(40.0 / h->GetBinWidth(1)))); hc->Smooth(2);
    int b0 = hc->FindBin(xmin), nb = hc->GetNbinsX(); double gmax = 0;
    // surface runs: skip the low-ADC noise bump (below 400 ADC) and its falling edge, on a coarse 200 ADC copy
    if (skipEdge) { TH1D* hv = (TH1D*)h->Clone(Form("%s_fv", name)); hv->Rebin(std::max(1, (int)(200.0 / h->GetBinWidth(1))));
      int v = hv->FindBin(xmin); if (hv->GetBinContent(v + 1) > hv->GetBinContent(v) && hv->GetBinCenter(v + 1) < 400) v++;
      if (hv->GetBinCenter(v) < 400) { while (v < hv->GetNbinsX() - 1 && hv->GetBinContent(v + 1) < 1.05 * hv->GetBinContent(v)) v++; b0 = std::max(b0, hc->FindBin(hv->GetBinLowEdge(v))); }
      delete hv; }
    for (int b = b0; b <= nb; b++) gmax = std::max(gmax, hc->GetBinContent(b));
    int pb = -1;
    for (int b = b0 + 2; b <= nb - 2 && pb < 0; b++) {
        double y = hc->GetBinContent(b); if (y < 0.2 * gmax) continue;
        bool top = true; for (int d = -2; d <= 2; d++) if (d && hc->GetBinContent(b + d) > y) top = false;
        if (top) pb = b;
    }
    if (pb < 0) { delete hc; return r; }
    double hc0 = hc->GetBinLowEdge(b0);
    double pk = hc->GetBinCenter(pb), hi = 2 * pk, ymin = hc->GetBinContent(pb);
    for (int b = pb + 1; b <= hc->FindBin(2 * pk); b++) if (hc->GetBinContent(b) < ymin) { ymin = hc->GetBinContent(b); hi = hc->GetBinCenter(b); }
    if (ymin > 0.9 * hc->GetBinContent(hc->FindBin(2 * pk))) hi = 2 * pk;   // no valley: plain single peak
    delete hc;
    TF1* fg = new TF1(Form("fp_%s", name), langaufun, std::max(0.6 * pk, hc0), hi, 4);
    fg->SetParameters(0.15 * pk, pk, h->Integral() * h->GetBinWidth(1), 0.1 * pk);
    fg->SetParLimits(0, pk * 0.03, pk * 1.5); fg->SetParLimits(1, pk * 0.5, pk * 1.5); fg->SetParLimits(3, pk * 0.005, pk * 0.4);
    h->Fit(fg, "QRN");
    if (fg->GetNDF() <= 0) { delete fg; return r; }
    r.mpv = fg->GetParameter(1); r.emp = fg->GetParError(1); r.w = fg->GetParameter(0); r.g = fg->GetParameter(3); r.chi2 = fg->GetChisquare(); r.ndf = fg->GetNDF(); r.f = fg; r.ok = true;
    return r;
}
#endif

#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMultiGraph.h"
#include "TPad.h"
#include "../Essential/LangausFit.h"
#include <map>
#include <vector>
#include <cmath>
#include <algorithm>

// VETO PMT response by period: one page per PMT (HV, MPV, spectra), then the HV-corrected summary.
// Inputs: results/misc/veto_pmt_history/ (2024-12 and 2025-01 KHU runs, 2025-04 run 1950, IBD runs C1 4288-4333 and C5 4347-4363 merged).
static const char* IN = "results/misc/veto_pmt_history/";
static const char* OUTPDF = "results/ibd_background/VetoPMT_PeriodPerPMT.pdf";
static const char* TMPDIR = "results/misc/veto_pmt_history/pages";
static int gPage = 0;
// one page = one SVG (keeps canvas size and fill transparency), joined with pdfunite at the end
static void savePage(TCanvas* cv) {
    TString f = Form("%s/p%02d.svg", TMPDIR, ++gPage); cv->Print(f, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", f.Data()));
}

struct Period { const char* label; const char* file; const char* hpre; int color; };
static const Period PER[6] = {
    {"2024-12 run 1439", "histograms_SADC_Data_001439.root", "h_Qsum_S_", kCyan + 2},
    {"2025-01 run 1451", "histograms_SADC_Data_001451.root", "h_Qsum_S_", kGray + 2},
    {"2025-01 run 1450", "histograms_SADC_Data_001450.root", "h_Qsum_S_", kAzure + 2},
    {"2025-04 run 1950", "histograms_SADC_Data_001950.root", "h_Qsum_S_", kGreen + 2},
    {"IBD runs 4288-4333 (C1)", "underground_C1_4288_4333.root", "sat_", kOrange + 7},
    {"IBD runs 4347-4363 (C5)", "underground_C5_4347_4363.root", "sat_", kMagenta + 1}};
// 2025-01 HV scan (same PMTs, uniform HV), used only for the gain exponent n
struct HVRun { int run; double hv; };
static const HVRun SCAN_A[6] = {{1451, 2000}, {1450, 2100}, {1449, 2200}, {1448, 2300}, {1447, 2400}, {1446, 2500}};
static const HVRun SCAN_B1[5] = {{1464, 2100}, {1453, 2200}, {1454, 2300}, {1455, 2400}, {1465, 2500}};   // VETO #10 #12 #14
static const HVRun SCAN_B2[5] = {{1461, 2100}, {1457, 2200}, {1458, 2300}, {1459, 2400}, {1460, 2500}};   // VETO #11 #13 #15
static const Period PERB[2] = {
    {"2025-01  run 1461", "histograms_SADC_Data_001461.root", "h_Qsum_S_", kAzure + 2},
    {"2025-01  run 1464", "histograms_SADC_Data_001464.root", "h_Qsum_S_", kAzure + 2}};
// 2024-12 surface runs: Type A HV scan (A1-A9, uniform HV), Type B runs 1432-1434 (same 6 PMTs as runs 1457-1461)
struct Run24 { int run; double hv; };
static const Run24 DEC24A[9] = {{1435, 2000}, {1436, 2200}, {1437, 2300}, {1438, 2400}, {1439, 2500}, {1441, 2500}, {1443, 2600}, {1444, 2500}, {1445, 2500}};
static const Run24 DEC24B[3] = {{1432, 0}, {1433, 2200}, {1434, 2200}};   // 1432 HV not as in the run sheet; 1434: PID 6 at 2300 V
static const Period PERB24 = {"2024-12  run 1433", "histograms_SADC_Data_001433.root", "h_Qsum_S_", kCyan + 2};

// PMT list in 2025 cable order (VETO #1 PMT1, PMT2, ...), then Type B
static const int PIDA[18] = {38, 27, 24, 9, 15, 30, 4, 5, 18, 2, 1, 3, 22, 12, 10, 7, 8, 19};
static const int PIDB[12] = {28, 29, 26, 11, 23, 25, 21, 13, 16, 17, 20, 6};
static const int VETOB[12] = {10, 10, 11, 11, 12, 12, 15, 15, 14, 14, 13, 13};

// HV per PID and period (V). 2025-01: uniform. 2025-04: run 1950 record. 2026-09: CAEN memo 2025-12-16 (cable order).
static std::map<int, double> HV_APR = {{38, 2023}, {27, 2064}, {24, 1966}, {9, 2184}, {15, 2140}, {30, 2002}, {4, 2008}, {5, 1884}, {18, 1814},
                                       {2, 1965}, {1, 1978}, {3, 1886}, {22, 2097}, {12, 2035}, {10, 2125}, {7, 1946}, {8, 2194}, {19, 2100}};
static std::map<int, double> HV_NOW = {{38, 1961}, {27, 2088}, {24, 2038}, {9, 2191}, {15, 2177}, {30, 2158}, {4, 2066}, {5, 1814}, {18, 2086},
                                       {2, 2015}, {1, 2022}, {3, 2018}, {33, 2168}, {12, 2093}, {10, 2184}, {7, 1999}, {8, 2212}, {19, 2093},
                                       {28, 1729}, {29, 1747}, {26, 1731}, {11, 1700}, {23, 2009}, {25, 1958}, {20, 1687}, {6, 1663},
                                       {16, 2015}, {17, 1829}, {21, 1902}, {13, 1874}};

struct Meas { bool ok = false, bad = false; double hv = 0, mpv = 0, emp = 0, sig = 0, gsig = 0, thr = 0, N = 0, chi2 = 0; int ndf = 0, ch = -1; TH1D* h = nullptr; TF1* f = nullptr; };

static Meas fitLandau(TH1D* h0, const char* name) {
    Meas m; if (!h0 || h0->GetEntries() < 100) return m;
    TH1D* h = (TH1D*)h0->Clone(name); h->Rebin(2); m.h = h; m.N = h->GetEntries();
    LGFit r = langausFit(h, name); if (!r.ok) return m;
    m.mpv = r.mpv; m.emp = r.emp; m.sig = r.w; m.gsig = r.g; m.chi2 = r.chi2; m.ndf = r.ndf; m.f = r.f; m.ok = true;
    return m;
}

// Surface Type B (stacked panels, two peaks): replace the fit by the first-peak Landau(x)Gauss
static Meas firstPeakMeas(Meas m, const char* name) {
    if (!m.ok) return m; LGFit r = firstPeakFit(m.h, name, true); if (!r.ok) { m.ok = false; return m; }
    m.mpv = r.mpv; m.emp = r.emp; m.sig = r.w; m.gsig = r.g; m.chi2 = r.chi2; m.ndf = r.ndf; m.f = r.f; m.bad = m.mpv < m.thr; return m;
}

// Read one PMT (by PID) from one file: returns the histogram, THR, and channel.
static Meas readPMT(const Period& P, int pid, const char* tag) {
    Meas m; TFile* f = TFile::Open(Form("%s%s", IN, P.file)); if (!f || f->IsZombie()) return m;
    TH1D* hp = (TH1D*)f->Get("pid"); TH1D* ht = (TH1D*)f->Get("thr"); int ch = -1;
    for (int c = 0; c < 30; c++) if ((int)hp->GetBinContent(c + 1) == pid) { ch = c; break; }
    if (ch < 0) { f->Close(); return m; }
    TH1D* h = (TH1D*)f->Get(Form("%s%d", P.hpre, ch)); double thr = ht->GetBinContent(ch + 1);
    if (h && thr < 40000 && h->GetEntries() >= 100) { m = fitLandau(h, Form("%s_%d_%d", tag, pid, ch)); m.thr = thr; m.ch = ch; m.bad = m.ok && m.mpv < thr; }
    f->Close(); return m;
}

// median of the spectrum above 200 ADC (robust against the double-peak shape of the surface Type B stack)
static double medianAbove(const char* file, int pid, double lo = 200) {
    TFile* f = TFile::Open(Form("%s%s", IN, file)); if (!f || f->IsZombie()) return 0;
    TH1D* hp = (TH1D*)f->Get("pid"); int ch = -1;
    for (int c = 0; c < 30; c++) if ((int)hp->GetBinContent(c + 1) == pid) { ch = c; break; }
    TH1D* h = ch >= 0 ? (TH1D*)f->Get(Form("h_Qsum_S_%d", ch)) : nullptr; double med = 0;
    if (h && h->GetEntries() > 100) { double tot = 0, cum = 0; int b0 = h->FindBin(lo);
        for (int b = b0; b <= h->GetNbinsX(); b++) tot += h->GetBinContent(b);
        for (int b = b0; b <= h->GetNbinsX(); b++) { cum += h->GetBinContent(b); if (cum >= 0.5 * tot) { med = h->GetBinCenter(b); break; } } }
    f->Close(); return med;
}
// slope of ln(value) vs ln(HV)
static double slopeN(const std::vector<std::pair<double, double>>& pts, double* err = nullptr) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int n = 0;
    for (auto& p : pts) if (p.second > 0) { double x = log(p.first), y = log(p.second); sx += x; sy += y; sxx += x * x; sxy += x * y; n++; }
    if (n < 2) return 0; double b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    if (err) { double a = (sy - b * sx) / n, ss = 0; for (auto& p : pts) if (p.second > 0) { double r = log(p.second) - a - b * log(p.first); ss += r * r; }
        *err = n > 2 ? sqrt(ss / (n - 2) / (sxx - sx * sx / n)) : 0; }
    return b;
}

// table with fixed column positions (proportional font, so no space padding)
static void drawTable(const std::vector<std::vector<TString>>& rows, const std::vector<double>& x, double ytop, double dy, double size) {
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextSize(size); t.SetTextAlign(12);
    for (size_t i = 0; i < rows.size(); i++) for (size_t j = 0; j < rows[i].size() && j < x.size(); j++) {
        t.SetTextColor(rows[i][j].Contains("no Data") ? kGray + 1 : rows[i][j].Contains("THR cut") ? kRed + 1 : kBlack);
        t.DrawLatex(x[j], ytop - i * dy, rows[i][j]);
    }
}

static void style() {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetTitleFont(132, ""); gStyle->SetPaperSize(32, 18);
}

// Left panel: area-normalized spectra (20 ADC bins, as fitted) on linear axes, log-log inset (right), one-column legend "run, HV, THR, MPV"
// spectra kept for the one-page overview of all PMTs
struct OvPMT { TString title; std::vector<TH1D*> h; std::vector<int> col; std::vector<TString> lab; double xmax; };
static std::vector<OvPMT> gOv;

static void drawSpectra(const std::vector<Meas*>& M, const std::vector<TString>& run, const std::vector<int>& col, const char* title) {
    const double lm = 0.15, rm = 0.04, bm = 0.11, tm = 0.08, ix0 = 0.36, ix1 = 0.96, iy0 = 0.36, iy1 = 0.68;
    gPad->SetLeftMargin(lm); gPad->SetBottomMargin(bm); gPad->SetRightMargin(rm); gPad->SetTopMargin(tm);
    std::vector<TH1D*> H(M.size(), nullptr); double ymax = 0, mmax = 0; int first = -1;
    for (size_t p = 0; p < M.size(); p++) if (M[p] && M[p]->ok) {
        H[p] = (TH1D*)M[p]->h->Clone(); H[p]->Scale(1. / H[p]->Integral());
        if (M[p]->N < 20000) { H[p]->Rebin(5); H[p]->Scale(0.2); }   // low statistics: 100 ADC bins, same per-20-ADC units
        ymax = std::max(ymax, H[p]->GetMaximum()); mmax = std::max(mmax, M[p]->mpv); if (first < 0) first = p; }
    if (first < 0) return;
    { OvPMT o; o.title = title; o.xmax = std::max(3 * mmax, 1000.);
      for (size_t p = 0; p < M.size(); p++) if (H[p]) { o.h.push_back((TH1D*)H[p]->Clone(Form("%s_ov", H[p]->GetName()))); o.col.push_back(col[p]); o.lab.push_back(run[p]); }
      gOv.push_back(o); }
    // frame height: data stays below the legend and below the inset on its x range
    double xmax = std::max(3 * mmax, 1000.), xin = (ix0 - lm) / (1 - lm - rm) * xmax, yin = 0;
    for (auto h : H) if (h) for (int b = h->FindBin(xin); b <= h->FindBin(xmax); b++) yin = std::max(yin, h->GetBinContent(b));
    double ytop = std::max({ymax * 1.6, yin / ((iy0 - bm) / (1 - bm - tm)) * 1.05});
    TLegend* lg = new TLegend(0.17, 0.70, 0.95, 0.91); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.023); lg->SetMargin(0.09);
    for (size_t p = 0; p < M.size(); p++) {
        if (!H[p]) { lg->AddEntry((TObject*)0, Form("run %s: no Data", run[p].Data()), ""); continue; }
        TH1D* h = H[p]; h->SetFillColorAlpha(col[p], 0.25); h->SetLineColor(col[p]); h->SetLineWidth(2);
        if ((int)p == first) {
            h->SetTitle(Form("%s;ADC;Events / %.0f ADC (area = 1)", title, h->GetBinWidth(1))); h->GetXaxis()->SetRangeUser(0, xmax); h->SetMinimum(0); h->SetMaximum(ytop);
            h->GetXaxis()->SetTitleSize(0.045); h->GetYaxis()->SetTitleSize(0.045); h->GetXaxis()->SetLabelSize(0.038); h->GetYaxis()->SetLabelSize(0.038);
            h->GetXaxis()->SetNdivisions(505); h->GetYaxis()->SetNoExponent(); h->GetYaxis()->SetTitleOffset(1.6); h->Draw("hist");
        } else h->Draw("hist same");
        TString lb = M[p]->bad ? Form("run %s, %.0f V, THR %.0f, MPV n/a (THR > peak)", run[p].Data(), M[p]->hv, M[p]->thr)
                               : Form("run %s, %.0f V, THR %.0f, MPV %.0f,  #chi^{2}/ndf %.1f", run[p].Data(), M[p]->hv, M[p]->thr, M[p]->mpv, M[p]->ndf > 0 ? M[p]->chi2 / M[p]->ndf : 0.);
        lg->AddEntry(h, M[p]->N < 20000 ? lb + "  [100 ADC]" : lb, "f");
    }
    lg->Draw(); gPad->RedrawAxis();
    TPad* in = new TPad(Form("in_%s", H[first]->GetName()), "", ix0, iy0, ix1, iy1); in->SetFillStyle(0); in->SetLogx(); in->SetLogy();
    in->SetLeftMargin(0.13); in->SetBottomMargin(0.2); in->SetRightMargin(0.03); in->SetTopMargin(0.03); in->Draw(); in->cd();
    bool f2 = true;
    for (auto h0 : H) {
        if (!h0) continue;
        TH1D* h = (TH1D*)h0->Clone(Form("%s_log", h0->GetName())); h->SetLineWidth(1);
        if (f2) { h->SetTitle(";ADC;"); h->GetYaxis()->SetNoExponent(false); h->GetXaxis()->SetRangeUser(30, 100000); h->SetMinimum(1e-5); h->SetMaximum(ymax * 3);
                  h->GetXaxis()->SetLabelSize(0.075); h->GetYaxis()->SetLabelSize(0.075); h->GetXaxis()->SetTitleSize(0.075); h->GetXaxis()->SetTitleOffset(1.0); h->Draw("hist"); f2 = false; }
        else h->Draw("hist same");
    }
    gPad->RedrawAxis();
}

void VetoPMTPeriod() {
    style(); TH1::AddDirectory(false);
    TCanvas* cv = new TCanvas("cv", "", 1600, 900);
    gSystem->Exec(Form("mkdir -p %s && rm -f %s/p*.svg %s/p*.pdf", TMPDIR, TMPDIR, TMPDIR));
    // summary containers: ratio of measured MPV to the 2025-01 prediction, per PMT and period
    std::vector<double> xA, rAprA, rNowA, rDecA, rC5A, xB, rNowB, rDecB, rC5B; std::vector<int> labA, labB; std::vector<bool> thrA, thrB, thrC5A, thrC5B;
    std::vector<double> nvals;

    // ---------- Type A: one page per PMT ----------
    for (int k = 0; k < 18; k++) {
        int pid = PIDA[k]; int veto = k / 2 + 1; const char* side = k % 2 ? "PMT2" : "PMT1";
        Meas M[6]; double hnow = HV_NOW.count(pid) ? HV_NOW[pid] : 0, hv[6] = {2500, 2000, 2100, HV_APR[pid], hnow, hnow};
        for (int p = 0; p < 6; p++) { M[p] = readPMT(PER[p], pid, Form("A%d", p)); M[p].hv = hv[p]; }
        if (pid == 22) M[4].ok = M[5].ok = false;   // replaced by PID 33 in IBD runs
        // gain exponent from the two 2025-01 runs, prediction for later periods
        double n = 8.4, nerr = 0, mpv2100 = 0;
        { std::vector<std::pair<double, double>> pts;
          for (auto& r : SCAN_A) { Period P = {"", Form("histograms_SADC_Data_%06d.root", r.run), "h_Qsum_S_", 0}; Meas q = readPMT(P, pid, Form("scan%d", r.run)); if (q.ok && q.mpv > 150) pts.push_back({r.hv, q.mpv}); }
          if (pts.size() >= 3) { n = slopeN(pts, &nerr); nvals.push_back(n); }
          else if (M[1].ok && M[2].ok) { n = log(M[2].mpv / M[1].mpv) / log(2100. / 2000.); nvals.push_back(n); } }
        if (M[2].ok) mpv2100 = M[2].mpv;
        auto pred = [&](double h) { return mpv2100 > 0 ? mpv2100 * pow(h / 2100., n) : 0; };

        cv->Clear(); cv->Divide(2, 1, 0.004, 0.004);
        // left: spectra
        cv->cd(1);
        { std::vector<Meas*> mp; std::vector<int> cl; for (int p = 0; p < 6; p++) { mp.push_back(&M[p]); cl.push_back(PER[p].color); }
          drawSpectra(mp, {"1439", "1451", "1450", "1950", "4288-4333 (C1)", "4347-4363 (C5)"}, cl, Form("PID %d   VETO #%d %s  (Type A)", pid, veto, side)); }
        // right: HV / MPV table and MPV-vs-period graph
        cv->cd(2); gPad->Divide(1, 2, 0.01, 0.01);
        cv->cd(2)->cd(1);
        std::vector<std::vector<TString>> rows = {{Form("PID %d,  VETO #%d %s (Type A)", pid, veto, side)}, {"period", "HV [V]", "MPV", "THR", "pred", "r", "note"}};
        for (int p = 0; p < 6; p++) {
            if (!M[p].ok) { rows.push_back({PER[p].label, "no Data"}); continue; }
            if (M[p].bad) { rows.push_back({PER[p].label, Form("%.0f", M[p].hv), "n/a", Form("%.0f", M[p].thr), "", "", "THR > peak"}); continue; }
            bool cut = M[p].thr >= M[p].mpv - 2 * M[p].sig; double pr = (p == 0 || p >= 3) ? pred(M[p].hv) : 0;
            rows.push_back({PER[p].label, Form("%.0f", M[p].hv), Form("%.0f", M[p].mpv), Form("%.0f", M[p].thr),
                            pr > 0 ? Form("%.0f", pr) : "", pr > 0 ? Form("%.2f", M[p].mpv / pr) : "", cut ? "THR cut" : (p == 0 && pid == 18) ? "old PMT 18" : ""});
        }
        rows.push_back({Form("slope n = %.2f #pm %.2f  (log-log, 2025-01 HV scan, 6 runs, 2000-2500 V)", n, nerr)});
        rows.push_back({"pred = 2025-01 MPV #times (HV / 2100 V)^{ n}"});
        rows.push_back({"r = MPV / pred;   red flag: THR #geq MPV #minus 2#sigma (Landau width)"});
        drawTable(rows, {0.03, 0.36, 0.48, 0.58, 0.68, 0.79, 0.88}, 0.95, 0.086, 0.05);
        cv->cd(2)->cd(2); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.2); gPad->SetRightMargin(0.04);
        TH1D* fr = new TH1D(Form("fr%d", pid), ";;MPV / HV-scaled 2025-01", 6, 0, 6); fr->SetMinimum(0); fr->SetMaximum(2.2);
        const char* shortLab[6] = {"Dec24", "Jan25 2000", "Jan25 2100", "Apr25", "IBD C1", "IBD C5"};
        for (int p = 0; p < 6; p++) fr->GetXaxis()->SetBinLabel(p + 1, shortLab[p]);
        fr->GetXaxis()->SetLabelSize(0.065); fr->GetXaxis()->LabelsOption("h"); fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetTitleOffset(0.95);
        fr->Draw(); TLine* one = new TLine(0, 1, 6, 1); one->SetLineStyle(2); one->Draw();
        TGraph* g = new TGraph(); TLatex t; t.SetTextFont(132); t.SetTextSize(0.07); t.SetTextAlign(22);
        for (int p = 0; p < 6; p++) {
            if (!M[p].ok) { t.SetTextColor(kGray + 1); t.DrawLatex(p + 0.5, 1.6, "no Data"); continue; }
            if (M[p].bad) { t.SetTextColor(kRed); t.DrawLatex(p + 0.5, 0.25, "n/a");
                if (p == 0) rDecA.push_back(-1); if (p == 3) { xA.push_back(k); rAprA.push_back(-1); }
                if (p == 4) { rNowA.push_back(-1); thrA.push_back(false); labA.push_back(pid); } if (p == 5) { rC5A.push_back(-1); thrC5A.push_back(false); }
                continue; }
            double pr = pred(M[p].hv); if (pr <= 0) continue; double r = M[p].mpv / pr;
            int i = g->GetN(); g->SetPoint(i, p + 0.5, std::min(r, 2.1));
            if (M[p].thr >= M[p].mpv - 2 * M[p].sig) { t.SetTextColor(kRed); t.DrawLatex(p + 0.5, 0.25, "THR"); }
            if (p == 0 && pid == 18) { t.SetTextColor(kCyan + 2); t.SetTextAlign(12); t.DrawLatex(p + 0.65, r, "old PMT 18"); t.SetTextAlign(22); }
            if (p == 0) rDecA.push_back(r);
            if (p == 3) { xA.push_back(k); rAprA.push_back(r); }
            if (p == 4) { rNowA.push_back(r); thrA.push_back(M[p].thr >= M[p].mpv - 2 * M[p].sig); labA.push_back(pid); }
            if (p == 5) { rC5A.push_back(r); thrC5A.push_back(M[p].thr >= M[p].mpv - 2 * M[p].sig); }
        }
        if (M[4].ok == false) { rNowA.push_back(-1); thrA.push_back(false); labA.push_back(pid); }
        if (M[5].ok == false || pred(M[5].hv) <= 0) { rC5A.push_back(-1); thrC5A.push_back(false); }
        if (M[3].ok == false) { xA.push_back(k); rAprA.push_back(-1); }
        if (M[0].ok == false) rDecA.push_back(-1);
        g->SetMarkerStyle(21); g->SetMarkerSize(1.6); g->SetMarkerColor(kOrange + 7); g->Draw("P same");
        savePage(cv);
    }

    // ---------- Type B: one page per PMT ----------
    for (int k = 0; k < 12; k++) {
        int pid = PIDB[k]; int veto = VETOB[k]; const char* side = k % 2 ? "PMT2" : "PMT1";
        const HVRun* scan = (veto == 10 || veto == 12 || veto == 14) ? SCAN_B1 : SCAN_B2;
        std::vector<std::pair<double, double>> pts;
        for (int i = 0; i < 5; i++) { Period P = {"", Form("histograms_SADC_Data_%06d.root", scan[i].run), "h_Qsum_S_", 0}; Meas q = firstPeakMeas(readPMT(P, pid, Form("bs%d", scan[i].run)), Form("bsf%d_%d", scan[i].run, pid)); if (q.ok) pts.push_back({scan[i].hv, q.mpv}); }
        double nBerr = 0, nB = slopeN(pts, &nBerr); if (nB <= 0) nB = 8.4;
        Meas Mjan = firstPeakMeas(readPMT(PERB[0], pid, Form("B0_%d", k)), Form("B0f_%d", k)); TString janRun = "1461";
        if (!Mjan.ok) { Mjan = firstPeakMeas(readPMT(PERB[1], pid, Form("B1_%d", k)), Form("B1f_%d", k)); janRun = "1464"; } Mjan.hv = 2100;
        Meas Mnow = readPMT(PER[4], pid, Form("B3_%d", k)); Mnow.hv = HV_NOW.count(pid) ? HV_NOW[pid] : 0;
        Meas Mc5 = readPMT(PER[5], pid, Form("B5_%d", k)); Mc5.hv = Mnow.hv;
        Meas Mdec = firstPeakMeas(readPMT(PERB24, pid, Form("B24_%d", k)), Form("B24f_%d", k)); Mdec.hv = 2200;
        const char* lab[5] = {"2024-12 run 1433", "2025-01 run 1461/1464", "2025-04", PER[4].label, PER[5].label};
        Meas* M[5] = {&Mdec, &Mjan, nullptr, &Mnow, &Mc5}; int col[5] = {kCyan + 2, kAzure + 2, kGreen + 2, kOrange + 7, kMagenta + 1};
        bool gN = Mnow.ok && !Mnow.bad, g5 = Mc5.ok && !Mc5.bad, gJ = Mjan.ok && !Mjan.bad, gD = Mdec.ok && !Mdec.bad;
        double pr = gJ && Mnow.hv > 0 ? Mjan.mpv * pow(Mnow.hv / 2100., nB) : 0;
        // 2024-12 vs 2025-01 at the same HV (2200 V, run 1457): first-peak ratio, no slope needed
        Meas M57 = firstPeakMeas(readPMT({"", "histograms_SADC_Data_001457.root", "h_Qsum_S_", 0}, pid, Form("B57_%d", k)), Form("B57f_%d", k));
        double rDec = gD && M57.ok ? Mdec.mpv / M57.mpv : -1;

        cv->Clear(); cv->Divide(2, 1, 0.004, 0.004);
        cv->cd(1);
        drawSpectra(std::vector<Meas*>(M, M + 5), {"1433", janRun, "1950", "4288-4333 (C1)", "4347-4363 (C5)"}, std::vector<int>(col, col + 5), Form("PID %d   VETO #%d %s  (Type B)", pid, veto, side));
        cv->cd(2); gPad->Divide(1, 2, 0.01, 0.01);
        cv->cd(2)->cd(1);
        bool cut = gN && Mnow.thr >= Mnow.mpv - 2 * Mnow.sig, cut5 = g5 && Mc5.thr >= Mc5.mpv - 2 * Mc5.sig;
        std::vector<std::vector<TString>> rows = {{Form("PID %d,  VETO #%d %s (Type B)", pid, veto, side)}, {"period", "HV [V]", "MPV", "THR", "pred", "r", "note"}};
        if (gD) rows.push_back({lab[0], Form("%.0f", Mdec.hv), Form("%.0f", Mdec.mpv), Form("%.0f", Mdec.thr), "", rDec > 0 ? Form("%.2f", rDec) : "", "/ run 1457"});
        else rows.push_back({lab[0], "no Data (panel not in 1432-1434)"});
        if (gJ) rows.push_back({lab[1], Form("%.0f", Mjan.hv), Form("%.0f", Mjan.mpv), Form("%.0f", Mjan.thr)}); else rows.push_back({lab[1], "no Data"});
        rows.push_back({lab[2], "no Data (Type A only)"});
        if (gN) rows.push_back({lab[3], Form("%.0f", Mnow.hv), Form("%.0f", Mnow.mpv), Form("%.0f", Mnow.thr), pr > 0 ? Form("%.0f", pr) : "", pr > 0 ? Form("%.2f", Mnow.mpv / pr) : "", cut ? "THR cut" : ""});
        else rows.push_back(Mnow.ok ? std::vector<TString>{lab[3], Form("%.0f", Mnow.hv), "n/a", Form("%.0f", Mnow.thr), "", "", "THR > peak"} : std::vector<TString>{lab[3], "no Data"});
        if (g5) rows.push_back({lab[4], Form("%.0f", Mc5.hv), Form("%.0f", Mc5.mpv), Form("%.0f", Mc5.thr), pr > 0 ? Form("%.0f", pr) : "", pr > 0 ? Form("%.2f", Mc5.mpv / pr) : "", cut5 ? "THR cut" : ""});
        else rows.push_back(Mc5.ok ? std::vector<TString>{lab[4], Form("%.0f", Mc5.hv), "n/a", Form("%.0f", Mc5.thr), "", "", "THR > peak"} : std::vector<TString>{lab[4], "no Data"});
        rows.push_back({Form("slope n = %.2f #pm %.2f  (log-log, 2025-01 HV scan, 5 runs)", nB, nBerr)});
        rows.push_back({"2024-12, 2025-01: MPV of the first peak (stacked panels)"});
        rows.push_back({"red flag: THR #geq MPV #minus 2#sigma (Landau width)"});
        drawTable(rows, {0.03, 0.36, 0.48, 0.58, 0.68, 0.79, 0.88}, 0.95, 0.086, 0.05);
        cv->cd(2)->cd(2); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.2); gPad->SetRightMargin(0.04);
        TH1D* fr = new TH1D(Form("frB%d", pid), ";;MPV / HV-scaled 2025-01", 5, 0, 5); fr->SetMinimum(0); fr->SetMaximum(2.6);
        const char* shortLabB[5] = {"Dec24", "Jan25", "Apr25", "IBD C1", "IBD C5"};
        for (int p = 0; p < 5; p++) fr->GetXaxis()->SetBinLabel(p + 1, shortLabB[p]);
        fr->GetXaxis()->SetLabelSize(0.075); fr->GetXaxis()->LabelsOption("h"); fr->GetYaxis()->SetTitleSize(0.065); fr->GetYaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetTitleOffset(0.95);
        fr->Draw(); TLine* one = new TLine(0, 1, 5, 1); one->SetLineStyle(2); one->Draw();
        TLatex t; t.SetTextFont(132); t.SetTextSize(0.07); t.SetTextAlign(22); t.SetTextColor(kGray + 1);
        t.DrawLatex(2.5, 1.8, "no Data"); if (!gJ) t.DrawLatex(1.5, 1.8, "no Data");
        TGraph* g = new TGraph(); if (gJ) g->SetPoint(g->GetN(), 1.5, 1.0);
        if (rDec > 0) g->SetPoint(g->GetN(), 0.5, std::min(rDec, 2.5)); else t.DrawLatex(0.5, 1.8, "no Data");
        if (gN && pr > 0) { g->SetPoint(g->GetN(), 3.5, std::min(Mnow.mpv / pr, 2.5)); if (cut) { t.SetTextColor(kRed); t.DrawLatex(3.5, 0.25, "THR"); } }
        else t.DrawLatex(3.5, 1.8, Mnow.ok ? "n/a" : "no Data");
        t.SetTextColor(kGray + 1);
        if (g5 && pr > 0) { g->SetPoint(g->GetN(), 4.5, std::min(Mc5.mpv / pr, 2.5)); if (cut5) { t.SetTextColor(kRed); t.DrawLatex(4.5, 0.25, "THR"); } }
        else t.DrawLatex(4.5, 1.8, Mc5.ok ? "n/a" : "no Data");
        g->SetMarkerStyle(21); g->SetMarkerSize(1.6); g->SetMarkerColor(kOrange + 7); g->Draw("P same");
        xB.push_back(k); rNowB.push_back(gN && pr > 0 ? Mnow.mpv / pr : -1); thrB.push_back(cut); labB.push_back(pid); rDecB.push_back(rDec);
        rC5B.push_back(g5 && pr > 0 ? Mc5.mpv / pr : -1); thrC5B.push_back(cut5);
        savePage(cv);
    }

    // ---------- summary page: all PMTs, HV-corrected ratio per period ----------
    cv->Clear(); cv->Divide(2, 1, 0.004, 0.004);
    auto drawSummary = [&](int pad, int nPMT, std::vector<int>& lab, std::vector<double>& rDec, std::vector<double>* rApr, std::vector<double>& rNow, std::vector<bool>& thr,
                           std::vector<double>& rC5, std::vector<bool>& thr5, const char* title, double ymax) {
        cv->cd(pad); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03);
        TH1D* fr = new TH1D(Form("sum%d", pad), Form("%s;PMT ID;MPV / (2025-01 MPV scaled by (HV/2100 V)^{n})", title), nPMT, 0, nPMT);
        fr->SetMinimum(0); fr->SetMaximum(ymax); for (int i = 0; i < nPMT; i++) fr->GetXaxis()->SetBinLabel(i + 1, Form("%d", lab[i]));
        fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleSize(0.045); fr->GetYaxis()->SetLabelSize(0.04); fr->GetYaxis()->SetTitleOffset(1.1); fr->GetXaxis()->SetTitleSize(0.045);
        fr->Draw(); TLine* one = new TLine(0, 1, nPMT, 1); one->SetLineWidth(2); one->Draw();
        TLegend* lg = new TLegend(0.13, 0.75, 0.97, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.026); lg->SetNColumns(2);
        TLatex t; t.SetTextFont(132); t.SetTextSize(0.035); t.SetTextAlign(22);
        TGraph* gd = new TGraph(); for (int i = 0; i < nPMT; i++) if (rDec[i] > 0) { gd->SetPoint(gd->GetN(), i + 0.5, rDec[i]);
            if (pad == 1 && lab[i] == 18) { t.SetTextColor(kCyan + 2); t.DrawLatex(i + 0.5, rDec[i] - 0.13, "old 18"); } }
        gd->SetMarkerStyle(25); gd->SetMarkerSize(1.5); gd->SetMarkerColor(kCyan + 2); if (gd->GetN()) gd->Draw("P same");
        lg->AddEntry(gd, pad == 1 ? "2024-12  run 1439 (2500 V)" : "2024-12  1433 / 1457 (2200 V)", "p");
        if (rApr) { TGraph* ga = new TGraph(); for (int i = 0; i < nPMT; i++) { if ((*rApr)[i] > 0) ga->SetPoint(ga->GetN(), i + 0.5, (*rApr)[i]); else { t.SetTextColor(kGreen + 2); t.DrawLatex(i + 0.5, 0.12, "no"); } }
            ga->SetMarkerStyle(20); ga->SetMarkerSize(1.5); ga->SetMarkerColor(kGreen + 2); ga->Draw("P same"); lg->AddEntry(ga, "2025-04  run 1950", "p"); }
        else lg->AddEntry((TObject*)0, "", "");
        TGraph* gn = new TGraph(); TGraph* gc = new TGraph();
        for (int i = 0; i < nPMT; i++) {
            if (rNow[i] <= 0) { t.SetTextColor(kGray + 1); t.DrawLatex(i + 0.5, 0.25, "no Data"); continue; }
            if (thr[i]) gc->SetPoint(gc->GetN(), i + 0.5, std::min(rNow[i], ymax * 0.97)); else gn->SetPoint(gn->GetN(), i + 0.5, std::min(rNow[i], ymax * 0.97));
        }
        gn->SetMarkerStyle(22); gn->SetMarkerSize(1.9); gn->SetMarkerColor(kOrange + 7); if (gn->GetN()) gn->Draw("P same");
        gc->SetMarkerStyle(26); gc->SetMarkerSize(1.9); gc->SetMarkerColor(kRed); if (gc->GetN()) gc->Draw("P same");
        TGraph* g5 = new TGraph(); TGraph* g5c = new TGraph();
        for (int i = 0; i < nPMT; i++) if (rC5[i] > 0) (thr5[i] ? g5c : g5)->SetPoint((thr5[i] ? g5c : g5)->GetN(), i + 0.5, std::min(rC5[i], ymax * 0.97));
        g5->SetMarkerStyle(33); g5->SetMarkerSize(2.0); g5->SetMarkerColor(kMagenta + 1); if (g5->GetN()) g5->Draw("P same");
        g5c->SetMarkerStyle(27); g5c->SetMarkerSize(2.0); g5c->SetMarkerColor(kMagenta + 1); if (g5c->GetN()) g5c->Draw("P same");
        lg->AddEntry(gn, "IBD runs 4288-4333 (C1)", "p"); lg->AddEntry(gc, "C1, THR #geq MPV #minus 2#sigma", "p");
        lg->AddEntry(g5, "IBD runs 4347-4363 (C5)", "p"); lg->AddEntry(g5c, "C5, THR #geq MPV #minus 2#sigma", "p"); lg->Draw();
    };
    drawSummary(1, 18, labA, rDecA, &rAprA, rNowA, thrA, rC5A, thrC5A, "Type A: response relative to 2025-01, HV corrected per PMT", 4.0);
    drawSummary(2, 12, labB, rDecB, nullptr, rNowB, thrB, rC5B, thrC5B, "Type B: response relative to 2025-01 (2100 V), first peak", 3.6);
    savePage(cv);
    // overview page (first in the PDF): all 30 PMTs, linear spectra, area = 1
    { TCanvas* co = new TCanvas("cOv", "", 2400, 1700); co->Divide(6, 5, 0.003, 0.004);
      size_t kB = 18; for (size_t k = 18; k < gOv.size(); k++) if (gOv[k].h.size() > gOv[kB].h.size()) kB = k;   // Type B legend where most periods exist
      for (size_t k = 0; k < gOv.size() && k < 30; k++) {
          co->cd(k + 1); gPad->SetLeftMargin(0.19); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.1);
          OvPMT& o = gOv[k]; double ym = 0; for (auto h : o.h) ym = std::max(ym, h->GetMaximum());
          bool leg = (k == 0 || k == kB); TLegend* lg = leg ? new TLegend(0.45, 0.50, 0.97, 0.88) : nullptr;
          if (lg) { lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05); }
          for (size_t i = 0; i < o.h.size(); i++) {
              TH1D* h = o.h[i]; h->SetLineWidth(1); h->SetLineColor(o.col[i]); h->SetFillColorAlpha(o.col[i], 0.25);
              if (i == 0) { TString t = o.title; t.ReplaceAll("   ", "  "); h->SetTitle(t + ";ADC;Events / 20 ADC (area = 1)");
                  h->GetXaxis()->SetRangeUser(0, o.xmax); h->SetMinimum(0); h->SetMaximum(ym * (leg ? 2.2 : 1.25)); h->GetXaxis()->SetNdivisions(505);
                  h->GetXaxis()->SetLabelSize(0.05); h->GetYaxis()->SetLabelSize(0.045); h->GetXaxis()->SetTitleSize(0.055); h->GetYaxis()->SetTitleSize(0.05);
                  h->GetYaxis()->SetNoExponent(); h->GetYaxis()->SetTitleOffset(1.85); h->GetYaxis()->SetNdivisions(505); h->Draw("hist"); }
              else h->Draw("hist same");
              if (lg) lg->AddEntry(h, "run " + o.lab[i], "f");
          }
          if (lg) lg->Draw(); gPad->RedrawAxis();
      }
      TString f = Form("%s/p00.svg", TMPDIR); co->Print(f, "svg");
      gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", f.Data())); }
    gSystem->Exec(Form("cd %s && for f in p*.svg; do rsvg-convert -f pdf -o ${f%%.svg}.pdf $f; done && pdfunite p*.pdf %s/%s && rm -f p*.svg p*.pdf", TMPDIR, gSystem->pwd(), OUTPDF));
    printf("-> %s  (%d Type A + %d Type B pages + summary)\n", OUTPDF, 18, 12);
}

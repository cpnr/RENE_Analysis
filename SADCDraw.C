// Draws the SADC Charge/Time/Coincidence/Response report PDF from a ROOT
// file produced by SADCScan.C. Kept separate from the (slow, NFS-bound)
// raw-PRD scan so style tweaks are a few seconds, not a full re-read.
//
// Usage:  root -l -b -q 'SADCDraw.C+("004237")'
//         root -l -b -q 'SADCDraw.C+("004237+004238+004239+004240")'
#include <iostream>
#include <vector>
#include <algorithm>
#include <map>
#include <cmath>
#include "TBox.h"
#include "TColor.h"
#include "TROOT.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TStyle.h"
#include "TString.h"
#include "TLatex.h"
#include "TVectorD.h"
#include "./essential/PathCondition.h"

// Landau fit around the max bin, MPV drawn on the pad. Range = [0.5,5]x the
// peak position, same window ReadVeto1.C's DoLandauFit used.
static double FitLandau(TH1D* h) {
    if (!h || h->GetEntries() < 50) return 0;
    int bmax = h->GetMaximumBin();
    double peakX = h->GetBinCenter(bmax);
    double peakY = h->GetBinContent(bmax);
    if (peakX <= 0) return 0;
    // Range narrowed from the original x5 upper bound: some channels show a
    // small secondary bump well past the real peak (pile-up/noise), and a
    // wide window pulls the single-Landau fit toward it. x2.5 keeps enough
    // of the right tail for the shape while excluding that second feature.
    TF1 f(Form("flan_%s", h->GetName()), "landau", peakX * 0.5, peakX * 2.5);
    f.SetParameters(peakY, peakX, peakX * 0.15);
    h->Fit(&f, "RQ0");
    double mpv = f.GetParameter(1);
    TF1 *fDraw = (TF1*)f.Clone();
    fDraw->SetLineColor(kRed+1); fDraw->SetLineWidth(1);
    fDraw->Draw("SAME");
    return mpv;
}

static void DrawLinLogInset(TVirtualPad* pad, TH1D* h, double zoomMax = -1, bool fitLandau = true) {
    pad->cd();
    pad->SetLeftMargin(0.16); pad->SetRightMargin(0.04);
    pad->SetTopMargin(0.10); pad->SetBottomMargin(0.16);
    h->SetLineColor(kBlue+1); h->SetLineWidth(1);
    if (zoomMax > 0) h->GetXaxis()->SetRangeUser(0, zoomMax);
    h->GetXaxis()->SetTitleSize(0.055); h->GetXaxis()->SetLabelSize(0.05);
    h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetLabelSize(0.05);
    h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
    h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
    h->GetXaxis()->SetTitleOffset(1.15); h->GetYaxis()->SetTitleOffset(1.2);
    h->GetXaxis()->SetNdivisions(505);
    h->Draw("HIST");
    // Landau MPV only makes sense for continuous charge spectra, not for a
    // discrete count distribution like fired-PMT multiplicity.
    double mpv = fitLandau ? FitLandau(h) : 0;

    if (h->GetEntries() > 0) {
        TPad *inset = new TPad(Form("%s_inset", h->GetName()), "", 0.42, 0.40, 0.92, 0.88);
        inset->SetLogy();
        inset->SetLeftMargin(0.18); inset->SetTopMargin(0.05);
        inset->SetBottomMargin(0.18); inset->SetRightMargin(0.06);
        inset->Draw();
        inset->cd();
        TH1D *hi = (TH1D*)h->Clone(Form("%s_i", h->GetName()));
        hi->SetTitle("");
        hi->SetLineWidth(1);
        hi->GetXaxis()->SetRange(1, hi->GetNbinsX());  // full range in the inset, not the zoomed one
        hi->GetXaxis()->SetTitleSize(0.065); hi->GetXaxis()->SetLabelSize(0.06);
        hi->GetYaxis()->SetTitleSize(0.065); hi->GetYaxis()->SetLabelSize(0.06);
        hi->GetXaxis()->SetTitleFont(132); hi->GetXaxis()->SetLabelFont(132);
        hi->GetYaxis()->SetTitleFont(132); hi->GetYaxis()->SetLabelFont(132);
        hi->GetYaxis()->SetTitleOffset(1.1);
        hi->GetXaxis()->SetNdivisions(504);
        hi->Draw("HIST");
        if (mpv > 0) {
            // Inside the inset, right side, pulled in from both the top and
            // right edges (and top-aligned so the glyphs hang below the
            // anchor) so it doesn't sit on the inset's own border line.
            TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.10); tx.SetTextColor(kRed+1);
            tx.SetTextAlign(33);
            tx.DrawLatex(0.88, 0.82, Form("MPV=%.0f", mpv));
        }
        pad->cd();
    }
}

// Exponential fit out to the LAST non-empty bin (full data range), skipping
// only the near-zero dead-time/afterpulsing bins before the peak. Skips
// entirely (no line, no label) when there isn't enough statistics for the
// fit to mean anything, or when the histogram doesn't actually look like a
// decaying peak (flat/noisy panels, e.g. from a low-rate PMT) -- judged by
// entry count plus peak-vs-tail-floor contrast, not just entries alone.
static double FitExpoFullRange(TH1D* h) {
    if (!h || h->GetEntries() < 300) return 0;
    int nb = h->GetNbinsX();
    int bmax = h->GetMaximumBin();
    double peakY = h->GetBinContent(bmax);
    if (peakY <= 0) return 0;

    // Noise floor: median bin content over the back third of the range.
    // A real exponential's peak should sit well above this; a flat/sparse
    // histogram (no real decay) won't.
    std::vector<double> tail;
    for (int b = nb - nb/3; b <= nb; ++b) tail.push_back(h->GetBinContent(b));
    std::sort(tail.begin(), tail.end());
    double floor = tail.empty() ? 0 : tail[tail.size()/2];
    if (peakY < std::max(5.0, 3.0 * floor)) return 0;

    int bLast = bmax;
    for (int b = nb; b >= bmax; --b) { if (h->GetBinContent(b) > 0) { bLast = b; break; } }
    double xlo = h->GetBinLowEdge(bmax);
    double xhi = h->GetBinLowEdge(bLast) + h->GetBinWidth(bLast);
    if (xhi <= xlo) return 0;

    TF1 f(Form("fexp_%s", h->GetName()), "expo", xlo, xhi);
    h->Fit(&f, "RQ0");
    double slope = f.GetParameter(1);
    double tau = (slope < 0) ? -1.0 / slope : 0;
    TF1 *fDraw = (TF1*)f.Clone();
    fDraw->SetLineColor(kRed+1); fDraw->SetLineWidth(1);
    fDraw->Draw("SAME");
    return tau;
}

static void DrawDtPad(TVirtualPad* pad, TH1D* h, const char* label, double liveSec) {
    pad->cd();
    gPad->SetLogy();
    gPad->SetLeftMargin(0.16); gPad->SetBottomMargin(0.16); gPad->SetTopMargin(0.10); gPad->SetRightMargin(0.04);
    h->SetTitle(Form("%s dT;dT [#mus];Entries", label));
    h->SetLineColor(kAzure+1); h->SetLineWidth(1);
    h->GetXaxis()->SetTitleSize(0.055); h->GetXaxis()->SetLabelSize(0.05);
    h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetLabelSize(0.05);
    h->GetXaxis()->SetTitleFont(132); h->GetXaxis()->SetLabelFont(132);
    h->GetYaxis()->SetTitleFont(132); h->GetYaxis()->SetLabelFont(132);
    h->GetXaxis()->SetTitleOffset(1.15);
    h->GetXaxis()->SetNdivisions(505);
    h->Draw("HIST");
    double tau = FitExpoFullRange(h);
    // Top-aligned (align=13) so the glyphs hang below the y anchor instead
    // of extending upward from it -- at this font size a bottom-aligned
    // label anchored near the top margin pokes out above the pad.
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.052); tx.SetTextColor(kRed+1);
    tx.SetTextAlign(13);
    if (liveSec > 0) tx.DrawLatex(0.30, 0.87, Form("Rate = %.2f Hz", h->GetEntries() / liveSec));
    if (tau > 0)      tx.DrawLatex(0.30, 0.76, Form("#tau = %.3g #mus", tau));
}

// ---- physical layout ("전개도") -------------------------------------------
// PMT ids at each installed position, from the installation layout drawing,
// cross-checked against the DAQ config PID map: all 15 positions match a
// config panel. The bottom-left position is drawn as PMT22 on the layout
// sketch but is PMT33 (ch13, THR900) in the config -- the config is taken as
// authoritative, so PMT33 is what is labelled here.
// left/right (or top/bottom for the side panels) is the physical arrangement,
// which for some panels is the reverse of the config's (ch 2p, ch 2p+1) order.
struct Slot {
    int    panel;           // config panel index
    int    pmtL, pmtR;      // PMT ids as physically arranged
    double x1, y1, x2, y2;  // NDC box
    bool   vertical;
};

static void DrawLayoutPage(const char* tagc, const int* pid, const int* thr,
                           TH1D* hPanelRate, TH1D** hPmtQ, double liveSec,
                           TString pdfName) {
    std::map<int,int> idxOf;                       // PMT id -> channel index
    for (int c = 0; c < 30; ++c) idxOf[pid[c]] = c;

    // Content area is y in [0.04, 0.90]; y in [0.92, 0.985] is reserved for
    // the title box so nothing gets clipped against the canvas edge.
    const double bx1 = 0.26, bx2 = 0.66;
    Slot slots[15] = {
        { 3,  5,  4, bx1, 0.8418, bx2, 0.9000, false},
        { 4, 18,  2, bx1, 0.7746, bx2, 0.8328, false},   // TOP CENTER
        { 5,  3,  1, bx1, 0.7074, bx2, 0.7656, false},
        { 2, 30, 15, bx1, 0.6268, bx2, 0.6850, false},
        { 1, 24,  9, bx1, 0.5596, bx2, 0.6178, false},
        { 0, 27, 38, bx1, 0.4924, bx2, 0.5506, false},
        { 9, 28, 29, 0.030, 0.2505, 0.098, 0.4521, true},
        {10, 26, 11, 0.108, 0.2505, 0.176, 0.4521, true},
        {11, 25, 23, 0.186, 0.2505, 0.254, 0.4521, true},
        {14, 20,  6, 0.660, 0.2505, 0.728, 0.4521, true},
        {13, 16, 17, 0.738, 0.2505, 0.806, 0.4521, true},
        {12, 21, 13, 0.816, 0.2505, 0.884, 0.4521, true},
        { 6, 33, 12, bx1, 0.1744, bx2, 0.2326, false},
        { 7, 10,  7, bx1, 0.1072, bx2, 0.1654, false},
        { 8,  8, 19, bx1, 0.0400, bx2, 0.0982, false},
    };

    // Colour scale over PMT singles rate. Rates span ~3 decades (a THR=1000
    // channel barely fires, a THR=100 one fires constantly), so map on log10 --
    // a linear scale would put every quiet channel in the same bottom bin.
    double rMin = 1e30, rMax = 0;
    for (int c = 0; c < 30; ++c) {
        double r = (liveSec > 0 && hPmtQ[c]) ? hPmtQ[c]->GetEntries() / liveSec : 0;
        if (r > 0) { rMin = std::min(rMin, r); rMax = std::max(rMax, r); }
    }
    if (rMax <= 0) { rMin = 0.1; rMax = 1; }
    if (rMin >= rMax) rMin = rMax / 10;
    double lMin = std::log10(rMin), lMax = std::log10(rMax);

    gStyle->SetPalette(kBird);
    int nCol = TColor::GetNumberOfColors();
    auto colOf = [&](double r) -> int {
        if (r <= 0) return kGray + 1;
        double t = (std::log10(r) - lMin) / (lMax - lMin);
        t = std::max(0.0, std::min(1.0, t));
        return TColor::GetColorPalette((int)(t * (nCol - 1)));
    };
    // Pick black or white label text so it stays legible against whatever
    // shade the box got -- the kBird palette runs from dark blue/purple
    // through to bright yellow, so a single fixed text colour disappears on
    // roughly half the range.
    auto textColOf = [](int colIdx) -> int {
        TColor *tc = gROOT->GetColor(colIdx);
        if (!tc) return kBlack;
        double lum = 0.299 * tc->GetRed() + 0.587 * tc->GetGreen() + 0.114 * tc->GetBlue();
        return (lum > 0.6) ? kBlack : kWhite;
    };

    TCanvas *c7 = new TCanvas("c7", "VETO layout", 1500, 1100);
    c7->cd();
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132);

    for (const Slot& s : slots) {
        double panelRate = hPanelRate->GetBinContent(s.panel + 1);

        // scintillator bar
        TBox *bar = new TBox(s.x1, s.y1, s.x2, s.y2);
        bar->SetFillColor(kWhite); bar->SetLineColor(kBlack); bar->SetLineWidth(2);
        bar->Draw("l");

        int iL = idxOf.count(s.pmtL) ? idxOf[s.pmtL] : -1;
        int iR = idxOf.count(s.pmtR) ? idxOf[s.pmtR] : -1;
        double rL = (iL >= 0 && liveSec > 0) ? hPmtQ[iL]->GetEntries() / liveSec : 0;
        double rR = (iR >= 0 && liveSec > 0) ? hPmtQ[iR]->GetEntries() / liveSec : 0;

        double cx = 0.5 * (s.x1 + s.x2), cy = 0.5 * (s.y1 + s.y2);

        if (!s.vertical) {
            double w = 0.085;
            int cL = colOf(rL), cR = colOf(rR);
            TBox *pL = new TBox(s.x1, s.y1, s.x1 + w, s.y2);
            TBox *pR = new TBox(s.x2 - w, s.y1, s.x2, s.y2);
            pL->SetFillColor(cL); pL->SetLineColor(kBlack); pL->Draw("l");
            pR->SetFillColor(cR); pR->SetLineColor(kBlack); pR->Draw("l");

            tx.SetTextAlign(22); tx.SetTextSize(0.017);
            tx.SetTextColor(textColOf(cL));
            tx.DrawLatex(s.x1 + w/2, cy + 0.013, Form("PMT%d", s.pmtL));
            tx.DrawLatex(s.x1 + w/2, cy - 0.014, Form("(THR%d)", thr[iL]));
            tx.SetTextColor(textColOf(cR));
            tx.DrawLatex(s.x2 - w/2, cy + 0.013, Form("PMT%d", s.pmtR));
            tx.DrawLatex(s.x2 - w/2, cy - 0.014, Form("(THR%d)", thr[iR]));

            tx.SetTextColor(kBlack);
            tx.SetTextSize(0.021);
            tx.DrawLatex(cx, cy + 0.013, Form("Panel %d", s.panel));
            tx.SetTextSize(0.018);
            tx.DrawLatex(cx, cy - 0.015, Form("AND %.1f Hz", panelRate));

            if (s.panel == 4) {
                tx.SetTextAlign(32); tx.SetTextColor(kRed+1); tx.SetTextSize(0.018);
                tx.DrawLatex(s.x1 - 0.012, cy, "#bf{TOP CENTER}");
                tx.SetTextColor(kBlack);
            }
        } else {
            double h = 0.062;
            int cL = colOf(rL), cR = colOf(rR);
            TBox *pT = new TBox(s.x1, s.y2 - h, s.x2, s.y2);
            TBox *pB = new TBox(s.x1, s.y1, s.x2, s.y1 + h);
            pT->SetFillColor(cL); pT->SetLineColor(kBlack); pT->Draw("l");
            pB->SetFillColor(cR); pB->SetLineColor(kBlack); pB->Draw("l");

            tx.SetTextAlign(22); tx.SetTextSize(0.015);
            tx.SetTextColor(textColOf(cL));
            tx.DrawLatex(cx, s.y2 - h/2 + 0.011, Form("PMT%d", s.pmtL));
            tx.DrawLatex(cx, s.y2 - h/2 - 0.013, Form("(THR%d)", thr[iL]));
            tx.SetTextColor(textColOf(cR));
            tx.DrawLatex(cx, s.y1 + h/2 + 0.011, Form("PMT%d", s.pmtR));
            tx.DrawLatex(cx, s.y1 + h/2 - 0.013, Form("(THR%d)", thr[iR]));

            tx.SetTextColor(kBlack);
            tx.SetTextSize(0.017);
            tx.DrawLatex(cx, cy + 0.012, Form("Panel %d", s.panel));
            tx.SetTextSize(0.015);
            tx.DrawLatex(cx, cy - 0.014, Form("%.1f Hz", panelRate));
        }
    }

    TBox *tgt = new TBox(0.290, 0.2640, 0.630, 0.4386);
    tgt->SetFillColorAlpha(kGray, 0.20);
    tgt->SetLineColor(kBlack); tgt->SetLineStyle(2);
    tgt->Draw("l");
    double tgtCy = 0.5 * (0.2640 + 0.4386);
    tx.SetTextAlign(22); tx.SetTextSize(0.024);
    tx.DrawLatex(0.460, tgtCy + 0.045, "#bf{TARGET}");
    tx.SetTextSize(0.020);
    tx.DrawLatex(0.335, tgtCy - 0.005, "PMT B");
    tx.DrawLatex(0.585, tgtCy - 0.005, "PMT A");
    tx.SetTextSize(0.015);
    tx.DrawLatex(0.460, tgtCy - 0.035, "(left)                    (right)");

    // colour map legend: PMT singles rate, log scale
    double lx1 = 0.915, lx2 = 0.950, ly1 = 0.450, ly2 = 0.850;
    const int nSeg = 60;
    for (int i = 0; i < nSeg; ++i) {
        double f0 = (double)i / nSeg, f1 = (double)(i + 1) / nSeg;
        TBox *seg = new TBox(lx1, ly1 + f0 * (ly2 - ly1), lx2, ly1 + f1 * (ly2 - ly1));
        seg->SetFillColor(TColor::GetColorPalette((int)(f0 * (nCol - 1))));
        seg->SetLineColor(-1);
        seg->Draw();
    }
    TBox *lb = new TBox(lx1, ly1, lx2, ly2);
    lb->SetFillStyle(0); lb->SetLineColor(kBlack); lb->Draw("l");
    tx.SetTextAlign(12); tx.SetTextSize(0.016);
    tx.DrawLatex(lx2 + 0.005, ly2, Form("%.0f Hz", rMax));
    tx.DrawLatex(lx2 + 0.005, ly1, Form("%.2g Hz", rMin));
    tx.DrawLatex(lx2 + 0.005, 0.5 * (ly1 + ly2), Form("%.2g", std::pow(10, 0.5 * (lMin + lMax))));
    tx.SetTextAlign(22); tx.SetTextSize(0.015);
    tx.SetTextAngle(90);
    tx.DrawLatex(lx1 - 0.012, 0.5 * (ly1 + ly2), "PMT singles rate (log)");
    tx.SetTextAngle(0);

    // Title, in its own box across the top.
    TBox *tbox = new TBox(0.02, 0.925, 0.98, 0.985);
    tbox->SetFillColor(kBlack); tbox->Draw("l");
    tx.SetTextAlign(22); tx.SetTextColor(kWhite); tx.SetTextSize(0.030);
    tx.DrawLatex(0.5, 0.955, Form("Run %s", tagc));
    tx.SetTextColor(kBlack);

    c7->Print(pdfName + ")", "pdf");
}

void SADCDraw(TString tag) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132); gStyle->SetTitleFont(132, "XYZ"); gStyle->SetLabelFont(132, "XYZ");
    char tagc[200]; sprintf(tagc, "%s", tag.Data());

    TString inName = Form("/scratch/junkyo/SampleFiles/Monitor/SADC_hists_Run%s.root", tagc);
    TFile *f = TFile::Open(inName, "READ");
    if (!f || f->IsZombie()) { std::cout << "[ERROR] missing " << inName << " -- run SADCScan.C first\n"; return; }

    TVectorD *vPid = (TVectorD*)f->Get("vPid");
    TVectorD *vThr = (TVectorD*)f->Get("vThr");
    int pid[30] = {0}, thr[30] = {0};
    if (vPid && vThr) for (int c = 0; c < 30; c++) { pid[c] = (int)(*vPid)[c]; thr[c] = (int)(*vThr)[c]; }

    TH1D *hPanelQ[15], *hPmtQ[30], *hPanelDt[15], *hPmtDt[30];
    for (int p = 0; p < 15; p++) { f->GetObject(Form("hPanelQ%d", p), hPanelQ[p]); hPanelQ[p]->SetDirectory(0); }
    for (int c = 0; c < 30; c++) { f->GetObject(Form("hPmtQ%d", c),   hPmtQ[c]);   hPmtQ[c]->SetDirectory(0); }
    for (int p = 0; p < 15; p++) { f->GetObject(Form("hPanelDt%d", p), hPanelDt[p]); hPanelDt[p]->SetDirectory(0); }
    for (int c = 0; c < 30; c++) { f->GetObject(Form("hPmtDt%d", c), hPmtDt[c]); hPmtDt[c]->SetDirectory(0); }
    TH1D *hMult; f->GetObject("hMult", hMult); hMult->SetDirectory(0);
    TH1D *hPanelQAll; f->GetObject("hPanelQAll", hPanelQAll); hPanelQAll->SetDirectory(0);
    TH2D *hCoinc; f->GetObject("hCoinc", hCoinc); hCoinc->SetDirectory(0);
    TH2D *hCoincPmt; f->GetObject("hCoincPmt", hCoincPmt); hCoincPmt->SetDirectory(0);
    TH1D *hMissingPerPanel; f->GetObject("hMissingPerPanel", hMissingPerPanel); hMissingPerPanel->SetDirectory(0);
    TH2D *hDropoutCause; f->GetObject("hDropoutCause", hDropoutCause); hDropoutCause->SetDirectory(0);
    TH1D *hPanelRate; f->GetObject("hPanelRate", hPanelRate); hPanelRate->SetDirectory(0);
    TVectorD *vLive = (TVectorD*)f->Get("vLive");
    double liveSec = vLive ? (*vLive)[0] : 0;
    f->Close();

    TString pdfName = Form(RESULT_DIR "SADC_ChargeTime_Run%s.pdf", tagc);

    // Page 1: panel charge, 5x3, linear + log inset + Landau MPV, zoomed x-range
    TCanvas *c1 = new TCanvas("c1", "Panel SADC charge", 2200, 1300);
    c1->Divide(5, 3);
    for (int p = 0; p < 15; p++) {
        hPanelQ[p]->SetTitle(Form("Panel %d (PMT%d/PMT%d);SADC Counts;Entries", p, pid[2*p], pid[2*p+1]));
        c1->cd(p + 1);
        int bmax = hPanelQ[p]->GetMaximumBin();
        double zoom = hPanelQ[p]->GetBinCenter(bmax) * 6;
        DrawLinLogInset(gPad, hPanelQ[p], zoom, false);
    }
    c1->Print(pdfName + "(", "pdf");

    // Page 2: per-PMT charge, 6x5 (all 30 channels)
    TCanvas *c2 = new TCanvas("c2", "Per-PMT SADC charge", 2200, 1600);
    c2->Divide(6, 5);
    for (int c = 0; c < 30; c++) {
        hPmtQ[c]->SetTitle(Form("PMT%d (THR%d);SADC Counts;Entries", pid[c], thr[c]));
        c2->cd(c + 1);
        int bmax = hPmtQ[c]->GetMaximumBin();
        double zoom = hPmtQ[c]->GetBinCenter(bmax) * 6;
        DrawLinLogInset(gPad, hPmtQ[c], zoom, false);
    }
    c2->Print(pdfName, "pdf");

    // Page 3: panel dT, 5x3, expo fit to full range, in us
    TCanvas *c3 = new TCanvas("c3", "Panel dT", 2200, 1300);
    c3->Divide(5, 3);
    for (int p = 0; p < 15; p++) { c3->cd(p + 1); DrawDtPad(gPad, hPanelDt[p], Form("Panel %d", p), liveSec); }
    c3->Print(pdfName, "pdf");

    // Page 3b/3c: per-PMT dT, 6x5 x2 (all 30 channels, split across 2 pages)
    TCanvas *c3b = new TCanvas("c3b", "PMT dT 0-14", 2200, 1300);
    c3b->Divide(5, 3);
    for (int c = 0; c < 15; c++) { c3b->cd(c + 1); DrawDtPad(gPad, hPmtDt[c], Form("PMT%d", pid[c]), liveSec); }
    c3b->Print(pdfName, "pdf");

    TCanvas *c3c = new TCanvas("c3c", "PMT dT 15-29", 2200, 1300);
    c3c->Divide(5, 3);
    for (int c = 15; c < 30; c++) { c3c->cd(c - 14); DrawDtPad(gPad, hPmtDt[c], Form("PMT%d", pid[c]), liveSec); }
    c3c->Print(pdfName, "pdf");

    // Page 4: misc (all-panel charge sum, multiplicity)
    TCanvas *c4 = new TCanvas("c4", "Misc", 1800, 800);
    c4->Divide(2, 1);
    c4->cd(1); DrawLinLogInset(gPad, hPanelQAll, -1, false);
    c4->cd(2); DrawLinLogInset(gPad, hMult, -1, false);
    c4->Print(pdfName, "pdf");

    // Page 5: VETO response -- 2D coincidence matrix + panel-by-panel dropout
    // NOTE: panel axis is raw index order (0-14), not a confirmed physical
    // top-to-bottom position (see SADCScan.C header comment).
    TCanvas *c5 = new TCanvas("c5", "VETO Response", 1800, 1500);
    c5->Divide(2, 2);
    c5->cd(1);
    gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.15); gPad->SetBottomMargin(0.13);
    hCoinc->SetTitle("Panel-Panel Coincidence;Panel index;Panel index");
    // Filled as (panel+1) -- bin N holds panel N-1's data -- so relabel bins
    // to show 0-14 and line up with the layout page / panel rate plot, which
    // both use raw 0-14 indexing.
    for (int p = 0; p < 15; ++p) {
        hCoinc->GetXaxis()->SetBinLabel(p + 1, Form("%d", p));
        hCoinc->GetYaxis()->SetBinLabel(p + 1, Form("%d", p));
    }
    hCoinc->GetXaxis()->SetTitleFont(132); hCoinc->GetYaxis()->SetTitleFont(132);
    hCoinc->GetXaxis()->SetLabelFont(132); hCoinc->GetYaxis()->SetLabelFont(132);
    hCoinc->Draw("COLZ");

    c5->cd(2);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13);
    hMissingPerPanel->SetTitle("Missing events per panel (index order);Panel index;Counts");
    hMissingPerPanel->SetLineColor(kOrange+7); hMissingPerPanel->SetFillColorAlpha(kOrange+7, 0.6);
    hMissingPerPanel->GetXaxis()->SetTitleFont(132); hMissingPerPanel->GetYaxis()->SetTitleFont(132);
    hMissingPerPanel->GetXaxis()->SetLabelFont(132); hMissingPerPanel->GetYaxis()->SetLabelFont(132);
    hMissingPerPanel->Draw("HIST");

    c5->cd(3);
    gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.15); gPad->SetBottomMargin(0.15);
    hDropoutCause->SetTitle("Dropout cause vs panel;0=L miss  1=both miss  2=R miss;Panel index");
    hDropoutCause->GetXaxis()->SetTitleFont(132); hDropoutCause->GetYaxis()->SetTitleFont(132);
    hDropoutCause->GetXaxis()->SetLabelFont(132); hDropoutCause->GetYaxis()->SetLabelFont(132);
    hDropoutCause->GetXaxis()->SetNdivisions(3);
    hDropoutCause->Draw("COLZ TEXT");

    c5->cd(4);
    gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13);
    hPanelRate->SetTitle("Panel VETO rate (true AND, per panel);Panel index;Rate [Hz]");
    hPanelRate->SetLineColor(kBlack); hPanelRate->SetMarkerStyle(20); hPanelRate->SetMarkerSize(0.9);
    hPanelRate->GetXaxis()->SetTitleFont(132); hPanelRate->GetYaxis()->SetTitleFont(132);
    hPanelRate->GetXaxis()->SetLabelFont(132); hPanelRate->GetYaxis()->SetLabelFont(132);
    hPanelRate->Draw("PE");
    c5->Print(pdfName, "pdf");

    // Page 6: PMT-PMT coincidence (30x30, same idea as the panel matrix but
    // at individual-channel resolution -- shows e.g. the two PMTs of a panel
    // lighting up as a strong off-diagonal pair, and any cross-panel/noise
    // coincidences as fainter spots elsewhere).
    TCanvas *c6 = new TCanvas("c6", "PMT-PMT Coincidence", 1500, 1300);
    gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.15); gPad->SetBottomMargin(0.14);
    hCoincPmt->SetTitle("PMT-PMT Coincidence;PMT number;PMT number");
    hCoincPmt->GetXaxis()->SetTitleFont(132); hCoincPmt->GetYaxis()->SetTitleFont(132);
    hCoincPmt->GetXaxis()->SetLabelFont(132); hCoincPmt->GetYaxis()->SetLabelFont(132);
    hCoincPmt->GetXaxis()->SetLabelSize(0.025); hCoincPmt->GetYaxis()->SetLabelSize(0.025);
    // Bins are channel-index order (1-30); relabel with the actual PMT id
    // installed on each channel, since "channel index" means nothing outside
    // this codebase.
    for (int c = 0; c < 30; ++c) {
        hCoincPmt->GetXaxis()->SetBinLabel(c + 1, Form("%d", pid[c]));
        hCoincPmt->GetYaxis()->SetBinLabel(c + 1, Form("%d", pid[c]));
    }
    hCoincPmt->GetXaxis()->LabelsOption("v");
    hCoincPmt->Draw("COLZ");
    c6->Print(pdfName, "pdf");

    // Page 7: the same panel response, but arranged in the detector's physical
    // layout ("전개도") instead of panel-index order, so a weak region reads as
    // a position rather than a number.
    DrawLayoutPage(tagc, pid, thr, hPanelRate, hPmtQ, liveSec, pdfName);

    std::cout << "[OUTPUT] " << pdfName << "\n";
}

// Panel-by-panel VETO response drawn in the DETECTOR'S PHYSICAL LAYOUT
// ("전개도" / unfolded view), rather than in raw panel-index order.
//
// Layout source: the installation layout drawing (whiteboard photo + schematic)
// giving PMT ids at each physical position. Cross-checked against the DAQ
// config PID map (essential channel order, /scratch/CONFIG/004237.config):
// 14 of 15 positions match a config panel exactly. The one exception is the
// bottom-row-1 position, drawn as PMT22 in the layout but read out as PMT33
// (ch13, THR=900) by the config -- flagged on the plot rather than silently
// renamed, since which of the two is stale is not determined here.
//
// Per position it reports, for that panel's PMT pair (a = ch 2p, b = ch 2p+1):
//   AND      : both fired -> counted as a real muon veto tag
//   a-miss   : only b fired (a below threshold)   <- potential lost muon
//   b-miss   : only a fired
//   both-miss: neither fired
// and colours the box by the pair efficiency
//   eff = AND / (AND + a-miss + b-miss)
// i.e. of the events where at least one PMT of the pair fired, how often the
// AND actually formed. A low value means that panel is losing tags to a
// single-sided dropout, which is the quantity that matters for whether the
// "same-panel AND" veto definition is costing us real muons.
//
// Usage:  root -l -b -q 'SADCLayout.C+("004237")'
#include <iostream>
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TColor.h"
#include "TString.h"
#include "TVectorD.h"
#include "./essential/PathCondition.h"

struct Slot {
    const char* name;       // position label
    int   panel;            // config panel index (-1 = unmatched)
    double x1, y1, x2, y2;  // NDC box
    bool  vertical;         // side panels: stack text tighter
};

void SADCLayout(TString tag) {
    gStyle->SetOptStat(0);
    gStyle->SetTextFont(132);
    char tagc[200]; sprintf(tagc, "%s", tag.Data());

    TString inName = Form("/scratch/junkyo/SampleFiles/Monitor/SADC_hists_Run%s.root", tagc);
    TFile *f = TFile::Open(inName, "READ");
    if (!f || f->IsZombie()) { std::cout << "[ERROR] missing " << inName << " -- run SADCScan.C first\n"; return; }

    TVectorD *vPid = (TVectorD*)f->Get("vPid");
    int pid[30] = {0};
    if (vPid) for (int c = 0; c < 30; c++) pid[c] = (int)(*vPid)[c];

    TH2D *hDrop; f->GetObject("hDropoutCause", hDrop);
    TH1D *hPanelQ[15];
    for (int p = 0; p < 15; p++) f->GetObject(Form("hPanelQ%d", p), hPanelQ[p]);
    if (!hDrop) { std::cout << "[ERROR] hDropoutCause missing\n"; return; }

    double andN[15], aMiss[15], bMiss[15], bothMiss[15], eff[15];
    for (int p = 0; p < 15; p++) {
        andN[p]     = hPanelQ[p] ? hPanelQ[p]->GetEntries() : 0;
        aMiss[p]    = hDrop->GetBinContent(hDrop->GetXaxis()->FindBin(0.0), hDrop->GetYaxis()->FindBin((double)p));
        bothMiss[p] = hDrop->GetBinContent(hDrop->GetXaxis()->FindBin(1.0), hDrop->GetYaxis()->FindBin((double)p));
        bMiss[p]    = hDrop->GetBinContent(hDrop->GetXaxis()->FindBin(2.0), hDrop->GetYaxis()->FindBin((double)p));
        double den  = andN[p] + aMiss[p] + bMiss[p];
        eff[p]      = (den > 0) ? andN[p] / den : -1;
    }
    f->Close();

    // ---- physical layout ----------------------------------------------------
    // Top group (3 bars, incl. TOP CENTER) and second group (3 bars) sit above
    // the target; three vertical panels on each side; three bars underneath.
    const double barX1 = 0.28, barX2 = 0.72;
    Slot slots[15] = {
        // top group: rows are (layout-left PMT / layout-right PMT)
        {"TOP  5 / 4",    3,  barX1, 0.895, barX2, 0.960, false},
        {"TOP CENTER 18/2", 4, barX1, 0.825, barX2, 0.890, false},
        {"TOP  3 / 1",    5,  barX1, 0.755, barX2, 0.820, false},
        // second group
        {"30 / 15",       2,  barX1, 0.670, barX2, 0.735, false},
        {"24 / 9",        1,  barX1, 0.600, barX2, 0.665, false},
        {"27 / 38",       0,  barX1, 0.530, barX2, 0.595, false},
        // left side (outer -> inner)
        {"28 / 29",       9,  0.030, 0.230, 0.115, 0.480, true},
        {"26 / 11",      10,  0.120, 0.230, 0.205, 0.480, true},
        {"25 / 23",      11,  0.210, 0.230, 0.295, 0.480, true},
        // right side (inner -> outer)
        {"20 / 6",       14,  0.705, 0.230, 0.790, 0.480, true},
        {"16 / 17",      13,  0.795, 0.230, 0.880, 0.480, true},
        {"21 / 13",      12,  0.885, 0.230, 0.970, 0.480, true},
        // bottom group
        {"22? / 12",      6,  barX1, 0.140, barX2, 0.205, false},
        {"10 / 7",        7,  barX1, 0.070, barX2, 0.135, false},
        {"8 / 19",        8,  barX1, 0.000, barX2, 0.065, false},
    };

    TCanvas *c = new TCanvas("cLayout", "VETO layout response", 1500, 1150);
    c->cd();

    // colour scale: efficiency 0.5 (red) -> 1.0 (green)
    auto effColor = [](double e) -> int {
        if (e < 0) return kGray;
        double t = (e - 0.5) / 0.5;
        if (t < 0) t = 0; if (t > 1) t = 1;
        return TColor::GetColor((float)(1.0 - t * 0.75), (float)(0.35 + t * 0.55), (float)0.35);
    };

    TLatex tx; tx.SetNDC(); tx.SetTextFont(132);

    for (const Slot& s : slots) {
        int p = s.panel;
        TBox *b = new TBox(s.x1, s.y1, s.x2, s.y2);
        b->SetFillColor(effColor(p >= 0 ? eff[p] : -1));
        b->SetLineColor(kBlack); b->SetLineWidth(2);
        b->Draw("l");

        double cx = 0.5 * (s.x1 + s.x2), cy = 0.5 * (s.y1 + s.y2);
        int a = (p >= 0) ? pid[2*p] : 0, bb = (p >= 0) ? pid[2*p+1] : 0;

        if (!s.vertical) {
            tx.SetTextAlign(12);
            tx.SetTextSize(0.019);
            tx.DrawLatex(s.x1 + 0.012, cy + 0.016, Form("#bf{%s}  (Panel %d)", s.name, p));
            tx.SetTextSize(0.016);
            tx.DrawLatex(s.x1 + 0.012, cy - 0.012,
                Form("AND %.0f   PMT%d-miss %.0f   PMT%d-miss %.0f   both %.0f",
                     andN[p], a, aMiss[p], bb, bMiss[p], bothMiss[p]));
            tx.SetTextAlign(32);
            tx.SetTextSize(0.021);
            tx.DrawLatex(s.x2 - 0.012, cy, Form("#bf{eff %.3f}", eff[p]));
        } else {
            tx.SetTextAlign(22);
            tx.SetTextSize(0.016);
            tx.DrawLatex(cx, s.y2 - 0.030, Form("#bf{%s}", s.name));
            tx.DrawLatex(cx, s.y2 - 0.058, Form("Panel %d", p));
            tx.SetTextSize(0.014);
            tx.DrawLatex(cx, cy + 0.020, Form("AND %.0f", andN[p]));
            tx.DrawLatex(cx, cy - 0.005, Form("PMT%d- %.0f", a, aMiss[p]));
            tx.DrawLatex(cx, cy - 0.030, Form("PMT%d- %.0f", bb, bMiss[p]));
            tx.DrawLatex(cx, cy - 0.055, Form("both %.0f", bothMiss[p]));
            tx.SetTextSize(0.018);
            tx.DrawLatex(cx, s.y1 + 0.025, Form("#bf{eff %.3f}", eff[p]));
        }
    }

    // target volume sketch between the side panels
    TBox *tgt = new TBox(0.305, 0.245, 0.695, 0.465);
    tgt->SetFillColorAlpha(kGray, 0.25); tgt->SetLineColor(kBlack); tgt->SetLineStyle(2);
    tgt->Draw("l");
    tx.SetTextAlign(22); tx.SetTextSize(0.024);
    tx.DrawLatex(0.5, 0.375, "#bf{TARGET}   (PMT B  #minus  PMT A)");
    tx.SetTextSize(0.016);
    tx.DrawLatex(0.5, 0.330, "left side panels                     right side panels");

    tx.SetTextAlign(12); tx.SetTextSize(0.020);
    tx.DrawLatex(0.02, 0.988, Form("#bf{Run %s  #minus  VETO panel response, detector layout view}", tagc));
    tx.SetTextSize(0.015);
    tx.DrawLatex(0.02, 0.508,
        "eff = AND / (AND + single-side miss).  Box colour: red = low, green = 1.0");
    tx.SetTextColor(kRed+2); tx.SetTextSize(0.014);
    tx.DrawLatex(0.02, 0.215,
        "note: bottom row-1 is PMT22 in the layout drawing but PMT33 (ch13, THR900) in the DAQ config");
    tx.SetTextColor(kBlack);

    TString out = Form(RESULT_DIR "SADC_LayoutResponse_Run%s.pdf", tagc);
    c->SaveAs(out);
    std::cout << "[OUTPUT] " << out << "\n";

    printf("\n  position          panel   AND        missA      missB     both       eff\n");
    for (const Slot& s : slots) {
        int p = s.panel;
        printf("  %-16s  %5d  %9.0f  %9.0f  %9.0f  %9.0f   %.4f\n",
               s.name, p, andN[p], aMiss[p], bMiss[p], bothMiss[p], eff[p]);
    }
}

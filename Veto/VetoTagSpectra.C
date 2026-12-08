#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TGraph.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/LangausFit.h"
#include <vector>
#include <algorithm>

// VETO PMT spectra in IBD runs (C1) for four muon tags, per PMT, with the Landau(x)Gauss MPV of each, and tag rates.
// sat: inner PMT A or B saturated. m2: >= 2 panels with both PMTs triggered (this one included).
// oth: another panel with PMT1+PMT2 ADC > 1000. both: sat and oth. veto: sat | m2 | any panel > 1000.
// Input: tag_<run>.root from VetoTagHist.C.
static const char* TG_DIR = "results/misc/veto_pmt_history/tags/";
static const char* TG_OUT = "results/ibd_background/VetoPMT_TagSpectra";
static const int vetoOf[15] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 14, 13};

struct TagSet { TH1D* h[5][30] = {{nullptr}}; TH1D *pid = nullptr, *thr = nullptr; double live = 0, ev[6] = {0}; int nrun = 0; };
static void tgLoad(TagSet& S, int lo, int hi) {
    const char* tn[5] = {"sat_", "m2_", "oth_", "both_", "veto_"};
    for (int r = lo; r <= hi; r++) {
        TFile f(Form("%stag_%d.root", TG_DIR, r)); if (f.IsZombie()) continue; S.nrun++;
        TH1D* pid = (TH1D*)f.Get("pid");
        if (!S.pid) { S.pid = (TH1D*)pid->Clone(Form("pid_%d", lo)); S.thr = (TH1D*)f.Get("thr")->Clone(Form("thr_%d", lo)); }
        for (int c = 0; c < 30; c++) if (pid->GetBinContent(c + 1) != S.pid->GetBinContent(c + 1)) printf("run %d ch %d: PID %.0f differs from %.0f\n", r, c, pid->GetBinContent(c + 1), S.pid->GetBinContent(c + 1));
        S.live += ((TH1D*)f.Get("live"))->GetBinContent(1);
        TH1D* cn = (TH1D*)f.Get("cnt"); for (int k = 0; k < 6; k++) S.ev[k] += cn->GetBinContent(k + 1);
        for (int t = 0; t < 5; t++) for (int c = 0; c < 30; c++) { TH1D* g = (TH1D*)f.Get(Form("%s%d", tn[t], c));
            if (!S.h[t][c]) S.h[t][c] = (TH1D*)g->Clone(Form("h%d_%d_%d", lo, t, c)); else S.h[t][c]->Add(g); }
    }
}
// per-panel rates (both PMTs of the panel above THR) and event-level rates, one page
static void tgTable(const TagSet& S, const char* title, const TString& svg) {
    TCanvas* ct = new TCanvas(Form("cR%s", svg.Data()), "", 1800, 1500); ct->cd();
    TLatex tl; tl.SetNDC(); tl.SetTextFont(132);
    tl.SetTextAlign(22); tl.SetTextSize(0.034); tl.DrawLatex(0.5, 0.965, Form("Tag rates [Hz], %s", title)); tl.SetTextSize(0.028);
    const double cx[6] = {0.08, 0.22, 0.38, 0.54, 0.70, 0.87};
    const char* hd[6] = {"VETO #", "PMT ID", "saturated", "#geq 2 panels", "#splitline{other panel}{   > 1000}", "#splitline{muon veto}{(any of 3)}"};
    const int ti[4] = {0, 1, 2, 4};
    double y = 0.905; for (int k = 0; k < 6; k++) tl.DrawLatex(cx[k], y, hd[k]);
    TLine ln; ln.SetNDC(); ln.SetLineWidth(2); ln.DrawLineNDC(0.04, y - 0.03, 0.96, y - 0.03);
    y -= 0.07;
    for (int v = 1; v <= 15; v++) {
        int c = -1; for (int k = 0; k < 15; k++) if (vetoOf[k] == v) c = 2 * k; if (c < 0) continue;
        tl.DrawLatex(cx[0], y, Form("%d", v)); tl.DrawLatex(cx[1], y, Form("%d, %d", (int)S.pid->GetBinContent(c + 1), (int)S.pid->GetBinContent(c + 2)));
        for (int t = 0; t < 4; t++) tl.DrawLatex(cx[t + 2], y, S.h[ti[t]][c] ? Form("%.3f", S.h[ti[t]][c]->GetEntries() / S.live) : "-");
        y -= 0.037;
    }
    ln.DrawLineNDC(0.04, y + 0.018, 0.96, y + 0.018);
    y -= 0.03;
    const char* en[5] = {"saturated", "#geq 2 panels", "any panel > 1000", "#geq 2 panels only (no saturation, no panel > 1000)", "muon veto (any of the 3 above)"}; const int ei[5] = {0, 1, 2, 4, 5};
    for (int k = 0; k < 5; k++) { tl.SetTextAlign(12); tl.DrawLatex(0.20, y, en[k]); tl.SetTextAlign(32); tl.DrawLatex(0.80, y, Form("%.3f", S.ev[ei[k]] / S.live)); y -= 0.037; }
    ln.DrawLineNDC(0.04, y + 0.018, 0.96, y + 0.018);
    ct->Print(svg, "svg");
}

void VetoTagSpectra() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TagSet C1, C24, C5; tgLoad(C1, 4237, 4334); tgLoad(C24, 4340, 4346); tgLoad(C5, 4347, 4363);
    const int NT = 4;
    const char* name[NT] = {"saturated", "#geq 2 panels", "other panel > 1000", "saturated & other > 1000"}; int col[NT] = {kOrange + 7, kAzure + 2, kGreen + 2, kMagenta + 1};
    TH1D* (*h)[30] = C1.h; TH1D *hp = C1.pid, *ht = C1.thr;
    TString hdr = Form("IBD runs C1 (%d runs)", C1.nrun);
    double mpv[NT][30] = {{0}}, nev[NT][30] = {{0}};
    TH1D* big[NT] = {nullptr}; double bigX = 1000, bigY = 0;   // first PMT kept for its own page
    TCanvas* cv = new TCanvas("cT", "", 2400, 1700); cv->Divide(6, 5, 0.003, 0.004);
    for (int c = 0; c < 30; c++) {
        cv->cd(c + 1); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.1);
        double ymax = 0, xmax = 1000; TH1D* d[NT] = {nullptr};
        for (int t = 0; t < NT; t++) {
            if (!h[t][c] || h[t][c]->GetEntries() < 100) continue;
            TH1D* g = (TH1D*)h[t][c]->Clone(Form("g%d_%d", t, c)); g->Rebin(2); nev[t][c] = g->GetEntries();
            LGFit r = langausFit(g, Form("lt%d_%d", t, c)); if (r.ok && r.mpv > ht->GetBinContent(c + 1)) mpv[t][c] = r.mpv;
            if (g->GetEntries() < 20000) g->Rebin(5);
            g->Scale(1. / g->Integral() / (g->GetBinWidth(1) / 20.));   // per 20 ADC, also for the 100 ADC bins
            d[t] = g; ymax = std::max(ymax, g->GetMaximum()); if (t == 0) xmax = std::max({1500., 4.5 * mpv[0][c], 5 * ht->GetBinContent(c + 1)});   // THR-based range when the MPV is n/a
        }
        if (c == 0) { for (int t = 0; t < NT; t++) if (d[t]) big[t] = (TH1D*)d[t]->Clone(Form("big%d", t)); bigX = xmax; bigY = ymax; }
        bool first = true;
        for (int t = 0; t < NT; t++) {
            if (!d[t]) continue;
            d[t]->SetLineColor(col[t]); d[t]->SetLineWidth(1); d[t]->SetFillColorAlpha(col[t], 0.25);
            if (first) { d[t]->SetTitle(Form("PID %d  (VETO #%d), THR %.0f;ADC;Events / 20 ADC (area = 1)", (int)hp->GetBinContent(c + 1), vetoOf[c / 2], ht->GetBinContent(c + 1)));
                d[t]->GetXaxis()->SetRangeUser(0, xmax); d[t]->SetMinimum(0); d[t]->SetMaximum(ymax * 1.3); d[t]->GetXaxis()->SetNdivisions(505);
                d[t]->GetXaxis()->SetLabelSize(0.05); d[t]->GetYaxis()->SetLabelSize(0.05); d[t]->GetXaxis()->SetTitleSize(0.055); d[t]->GetYaxis()->SetTitleSize(0.05);
                d[t]->GetYaxis()->SetNoExponent(); d[t]->GetYaxis()->SetTitleOffset(1.3); d[t]->Draw("hist"); first = false; }
            else d[t]->Draw("hist same");
        }
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.05); tx.SetTextAlign(31);
        for (int t = 0; t < NT; t++) { tx.SetTextColor(col[t]); tx.DrawLatex(0.93, 0.83 - 0.065 * t, mpv[t][c] > 0 ? Form("MPV %.0f", mpv[t][c]) : "MPV n/a"); }
        if (c == 0) { TLegend* lg = new TLegend(0.35, 0.36, 0.97, 0.60); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045); lg->SetHeader(hdr);
            for (int t = 0; t < NT; t++) if (d[t]) lg->AddEntry(d[t], name[t], "f"); lg->Draw(); }
        gPad->RedrawAxis();
    }
    TString p1 = Form("%s_p1.svg", TG_OUT); cv->Print(p1, "svg");
    // first PMT alone on one page
    TCanvas* cb = new TCanvas("cB", "", 1400, 1000); cb->cd(); gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.08);
    bool fb = true;
    for (int t = 0; t < NT; t++) {
        if (!big[t]) continue;
        big[t]->SetLineColor(col[t]); big[t]->SetLineWidth(2); big[t]->SetFillColorAlpha(col[t], 0.25);
        if (fb) { big[t]->SetTitle(Form("PID %d  (VETO #%d), THR %.0f;ADC;Events / 20 ADC (area = 1)", (int)hp->GetBinContent(1), vetoOf[0], ht->GetBinContent(1)));
            big[t]->GetXaxis()->SetRangeUser(0, bigX); big[t]->SetMinimum(0); big[t]->SetMaximum(bigY * 1.3); big[t]->GetXaxis()->SetNdivisions(510);
            big[t]->GetXaxis()->SetLabelSize(0.04); big[t]->GetYaxis()->SetLabelSize(0.04); big[t]->GetXaxis()->SetTitleSize(0.045); big[t]->GetYaxis()->SetTitleSize(0.045);
            big[t]->GetYaxis()->SetNoExponent(); big[t]->GetYaxis()->SetTitleOffset(1.25); big[t]->Draw("hist"); fb = false; }
        else big[t]->Draw("hist same");
    }
    { TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.04); tx.SetTextAlign(31);
      for (int t = 0; t < NT; t++) { tx.SetTextColor(col[t]); tx.DrawLatex(0.95, 0.86 - 0.05 * t, mpv[t][0] > 0 ? Form("MPV %.0f", mpv[t][0]) : "MPV n/a"); }
      TLegend* lg = new TLegend(0.40, 0.48, 0.80, 0.70); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036); lg->SetHeader(hdr);
      for (int t = 0; t < NT; t++) if (big[t]) lg->AddEntry(big[t], name[t], "f"); lg->Draw(); gPad->RedrawAxis(); }
    TString pb = Form("%s_pb.svg", TG_OUT); cb->Print(pb, "svg");
    // summary: MPV of each tag relative to the saturated tag
    TCanvas* cs = new TCanvas("cS", "", 1800, 700); cs->cd(); gPad->SetLeftMargin(0.07); gPad->SetRightMargin(0.02); gPad->SetBottomMargin(0.14);
    TH1D* fr = new TH1D("frT", Form("MPV relative to the saturated tag (%s);PMT ID (VETO #);MPV(tag) / MPV(saturated)", hdr.Data()), 30, 0, 30);
    for (int c = 0; c < 30; c++) fr->GetXaxis()->SetBinLabel(c + 1, Form("%d (#%d)", (int)hp->GetBinContent(c + 1), vetoOf[c / 2]));
    fr->SetMinimum(0); fr->SetMaximum(2.4); fr->GetXaxis()->SetLabelSize(0.035); fr->GetYaxis()->SetTitleOffset(0.7); fr->GetYaxis()->SetTitleSize(0.05); fr->Draw();
    TLine* one = new TLine(0, 1, 30, 1); one->SetLineStyle(2); one->Draw();
    TLegend* lg = new TLegend(0.08, 0.72, 0.60, 0.88); lg->SetNColumns(3); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    int mk[NT] = {24, 25, 26, 27}; double msz[NT] = {2.4, 2.4, 2.6, 3.4};
    for (int t = 1; t < NT; t++) { TGraph* g = new TGraph;
        for (int c = 0; c < 30; c++) if (mpv[0][c] > 0 && mpv[t][c] > 0) g->SetPoint(g->GetN(), c + 0.5, mpv[t][c] / mpv[0][c]);
        g->SetMarkerStyle(mk[t]); g->SetMarkerSize(msz[t]); g->SetMarkerColor(col[t]); g->Draw("P same"); lg->AddEntry(g, name[t], "p"); }
    lg->Draw(); gPad->RedrawAxis();
    TString p2 = Form("%s_p2.svg", TG_OUT); cs->Print(p2, "svg");
    // rate tables per configuration, then event-level rates for all IBD runs
    TString p3 = Form("%s_p3.svg", TG_OUT), p4 = Form("%s_p4.svg", TG_OUT), p5 = Form("%s_p5.svg", TG_OUT);
    tgTable(C1, Form("IBD runs 4237-4334 (C1, %d runs)", C1.nrun), p3);
    tgTable(C5, Form("IBD runs 4347-4363 (C5, %d runs)", C5.nrun), p4);
    TagSet* G[4] = {&C1, &C24, &C5, nullptr}; TagSet A; A.live = C1.live + C24.live + C5.live; A.nrun = C1.nrun + C24.nrun + C5.nrun;
    for (int k = 0; k < 6; k++) A.ev[k] = C1.ev[k] + C24.ev[k] + C5.ev[k]; G[3] = &A;
    TCanvas* ca = new TCanvas("cA", "", 1800, 900); ca->cd();
    TLatex tl; tl.SetNDC(); tl.SetTextFont(132); tl.SetTextAlign(22); tl.SetTextSize(0.055); tl.DrawLatex(0.5, 0.93, "Muon tag rates [Hz], all IBD runs"); tl.SetTextSize(0.045);
    const double cx[5] = {0.27, 0.53, 0.67, 0.81, 0.93};
    const char* gh[4] = {"C1", "C2-C4", "C5", "all"};
    double y = 0.80; for (int g = 0; g < 4; g++) tl.DrawLatex(cx[g + 1], y, Form("#splitline{   %s}{(%d runs)}", gh[g], G[g]->nrun));
    TLine ln; ln.SetNDC(); ln.SetLineWidth(2); ln.DrawLineNDC(0.04, y - 0.07, 0.96, y - 0.07);
    y -= 0.14;
    const char* en[5] = {"saturated", "#geq 2 panels", "any panel > 1000", "#geq 2 panels only (no saturation, no panel > 1000)", "muon veto (any of the 3 above)"}; const int ei[5] = {0, 1, 2, 4, 5};
    for (int k = 0; k < 5; k++) { tl.SetTextAlign(12); tl.DrawLatex(0.06, y, en[k]); tl.SetTextAlign(22);
        for (int g = 0; g < 4; g++) tl.DrawLatex(cx[g + 1], y, Form("%.3f", G[g]->ev[ei[k]] / G[g]->live)); y -= 0.085; }
    ln.DrawLineNDC(0.04, y + 0.04, 0.96, y + 0.04);
    ca->Print(p5, "svg");
    for (TString f : {p1, pb, p2, p3, p4, p5}) gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s", f.Data(), f.Data(), f.Data()));
    TString all; for (TString f : {p1, pb, p2, p3, p4, p5}) all += f + ".pdf ";
    gSystem->Exec(Form("pdfunite %s %s.pdf && rm -f %s", all.Data(), TG_OUT, all.Data()));
    for (TString f : {p1, pb, p2, p3, p4, p5}) gSystem->Exec(Form("rm -f %s", f.Data()));
    printf(" ch  PID VETO  THR |   N sat   MPV |   N m2    MPV |  N oth    MPV |  N both   MPV\n");
    for (int c = 0; c < 30; c++) { printf(" %2d  %3d  #%-2d %5.0f", c, (int)hp->GetBinContent(c + 1), vetoOf[c / 2], ht->GetBinContent(c + 1));
        for (int t = 0; t < NT; t++) printf(" | %7.0f %5.0f", nev[t][c], mpv[t][c]); printf("\n"); }
}

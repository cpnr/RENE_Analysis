#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/LangausFit.h"
#include <map>
#include <vector>
#include <algorithm>

// Surface VETO test (2025, vertical through-going muons) vs IBD runs (target-saturated muons), per PMT ID.
// Usage: root -l -b -q 'Veto/VetoPMTCompare.C+(1950,9999,"C1")'   (9999 = C1 runs 4288-4333, 9998 = C5 runs 4347-4363)
static const char* IN = "results/misc/veto_pmt_history/";
static const char* OUTDIR = "results/ibd_background/";
static const int PID2025[30] = {38, 27, 24, 9, 15, 30, 4, 5, 18, 2, 1, 3, 22, 12, 10, 7, 8, 19, 28, 29, 26, 11, 23, 25, 20, 6, 16, 17, 21, 13};
static const int HV2025[20] = {2023, 2064, 1966, 2184, 2140, 2002, 2008, 1784, 1814, 1965, 1978, 1886, 2097, 2035, 2125, 1946, 2194, 2100, 1995, 2214};

struct Fit { double mpv, sig, chi2, ndf, N; TF1* f; };
static Fit landau(TH1D* h, const char* name) {
    Fit F{0, 0, 0, 0, h->Integral(), nullptr};
    LGFit r = langausFit(h, name); if (!r.ok) return F;
    F.mpv = r.mpv; F.sig = r.w; F.chi2 = r.chi2; F.ndf = r.ndf; F.f = r.f;
    return F;
}

void VetoPMTCompare(int testRun = 1969, int nowRun = 4330, const char* clabel = "C1") {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH1::AddDirectory(false);
    TString tpath = Form("%shistograms_SADC_Data_%06d.root", IN, testRun);
    TFile fT(tpath);
    TFile fN(nowRun == 9999 ? Form("%sunderground_C1_4288_4333.root", IN) : nowRun == 9998 ? Form("%sunderground_C5_4347_4363.root", IN) : Form("%sunderground_%d.root", IN, nowRun));
    TH1D* hpid = (TH1D*)fN.Get("pid"); TH1D* hthr = (TH1D*)fN.Get("thr");
    std::map<int, int> nowCh; for (int c = 0; c < 30; c++) nowCh[(int)hpid->GetBinContent(c + 1)] = c;
    std::vector<int> order; for (int c = 0; c < 18; c++) order.push_back(c);   // 2025 channels 0-17 = VETO #1-#9
    gStyle->SetPaperSize(50, 30);
    TCanvas* cv = new TCanvas("cv", "", 3000, 1800); cv->Divide(6, 3, 0.003, 0.004);
    printf("\n%-4s %-5s %-9s %-9s %-9s %-9s %-7s %-7s\n", "PID", "panel", "MPV2025", "sig2025", "MPVnow", "signow", "ratio", "THRnow");
    FILE* tab = fopen(Form("%stables/pmtcompare_%d_%d.txt", IN, testRun, nowRun), "w");
    printf("test file: %s\n", tpath.Data());
    for (int k = 0; k < 18; k++) {
        int cT = order[k], pid = PID2025[cT];
        TH1D* hT = (TH1D*)fT.Get(Form("h_Qsum_S_%d", cT)); if (!hT) continue;
        hT = (TH1D*)hT->Clone(Form("t%d", k)); hT->Rebin(2);   // 20 ADC/bin
        TH1D* hN = nullptr; int cN = -1;
        if (nowCh.count(pid)) { cN = nowCh[pid]; hN = (TH1D*)((TH1D*)fN.Get(Form("sat_%d", cN)))->Clone(Form("n%d", k)); hN->Rebin(2); }
        Fit FT = landau(hT, Form("flT%d", k)); Fit FN = hN ? landau(hN, Form("flN%d", k)) : Fit{0, 0, 0, 0, 0, nullptr};
        double thrN = cN >= 0 ? hthr->GetBinContent(cN + 1) : 0;
        printf("%-4d %-5s %-9.0f %-9.0f %-9.0f %-9.0f %-7.2f %-7.0f\n", pid, Form("#%d%s", cT / 2 + 1, cT % 2 ? "B" : "A"), FT.mpv, FT.sig, FN.mpv, FN.sig, FT.mpv > 0 ? FN.mpv / FT.mpv : 0, thrN);
        fprintf(tab, "%d %d %.1f %.1f %.1f %.1f %.0f %d\n", pid, cT, FT.mpv, FT.sig, FN.mpv, FN.sig, thrN, HV2025[cT]);
        cv->cd(k + 1); gPad->SetLogx(); gPad->SetLogy(); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.14); gPad->SetRightMargin(0.03);
        hT->GetXaxis()->SetRangeUser(50, 20000); if (hT->Integral() > 0) hT->Scale(1.0 / hT->Integral());
        if (hN && hN->Integral() > 0) hN->Scale(1.0 / hN->Integral());
        double ymax = hT->GetMaximum(); if (hN) ymax = std::max(ymax, hN->GetMaximum());
        hT->SetTitle(Form("PID %d  (2025 VETO #%d%s, now ch %d);PMT ADC;normalized", pid, cT / 2 + 1, cT % 2 ? "B" : "A", cN));
        hT->GetXaxis()->SetTitleSize(0.06); hT->GetYaxis()->SetTitleSize(0.06); hT->GetXaxis()->SetLabelSize(0.05); hT->GetYaxis()->SetLabelSize(0.05); hT->GetYaxis()->SetTitleOffset(1.1);
        hT->GetXaxis()->SetRangeUser(100, 100000); hT->SetMinimum(1e-5); hT->SetMaximum(ymax * 60);
        hT->SetFillColorAlpha(kAzure + 2, 0.4); hT->SetLineColor(kAzure + 2); hT->Draw("hist");
        if (hN) { hN->SetFillColorAlpha(kOrange + 7, 0.4); hN->SetLineColor(kOrange + 7); hN->Draw("hist same"); }
        TLatex t; t.SetNDC(); t.SetTextSize(0.052); t.SetTextFont(132);
        t.DrawLatex(0.18, 0.835, Form("MPV 2025: %.0f", FT.mpv));
        t.DrawLatex(0.18, 0.765, FN.mpv > 0 ? Form("now: %.0f (#times%.2f)", FN.mpv, FN.mpv / FT.mpv) : "now: no Data");
        if (k == 0) { TLegend* lg = new TLegend(0.57, 0.71, 0.97, 0.87); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.033); lg->SetMargin(0.17);
            lg->AddEntry(hT, Form("run %d", testRun), "f"); if (hN) lg->AddEntry(hN, nowRun == 9999 ? "IBD runs 4288-4333" : nowRun == 9998 ? "IBD runs 4347-4363" : Form("IBD run %d", nowRun), "f"); lg->Draw(); }
        gPad->RedrawAxis();
    }
    fclose(tab);
    TString svg = Form("%sVetoPMT_Surface_vs_IBDrun_%s.svg", OUTDIR, clabel); cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", svg.Data()));
    gSystem->Exec(Form("rsvg-convert -f pdf -o %sVetoPMT_Surface_vs_IBDrun_%s.pdf %s && rm -f %s", OUTDIR, clabel, svg.Data(), svg.Data()));
    printf("[VetoPMTCompare] -> %sVetoPMT_Surface_vs_IBDrun_%s.pdf\n", OUTDIR, clabel);
}

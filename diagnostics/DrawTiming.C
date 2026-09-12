// DrawTiming.C  — Pipeline resource usage visualization
// Fill the values below from each Step's output, then run:
//   root -l -b -q DrawTiming.C

#include "TCanvas.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TPad.h"
#include <algorithm>

void DrawTiming() {

    // ── Fill these after running each step ──────────────────────────
    const char* stepName[4] = { "Step1", "Step2", "Step3", "Step4" };

    double realTime[4] = { 0, 0, 0, 0 };   // Real time  [s]
    double cpuPct[4]   = { 0, 0, 0, 0 };   // CPU usage  [%]
    double memRSS[4]   = { 0, 0, 0, 0 };   // Memory RSS [MB]
    double outSize[4]  = { 0, 0, 0, 0 };   // Output file size [MB]
    // ────────────────────────────────────────────────────────────────

    gStyle->SetOptStat(0);
    gStyle->SetFrameLineWidth(2);

    TCanvas *c = new TCanvas("cTiming", "Pipeline Resource Usage", 1400, 900);
    c->Divide(2, 2);

    auto makeH = [&](const char* name, const char* ytitle, Color_t col) {
        TH1D *h = new TH1D(name, Form(";Step;%s", ytitle), 4, 0.5, 4.5);
        for (int i=0;i<4;i++) h->GetXaxis()->SetBinLabel(i+1, stepName[i]);
        h->SetFillColor(col); h->SetFillStyle(1001);
        h->SetLineColor(col); h->SetLineWidth(2);
        h->GetXaxis()->SetLabelFont(132); h->GetXaxis()->SetLabelSize(0.07);
        h->GetYaxis()->SetLabelFont(132); h->GetYaxis()->SetTitleFont(132);
        h->GetYaxis()->SetTitleSize(0.055); h->GetYaxis()->SetTitleOffset(1.0);
        h->SetStats(0);
        return h;
    };

    TH1D *hTime = makeH("hTime", "Real Time [s]",    kBlue+1);
    TH1D *hCPU  = makeH("hCPU",  "CPU Usage [%]",    kRed+1);
    TH1D *hMem  = makeH("hMem",  "Memory RSS [MB]",  kGreen+2);
    TH1D *hSize = makeH("hSize", "Output Size [MB]", kOrange+1);

    for (int i=0;i<4;i++) {
        hTime->SetBinContent(i+1, realTime[i]);
        hCPU ->SetBinContent(i+1, cpuPct[i]);
        hMem ->SetBinContent(i+1, memRSS[i]);
        hSize->SetBinContent(i+1, outSize[i]);
    }

    auto drawPad = [&](int pad, TH1D* h, const char* title, double vals[]) {
        c->cd(pad);
        gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.15);
        h->SetTitle(title); h->SetTitleFont(132);
        double ymax = *std::max_element(vals, vals+4);
        h->SetMaximum(ymax > 0 ? ymax * 1.35 : 10);
        h->SetMinimum(0);
        h->Draw("BAR2");
        TLatex tex; tex.SetTextFont(132); tex.SetTextSize(0.055); tex.SetTextAlign(21);
        for (int i=0;i<4;i++)
            if (vals[i] > 0)
                tex.DrawLatex(i+1, vals[i] + h->GetMaximum()*0.02,
                              Form("%.0f", vals[i]));
    };

    drawPad(1, hTime, "Real Time",    realTime);
    drawPad(2, hCPU,  "CPU Usage",    cpuPct);
    drawPad(3, hMem,  "Memory (RSS)", memRSS);
    drawPad(4, hSize, "Output Size",  outSize);

    c->SaveAs("PipelineTiming.pdf");
    printf("\n  Saved: PipelineTiming.pdf\n");
}

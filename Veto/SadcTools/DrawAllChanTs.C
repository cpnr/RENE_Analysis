#include <TFile.h>
#include <TVectorD.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLine.h>
#include <TLatex.h>

// Per-channel SADC trigger rate vs subrun, for the whole run, from the summary
// produced by allchan_timeseries.C. Laid out 4x4 so each row of pads holds
// exactly two complete VETO panels (a panel is two PMTs: ch 2p and 2p+1).
void DrawAllChanTs(const char* inFile = "results/misc/AllChanTs.root", int run = 4237){
  TFile f(inFile);
  if (f.IsZombie()) { printf("[ERROR] cannot open %s\n", inFile); return; }
  TVectorD *vSub = (TVectorD*)f.Get("vSub");
  TVectorD *vPid = (TVectorD*)f.Get("vPid");
  TVectorD *vThr = (TVectorD*)f.Get("vThr");
  if (!vSub || !vPid || !vThr) { printf("[ERROR] missing vectors\n"); return; }
  int n = vSub->GetNrows();

  TGraph *g[30];
  for (int ch = 0; ch < 30; ch++) {
    TVectorD *vR = (TVectorD*)f.Get(Form("vRate%d", ch));
    g[ch] = new TGraph(n);
    for (int i = 0; i < n; i++) g[ch]->SetPoint(i, (*vSub)[i], (*vR)[i]);
    g[ch]->SetMarkerStyle(20); g[ch]->SetMarkerSize(0.5);
    g[ch]->SetLineColor(kBlue+1); g[ch]->SetMarkerColor(kBlue+1);
  }

  gStyle->SetOptStat(0);
  for (int part = 0; part < 2; part++) {
    int chStart = part*16, chEnd = std::min(30, chStart+16);
    TCanvas *c = new TCanvas(Form("cts%d",part), "SADC rate vs subrun", 2400, 1800);
    c->Divide(4,4,0.002,0.002);
    for (int ch = chStart; ch < chEnd; ch++) {
      c->cd(ch-chStart+1);
      gPad->SetTopMargin(0.14); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13);
      g[ch]->SetTitle(Form("panel%02d  PID%d (THR%d);subrun;Rate [Hz]", ch/2, (int)(*vPid)[ch], (int)(*vThr)[ch]));
      g[ch]->Draw("APL");
      g[ch]->GetXaxis()->SetLabelSize(0.05); g[ch]->GetYaxis()->SetLabelSize(0.05);
      g[ch]->GetXaxis()->SetTitleSize(0.055); g[ch]->GetYaxis()->SetTitleSize(0.055);
      g[ch]->GetYaxis()->SetTitleOffset(1.15);
      gPad->SetTitle("");
      // mark the PID24 spike window so every pad shares the same reference
      double ymin = gPad->GetUymin(), ymax = gPad->GetUymax();
      TLine *l1 = new TLine(5551, ymin, 5551, ymax); l1->SetLineColor(kRed); l1->SetLineStyle(2); l1->Draw();
      TLine *l2 = new TLine(6520, ymin, 6520, ymax); l2->SetLineColor(kRed); l2->SetLineStyle(2); l2->Draw();
    }
    c->SaveAs(Form("results/SADC_RateVsSubrun_Run%06d_part%d.pdf", run, part+1));
    printf("[SAVED] results/SADC_RateVsSubrun_Run%06d_part%d.pdf\n", run, part+1);
  }
}

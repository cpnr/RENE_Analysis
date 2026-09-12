#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/helper_functions.cc"

// SADC per-channel S_ADC spectra, normal vs spike subrun.
// Laid out 4 columns x 4 rows = 16 pads: a VETO panel is two PMTs (ch 2p, 2p+1),
// so each row of 4 pads holds exactly two complete panels and no panel is ever
// split across a row boundary. 30 channels -> 2 canvases (16 + 14 pads).
void spec_grid_4x4(int normalSub = 100, int spikeSub = 5751, int run = 4237){
  char rs[16]; sprintf(rs, "%06d", run);
  int samples[2] = {normalSub, spikeSub};
  int colors[2] = {kBlack, kRed+1};

  TH1D* h[2][30];
  int pid[30]={0}, thr[30]={0};

  for (int k = 0; k < 2; k++) {
    TChain c("Event");
    c.Add(Form("/scratch/RAW/%s/PRD/PRD_%s.%05d.root", rs, rs, samples[k]));
    c.SetBranchStatus("*", 0);
    c.SetBranchStatus("S_Triggered", 1);
    c.SetBranchStatus("S_ADC", 1);
    setbranch(&c);
    Long64_t n = c.GetEntries();
    for (int ch = 0; ch < 30; ch++) h[k][ch] = new TH1D(Form("h_%d_%d",k,ch), "", 100, 0, 4000);
    for (Long64_t i = 0; i < n; i++) {
      c.GetEntry(i);
      for (int ch = 0; ch < 30; ch++) if (Sbit[ch]) h[k][ch]->Fill(Sadc[ch]);
    }
    for (int ch = 0; ch < 30; ch++) {
      pid[ch]=Spid[ch]; thr[ch]=Sthr[ch];
      h[k][ch]->SetLineColor(colors[k]); h[k][ch]->SetLineWidth(2);
    }
  }

  gStyle->SetOptStat(0);
  for (int part = 0; part < 2; part++) {
    int chStart = part * 16;
    int chEnd   = std::min(30, chStart + 16);
    TCanvas *c1 = new TCanvas(Form("cg%d",part), "SADC per-channel spectra", 2400, 1800);
    c1->Divide(4, 4, 0.002, 0.002);
    for (int ch = chStart; ch < chEnd; ch++) {
      c1->cd(ch - chStart + 1);
      gPad->SetLogy(); gPad->SetTopMargin(0.14); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.12);
      double ymax = std::max(h[0][ch]->GetMaximum(), h[1][ch]->GetMaximum());
      if (ymax <= 0) ymax = 1;
      h[0][ch]->SetMaximum(ymax*3); h[0][ch]->SetMinimum(0.5);
      // panel index makes the 2-PMT grouping explicit in the pad title
      h[0][ch]->SetTitle(Form("panel%02d  PID%d (THR%d);S_ADC;", ch/2, pid[ch], thr[ch]));
      h[0][ch]->GetXaxis()->SetLabelSize(0.055); h[0][ch]->GetYaxis()->SetLabelSize(0.05);
      h[0][ch]->GetXaxis()->SetTitleSize(0.06);
      h[0][ch]->SetTitleSize(0.075, "T");
      h[0][ch]->Draw("HIST");
      h[1][ch]->Draw("HIST SAME");
    }
    c1->cd(0);
    TLegend *leg = new TLegend(0.01, 0.965, 0.32, 0.997);
    leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.011);
    leg->AddEntry(h[0][0], Form("sub%05d normal", normalSub), "l");
    leg->AddEntry(h[1][0], Form("sub%05d spike",  spikeSub),  "l");
    leg->Draw();
    c1->SaveAs(Form("results/SADC_Spectrum_4x4_Run%s_part%d.pdf", rs, part+1));
    printf("[SAVED] results/SADC_Spectrum_4x4_Run%s_part%d.pdf\n", rs, part+1);
  }
}

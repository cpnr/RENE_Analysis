#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/helper_functions.cc"
void spec_grid2(){
  int samples[2] = {5540, 6000};
  const char* label[2] = {"normal", "spike"};
  int colors[2] = {kBlack, kRed+1};

  TH1D* h[2][30];
  int pid[30]={0}, thr[30]={0};

  for (int k = 0; k < 2; k++) {
    TChain c("Event");
    c.Add(Form("/scratch/RAW/004237/PRD/PRD_004237.%05d.root", samples[k]));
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
    for (int ch = 0; ch < 30; ch++) { pid[ch]=Spid[ch]; thr[ch]=Sthr[ch]; h[k][ch]->SetLineColor(colors[k]); h[k][ch]->SetLineWidth(2); }
  }

  gStyle->SetOptStat(0);
  // Split into two canvases of 15 channels (3x5) each, larger per-pad size.
  for (int half = 0; half < 2; half++) {
    TCanvas *c1 = new TCanvas(Form("c%d",half), "SADC per-channel spectra", 2600, 1800);
    c1->Divide(3,5,0.002,0.002);
    for (int j = 0; j < 15; j++) {
      int ch = half*15 + j;
      c1->cd(j+1);
      gPad->SetLogy(); gPad->SetTopMargin(0.16); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.11);
      double ymax = std::max(h[0][ch]->GetMaximum(), h[1][ch]->GetMaximum());
      h[0][ch]->SetMaximum(ymax*3); h[0][ch]->SetMinimum(0.5);
      h[0][ch]->SetTitle(Form("PID%d (THR%d);S_ADC;", pid[ch], thr[ch]));
      h[0][ch]->GetXaxis()->SetLabelSize(0.06); h[0][ch]->GetYaxis()->SetLabelSize(0.055);
      h[0][ch]->SetTitleSize(0.09, "T");
      h[0][ch]->Draw("HIST");
      h[1][ch]->Draw("HIST SAME");
    }
    c1->cd(0);
    TLegend *leg = new TLegend(0.01,0.965,0.30,0.995);
    leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.012);
    leg->AddEntry(h[0][0], "sub05540 normal", "l");
    leg->AddEntry(h[1][0], "sub06000 spike", "l");
    leg->Draw();
    c1->SaveAs(Form("results/SADC_Spectrum_PerChannel_Run004237_part%d.pdf", half+1));
    printf("[SAVED] results/SADC_Spectrum_PerChannel_Run004237_part%d.pdf\n", half+1);
  }
}

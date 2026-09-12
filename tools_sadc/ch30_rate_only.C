#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/helper_functions.cc"
void ch30_rate_only(){
  int samples[2] = {100, 5751};   // normal, spike(peak)
  const char* label[2] = {"Normal (sub00100)", "Spike (sub05751)"};
  long cnt[2][30] = {{0}};
  int pid[30] = {0}; int thr[30] = {0};

  for (int k = 0; k < 2; k++) {
    TChain ch("Event");
    ch.Add(Form("/scratch/RAW/004237/PRD/PRD_004237.%05d.root", samples[k]));
    ch.SetBranchStatus("*", 0);
    ch.SetBranchStatus("S_Triggered", 1);
    setbranch(&ch);
    Long64_t n = ch.GetEntries();
    for (Long64_t i = 0; i < n; i++) {
      ch.GetEntry(i);
      for (int c = 0; c < 30; c++) if (Sbit[c]) cnt[k][c]++;
    }
    for (int c = 0; c < 30; c++) { pid[c] = Spid[c]; thr[c] = Sthr[c]; }
  }

  gStyle->SetOptStat(0);
  TH1D *hN = new TH1D("hN", "", 30, 0, 30);
  TH1D *hS = new TH1D("hS", "", 30, 0, 30);
  double maxRate = 0;
  for (int c = 0; c < 30; c++) {
    double rN = cnt[0][c] / 60.0, rS = cnt[1][c] / 60.0;
    hN->SetBinContent(c+1, rN); hS->SetBinContent(c+1, rS);
    maxRate = std::max({maxRate, rN, rS});
    hN->GetXaxis()->SetBinLabel(c+1, Form("PID%d(%d)", pid[c], thr[c]));
  }

  TCanvas *c1 = new TCanvas("c1", "SADC per-channel rate", 1400, 700);
  c1->SetLeftMargin(0.07); c1->SetRightMargin(0.03);
  c1->SetTopMargin(0.10); c1->SetBottomMargin(0.20);
  // no grid: SetGridy() intentionally not called

  hN->SetTitle("SADC channel Rate: PMT ID(THR)  [Run 004237]  norm=sub00100, spike=sub05751(peak);;Rate [Hz]");
  hN->SetLineColor(kBlack); hN->SetLineWidth(2); hN->SetFillColorAlpha(kBlack, 0.15);
  hS->SetLineColor(kRed+1); hS->SetLineWidth(2); hS->SetFillColorAlpha(kRed+1, 0.25);
  hN->GetXaxis()->LabelsOption("v"); hN->GetXaxis()->SetLabelSize(0.035);
  hN->GetYaxis()->SetTitleSize(0.045); hN->GetYaxis()->SetLabelSize(0.035); hN->GetYaxis()->SetTitleOffset(0.75);
  hN->SetMaximum(maxRate * 1.25);
  hN->SetMinimum(0);
  hN->Draw("HIST");
  hS->Draw("HIST SAME");

  // Small legend, placed inside the frame (upper area, left of the peak bin's
  // empty space) rather than spanning across the title.
  TLegend *leg = new TLegend(0.30, 0.80, 0.55, 0.90);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.028);
  leg->AddEntry(hN, label[0], "f");
  leg->AddEntry(hS, label[1], "f");
  leg->Draw();

  c1->SaveAs("results/SADC_ChannelRate_Run004237_Normal_vs_Spike.pdf");
  printf("[SAVED] results/SADC_ChannelRate_Run004237_Normal_vs_Spike.pdf\n");
}

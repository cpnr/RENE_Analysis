#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/helper_functions.cc"
void spec_final(){
  int samples[2] = {5540, 6000};
  const char* label[2] = {"sub05540 (normal)", "sub06000 (spike)"};
  int ch = 3; // PID24, THR150

  TH1D* h[2]; int colors[2]={kBlack, kRed+1};
  for (int k=0;k<2;k++){
    TChain c("Event");
    c.Add(Form("/scratch/RAW/004237/PRD/PRD_004237.%05d.root", samples[k]));
    c.SetBranchStatus("*",0); c.SetBranchStatus("S_Triggered",1); c.SetBranchStatus("S_ADC",1);
    setbranch(&c);
    Long64_t n=c.GetEntries();
    h[k]=new TH1D(Form("h%d",k),"",150,0,3000);
    for (Long64_t i=0;i<n;i++){ c.GetEntry(i); if(Sbit[ch]) h[k]->Fill(Sadc[ch]); }
    h[k]->SetLineColor(colors[k]); h[k]->SetLineWidth(2);
  }
  gStyle->SetOptStat(0);
  double ymax = std::max(h[0]->GetMaximum(), h[1]->GetMaximum());

  TCanvas *c1=new TCanvas("c1","",1100,800);
  c1->SetLeftMargin(0.11); c1->SetTopMargin(0.10);
  // no SetGrid* calls -- no grid on either pad

  // ---- main pad: linear scale, headroom so the peak bin isn't clipped ----
  h[0]->SetTitle("SADC integrated charge spectrum: ch03 (PID24, THR150) -- Run 004237;S_ADC [counts];Entries");
  h[0]->SetMaximum(ymax * 1.15);
  h[0]->SetMinimum(0);
  h[0]->Draw("HIST");
  h[1]->Draw("HIST SAME");

  // ---- inset: log scale, upper-right, with legend placed BELOW it ----
  TPad *pin = new TPad("pin","",0.47,0.42,0.89,0.82);
  pin->SetLeftMargin(0.16); pin->SetRightMargin(0.03);
  pin->SetTopMargin(0.08); pin->SetBottomMargin(0.16);
  pin->SetLogy();
  pin->Draw();
  pin->cd();
  TH1D *h0log = (TH1D*)h[0]->Clone("h0log");
  TH1D *h1log = (TH1D*)h[1]->Clone("h1log");
  h0log->SetTitle(";S_ADC;Entries");
  h0log->SetMinimum(0.5); h0log->SetMaximum(ymax*3);
  h0log->GetXaxis()->SetLabelSize(0.07); h0log->GetYaxis()->SetLabelSize(0.07);
  h0log->GetXaxis()->SetTitleSize(0.08); h0log->GetYaxis()->SetTitleSize(0.08);
  h0log->GetYaxis()->SetTitleOffset(0.9);
  h0log->Draw("HIST");
  h1log->Draw("HIST SAME");

  c1->cd();
  TLegend *leg = new TLegend(0.47, 0.30, 0.89, 0.41);
  leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.03);
  leg->AddEntry(h[0], label[0], "l");
  leg->AddEntry(h[1], label[1], "l");
  leg->Draw();

  c1->SaveAs("results/SADC_Spectrum_ch03_PID24_big.pdf");
  printf("[SAVED]\n");
}

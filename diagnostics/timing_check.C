#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "./essential/AnalysisCondition.h"
#include <iostream>

void timing_check(int run=4221){
  char rs[32]; sprintf(rs,"%06d",run);
  TFile*f=TFile::Open(Form("/scratch/junkyo/SampleFiles/Step3/step4_Run%s.root",rs));
  TTree*tOn=(TTree*)f->Get("T_IBD");
  TTree*tAc=(TTree*)f->Get("T_IBD_Acci");
  IBD_Pair p;

  TH1D*hOn=new TH1D("hOn","",150,0,300);
  tOn->SetBranchAddress("pair",&p);
  for(Long64_t i=0;i<tOn->GetEntries();i++){tOn->GetEntry(i);hOn->Fill(p._dt_coinc);}
  TH1D*hAc=new TH1D("hAc","",150,0,300);
  tAc->SetBranchAddress("pair",&p);
  double acMin=1e9,acMax=-1e9;
  for(Long64_t i=0;i<tAc->GetEntries();i++){tAc->GetEntry(i);hAc->Fill(p._dt_coinc); if(p._dt_coinc<acMin)acMin=p._dt_coinc; if(p._dt_coinc>acMax)acMax=p._dt_coinc;}

  std::cout<<"\n=== AmBe Run "<<rs<<" Timing ===\n";
  std::cout<<Form("On-time=%lld  Acci=%lld\n",tOn->GetEntries(),tAc->GetEntries());
  std::cout<<Form("Acci dt range: %.1f ~ %.1f us  (effective off-time window)\n",acMin,acMax);

  // on-time 비어있는 지점 확인
  int lastNonZero=0;
  for(int b=1;b<=hOn->GetNbinsX();b++) if(hOn->GetBinContent(b)>0) lastNonZero=b;
  std::cout<<Form("On-time 마지막 비제로 dt = %.0f us\n", hOn->GetBinCenter(lastNonZero));

  // 올바른 범위 [2,100]로 재피팅
  TF1*f1=new TF1("f1","[0]*exp(-x/[1])",2,100);
  f1->SetParameters(hOn->GetMaximum(),40);
  hOn->Fit(f1,"RQ0N");
  std::cout<<Form("\n[Fit exp, 2~100us]  tau = %.2f +/- %.2f us   chi2/ndf=%.1f/%d\n",
      f1->GetParameter(1),f1->GetParError(1),f1->GetChisquare(),f1->GetNDF());

  // floor 포함
  TF1*f2=new TF1("f2","[0]*exp(-x/[1])+[2]",2,100);
  f2->SetParameters(hOn->GetMaximum(),40,1); f2->SetParLimits(2,0,1e5);
  hOn->Fit(f2,"RQ0N");
  std::cout<<Form("[Fit exp+C, 2~100us]  tau = %.2f +/- %.2f us   floor=%.2f   chi2/ndf=%.1f/%d\n",
      f2->GetParameter(1),f2->GetParError(1),f2->GetParameter(2),f2->GetChisquare(),f2->GetNDF());

  // acci 분포 구간
  std::cout<<"\nAcci dt 분포(20us bin):\n";
  for(int lo=180; lo<300; lo+=20){
    int b1=hAc->FindBin(lo+0.5),b2=hAc->FindBin(lo+19.5);
    std::cout<<Form("  [%3d-%3d]: %5.0f\n",lo,lo+20,hAc->Integral(b1,b2));
  }
}

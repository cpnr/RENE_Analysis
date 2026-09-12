#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
void vetocheck(){
  // Raw dt-since-last-muon distribution for TARGET-triggered singles, straight
  // from Step1 (before any veto cut is applied), to see how long the
  // muon-correlated excess actually takes to decay to baseline.
  TH1D *h = new TH1D("h", "", 200, 0, 4000);  // 20us bins, 0-4000us
  long nTot=0;
  for (int sid = 0; sid < 300; sid++) {
    TFile* f = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step1/parts/step1_Run004237_sub%05d.root", sid));
    if(!f||f->IsZombie()) continue;
    TTree* t=(TTree*)f->Get("T_Event"); if(!t){f->Close();continue;}
    EventID c0,c1; t->SetBranchAddress("ch0",&c0); t->SetBranchAddress("ch1",&c1);
    Long64_t n=t->GetEntries();
    for(Long64_t i=0;i<n;i++){ t->GetEntry(i);
      if(c0._is_muon) continue;               // muon tag itself, not what we want
      bool tgt = (c0._qsum>-900)||(c1._qsum>-900);
      if(!tgt) continue;                       // only target-triggered singles
      if(c0._dt<0) continue;                   // no muon seen yet this run
      h->Fill(c0._dt);
      nTot++;
    }
    f->Close();
  }
  // baseline: average bin content over [2000,4000]us, well past any plausible correlated tail
  double base=0; int nb=0;
  for(int b=1;b<=h->GetNbinsX();b++){ double x=h->GetBinCenter(b); if(x>2000){base+=h->GetBinContent(b); nb++;} }
  base/=nb;
  printf("ROW total target singles with dt>=0: %ld\n", nTot);
  printf("ROW baseline rate (2000-4000us avg, per 20us bin) = %.1f\n", base);
  printf("ROW  dt[us]bin   count   count/baseline\n");
  for(int b=1;b<=100;b++){ double x=h->GetBinCenter(b);
    if(b%2) continue; // print every other bin (40us steps)
    printf("ROW %7.0f   %6.0f   %.3f\n", x, h->GetBinContent(b), base>0? h->GetBinContent(b)/base:0);
  }
}

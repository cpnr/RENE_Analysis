#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include <cstdio>
#include <map>
// Is the "dead" channel really at the -999 sentinel, or does it hold a genuinely
// NEGATIVE integrated charge?  The earlier filters used _qsum < 0, which cannot
// tell the two apart. _time < 0 means GetBinAbove failed (sentinel path);
// _time >= 0 means the pulse WAS found and the integral itself came out negative.
void NegativeChargeDiag(const char* run="004241", int maxSub=300){
  long n=0, exact999=0, negOther=0, timeNeg=0, timePos=0; int shown=0;
  std::map<int,long> tHist;   // dead._time bucket
  double sumAdc=0;
  for(int s=0;s<maxSub;s++){
    TString f=Form("/scratch/junkyo/SampleFiles/Step1/parts/step1_Run%s_sub%05d.root",run,s);
    if(gSystem->AccessPathName(f)) continue;
    TFile* a=TFile::Open(f); TTree* t=(TTree*)a->Get("T_Event");
    EventID c0,c1; t->SetBranchAddress("ch0",&c0); t->SetBranchAddress("ch1",&c1);
    for(Long64_t i=0;i<t->GetEntries();i++){
      t->GetEntry(i);
      bool m0=(c0._qsum<0), m1=(c1._qsum<0); if(m0==m1) continue;
      const EventID& dead=m0?c0:c1; const EventID& live=m0?c1:c0;
      if(dead._pedestal< -900 || live._qsum<3000) continue;
      n++;
      if(dead._qsum==-999) exact999++; else negOther++;
      if(dead._time<0) timeNeg++; else timePos++;
      int tb = dead._time<0? -1 : (int)(dead._time/50)*50; tHist[tb]++;
      sumAdc+=dead._adc;
      if(shown<10){ printf("VL  sub%05d evt%d ch%d  dead: qsum=%.2f time=%.0f adc=%.1f max=%.1f ped=%.1f | live qsum=%.0f time=%.0f\n",
          s,(int)i,m0?0:1,dead._qsum,dead._time,dead._adc,dead._max,dead._pedestal,live._qsum,live._time); shown++; }
    }
    a->Close();
  }
  printf("VL total %ld | dead qsum == -999 exactly: %ld | other negative: %ld\n",n,exact999,negOther);
  printf("VL dead _time <0 (search failed): %ld | _time >=0 (pulse found, integral negative): %ld\n",timeNeg,timePos);
  printf("VL dead _time distribution (50-sample buckets):");
  for(auto&kv:tHist) printf("  [%d]=%ld",kv.first,kv.second); printf("\n");
  printf("VL mean dead _adc (raw integral) = %.1f\n", n? sumAdc/n : 0);
}

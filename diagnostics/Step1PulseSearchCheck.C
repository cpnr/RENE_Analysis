#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include "TH1D.h"
#include <cstdio>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
// Validate the proposed Step1 pulse-finding fix before touching Step1:
//  (a) RECOVERY  : the 1904 ch1 negative-charge events must come back with a
//                  sensible positive charge (compare to the partner channel);
//  (b) REGRESSION: on ordinary events the new algorithm must reproduce the
//                  current one -- if it does not, it cannot be dropped in.
static const double DT_NS=2.0, DYN=2500.0, RES=4096.0, IMP=50.0, C2N=1.6*0.7;
static double toNpe(double integral){ return DT_NS*((DYN/RES)*integral)/IMP/C2N; }

// current Step1 behaviour (AnalysisStep1.C processChannel)
static double curCharge(const std::vector<unsigned short>& w,double thr,bool& ok){
  int N=w.size(); int np=std::min(100,N); double ped=0; for(int k=0;k<np;k++) ped+=w[k]; ped/=np;
  int t=-1; for(int i=0;i<N;i++) if(w[i]-ped>thr){t=i;break;}
  if(t<0){ok=false;return -999;}
  int s=std::max(0,t-10), e=std::min(N,t+240); double integ=0; for(int i=s;i<e;i++) integ+=w[i]-ped;
  ok=true; return toNpe(integ);
}
// proposed (variant C): identical to the current search -- first-100 pedestal,
// forward scan for the first sample over threshold, same t-10..t+240 window --
// with ONE added acceptance test: the integration window must contain the
// waveform's global maximum. On an ordinary pulse the first crossing is the
// main pulse's rising edge, its window holds the maximum, and the result is
// bit-for-bit the current one. When early noise fires the search first (the
// ch1 failure mode), that window misses the maximum, so the excursion is
// skipped and the scan continues to the real pulse. Non-positive integral is
// reported invalid instead of being stored as a negative charge.
static double newCharge(const std::vector<unsigned short>& w,double thr,bool& ok){
  int N=w.size(); int np=std::min(100,N); double ped=0; for(int k=0;k<np;k++) ped+=w[k]; ped/=np;
  int im=0; for(int k=1;k<N;k++) if(w[k]>w[im]) im=k;
  if(w[im]-ped<=thr){ok=false;return -999;}
  int i=0, t=-1;
  while(i<N){
    int c=-1; for(int k=i;k<N;k++) if(w[k]-ped>thr){c=k;break;}
    if(c<0) break;
    int s0=std::max(0,c-10), e0=std::min(N,c+240);
    if(im>=s0 && im<e0){ t=c; break; }
    int k=c; while(k<N && w[k]-ped>thr) k++;      // skip to the end of this excursion
    i=k;
  }
  if(t<0){ok=false;return -999;}
  int s=std::max(0,t-10), e=std::min(N,t+240); double integ=0; for(int i2=s;i2<e;i2++) integ+=w[i2]-ped;
  if(integ<=0){ok=false;return -999;}
  ok=true; return toNpe(integ);
}
struct T{int evt,dead;double liveQ;};
void Step1PulseSearchCheck(const char* run="004241"){
  // ---- (a) recovery on the known-bad events (subruns 0-299) ----
  std::map<int,std::vector<T>> want;
  for(int s=0;s<300;s++){
    TString f=Form("/scratch/junkyo/SampleFiles/Step1/parts/step1_Run%s_sub%05d.root",run,s);
    if(gSystem->AccessPathName(f)) continue;
    TFile* a=TFile::Open(f); TTree* t=(TTree*)a->Get("T_Event");
    EventID c0,c1; t->SetBranchAddress("ch0",&c0); t->SetBranchAddress("ch1",&c1);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      bool m0=(c0._qsum<0), m1=(c1._qsum<0); if(m0==m1) continue;
      const EventID& dead=m0?c0:c1; const EventID& live=m0?c1:c0;
      if(dead._pedestal< -900 || live._qsum<3000 || dead._time<0) continue;
      want[s].push_back({(int)i,m0?0:1,live._qsum}); }
    a->Close();
  }
  long n=0, rec=0; double sumRatio=0; TH1D hR("hR","",40,0,2); TH1D hQ("hQ","",50,0,5000); TH1D hErr("hErr","",100,-200,600);
  for(auto& kv:want){
    TString fp=Form("/scratch/RAW/%s/PRD/PRD_%s.%05d.root",run,run,kv.first);
    TFile* b=TFile::Open(fp); if(!b||b->IsZombie()){if(b)b->Close();continue;}
    TTree* tp=(TTree*)b->Get("Event"); std::vector<unsigned short>* wf[2]={nullptr,nullptr}; unsigned short thr[4];
    tp->SetBranchStatus("*",0); tp->SetBranchStatus("F_Waveform_0",1); tp->SetBranchStatus("F_Waveform_1",1); tp->SetBranchStatus("F_THR",1);
    tp->SetBranchAddress("F_Waveform_0",&wf[0]); tp->SetBranchAddress("F_Waveform_1",&wf[1]); tp->SetBranchAddress("F_THR",&thr);
    for(auto& e:kv.second){ tp->GetEntry(e.evt); int ch=e.dead; if(!wf[ch]||wf[ch]->empty()) continue;
      bool ok,okc; double q=newCharge(*wf[ch],thr[ch],ok); double qc=curCharge(*wf[ch],thr[ch],okc); n++; if(ok&&okc) hErr.Fill(q-qc);
      if(ok){ rec++; hQ.Fill(q); double r=q/e.liveQ; sumRatio+=r; hR.Fill(r); } }
    b->Close();
  }
  printf("FV (a) RECOVERY: %ld bad ch1 events -> new algorithm valid for %ld (%.1f%%)\n",n,rec,100.0*rec/n);
  printf("FV     recovered ch1 charge: mean %.0f NPE, median %.0f NPE ; ratio ch1/ch0 mean %.3f (median %.3f)\n",
         hQ.GetMean(), [&]{double q[1]={0.5},v[1];hQ.GetQuantiles(1,v,q);return v[0];}(),
         rec?sumRatio/rec:0, [&]{double q[1]={0.5},v[1];hR.GetQuantiles(1,v,q);return v[0];}());

  printf("FV     energy error of CURRENT reco on these events (new-cur): mean %.0f NPE, RMS %.0f NPE\n",hErr.GetMean(),hErr.GetRMS());
  // ---- (b) regression on ordinary events: subruns 0-2, both channels ----
  long m=0, agree1=0, agree3=0, newInvalid=0, curInvalid=0; double sumAbs=0; int shownBad=0;
  for(int s=0;s<3;s++){
    TString fp=Form("/scratch/RAW/%s/PRD/PRD_%s.%05d.root",run,run,s);
    TFile* b=TFile::Open(fp); if(!b||b->IsZombie()){if(b)b->Close();continue;}
    TTree* tp=(TTree*)b->Get("Event"); std::vector<unsigned short>* wf[2]={nullptr,nullptr}; unsigned short thr[4]; int fb[4];
    tp->SetBranchStatus("*",0); tp->SetBranchStatus("F_Waveform_0",1); tp->SetBranchStatus("F_Waveform_1",1);
    tp->SetBranchStatus("F_THR",1); tp->SetBranchStatus("F_Triggered",1);
    tp->SetBranchAddress("F_Waveform_0",&wf[0]); tp->SetBranchAddress("F_Waveform_1",&wf[1]);
    tp->SetBranchAddress("F_THR",&thr); tp->SetBranchAddress("F_Triggered",&fb);
    Long64_t N=tp->GetEntries();
    for(Long64_t i=0;i<N;i++){ tp->GetEntry(i);
      for(int ch=0;ch<2;ch++){ if(!fb[ch]||!wf[ch]||wf[ch]->empty()) continue;
        bool okc,okn; double qc=curCharge(*wf[ch],thr[ch],okc), qn=newCharge(*wf[ch],thr[ch],okn);
        if(!okc){curInvalid++;continue;} if(qc<=0) continue;   // only compare where current gave a positive charge
        m++; if(!okn){newInvalid++;continue;}
        double rel=fabs(qn-qc)/qc; sumAbs+=rel; if(rel<0.01)agree1++; if(rel<0.03)agree3++;
        if(rel>=0.03 && shownBad<5){ printf("FV     disagree ex: sub%d evt%lld ch%d cur=%.1f new=%.1f (%.1f%%)\n",s,i,ch,qc,qn,100*rel); shownBad++; }
      } }
    b->Close();
  }
  printf("FV (b) REGRESSION on %ld ordinary channel-pulses: within 1%%: %.2f%%, within 3%%: %.2f%%, mean |rel diff| %.3f%%\n",
         m,100.0*agree1/m,100.0*agree3/m,100.0*sumAbs/m);
  printf("FV     new algorithm flagged invalid where current was valid: %ld (%.3f%%)\n",newInvalid,100.0*newInvalid/m);
}

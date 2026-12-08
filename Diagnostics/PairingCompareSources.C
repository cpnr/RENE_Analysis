#include "../Essential/PathCondition.h"
#include "TFile.h"
#include "TTree.h"
#include <cstdio>
static double G(const char* f,const char* t){
  TFile* x=TFile::Open(f); if(!x||x->IsZombie()){ if(x)x->Close(); return -1; }
  TTree* y=(TTree*)x->Get(t); double n=y?y->GetEntries():-1; x->Close(); return n;
}
void PairingCompareSources(){
  const char* S=SAMPLE_DIR "Step3/";
  struct R{int run;const char*src;const char*dur;};
  R rs[]={{4221,"AmBe","72h"},{4223,"AmBe","22h"},{4230,"Cf252","21h"},
          {4231,"Cf252","22h"},{4232,"Cf252","2h"},{4234,"Cf252","1h"}};
  printf("SRC %-6s %-6s %-5s | %12s %12s %8s | %10s %10s %8s | %10s %10s\n",
         "run","src","dur","cand_cur","cand_train","d%","IBD_cur","IBD_train","d%","net_cur","net_train");
  for(auto r : rs){
    TString a3=Form("%sstep3_Run%06d_nGd.root",S,r.run), a4=Form("%sstep4_Run%06d_nGd.root",S,r.run);
    TString b3=Form("%sstep3_Run%06d_nGd_train.root",S,r.run), b4=Form("%sstep4_Run%06d_nGd_train.root",S,r.run);
    double c1=G(a3,"T_Paired"), m1=G(a4,"T_IBD"), x1=G(a4,"T_IBD_Acci");
    double c2=G(b3,"T_Paired"), m2=G(b4,"T_IBD"), x2=G(b4,"T_IBD_Acci");
    if(c1<0||c2<0){ printf("SRC %-6d %-6s %-5s | (missing: cur=%.0f train=%.0f)\n",r.run,r.src,r.dur,c1,c2); continue; }
    double n1=m1-0.99*x1, n2=m2-0.99*x2;
    printf("SRC %-6d %-6s %-5s | %12.0f %12.0f %+7.2f | %10.0f %10.0f %+7.2f | %10.1f %10.1f\n",
           r.run,r.src,r.dur,c1,c2,100*(c2/c1-1),m1,m2,100*(m2/m1-1),n1,n2);
  }
}

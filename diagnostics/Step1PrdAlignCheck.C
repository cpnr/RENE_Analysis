#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "TFile.h"
#include "TTree.h"
#include "TSystem.h"
#include <cstdio>

// Why do Step1 parts and PRD files disagree on entry count for run 4237?
// Sample subruns across the run, compare counts, and where they match, check
// that the join by entry index actually lines the same triggers up: Step1's
// _timestamp is TCBTRGTime plus a constant carry within a subrun, so
// (_timestamp - TCBTRGTime) must be the SAME for every entry if they are the
// same events in the same order.

void Step1PrdAlignCheck(const char* run="004237", int step=800){
    int nOK=0, nBad=0, nMissing=0, nDrift=0;
    for(int s=0;s<40000;s+=step){
        TString f1=Form("/scratch/junkyo/SampleFiles/Step1/parts/step1_Run%s_sub%05d.root",run,s);
        TString fp=Form("/scratch/RAW/%s/PRD/PRD_%s.%05d.root",run,run,s);
        if(gSystem->AccessPathName(f1)||gSystem->AccessPathName(fp)){ nMissing++; continue; }
        TFile*a=TFile::Open(f1); TFile*b=TFile::Open(fp);
        if(!a||a->IsZombie()||!b||b->IsZombie()){ nMissing++; if(a)a->Close(); if(b)b->Close(); continue; }
        TTree*t1=(TTree*)a->Get("T_Event"); TTree*tp=(TTree*)b->Get("Event");
        if(!t1||!tp){ nMissing++; a->Close(); b->Close(); continue; }
        Long64_t n1=t1->GetEntries(), n2=tp->GetEntries();
        if(n1!=n2){
            printf("CNT  sub%05d  step1=%8lld  prd=%8lld   diff=%+lld\n",s,n1,n2,n1-n2);
            nBad++; a->Close(); b->Close(); continue;
        }
        // counts agree -- now verify the index join really pairs the same triggers
        EventID c0; t1->SetBranchAddress("ch0",&c0);
        double tcb=0; tp->SetBranchStatus("*",0); tp->SetBranchStatus("TCBTRGTime",1);
        tp->SetBranchAddress("TCBTRGTime",&tcb);
        double off0=0; bool first=true; double maxDev=0;
        Long64_t nchk=std::min((Long64_t)3000,n1);
        for(Long64_t i=0;i<nchk;i++){
            t1->GetEntry(i); tp->GetEntry(i);
            double d=c0._timestamp-tcb;
            if(first){ off0=d; first=false; }
            double dev=fabs(d-off0);
            if(dev>maxDev) maxDev=dev;
        }
        if(maxDev>1000){ printf("DRIFT sub%05d counts match but offset drifts by %.0f ns\n",s,maxDev); nDrift++; }
        else nOK++;
        a->Close(); b->Close();
    }
    printf("\nSUMMARY run %s : aligned=%d  count-mismatch=%d  drift=%d  missing=%d\n",
           run,nOK,nBad,nDrift,nMissing);
}

#include "/home/ojk/analysis3/essential/AnalysisCondition.h"

// Veto-window sizing, restricted to the energy region the veto actually has to
// protect: the n-Gd delayed window. A muon that drops neutrons in the target
// makes capture-like events at 4-10 MeV with tau_c ~ 28 us, and those are what
// fake an IBD delayed signal -- not the bulk of low-energy singles. Sizing the
// veto off ALL target singles (vetocheck_v2) understates the needed window
// because the low-energy bulk has no such tail.
//
// Same exponential-baseline subtraction as v2: muons arrive Poisson at ~850 Hz,
// so time-since-last-muon falls as exp(-dt/tau_mu) even with zero correlation.
void vetocheck_v3(int run = 4237, int nSub = 300){
  char rs[16]; sprintf(rs, "%06d", run);
  SetChannel(CH_NGD);
  const double eLo = S2_MIN_NPE, eHi = S2_MAX_NPE;   // n-Gd delayed window in NPE

  TH1D *hAll = new TH1D("hAll","",100,0,2000);   // 20us bins, all target singles
  TH1D *hDel = new TH1D("hDel","",100,0,2000);   // same, but only n-Gd-window energy
  hAll->Sumw2(); hDel->Sumw2();
  long nAll=0, nDel=0;
  for (int sid = 0; sid < nSub; sid++) {
    TFile* f = TFile::Open(Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, sid));
    if(!f||f->IsZombie()) continue;
    TTree* t=(TTree*)f->Get("T_Event"); if(!t){f->Close();continue;}
    EventID c0,c1; t->SetBranchAddress("ch0",&c0); t->SetBranchAddress("ch1",&c1);
    Long64_t n=t->GetEntries();
    for(Long64_t i=0;i<n;i++){ t->GetEntry(i);
      if(c0._is_muon) continue;
      double q0=(c0._qsum>-900)?c0._qsum:0, q1=(c1._qsum>-900)?c1._qsum:0;
      double npe=q0+q1;
      if(npe<=0) continue;
      if(c0._dt<0 || c0._dt>2000) continue;
      hAll->Fill(c0._dt); nAll++;
      if(npe>=eLo && npe<=eHi){ hDel->Fill(c0._dt); nDel++; }
    }
    f->Close();
  }
  printf("ROW n-Gd delayed window: %.0f-%.0f NPE (%.1f-%.1f MeV linear)\n", eLo,eHi,eLo/_NPE_MEV,eHi/_NPE_MEV);
  printf("ROW all target singles=%ld   in delayed window=%ld\n", nAll, nDel);

  TF1 *fA = new TF1("fA","[0]*TMath::Exp(-x/[1])",1000,2000);
  fA->SetParameters(hAll->GetBinContent(hAll->FindBin(1000)),1175.);
  hAll->Fit(fA,"RQ0");
  TF1 *fD = new TF1("fD","[0]*TMath::Exp(-x/[1])",1000,2000);
  fD->SetParameters(hDel->GetBinContent(hDel->FindBin(1000)),1175.);
  hDel->Fit(fD,"RQ0");
  printf("ROW baseline tau: all=%.0fus  delayed-window=%.0fus\n", fA->GetParameter(1), fD->GetParameter(1));

  printf("ROW  dt[us] | allSingles ratio | delayedWindow obs  exp   ratio\n");
  for(int b=1;b<=25;b++){
    double x=hAll->GetBinCenter(b);
    double oA=hAll->GetBinContent(b), eA=fA->Eval(x);
    double oD=hDel->GetBinContent(b), eD=fD->Eval(x);
    printf("ROW %7.0f | %16.4f | %8.0f %8.0f  %.4f\n",
           x, eA>0?oA/eA:0, oD, eD, eD>0?oD/eD:0);
  }
}

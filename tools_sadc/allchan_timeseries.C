#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/helper_functions.cc"
void allchan_timeseries(){
  const int STEP = 100;
  const int MAXSUB = 12719;
  std::vector<double> subid;
  std::vector<double> rate[30];
  int pid[30]={0}, thr[30]={0};
  bool gotPidThr = false;

  int nDone = 0;
  for (int sid = 0; sid <= MAXSUB; sid += STEP) {
    TChain c("Event");
    c.Add(Form("/scratch/RAW/004237/PRD/PRD_004237.%05d.root", sid));
    c.SetBranchStatus("*", 0); c.SetBranchStatus("S_Triggered", 1);
    setbranch(&c);
    Long64_t n = c.GetEntries();
    if (n == 0) continue;
    long cnt[30] = {0};
    for (Long64_t i = 0; i < n; i++) { c.GetEntry(i); for (int ch=0; ch<30; ch++) if (Sbit[ch]) cnt[ch]++; }
    if (!gotPidThr) { for (int ch=0; ch<30; ch++) { pid[ch]=Spid[ch]; thr[ch]=Sthr[ch]; } gotPidThr = true; }
    subid.push_back(sid);
    for (int ch=0; ch<30; ch++) rate[ch].push_back(cnt[ch]/60.0);
    nDone++;
    if (nDone % 20 == 0) printf("[progress] sub%05d done (%d points so far)\n", sid, nDone);
  }
  printf("[INFO] total sampled points: %zu\n", subid.size());

  TFile *fo = new TFile("/tmp/allchan_ts.root", "RECREATE");
  TTree *to = new TTree("T","");
  int npts = subid.size();
  to->Branch("npts", &npts, "npts/I");
  to->Fill();
  TVectorD vSub(subid.size());
  for (size_t i=0;i<subid.size();i++) vSub[i]=subid[i];
  vSub.Write("vSub");
  for (int ch=0; ch<30; ch++) {
    TVectorD vR(rate[ch].size());
    for (size_t i=0;i<rate[ch].size();i++) vR[i]=rate[ch][i];
    vR.Write(Form("vRate%d", ch));
  }
  TVectorD vPid(30), vThr(30);
  for (int ch=0; ch<30; ch++) { vPid[ch]=pid[ch]; vThr[ch]=thr[ch]; }
  vPid.Write("vPid"); vThr.Write("vThr");
  fo->Close();
  printf("[SAVED] /tmp/allchan_ts.root\n");
}

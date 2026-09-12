#include "/home/ojk/analysis3/essential/AnalysisCondition.h"

// Is the 150 us muon-veto window long enough?
//
// The naive version of this check -- histogram "time since last muon" for
// target singles and look for where it flattens -- does NOT work. Muons arrive
// as a Poisson process at ~800 Hz, so even for singles completely uncorrelated
// with muons the time-since-last-muon distribution falls as exp(-dt/tau_mu)
// with tau_mu ~ 1250 us. That exponential alone looks like a huge "excess"
// out past 1 ms and would badly overstate the needed veto length.
//
// So: fit that uncorrelated exponential in a far region where genuine
// muon-induced activity is long dead, extrapolate it back, and look at the
// RATIO of observed to extrapolated. Only the ratio's rise above 1 at small dt
// is real muon-correlated excess, and the dt where it returns to 1 is the
// window actually needed.
void vetocheck_v2(int run = 4237, int nSub = 300){
  char rs[16]; sprintf(rs, "%06d", run);
  TH1D *h = new TH1D("h", "", 200, 0, 4000);   // 20 us bins
  h->Sumw2();
  long nTot = 0;
  for (int sid = 0; sid < nSub; sid++) {
    TFile* f = TFile::Open(Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, sid));
    if(!f||f->IsZombie()) continue;
    TTree* t=(TTree*)f->Get("T_Event"); if(!t){f->Close();continue;}
    EventID c0,c1; t->SetBranchAddress("ch0",&c0); t->SetBranchAddress("ch1",&c1);
    Long64_t n=t->GetEntries();
    for(Long64_t i=0;i<n;i++){ t->GetEntry(i);
      if(c0._is_muon) continue;                 // the muon tag itself
      if(!((c0._qsum>-900)||(c1._qsum>-900))) continue;  // target-triggered only
      if(c0._dt<0) continue;                    // no muon seen yet
      h->Fill(c0._dt); nTot++;
    }
    f->Close();
  }
  printf("ROW target singles used: %ld  (over %d subruns of run %s)\n", nTot, nSub, rs);

  // Uncorrelated baseline: pure exponential fitted far from any muon-induced tail.
  TF1 *fexp = new TF1("fexp", "[0]*TMath::Exp(-x/[1])", 2000, 4000);
  fexp->SetParameters(h->GetBinContent(h->FindBin(2000)), 1250.0);
  h->Fit(fexp, "RQ0");
  printf("ROW fitted uncorrelated exponential: A=%.1f  tau=%.1f us  (1/tau = %.1f Hz muon rate)\n",
         fexp->GetParameter(0), fexp->GetParameter(1), 1e6/fexp->GetParameter(1));

  printf("ROW  dt[us]   observed   expected(uncorr)   ratio\n");
  for (int b = 1; b <= 100; b++) {
    double x = h->GetBinCenter(b);
    if ((b % 2) && x > 200) continue;   // dense below 200us, every 40us above
    double obs = h->GetBinContent(b);
    double exp_ = fexp->Eval(x);
    printf("ROW %7.0f %10.0f %14.0f   %.4f\n", x, obs, exp_, exp_>0? obs/exp_ : 0);
  }
}

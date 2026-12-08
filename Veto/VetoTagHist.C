#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include <vector>
#include "../Essential/HelperFunctions.cc"
#include "../Essential/Format.cc"
#include "../Essential/AnalysisCondition.h"

// Per-PMT VETO ADC for each muon tag, filled when both PMTs of the panel are above THR.
// sat: inner saturation. m2: >= 2 panels. oth: another panel with PMT1+PMT2 > 1000. both: sat & oth.
// veto: the muon veto itself (sat | >= 2 panels | any panel > 1000). cnt: event counts per tag and live time.
void VetoTagHist(int run, int step = 1) {
    TH1::AddDirectory(false);
    char rs[16]; sprintf(rs, "%06d", run);
    const int NT = 5; const char* tn[NT] = {"sat_", "m2_", "oth_", "both_", "veto_"};
    TH1D* h[NT][30]; int pid[30] = {0}; unsigned short thr[30] = {0};
    for (int t = 0; t < NT; t++) for (int c = 0; c < 30; c++) h[t][c] = new TH1D(Form("%s%d", tn[t], c), "", 10000, -1000, 99000);
    // event counts: sat, >=2p, any panel > 1000, sat & >1000, >=2p only, veto (OR)
    TH1D* cnt = new TH1D("cnt", "sat;p2;hi;sathi;p2only;veto", 6, 0, 6);
    double live = 0;
    for (int s = 0; s < 1441; s += step) {
        TFile f1(Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, s)); if (f1.IsZombie()) continue;
        TTree* st = (TTree*)f1.Get("T_State"); Double_t a = 0, b = 0; st->SetBranchAddress("start_time", &a); st->SetBranchAddress("end_time", &b); st->GetEntry(0); live += (b - a) * 1e-9;
        TTree* t = (TTree*)f1.Get("T_Event"); EventID c0, c1;
        t->SetBranchStatus("*", 0); t->SetBranchStatus("ch0", 1); t->SetBranchStatus("ch1", 1);
        t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1);
        Long64_t n = t->GetEntries(); std::vector<char> sat(n, 0);
        for (Long64_t i = 0; i < n; i++) { t->GetEntry(i); sat[i] = c0._saturate || c1._saturate; }
        TChain c("Event"); c.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s));
        c.SetBranchStatus("*", 0); for (auto br : {"S_Triggered", "S_ADC", "S_THR", "S_PmtID"}) c.SetBranchStatus(br, 1); setbranch(&c);
        Long64_t m = std::min(n, c.GetEntries());
        for (Long64_t i = 0; i < m; i++) {
            initializing(); c.GetEntry(i);
            if (i == 0) for (int k = 0; k < 30; k++) { pid[k] = Spid[k]; thr[k] = Sthr[k]; }
            bool pr[15], hi[15]; int np = 0, nHi = 0;
            for (int p = 0; p < 15; p++) { pr[p] = Sbit[2 * p] > 0 && Sbit[2 * p + 1] > 0; hi[p] = pr[p] && (Sadc[2 * p] + Sadc[2 * p + 1]) > SADC_MU_ADC; np += pr[p]; nHi += hi[p]; }
            bool S = sat[i], P2 = np >= 2, H = nHi > 0, V = S || P2 || H;
            if (S) cnt->Fill(0.5); if (P2) cnt->Fill(1.5); if (H) cnt->Fill(2.5); if (S && H) cnt->Fill(3.5); if (P2 && !S && !H) cnt->Fill(4.5); if (V) cnt->Fill(5.5);
            for (int p = 0; p < 15; p++) {
                if (!pr[p]) continue;
                bool oth = nHi - (hi[p] ? 1 : 0) > 0;   // tagged by a different panel
                bool tag[NT] = {S, P2, oth, S && oth, V};
                for (int k = 0; k < NT; k++) if (tag[k]) { h[k][2 * p]->Fill(Sadc[2 * p]); h[k][2 * p + 1]->Fill(Sadc[2 * p + 1]); }
            }
        }
    }
    TFile fo(Form("results/misc/veto_pmt_history/tags/tag_%d.root", run), "RECREATE");
    for (int t = 0; t < NT; t++) for (int c = 0; c < 30; c++) h[t][c]->Write();
    TH1D hp("pid", "", 30, 0, 30), ht("thr", "", 30, 0, 30), hl("live", "", 1, 0, 1);
    for (int c = 0; c < 30; c++) { hp.SetBinContent(c + 1, pid[c]); ht.SetBinContent(c + 1, thr[c]); }
    hl.SetBinContent(1, live); hp.Write(); ht.Write(); hl.Write(); cnt->Write();
    printf("[VetoTagHist] run %d live %.2f h  sat %.0f  veto %.0f\n", run, live / 3600, cnt->GetBinContent(1), cnt->GetBinContent(6));
}

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"

struct PairedEvent {
    int    _event_num;
    int    _subrun_id;
    double _time_diff;
    double _prompt_qsum;
    double _delayed_qsum;
    double _tot_qsum;
};

void DrawStep4(int run, int startSubrun, int endSubrun) {
    gStyle->SetOptStat(0);
    gStyle->SetFrameLineWidth(2);
    gStyle->SetPalette(kBird);

    char run_str[100]; sprintf(run_str, "%06d", run);
    TString fname = Form("/users/cpnr/ojk/analysis/PairingCode/SampleFiles/Step3/Paired_Run%s_Sub%d_%d_Final.root", run_str, startSubrun, endSubrun);
    
    TFile *f = TFile::Open(fname);
    if (!f || f->IsZombie()) { printf("File not found\n"); return; }

    TTree *t = (TTree*)f->Get("T_Paired");
    PairedEvent p;
    t->SetBranchAddress("pair", &p);

    // Histograms
    TH1D *hDt = new TH1D("hDt", "Time Interval;Time [#mus];Entries", 30, 0, 30);
    TH1D *hPrompt = new TH1D("hPrompt", "Prompt Energy (Final);Charge [NPE];Entries", 50, 0, 6000);
    TH1D *hDelay = new TH1D("hDelay", "Delayed Energy (Final);Charge [NPE];Entries", 50, 0, 8000);
    TH2D *h2D = new TH2D("h2D", "Delayed vs Prompt;Prompt [NPE];Delayed [NPE]", 80, 0, 6000, 80, 0, 8000);

    Long64_t N = t->GetEntries();
    for(Long64_t i=0; i<N; i++){
        t->GetEntry(i);
        hDt->Fill(p._time_diff);
        hPrompt->Fill(p._prompt_qsum);
        hDelay->Fill(p._delayed_qsum);
        h2D->Fill(p._prompt_qsum, p._delayed_qsum);
    }

    TCanvas *c1 = new TCanvas("cFinal", "Final IBD Selection", 1200, 800);
    c1->Divide(2, 2);

    // 1. Time
    c1->cd(1); hDt->SetLineColor(kBlack); hDt->SetLineWidth(2); hDt->Draw("HIST");
    
    // 2. 2D
    c1->cd(2); gPad->SetRightMargin(0.12); h2D->Draw("COLZ");
    TBox *box = new TBox(560, 2240, 5600, 5600); box->SetFillStyle(0); box->SetLineColor(kRed); box->SetLineWidth(2); box->Draw();

    // 3. Delayed
    c1->cd(3); hDelay->SetLineColor(kRed); hDelay->SetLineWidth(2); hDelay->Draw("HIST");
    TLatex lat; lat.SetNDC(); lat.SetTextColor(kRed); lat.DrawLatex(0.5, 0.8, "Delayed (n-Gd)");

    // 4. Prompt (여기가 중요)
    c1->cd(4); hPrompt->SetLineColor(kBlue); hPrompt->SetLineWidth(2); hPrompt->Draw("HIST");
    lat.SetTextColor(kBlue); lat.DrawLatex(0.5, 0.8, "Prompt (Clean)");

    c1->SaveAs(Form("Step4_Final_Run%s.png", run_str));
}

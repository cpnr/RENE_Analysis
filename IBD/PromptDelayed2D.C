// PromptDelayed2D.C
//   Prompt vs delayed energy of IBD candidates after the preselection only (NEOS-style contour):
//   Step2 singles >= 1.2 MeV with the 150 us muon veto and echo removal, delayed-first pairing with the nearest
//   preceding single in the time window, no energy or isolation cut.
//   Page 1: dT [2,100] us (nGd window), page 2: dT [2,400] us, page 3: final nGd candidates (step4 T_IBD).
//
// Usage:   root -l -b -q 'IBD/PromptDelayed2D.C+(4237, "outdir")'   one run -> outdir/pd2d_Run<run>.root
//          root -l -b -q 'IBD/PromptDelayed2D.C+(0, "outdir")'      sum the runs, draw
// Output:  results/ibd_background/PromptDelayed2D_nGd.pdf

#include <cstdio>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const double EP_MAX = 20, ED_MAX = 20, LOWER_LIMIT_MEV = 1.2, WIN[2] = {100, 400};

static void processRun(int run, TString outDir) {
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US);
    if (!tIn || tIn->GetEntries() == 0) { printf("[ERROR] no Step2 for run %d\n", run); return; }
    double liveSec = 0, deadSec = MuonVetoDeadSec(rs, MUON_VETO_US, &liveSec);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, LOWER_LIMIT, "Load Step2", MUON_VETO_US);
    delete tIn;
    std::sort(ev.begin(), ev.end());
    // DAQ re-trigger echoes, as in RunBothChannels
    { std::vector<S1S2_Candidate> k; k.reserve(ev.size());
      for (const auto& e : ev) {
          if (!k.empty()) { double d = e._t_us - k.back()._t_us;
              if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * k.back()._pe_sum) continue; }
          k.push_back(e);
      }
      ev.swap(k); }

    TFile fo(Form("%s/pd2d_Run%s.root", outDir.Data(), rs), "RECREATE");
    TH2D* h[2];
    for (int w = 0; w < 2; w++) h[w] = new TH2D(Form("h%d", w), "", 200, 0, EP_MAX, 200, 0, ED_MAX);
    const Long64_t n = ev.size();
    for (Long64_t i2 = 1; i2 < n; ++i2) {
        // delayed-first: nearest preceding single at least 2 us earlier
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2]._t_us - ev[i1]._t_us;
            if (dt > WIN[1]) break;
            if (dt < DT_MIN_US) continue;
            double ep = NpeToMeV(ev[i1]._pe_sum), ed = NpeToMeV(ev[i2]._pe_sum);
            h[1]->Fill(ep, ed); if (dt <= WIN[0]) h[0]->Fill(ep, ed);
            break;
        }
    }
    for (int w = 0; w < 2; w++) h[w]->Write();
    TParameter<double>("live", liveSec - deadSec).Write();
    fo.Close();
    printf("[DONE] run %d: pairs %.0f (100 us), %.0f (400 us)\n", run, h[0]->GetEntries(), h[1]->GetEntries());
}

static void draw(TString inDir) {
    SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz");
    gStyle->SetLabelSize(0.05, "xyz"); gStyle->SetTitleSize(0.055, "xyz"); gStyle->SetPalette(kRainBow); gStyle->SetNumberContours(30);
    TH2D* h[3]; for (int w = 0; w < 3; w++) { h[w] = new TH2D(Form("H%d", w), "", 200, 0, EP_MAX, 200, 0, ED_MAX); h[w]->SetDirectory(0); }
    double live = 0; int nr = 0;
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form("%s/pd2d_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); nr++; live += ((TParameter<double>*)f.Get("live"))->GetVal();
        for (int w = 0; w < 2; w++) h[w]->Add((TH2D*)f.Get(Form("h%d", w)));
    }
    // final candidates from step4, all runs
    int ni = 0;
    for (int r = 4237; r <= 4363; r++) {
        TString f4n = Form(SAMPLE_DIR "Step3/step4_Run%06d_nGd.root", r); if (gSystem->AccessPathName(f4n)) continue;
        TFile f4(f4n); TTree* t = (TTree*)f4.Get("T_IBD"); if (!t) continue; ni++;
        IBD_Pair p; t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); h[2]->Fill(NpeToMeV(p._s1_energy), NpeToMeV(p._s2_energy)); }
    }
    printf("%d runs (%.2f live days): pairs %.0f (2-100 us), %.0f (2-400 us); step4 candidates %.0f from %d runs\n",
           nr, live / 86400, h[0]->GetEntries(), h[1]->GetEntries(), h[2]->GetEntries(), ni);

    TCanvas* cv = new TCanvas("cPD", "", 1000, 850);
    TString pdf = "results/ibd_background/PromptDelayed2D_nGd.pdf", pages = "";
    const char* lab[3] = {"Time coincidence [2, 100] #mus", "Time coincidence [2, 400] #mus", "Final nGd candidates"};
    for (int pg = 0; pg < 3; pg++) {
        cv->Clear(); cv->SetLogz(); cv->SetLeftMargin(0.12); cv->SetRightMargin(0.15); cv->SetBottomMargin(0.13); cv->SetTopMargin(0.08);
        h[pg]->GetXaxis()->SetTitle("Prompt Energy [MeV]"); h[pg]->GetYaxis()->SetTitle("Delayed Energy [MeV]");
        h[pg]->GetYaxis()->SetTitleOffset(1.0);
        h[pg]->GetXaxis()->SetRangeUser(LOWER_LIMIT_MEV, EP_MAX); h[pg]->GetYaxis()->SetRangeUser(LOWER_LIMIT_MEV, ED_MAX);   // frame starts at the 1.2 MeV threshold
        h[pg]->SetMinimum(1); h[pg]->SetMaximum(pg < 2 ? 1e5 : 1e2); h[pg]->Draw("colz");
        TLatex t; t.SetTextFont(132); t.SetNDC(); t.SetTextSize(0.045); t.SetTextAlign(11); t.DrawLatex(0.12, 0.94, lab[pg]);
        t.SetTextAlign(31); t.SetTextSize(0.04); t.DrawLatex(0.85, 0.94, Form("Live time %.1f days", live / 86400));
        TString sv = Form("results/ibd_background/PromptDelayed2D_nGd_p%d.svg", pg); cv->Print(sv, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", sv.Data(), sv.Data(), sv.Data(), sv.Data()));
        pages += sv + ".pdf ";
    }
    gSystem->Exec(Form("pdfunite %s %s && rm -f %s", pages.Data(), pdf.Data(), pages.Data()));
    printf("-> %s\n", pdf.Data());
}

void PromptDelayed2D(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

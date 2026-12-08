#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include <fstream>
#include <vector>
#include "../Essential/AnalysisCondition.h"

// Prompt-energy cut flow of the nGd selection (DrawIBD style, conference version): all events, after the muon veto, IBD candidates
// (time coincidence + energy), after the isolation cut, accidental, candidates - accidental; per day, 0.2 MeV bins.
// CutFlowSpectraRun(run) -> results/misc/cutflow/cf_<run>.root (singles from Step2); CutFlowSpectraDraw() -> results/ibd_background/CutFlowSpectra_nGd.pdf
static const char* CF_DIR = "results/misc/cutflow/";

void CutFlowSpectraRun(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD); gSystem->mkdir(CF_DIR, true);
    TFile f2(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); if (f2.IsZombie()) { printf("missing step2 %d\n", run); return; }
    TTree* t = (TTree*)f2.Get("T_Event"); Float_t q0, q1; Double_t dm; t->SetBranchStatus("*", 0); for (auto b : {"q0", "q1", "dt_mu"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("dt_mu", &dm);
    TH1D hAll("hAll", "", 60, 0, 12), hVeto("hVeto", "", 60, 0, 12);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); double E = NpeToMeV(std::max(0.f, q0) + std::max(0.f, q1)); hAll.Fill(E); if (dm >= 0 && dm < MUON_VETO_US) continue; hVeto.Fill(E); }
    TFile fo(Form("%scf_%d.root", CF_DIR, run), "RECREATE"); hAll.Write(); hVeto.Write();
}

void CutFlowSpectraDraw(const char* runlist = "results/misc/AllRuns75_runlist.txt", const char* tag = "AllRuns75") {
    TH1::AddDirectory(false); gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TH1D* h[6]; const char* ttl = ";Prompt energy [MeV];Events / day / 0.2 MeV";
    for (int k = 0; k < 6; k++) { h[k] = new TH1D(Form("cf%d", k), ttl, 60, 0, 12); h[k]->Sumw2(); }
    std::ifstream in(runlist); int r, n = 0; while (in >> r) { TFile f(Form("%scf_%d.root", CF_DIR, r)); if (f.IsZombie()) { printf("missing cf %d\n", r); continue; } h[0]->Add((TH1D*)f.Get("hAll")); h[1]->Add((TH1D*)f.Get("hVeto")); n++; }
    TFile f3(Form("%sStep3/step3_Run%s_nGd.root", SAMPLE_DIR, tag)), f4(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, tag));
    IBD_Pair p; auto fill = [&](TTree* t, TH1D* hh) { t->SetBranchAddress("pair", &p); for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); hh->Fill(NpeToMeV(p._s1_energy)); } };
    fill((TTree*)f3.Get("T_Paired"), h[2]); fill((TTree*)f4.Get("T_IBD"), h[3]); fill((TTree*)f4.Get("T_IBD_Acci"), h[4]); h[4]->Scale(sc);
    double days = (((TParameter<double>*)f4.Get("live_sec"))->GetVal() - ((TParameter<double>*)f4.Get("veto_dead_sec"))->GetVal()) / 86400;
    h[5]->Add(h[3]); h[5]->Add(h[4], -1); for (int k = 0; k < 6; k++) h[k]->Scale(1. / days);
    TCanvas* cv = new TCanvas("cCFS", "", 1000, 800); gPad->SetLogy(); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.04);
    const char* lab[6] = {"All events", "After muon veto", "IBD candidates", "After isolation", "Accidental", "Candidates #minus accidental"};
    int col[6] = {kGray + 2, kBlack, kGreen + 2, kAzure + 2, kRed + 1, kMagenta + 1}; int sty[6] = {1, 1, 1, 1, 2, 1};
    h[0]->SetMinimum(1e-2); h[0]->SetMaximum(h[0]->GetMaximum() * 3e3);
    h[0]->GetXaxis()->SetTitleSize(0.06); h[0]->GetYaxis()->SetTitleSize(0.06); h[0]->GetXaxis()->SetLabelSize(0.05); h[0]->GetYaxis()->SetLabelSize(0.05); h[0]->GetYaxis()->SetTitleOffset(1.15); h[0]->GetXaxis()->SetTitleOffset(1.05);
    TLegend* lg = new TLegend(0.48, 0.62, 0.96, 0.95); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
    for (int k = 0; k < 6; k++) { h[k]->SetLineColor(col[k]); h[k]->SetMarkerColor(col[k]); h[k]->SetLineWidth(3); h[k]->SetLineStyle(sty[k]); h[k]->Draw(k ? "HIST E SAME" : "HIST E"); lg->AddEntry(h[k], lab[k], "l"); }
    lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/CutFlowSpectra_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/CutFlowSpectra_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("%d runs, %.2f days; per day: all %.0f, after veto %.0f, candidates %.1f, after isolation %.1f, accidental %.1f, difference %.1f\n", n, days, h[0]->Integral(), h[1]->Integral(), h[2]->Integral(), h[3]->Integral(), h[4]->Integral(), h[5]->Integral());
}

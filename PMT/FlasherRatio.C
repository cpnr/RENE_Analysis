#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include "../Essential/AnalysisCondition.h"

// Q_A / Q_B of every event with E >= 1.2 MeV (Step2 T_Event + T_Muon + T_Saturated), split by category:
// A and B saturated, A only, B only E >= 6 MeV, flasher candidates (B only, E < 6 MeV), muon-tagged unsaturated, the rest.
// FlasherRatioRun(run) -> results/misc/flasher_ibd/fr_<run>.root; FlasherRatioDraw() -> results/ibd_background/FlasherRatio.pdf
static const int FR_N = 7;
static const char* FR_NAME[FR_N] = {"All events (E #geq 1.2 MeV)", "Saturation (A and B)", "Saturation (A only)", "Saturation (B only, E #geq 6 MeV)", "Flasher candidates", "Muon-tagged", "Others"};

void FlasherRatioRun(int run) {
    TH1::AddDirectory(false);
    TFile f(Form("%sStep2/step2_Run%06d.root", SAMPLE_DIR, run)); if (f.IsZombie()) return;
    std::vector<double> xb; for (int i = 0; i <= 120; i++) xb.push_back(std::pow(10., -3 + 6. * i / 120));
    TH1D* h[FR_N]; for (int k = 0; k < FR_N; k++) h[k] = new TH1D(Form("fr%d", k), "", 120, xb.data());
    const double thr = MeVToNpe(1.2);
    auto fill = [&](double qa, double qb, int k) { if (qa <= 0 || qb <= 0 || qa + qb < thr) return; double r = qa / qb; h[0]->Fill(r); h[k]->Fill(r); };
    // T_Event: unsaturated, not muon-tagged
    TTree* t = (TTree*)f.Get("T_Event"); Float_t q0, q1;
    t->SetBranchStatus("*", 0); t->SetBranchStatus("q0", 1); t->SetBranchStatus("q1", 1); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); fill(q0, q1, 6); }
    // T_Muon and T_Saturated: saturation classes first, then muon-tagged
    for (const char* tn : {"T_Saturated", "T_Muon"}) {
        TTree* u = (TTree*)f.Get(tn); if (!u) continue; EventID c0, c1;
        u->SetBranchStatus("*", 0); u->SetBranchStatus("ch0", 1); u->SetBranchStatus("ch1", 1); u->SetBranchAddress("ch0", &c0); u->SetBranchAddress("ch1", &c1);
        for (Long64_t i = 0; i < u->GetEntries(); i++) { u->GetEntry(i);
            bool sa = c0._saturate, sb = c1._saturate; double E = NpeToMeV(std::max(0.0, c0._qsum) + std::max(0.0, c1._qsum));
            int k = sa && sb ? 1 : sa ? 2 : sb ? (E < 6 ? 4 : 3) : (tn[2] == 'M' ? 5 : 6);
            fill(c0._qsum, c1._qsum, k); }
    }
    TFile fo(Form("results/misc/flasher_ibd/fr_%d.root", run), "RECREATE"); for (int k = 0; k < FR_N; k++) h[k]->Write();
    TH1D hl("live", "", 1, 0, 1); hl.SetBinContent(1, ((TTree*)f.Get("T_Counts"))->GetEntries() * 60.0); hl.Write();
}

void FlasherRatioDraw() {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH1D* h[FR_N] = {nullptr}; double live = 0;
    for (int r = 4237; r <= 4363; r++) {
        TFile f(Form("results/misc/flasher_ibd/fr_%d.root", r)); if (f.IsZombie()) continue;
        live += ((TH1D*)f.Get("live"))->GetBinContent(1);
        for (int k = 0; k < FR_N; k++) { TH1D* g = (TH1D*)f.Get(Form("fr%d", k)); if (!h[k]) h[k] = (TH1D*)g->Clone(Form("FR%d", k)); else h[k]->Add(g); }
    }
    for (int k = 0; k < FR_N; k++) h[k]->Scale(1. / live);   // Hz per bin
    int col[FR_N] = {kBlack, kMagenta + 2, kRed + 1, kOrange + 7, kCyan + 2, kBlue + 1, kGray + 1};
    TCanvas* cv = new TCanvas("cFR", "", 1400, 950); cv->cd(); gPad->SetLogx(); gPad->SetLogy();
    gPad->SetLeftMargin(0.12); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.04);
    TH1D* a = h[0]; a->SetTitle(";Q_{A} / Q_{B};Rate [Hz] / bin"); a->SetLineColor(kBlack); a->SetLineWidth(2);
    a->GetXaxis()->SetTitleSize(0.05); a->GetYaxis()->SetTitleSize(0.05); a->GetXaxis()->SetLabelSize(0.045); a->GetYaxis()->SetLabelSize(0.045);
    a->GetXaxis()->SetTitleOffset(1.1); a->GetYaxis()->SetTitleOffset(1.15); a->GetXaxis()->SetRangeUser(1e-2, 1e2);
    a->SetMinimum(1e-6); a->SetMaximum(a->GetMaximum() * 1e3); a->Draw("HIST");
    for (int k = FR_N - 1; k >= 1; k--) { h[k]->SetLineColor(col[k]); h[k]->SetLineWidth(1); h[k]->SetFillColorAlpha(col[k], 0.35); h[k]->Draw("HIST SAME"); }
    a->Draw("HIST SAME");
    TLegend* lg = new TLegend(0.15, 0.70, 0.62, 0.95); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
    lg->AddEntry(a, FR_NAME[0], "l"); for (int k = 1; k < FR_N; k++) lg->AddEntry(h[k], FR_NAME[k], "f"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/FlasherRatio.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/FlasherRatio.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("live %.1f d, E >= 1.2 MeV\n%-36s %10s %8s %16s\n", live / 86400, "category", "rate[Hz]", "share", "share Q_A/Q_B<0.3");
    int b3 = h[0]->FindBin(0.3 - 1e-9);
    for (int k = 0; k < FR_N; k++) printf("%-36s %10.4f %7.3f%% %15.3f%%\n", FR_NAME[k], h[k]->Integral(), 100 * h[k]->Integral() / h[0]->Integral(), 100 * h[k]->Integral(1, b3) / h[0]->Integral(1, b3));
}

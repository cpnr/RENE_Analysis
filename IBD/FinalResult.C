#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TPad.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"

// Conference figure of the nGd IBD-candidate sample: prompt energy, delayed energy and capture time for candidates, the accidental
// control sample (x 0.98) and the difference; poster mode draws candidates - accidental only, with a log-scale inset. -> results/ibd_background/FinalResult_nGd.pdf
void FinalResult(const char* tag = "AllRuns75", double days = 107.75, bool candOnly = false) {   // candOnly: candidates only -> IBDCandidates_nGd.pdf
    TH1::AddDirectory(false); gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    SetChannel(CH_NGD); const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US; TFile f(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, tag));
    TH1D *hP[2], *hD[2], *hT[2];
    for (int o = 0; o < 2; o++) { hP[o] = new TH1D(Form("P%d", o), ";Prompt energy [MeV];Candidates / day / 0.2 MeV", 50, 0, 10); hD[o] = new TH1D(Form("D%d", o), ";Delayed energy [MeV];Candidates / day / 0.2 MeV", 20, 6, 10); hT[o] = new TH1D(Form("T%d", o), ";Prompt – delayed time [µs];Candidates / day / 5 µs", 20, 0, 100);   // prompt axis from 0, entries start at the 1.2 MeV cut
        for (TH1D* h : {hP[o], hD[o], hT[o]}) h->Sumw2();
        TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); hP[o]->Fill(NpeToMeV(p._s1_energy)); hD[o]->Fill(NpeToMeV(p._s2_energy)); hT[o]->Fill(o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc); }
        for (TH1D* h : {hP[o], hD[o], hT[o]}) h->Scale((o ? sc : 1.0) / days); }
    TCanvas* cv = new TCanvas("cFR", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003); TH1D* net[3]; TH1D* C[3] = {hP[0], hD[0], hT[0]}; TH1D* A[3] = {hP[1], hD[1], hT[1]};
    for (int k = 0; k < 3; k++) { cv->cd(k + 1); gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.16); gPad->SetTopMargin(0.04);
        net[k] = (TH1D*)C[k]->Clone(Form("net%d", k)); net[k]->Add(A[k], -1);
        C[k]->SetLineColor(kBlack); C[k]->SetMarkerColor(kBlack); C[k]->SetLineWidth(1); A[k]->SetLineColor(kGray + 2); A[k]->SetMarkerColor(kGray + 2); A[k]->SetLineWidth(1); A[k]->SetFillColorAlpha(kGray + 1, 0.35); net[k]->SetLineColor(kAzure + 2); net[k]->SetMarkerColor(kAzure + 2); net[k]->SetLineWidth(1);
        TH1D* M = candOnly ? C[k] : net[k];   // poster: candidates only, or candidates - accidental only
        M->GetXaxis()->SetTitleSize(0.065); M->GetYaxis()->SetTitleSize(0.065); M->GetXaxis()->SetLabelSize(0.055); M->GetYaxis()->SetLabelSize(0.055); M->GetYaxis()->SetTitleOffset(1.25); M->GetXaxis()->SetTitleOffset(1.1);
        M->SetMinimum(0); M->SetMaximum(M->GetMaximum() * (candOnly ? 1.35 : 3.1)); M->Draw("HIST E");
        TLegend* lg = candOnly ? new TLegend(0.33, 0.86, 0.97, 0.955) : new TLegend(0.20, 0.865, 0.97, 0.925); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.046);
        lg->AddEntry(M, candOnly ? "IBD candidates" : "Candidates – accidental", "l");
        TF1* fe = nullptr;
        if (k == 2 && !candOnly) { fe = new TF1("fe", "[0]*exp(-x/[1])+[2]", 5, 100); fe->SetParameters(net[2]->GetBinContent(2), 30, net[2]->GetBinContent(18)); net[2]->Fit(fe, "QRN");
            fe->SetLineColor(kRed + 1); fe->SetLineStyle(1); fe->SetLineWidth(2); fe->Draw("SAME");
            TLatex tf; tf.SetNDC(); tf.SetTextFont(132); tf.SetTextSize(0.055); tf.SetTextColor(kRed + 1); tf.DrawLatex(0.22, 0.62, Form("%.0f \u00b1 %.0f \u00b5s", fe->GetParameter(1), fe->GetParError(1))); }   // fit value as text, not in the legend   // fit drawn, tau not printed (poster)
        lg->Draw(); gPad->RedrawAxis();
        if (!candOnly) {   // log-scale inset between the data and the legend
            TVirtualPad* mp = gPad; TPad* in = new TPad(Form("in%d", k), "", 0.555, 0.415, 0.935, 0.795); in->SetFillStyle(4000); in->SetLogy(); in->SetLeftMargin(0.17); in->SetRightMargin(0.03); in->SetBottomMargin(0.16); in->SetTopMargin(0.03); in->Draw(); in->cd();
            TH1D* n2 = (TH1D*)net[k]->Clone(Form("ni%d", k)); double lo = 1e9; for (int b = 1; b <= n2->GetNbinsX(); b++) if (n2->GetBinContent(b) > 0) lo = std::min(lo, n2->GetBinContent(b));
            n2->SetMinimum(std::max(1e-3, 0.5 * lo)); n2->SetMaximum(net[k]->GetBinContent(net[k]->GetMaximumBin()) * 3); n2->SetTitle(""); n2->GetXaxis()->SetTitle(""); n2->GetYaxis()->SetTitle("");
            n2->GetXaxis()->SetLabelSize(0); n2->GetYaxis()->SetLabelSize(0.13); n2->GetXaxis()->SetLabelOffset(0.02); n2->GetYaxis()->SetNdivisions(503); n2->GetXaxis()->SetNdivisions(505);
            n2->Draw("HIST E"); if (fe) fe->Draw("SAME"); in->RedrawAxis(); mp->cd(); }
    }
    TString base = candOnly ? "results/ibd_background/IBDCandidates_nGd" : "results/ibd_background/FinalResult_nGd", svg = base + ".svg"; cv->Print(svg, "svg");
    gSystem->Exec("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' " + svg + " && rsvg-convert -f pdf -o " + base + ".pdf " + svg + " && rm -f " + svg);
    TParameter<double>* l = (TParameter<double>*)f.Get("live_sec"); TParameter<double>* d = (TParameter<double>*)f.Get("veto_dead_sec");
    printf("live %.2f d, candidates %.0f, accidental %.0f, net %.2f +- %.2f /day\n", (l->GetVal() - d->GetVal()) / 86400, hP[0]->Integral() * days, hP[1]->Integral() * days / sc, net[0]->Integral(), std::sqrt(hP[0]->Integral() * days + sc * sc * hP[1]->Integral() * days / sc) / days);
}

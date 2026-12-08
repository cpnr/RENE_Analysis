#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>

// Same layout as PSDPairsDraw, for any method branch of results/misc/psd/pairs_methods.root (RENE4): net candidate prompts vs accidental prompts,
// |A| < 0.2, cut at the accidental 90 % quantile (upper or lower tail, chosen from the 1.2-2 MeV slice); delayed 6-10 MeV gammas as control.
// -> results/ibd_background/PSD_IBDpairs_<method>.pdf
void PSDPairsMethodDraw(const char* method = "prospect_p50_AB", const char* label = "PROSPECT tail fraction, Q(CFD+40..120) / Q(CFD-12..120), A+B", double xlo = 0, double xhi = 0.6) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TFile f("results/misc/psd/pairs_methods.root"); TTree* t = (TTree*)f.Get("T_PairsMethods"); Int_t acci, ok[2]; Float_t E[2], A[2], v[2];
    t->SetBranchAddress("acci", &acci); t->SetBranchAddress("ok", ok); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A); t->SetBranchAddress(method, v);
    const double sc = 0.98;
    struct Sl { int s; double lo, hi; const char* name; }; const Sl sl[4] = {{0, 1.2, 2, "prompt 1.2-2 MeV"}, {0, 2, 3, "prompt 2-3 MeV"}, {0, 3, 4, "prompt 3-4 MeV"}, {1, 6, 10, "delayed 6-10 MeV (#gamma control)"}};
    // direction from the 1.2-2 MeV slice
    bool high = true; { std::vector<double> xa, xc; for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (!ok[0] || E[0] < 1.2 || E[0] >= 2 || std::fabs(A[0]) > 0.2) continue; (acci ? xa : xc).push_back(v[0]); }
        std::sort(xa.begin(), xa.end()); double q90 = xa[(size_t)(0.9 * xa.size())], q10 = xa[(size_t)(0.1 * xa.size())];
        double eh = std::count_if(xc.begin(), xc.end(), [&](double y) { return y > q90; }) / (double)xc.size(), el = std::count_if(xc.begin(), xc.end(), [&](double y) { return y < q10; }) / (double)xc.size(); high = eh >= el; }
    TCanvas* cv = new TCanvas("cPPM", "", 2100, 1400); cv->Divide(3, 2, 0.004, 0.004);
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.3); };
    TGraphErrors* g = new TGraphErrors(); double ctrl = 0;
    for (int k = 0; k < 4; k++) { const Sl& q = sl[k];
        TH1D* hc = new TH1D(Form("hc%d", k), "", 60, xlo, xhi); TH1D* ha = new TH1D(Form("ha%d", k), "", 60, xlo, xhi); hc->Sumw2(); ha->Sumw2(); std::vector<double> xs, xc;
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (!ok[q.s] || E[q.s] < q.lo || E[q.s] >= q.hi || std::fabs(A[q.s]) > 0.2) continue; double x = v[q.s]; if (x == -9.f) continue; if (acci) { ha->Fill(x); xs.push_back(x); } else { hc->Fill(x); xc.push_back(x); } }   // -9 = waveform not usable
        if (xs.size() < 30) continue; std::sort(xs.begin(), xs.end()); double qc = xs[(size_t)((high ? 0.9 : 0.1) * xs.size())];
        auto above = [&](std::vector<double>& x) { return (double)std::count_if(x.begin(), x.end(), [&](double y) { return high ? y > qc : y < qc; }); };
        TH1D* hn = (TH1D*)hc->Clone(); hn->Add(ha, -sc); double net = xc.size() - sc * xs.size(), na = xs.size(); double aa = above(xs), cc = above(xc); double fn = (cc - sc * aa) / net, fa = aa / na, en = std::sqrt(cc + sc * sc * aa) / net;   // counts, not the in-range integral
        g->SetPoint(k, k < 3 ? 0.5 * (q.lo + q.hi) : 8, fn - fa); g->SetPointError(k, 0.5 * (q.hi - q.lo), en); if (k == 3) ctrl = fn - fa;
        cv->cd(k + 1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        hn->Scale(1. / net); ha->Scale(1. / na); hn->SetLineColor(kAzure + 2); hn->SetMarkerColor(kAzure + 2); hn->SetLineWidth(2); ha->SetLineColor(kGray + 2); ha->SetLineWidth(2); ha->SetFillColorAlpha(kGray + 1, 0.35);
        ax(hn); hn->SetTitle(Form("%s, |A| < 0.2;%s;Normalized / bin", q.name, label)); hn->SetMinimum(0); hn->SetMaximum(std::max(hn->GetMaximum(), ha->GetMaximum()) * 1.6); hn->GetXaxis()->SetTitleSize(0.038);
        hn->Draw("HIST E"); ha->Draw("HIST SAME"); hn->Draw("HIST E SAME");
        TLine* l = new TLine(qc, 0, qc, hn->GetMaximum() * 0.62); l->SetLineStyle(2); l->SetLineWidth(2); l->Draw();
        TLegend* lg = new TLegend(high ? 0.17 : 0.45, 0.66, high ? 0.70 : 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
        lg->AddEntry(hn, Form("candidate #minus acci (%.0f)", net), "l"); lg->AddEntry(ha, Form("accidental (%.0f)", na), "f"); lg->AddEntry(l, Form("acci %s line: %.0f%% vs %.0f%% beyond", high ? "90%" : "10%", 100 * fa, 100 * fn), "l"); lg->Draw(); gPad->RedrawAxis(); }
    cv->cd(5); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
    TH1D* fr = new TH1D("fr", Form("Excess beyond the accidental %s quantile;Energy [MeV];(candidate #minus acci) #minus accidental fraction", high ? "90%" : "10%"), 1, 1, 10); fr->SetMinimum(-0.05); fr->SetMaximum(0.45); ax(fr); fr->Draw();
    TLine* z = new TLine(1, 0, 10, 0); z->SetLineStyle(2); z->Draw(); g->SetMarkerStyle(20); g->SetMarkerColor(kAzure + 2); g->SetLineColor(kAzure + 2); g->SetMarkerSize(1.3); g->Draw("P SAME");
    TLegend* lg = new TLegend(0.17, 0.74, 0.96, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034); lg->AddEntry(g, method, "p"); lg->AddEntry((TObject*)0, Form("8 MeV point = delayed #gamma control (%+.2f)", ctrl), ""); lg->Draw(); gPad->RedrawAxis();
    TString svg = Form("results/ibd_background/PSD_IBDpairs_%s.svg", method); cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_IBDpairs_%s.pdf %s && rm -f %s", svg.Data(), method, svg.Data(), svg.Data()));
    printf("-> results/ibd_background/PSD_IBDpairs_%s.pdf (%s tail), gamma control %+.3f\n", method, high ? "upper" : "lower", ctrl);
}

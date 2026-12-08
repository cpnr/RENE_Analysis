#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"
#include <vector>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"

// nGd dT shape: 150 us vs 1 ms muon veto (69 IBD runs), 1 ms split by delayed band, and the n-Gd capture time from AmBe / Cf
struct Fit { double tau, etau, flat, chi2ndf, net; };

// start values: C from the 80-100 us tail, A from the 5-10 us bin, tau 30 us
static void Seed(TH1D* h, TF1* fe) {
    double C = std::max(0., (h->GetBinContent(17) + h->GetBinContent(18) + h->GetBinContent(19) + h->GetBinContent(20)) / 4);
    double A = std::max(1e-6, (h->GetBinContent(2) - C) * exp(7.5 / 30.));
    fe->SetParameters(A, 30, C); fe->SetParLimits(1, 3, 1000); fe->SetParLimits(2, 0, 10 * h->GetMaximum());
}

static Fit FitDT(TH1D* h, const char* name, double xmin = 5) {
    TF1* fe = new TF1(name, "[0]*exp(-x/[1])+[2]", xmin, 100);
    Seed(h, fe); h->Fit(fe, "QRNM");
    double I = h->Integral();
    return {fe->GetParameter(1), fe->GetParError(1), 100 * fe->GetParameter(2) * h->GetNbinsX() / std::max(1e-9, I), fe->GetNDF() > 0 ? fe->GetChisquare() / fe->GetNDF() : 0., I};
}

// fill candidate and acci dT (and delayed E) for pairs with delayed in [dlo, dhi)
static void FillPairs(const std::vector<TString>& files, double dlo, double dhi, TH1D* hc, TH1D* ha, TH1D* hEc = nullptr, TH1D* hEa = nullptr) {
    for (auto& fn : files) {
        TFile f(fn); if (f.IsZombie()) continue;
        for (int o = 0; o < 2; o++) {
            TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); if (!t) continue;
            IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i); double ed = NpeToMeV(p._s2_energy), dt = o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
                TH1D* hE = o ? hEa : hEc; if (hE) hE->Fill(ed);
                if (ed < dlo || ed >= dhi) continue;
                (o ? ha : hc)->Fill(dt);
            }
        }
    }
}

void TauVeto1ms(double days = 102.06, double acciCorr1ms = 1.027) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    const TString d3 = Form("%sStep3/", SAMPLE_DIR);
    std::vector<TString> f150, f1ms;
    { TSystemDirectory d("d", d3); TList* l = d.GetListOfFiles(); TIter nx(l); TObject* o;
      while ((o = nx())) { TString nm = o->GetName(); if (nm.BeginsWith("step4_Run") && nm.EndsWith("_nGd_veto1000.root")) {
          f1ms.push_back(d3 + nm); TString b = nm; b.ReplaceAll("_veto1000", ""); f150.push_back(d3 + b); } } }
    std::sort(f150.begin(), f150.end()); std::sort(f1ms.begin(), f1ms.end());

    auto mk = [](const char* n) { return new TH1D(n, ";ΔT [μs];(Candidate − Acci) / day / 5 μs", 20, 0, 100); };
    auto net = [&](TH1D* c, TH1D* a, double s, double norm) { TH1D* h = (TH1D*)c->Clone(); h->Add(a, -s); h->Scale(1. / norm); return h; };

    // IBD: 150 us vs 1 ms (all delayed 6-10), 1 ms split 6-7.5 / 7.5-9
    TH1D *c150 = mk("c150"), *a150 = mk("a150"), *c1 = mk("c1"), *a1 = mk("a1");
    FillPairs(f150, 6, 10, c150, a150); FillPairs(f1ms, 6, 10, c1, a1);
    TH1D *cL = mk("cL"), *aL = mk("aL"), *cH = mk("cH"), *aH = mk("aH");
    FillPairs(f1ms, 6, 7.5, cL, aL); FillPairs(f1ms, 7.5, 9, cH, aH);
    TH1D* N150 = net(c150, a150, sc, days);
    TH1D* N1 = net(c1, a1, sc * acciCorr1ms, days);
    TH1D* N1raw = net(c1, a1, sc, days);
    TH1D* NL = net(cL, aL, sc * acciCorr1ms, days);
    TH1D* NH = net(cH, aH, sc * acciCorr1ms, days);

    // sources: delayed spectrum to locate the n-Gd peak, then dT in peak +- 1 MeV
    struct Src { const char* nm; std::vector<TString> f; double norm; } src[2] = {
        {"AmBe 4221", {d3 + "step4_Run004221_nGd.root"}, 1},
        {"Cf-252 4230+4231", {d3 + "step4_Run004230_nGd.root", d3 + "step4_Run004231_nGd.root"}, 1}};
    TH1D *Ns[2], *Es[2]; double pk[2];
    for (int k = 0; k < 2; k++) {
        TH1D* ec = new TH1D(Form("ec%d", k), ";Delayed energy [MeV];(Candidate − Acci) / 0.1 MeV", 40, 6, 10), *ea = (TH1D*)ec->Clone(Form("ea%d", k));
        TH1D *dc = mk(Form("dc%d", k)), *da = mk(Form("da%d", k));
        FillPairs(src[k].f, 6, 10, dc, da, ec, ea);
        Es[k] = net(ec, ea, sc, 1);
        TF1 g(Form("g%d", k), "gaus", 6, 10); int b = Es[k]->GetMaximumBin(); double x0 = Es[k]->GetBinCenter(b);
        g.SetParameters(Es[k]->GetMaximum(), x0, 0.4); Es[k]->Fit(&g, "QRN", "", x0 - 0.5, x0 + 0.5); pk[k] = g.GetParameter(1);
        TH1D *dc2 = mk(Form("dc2%d", k)), *da2 = mk(Form("da2%d", k));
        FillPairs(src[k].f, pk[k] - 1, pk[k] + 1, dc2, da2);
        // high source rate: the 1 ms acci window over-subtracts (pairs are lost to multiplicity), so fit candidates with a free C
        Ns[k] = (TH1D*)dc2->Clone(Form("Ns%d", k)); Ns[k]->Sumw2(); Ns[k]->Scale(1. / Ns[k]->Integral()); Ns[k]->GetYaxis()->SetTitle("Candidates, normalized / 5 μs");
    }

    Fit r150 = FitDT(N150, "f150"), r1 = FitDT(N1, "f1"), r1raw = FitDT(N1raw, "f1raw"), rL = FitDT(NL, "fL"), rH = FitDT(NH, "fH");
    Fit rs[2], rt[2]; for (int k = 0; k < 2; k++) { rs[k] = FitDT(Ns[k], Form("fs%d", k)); rt[k] = FitDT(Ns[k], Form("ft%d", k), 20); }
    Fit r150t = FitDT(N150, "f150t", 20), r1t = FitDT(N1, "f1t", 20);

    TCanvas* cv = new TCanvas("cTV", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto style = [](TH1D* h, int c) { h->SetLineColor(c); h->SetMarkerColor(c); h->SetLineWidth(2);
        h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); };
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.033);
    auto drawFit = [&](TH1D* h, int c, const char* n, double xmin = 5) { TF1* fe = new TF1(n, "[0]*exp(-x/[1])+[2]", xmin, 100); Seed(h, fe);
        h->Fit(fe, "QRNM"); fe->SetLineColor(c); fe->SetLineWidth(2); fe->SetNpx(300); fe->Draw("same");
        TF1* fc = new TF1(Form("%s_c", n), "[0]", xmin, 100); fc->SetParameter(0, fe->GetParameter(2)); fc->SetLineColor(c); fc->SetLineStyle(2); fc->SetLineWidth(2); fc->Draw("same"); };
    auto lab = [&](double y, int c, const char* s, const Fit& r) { tx.SetTextColor(c);
        tx.DrawLatex(0.19, y, s); tx.DrawLatex(0.38, y, r.etau < 0.5 ? Form("τ = %.2f ± %.2f μs", r.tau, r.etau) : Form("τ = %.1f ± %.1f μs", r.tau, r.etau));
        tx.DrawLatex(0.67, y, Form("flat %.0f%%", r.flat)); tx.DrawLatex(0.79, y, Form("χ²/ndf %.1f", r.chi2ndf)); };

    // 1. 150 us vs 1 ms veto
    cv->cd(1); pad(); style(N150, kGray + 2); style(N1, kRed + 1);
    N150->SetMinimum(0); N150->SetMaximum(std::max(N150->GetMaximum(), N1->GetMaximum()) * 2.0); N150->Draw("HIST E"); N1->Draw("HIST E same");
    drawFit(N150, kGray + 2, "d150"); drawFit(N1, kRed + 1, "d1");
    lab(0.88, kGray + 2, "veto 150 μs", r150); lab(0.82, kRed + 1, "veto 1 ms", r1);
    tx.SetTextColor(kBlack); tx.DrawLatex(0.20, 0.76, "IBD runs, delayed 6-10 MeV"); tx.DrawLatex(0.20, 0.71, "fit 5-100 μs, dashed: C"); gPad->RedrawAxis();
    // 2. 1 ms, delayed bands
    cv->cd(2); pad(); style(NL, kOrange + 7); style(NH, kAzure + 2);
    NL->SetMinimum(0); NL->SetMaximum(std::max(NL->GetMaximum(), NH->GetMaximum()) * 2.0); NL->Draw("HIST E"); NH->Draw("HIST E same");
    drawFit(NL, kOrange + 7, "dL"); drawFit(NH, kAzure + 2, "dH");
    lab(0.88, kOrange + 7, "6-7.5 MeV", rL); lab(0.82, kAzure + 2, "7.5-9 MeV", rH);
    tx.SetTextColor(kBlack); tx.DrawLatex(0.20, 0.76, "IBD runs, veto 1 ms"); tx.DrawLatex(0.20, 0.71, "fit 5-100 μs, dashed: C"); gPad->RedrawAxis();
    // 3. sources
    cv->cd(3); pad(); style(Ns[0], kGreen + 2); style(Ns[1], kMagenta + 1);
    Ns[0]->SetMinimum(0); Ns[0]->SetMaximum(std::max(Ns[0]->GetMaximum(), Ns[1]->GetMaximum()) * 2.0); Ns[0]->Draw("HIST E"); Ns[1]->Draw("HIST E same");
    drawFit(Ns[0], kGreen + 2, "ds0", 20); drawFit(Ns[1], kMagenta + 1, "ds1", 20);
    lab(0.88, kGreen + 2, "AmBe 4221", rt[0]); lab(0.82, kMagenta + 1, "Cf 4230+31", rt[1]);
    tx.SetTextColor(kBlack); tx.DrawLatex(0.20, 0.76, Form("delayed: peak ± 1 MeV (peak AmBe %.2f, Cf %.2f MeV)", pk[0], pk[1]));
    tx.DrawLatex(0.20, 0.70, "candidates only, fit 20-100 μs, dashed: C"); gPad->RedrawAxis();

    TString svg = "results/ibd_background/TauVeto1ms_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/TauVeto1ms_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    auto pr = [](const char* s, const Fit& r) { printf("%-28s net %8.2f  tau %5.2f +- %4.2f us  flat %5.1f%%  chi2/ndf %.2f\n", s, r.net, r.tau, r.etau, r.flat, r.chi2ndf); };
    printf("files: %zu (150 us) / %zu (1 ms)\n", f150.size(), f1ms.size());
    pr("IBD 150us 6-10", r150); pr("IBD 1ms 6-10 (acci x1.027)", r1); pr("IBD 1ms 6-10 (no corr)", r1raw);
    pr("IBD 1ms 6-7.5", rL); pr("IBD 1ms 7.5-9", rH);
    printf("AmBe peak %.2f MeV, window %.2f-%.2f\n", pk[0], pk[0] - 1, pk[0] + 1); pr("AmBe 4221 5-100", rs[0]); pr("AmBe 4221 20-100", rt[0]);
    printf("Cf peak %.2f MeV, window %.2f-%.2f\n", pk[1], pk[1] - 1, pk[1] + 1); pr("Cf 4230+4231 5-100", rs[1]); pr("Cf 4230+4231 20-100", rt[1]);
    pr("IBD 150us 20-100", r150t); pr("IBD 1ms 20-100", r1t);
}

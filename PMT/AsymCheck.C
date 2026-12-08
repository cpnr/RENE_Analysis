// AsymCheck.C
//   Is the PMT charge asymmetry A = (QB - QA)/(QA + QB) a position measure, and does the energy depend on it?
//   nGd pairs with the step4 cuts (150 us muon veto, echo removal, delayed-first pairing in [2,100) us, isolation 200/400 us),
//   delayed window opened to 3-12 MeV; accidentals from [1000,1100) us. QA, QB kept for prompt and delayed.
//   Page 1: prompt A vs delayed A (candidates - accidentals) and the correlation for candidates / accidentals.
//   Page 2: delayed and prompt energy vs A: E = f(QA + QB) and E_geo = f(2 sqrt(QA QB)).
//   Printed: Gd peak (delayed 6-10 MeV mean) and <QB>/<QA> on the A half and B half per period (C1, C2-C4, C5).
//
// Usage:   root -l -b -q 'PMT/AsymCheck.C+(4237, "outdir")'   one run -> outdir/asym_Run<run>.root (pair tree)
//          root -l -b -q 'PMT/AsymCheck.C+(0, "outdir")'      draw
// Output:  results/ibd_background/AsymCheck_nGd.pdf

#include <cstdio>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

struct Sg { double t, qa, qb; double q() const { return qa + qb; } };

static void processRun(int run, TString outDir) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* t = OpenStep2Clean(rs, MUON_VETO_US);
    if (!t || t->GetEntries() == 0 || !t->GetBranch("q0")) { printf("[ERROR] no slim Step2 for run %d\n", run); return; }
    Double_t tu = 0, dmu = -1; Float_t q0 = 0, q1 = 0; bool hasMu = t->GetBranch("dt_mu");
    t->SetBranchStatus("*", 0); for (const char* b : {"t_us", "q0", "q1"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    if (hasMu) { t->SetBranchStatus("dt_mu", 1); t->SetBranchAddress("dt_mu", &dmu); }
    // same single selection as LoadCleanSingles, keeping both charges
    std::vector<Sg> ev; ev.reserve(t->GetEntries());
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (hasMu && dmu >= 0 && dmu < MUON_VETO_US) continue;
        if (q0 < 5.0 && q1 < 5.0) continue;
        Sg s{tu, std::max(0.0, (double)q0), std::max(0.0, (double)q1)};
        if (s.q() > LOWER_LIMIT) ev.push_back(s);
    }
    delete t;
    std::sort(ev.begin(), ev.end(), [](const Sg& a, const Sg& b) { return a.t < b.t; });
    // DAQ re-trigger echoes, as in RunBothChannels
    { std::vector<Sg> k; k.reserve(ev.size());
      for (const auto& e : ev) {
          if (!k.empty()) { double d = e.t - k.back().t; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e.q() < ECHO_FRAC * k.back().q()) continue; }
          k.push_back(e);
      }
      ev.swap(k); }

    const Long64_t n = ev.size();
    const double edLo = MeVToNpe(3.0), edHi = MeVToNpe(12.0);
    auto isS1 = [&](Long64_t i) { return ev[i].q() >= S1_MIN_NPE && ev[i].q() <= S1_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1].t <= ev[i1].t + DT_MAX_US) ++w; return w; };
    // multiplicity, same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1].q() >= LOWER_LIMIT && ev[i1].t - ev[i1 - 1].t < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1].q() >= LOWER_LIMIT && ev[i2 + 1].t - ev[i2].t < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    // delayed-first, nearest preceding prompt in [lo, hi) passing multiplicity; returns its index or -1
    auto prompt = [&](Long64_t i2, double lo, double hi) -> Long64_t {
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2].t - ev[i1].t;
            if (dt > hi) break;
            if (dt >= lo && isS1(i1)) return pass(i1, i2) ? i1 : -1;
        }
        return -1;
    };

    TFile fo(Form("%s/asym_Run%s.root", outDir.Data(), rs), "RECREATE");
    TTree tr("T", "nGd pairs with PMT charges");
    Int_t acci, rn = run; Double_t qaP, qbP, qaD, qbD, dt;
    tr.Branch("run", &rn); tr.Branch("acci", &acci); tr.Branch("dt", &dt);
    tr.Branch("qaP", &qaP); tr.Branch("qbP", &qbP); tr.Branch("qaD", &qaD); tr.Branch("qbD", &qbD);
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (ev[i2].q() < edLo || ev[i2].q() > edHi) continue;
        for (acci = 0; acci < 2; acci++) {
            Long64_t i1 = acci ? prompt(i2, DT_ACCI_US, DT_ACCI_US + DT_MAX_US) : prompt(i2, DT_MIN_US, DT_MAX_US);
            if (i1 < 0) continue;
            dt = ev[i2].t - ev[i1].t; qaP = ev[i1].qa; qbP = ev[i1].qb; qaD = ev[i2].qa; qbD = ev[i2].qb; tr.Fill();
        }
    }
    tr.Write(); fo.Close();
    printf("[DONE] run %d: %lld pairs\n", run, tr.GetEntries());
}

static void draw(TString inDir) {
    SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz"); gStyle->SetPalette(kRainBow);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TChain ch("T"); for (int r = 4237; r <= 4363; r++) { TString fn = Form("%s/asym_Run%06d.root", inDir.Data(), r); if (!gSystem->AccessPathName(fn)) ch.Add(fn); }
    Int_t acci, run; Double_t qaP, qbP, qaD, qbD, dt;
    ch.SetBranchAddress("run", &run); ch.SetBranchAddress("acci", &acci); ch.SetBranchAddress("dt", &dt);
    ch.SetBranchAddress("qaP", &qaP); ch.SetBranchAddress("qbP", &qbP); ch.SetBranchAddress("qaD", &qaD); ch.SetBranchAddress("qbD", &qbD);
    auto asym = [](double a, double b) { return (b - a) / (a + b); };

    const int NA = 24; const double A0 = -0.6, A1 = 0.6;
    TH2D* hAA[2]; for (int o = 0; o < 2; o++) hAA[o] = new TH2D(Form("hAA%d", o), "", 30, -0.6, 0.6, 30, -0.6, 0.6);
    // net sums per delayed-A bin: [0] delayed Gd 6-10 E, [1] E_geo, and the same for the prompt vs prompt A
    TH1D *wD = new TH1D("wD", "", NA, A0, A1), *sD = (TH1D*)wD->Clone("sD"), *gD = (TH1D*)wD->Clone("gD"), *s2D = (TH1D*)wD->Clone("s2D"), *g2D = (TH1D*)wD->Clone("g2D");
    TH1D *wP = (TH1D*)wD->Clone("wP"), *sP = (TH1D*)wD->Clone("sP"), *gP = (TH1D*)wD->Clone("gP"), *s2P = (TH1D*)wD->Clone("s2P"), *g2P = (TH1D*)wD->Clone("g2P");
    // Gd peak per period and half: [period][half] net sum, sum E, sum E^2
    const char* pname[3] = {"C1 (4237-4334)", "C2-C4 (4340-4346)", "C5 (4347-4363)"};
    double pw[3][2] = {{0}}, ps[3][2] = {{0}}, ps2[3][2] = {{0}}, pqa[3][2] = {{0}}, pqb[3][2] = {{0}};
    double cxy[2] = {0}, cx[2] = {0}, cy[2] = {0}, cxx[2] = {0}, cyy[2] = {0}, cn[2] = {0};
    long nInBox[2] = {0};
    for (Long64_t i = 0; i < ch.GetEntries(); i++) {
        ch.GetEntry(i);
        double w = acci ? -sc : 1.0, aP = asym(qaP, qbP), aD = asym(qaD, qbD);
        double eP = NpeToMeV(qaP + qbP), eD = NpeToMeV(qaD + qbD), gPv = NpeToMeV(2 * sqrt(qaP * qbP)), gDv = NpeToMeV(2 * sqrt(qaD * qbD));
        bool gd = eD >= 6 && eD <= 10;
        if (gd) { nInBox[acci]++;
            hAA[0]->Fill(aP, aD, w);
            cn[acci]++; cx[acci] += aP; cy[acci] += aD; cxy[acci] += aP * aD; cxx[acci] += aP * aP; cyy[acci] += aD * aD;
            wP->Fill(aP, w); sP->Fill(aP, w * eP); s2P->Fill(aP, w * eP * eP); gP->Fill(aP, w * gPv); g2P->Fill(aP, w * gPv * gPv);
        }
        // delayed response: Gd captures selected loosely on E_geo so the cut does not follow the position effect
        if (gDv >= 6 && gDv <= 10) { wD->Fill(aD, w); sD->Fill(aD, w * eD); s2D->Fill(aD, w * eD * eD); gD->Fill(aD, w * gDv); g2D->Fill(aD, w * gDv * gDv); }
        if (gd) { int p = run <= 4334 ? 0 : run <= 4346 ? 1 : 2, h = aD > 0.05; pw[p][h] += w; ps[p][h] += w * eD; ps2[p][h] += w * eD * eD; pqa[p][h] += w * qaD; pqb[p][h] += w * qbD; }
    }
    printf("pairs with delayed 6-10 MeV: candidates %ld, accidentals %ld\n", nInBox[0], nInBox[1]);
    for (int o = 0; o < 2; o++) {
        double vx = cxx[o] / cn[o] - pow(cx[o] / cn[o], 2), vy = cyy[o] / cn[o] - pow(cy[o] / cn[o], 2);
        printf("%s: corr(prompt A, delayed A) = %.3f (N %.0f)\n", o ? "accidentals" : "candidates ", (cxy[o] / cn[o] - cx[o] * cy[o] / cn[o] / cn[o]) / sqrt(vx * vy), cn[o]);
    }
    // weighted mean and its error per A bin
    auto prof = [&](TH1D* w, TH1D* s, TH1D* s2, const char* n) {
        TGraphErrors* g = new TGraphErrors; g->SetName(n);
        for (int b = 1; b <= NA; b++) { double W = w->GetBinContent(b); if (W < 40) continue;
            double m = s->GetBinContent(b) / W, v = std::max(0.0, s2->GetBinContent(b) / W - m * m);
            g->SetPoint(g->GetN(), w->GetBinCenter(b), m); g->SetPointError(g->GetN() - 1, 0, sqrt(v / W)); }
        return g;
    };
    TGraphErrors *gDs = prof(wD, sD, s2D, "gDs"), *gDg = prof(wD, gD, g2D, "gDg"), *gPs = prof(wP, sP, s2P, "gPs"), *gPg = prof(wP, gP, g2P, "gPg");
    printf("\ndelayed (Gd, 6-10 MeV on E_geo) vs delayed A:   A   E_sum   E_geo\n");
    for (int i = 0; i < gDs->GetN(); i++) printf("  %+.2f  %.2f  %.2f\n", gDs->GetX()[i], gDs->GetY()[i], gDg->GetY()[i]);
    printf("\nprompt vs prompt A (pairs with delayed 6-10):   A   E_sum   E_geo\n");
    for (int i = 0; i < gPs->GetN(); i++) printf("  %+.2f  %.2f  %.2f\n", gPs->GetX()[i], gPs->GetY()[i], gPg->GetY()[i]);
    printf("\nGd delayed per period: half  net  mean E  <QB>/<QA>\n");
    for (int p = 0; p < 3; p++) for (int h = 0; h < 2; h++) {
        double m = ps[p][h] / pw[p][h], e = sqrt(std::max(0.0, ps2[p][h] / pw[p][h] - m * m) / pw[p][h]);
        printf("  %-20s %s  %6.0f  %.3f +- %.3f  %.3f\n", pname[p], h ? "B half (A>0.05)" : "A half (A<0.05)", pw[p][h], m, e, pqb[p][h] / pqa[p][h]);
    }

    TCanvas* cv = new TCanvas("cAC", "", 1800, 750);
    TString pdf = "results/ibd_background/AsymCheck_nGd.pdf", pages = "";
    auto page = [&](int k) { TString sv = Form("results/ibd_background/AsymCheck_nGd_p%d.svg", k); cv->Print(sv, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", sv.Data(), sv.Data(), sv.Data(), sv.Data()));
        pages += sv + ".pdf "; };
    // page 1: prompt A vs delayed A, and the delayed-A distribution in prompt-A slices
    cv->Clear(); cv->Divide(2, 1, 0.004, 0.004);
    cv->cd(1); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.19); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05);
    hAA[0]->GetXaxis()->SetTitle("Prompt A = (Q_{B} #minus Q_{A}) / (Q_{A} + Q_{B})"); hAA[0]->GetYaxis()->SetTitle("Delayed A");
    hAA[0]->GetZaxis()->SetTitle("candidates #minus accidentals"); hAA[0]->GetZaxis()->SetTitleOffset(1.0); hAA[0]->SetMinimum(0); hAA[0]->Draw("colz");
    cv->cd(2); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05);
    const double sl[4] = {-0.6, -0.05, 0.12, 0.6}; int sc3[3] = {kRed + 1, kBlack, kAzure + 2}; TH1D* py[3]; double ym = 0;
    for (int k = 0; k < 3; k++) { py[k] = hAA[0]->ProjectionY(Form("py%d", k), hAA[0]->GetXaxis()->FindBin(sl[k] + 1e-6), hAA[0]->GetXaxis()->FindBin(sl[k + 1] - 1e-6), "e"); ym = std::max(ym, py[k]->GetMaximum()); }
    TLegend* l1 = new TLegend(0.16, 0.76, 0.70, 0.94); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.042);
    for (int k = 0; k < 3; k++) { py[k]->SetLineColor(sc3[k]); py[k]->SetLineWidth(2);
        if (!k) { py[k]->GetXaxis()->SetTitle("Delayed A"); py[k]->GetYaxis()->SetTitle("candidates #minus accidentals / 0.04"); py[k]->SetMinimum(0); py[k]->SetMaximum(ym * 1.5); py[k]->Draw("hist e"); }
        else py[k]->Draw("hist e same");
        l1->AddEntry(py[k], Form("prompt A in [%.2f, %.2f)", sl[k], sl[k + 1]), "l"); }
    l1->Draw(); page(0);
    // page 2: energy vs A
    cv->Clear(); cv->Divide(2, 1, 0.004, 0.004);
    TGraphErrors* gr[2][2] = {{gDs, gDg}, {gPs, gPg}};
    const char* ttl[2] = {"Delayed (Gd capture)", "Prompt (pairs with delayed 6-10 MeV)"};
    for (int k = 0; k < 2; k++) {
        cv->cd(k + 1); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05);
        double lo = 1e9, hi = -1e9; for (int j = 0; j < 2; j++) for (int i = 0; i < gr[k][j]->GetN(); i++) { lo = std::min(lo, gr[k][j]->GetY()[i]); hi = std::max(hi, gr[k][j]->GetY()[i]); }
        TH1D* fr = new TH1D(Form("fr%d", k), Form(";%s A;mean energy [MeV]", k ? "Prompt" : "Delayed"), 10, A0, A1);
        fr->SetMinimum(lo - 0.15 * (hi - lo)); fr->SetMaximum(hi + 0.6 * (hi - lo)); fr->Draw();
        for (int j = 0; j < 2; j++) { gr[k][j]->SetMarkerStyle(j ? 24 : 20); gr[k][j]->SetMarkerSize(1.4); gr[k][j]->SetMarkerColor(j ? kRed + 1 : kBlack); gr[k][j]->SetLineColor(j ? kRed + 1 : kBlack); gr[k][j]->Draw("P same"); }
        TLegend* lg = new TLegend(0.16, 0.76, 0.96, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042); lg->SetHeader(ttl[k]);
        lg->AddEntry(gr[k][0], "E from Q_{A} + Q_{B}", "pe"); lg->AddEntry(gr[k][1], "E_{geo} from 2#sqrt{Q_{A}Q_{B}}", "pe"); lg->Draw();
    }
    page(1);
    gSystem->Exec(Form("pdfunite %s %s && rm -f %s", pages.Data(), pdf.Data(), pages.Data()));
    printf("-> %s\n", pdf.Data());
}

void AsymCheck(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

// SourceDelayed.C
//   Delayed-energy shape of nGd pairs in neutron-source runs vs IBD runs.
//   Source runs: step4 cuts (150 us muon veto, echo removal, delayed-first pairing in [2,100) us, isolation 200/400 us),
//   delayed window opened to 4-12 MeV; accidentals from [1000,1100) us scaled by 0.98.
//   IBD runs: step4 T_IBD / T_IBD_Acci (delayed 6-10 MeV).
//
// Usage:   root -l -b -q 'Source/SourceDelayed.C+(4221, "outdir")'   one source run -> outdir/src_Run<run>.root
//          root -l -b -q 'Source/SourceDelayed.C+(0, "outdir")'      draw
// Output:  results/ibd_background/SourceDelayed_nGd.pdf

#include <cstdio>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const double ED_LO = 4, ED_HI = 12;
static const int NBIN = 40;   // 0.2 MeV

static void processRun(int run, TString outDir) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US);
    if (!tIn || tIn->GetEntries() == 0) { printf("[ERROR] no Step2 for run %d\n", run); return; }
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

    const Long64_t n = ev.size();
    const double edLo = MeVToNpe(ED_LO), edHi = MeVToNpe(ED_HI);
    auto isS1 = [&](Long64_t i) { return ev[i]._pe_sum >= S1_MIN_NPE && ev[i]._pe_sum <= S1_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1]._t_us <= ev[i1]._t_us + DT_MAX_US) ++w; return w; };
    // multiplicity, same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1]._pe_sum >= LOWER_LIMIT && ev[i1]._t_us - ev[i1 - 1]._t_us < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1]._pe_sum >= LOWER_LIMIT && ev[i2 + 1]._t_us - ev[i2]._t_us < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    // delayed-first, nearest preceding prompt in [lo, hi) that passes multiplicity
    auto paired = [&](Long64_t i2, double lo, double hi) {
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2]._t_us - ev[i1]._t_us;
            if (dt > hi) break;
            if (dt >= lo && isS1(i1)) return pass(i1, i2);
        }
        return false;
    };

    TFile fo(Form("%s/src_Run%s.root", outDir.Data(), rs), "RECREATE");
    TH1D hc("hc", "", NBIN, ED_LO, ED_HI), ha("ha", "", NBIN, ED_LO, ED_HI);
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (ev[i2]._pe_sum < edLo || ev[i2]._pe_sum > edHi) continue;
        double ed = NpeToMeV(ev[i2]._pe_sum);
        if (paired(i2, DT_MIN_US, DT_MAX_US)) hc.Fill(ed);
        if (paired(i2, DT_ACCI_US, DT_ACCI_US + DT_MAX_US)) ha.Fill(ed);
    }
    hc.Write(); ha.Write(); fo.Close();
    printf("[DONE] run %d: candidates %.0f, accidentals %.0f\n", run, hc.GetEntries(), ha.GetEntries());
}

static void draw(TString inDir) {
    SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    // net delayed spectrum of one source group
    auto src = [&](std::vector<int> runs, const char* name) -> TH1D* {
        TH1D* h = new TH1D(name, "", NBIN, ED_LO, ED_HI); h->Sumw2(); int nr = 0;
        for (int r : runs) { TString fn = Form("%s/src_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue;
            TFile f(fn); nr++; h->Add((TH1D*)f.Get("hc")); h->Add((TH1D*)f.Get("ha"), -sc); }
        return nr ? h : nullptr;
    };
    TH1D* hAm = src({4221}, "AmBe"); TH1D* hCf = src({4230, 4231}, "Cf");
    // IBD runs from step4
    TH1D* hI = new TH1D("IBD", "", NBIN, ED_LO, ED_HI); hI->Sumw2();
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form(SAMPLE_DIR "Step3/step4_Run%06d_nGd.root", r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn);
        for (int o = 0; o < 2; o++) { TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); hI->Fill(NpeToMeV(p._s2_energy), o ? -sc : 1.0); } }
    }
    // shapes normalised to the 6-10 MeV area; 6-7.5 / 6-9 fractions and peak position
    auto I = [](TH1D* h, double a, double b, double* e = nullptr) { double d; return h->IntegralAndError(h->FindBin(a + 1e-6), h->FindBin(b - 1e-6), e ? *e : d); };
    TH1D* hs[3] = {hI, hAm, hCf}; const char* nm[3] = {"IBD runs (69 runs)", "AmBe (run 4221)", "Cf-252 (runs 4230, 4231)"};
    int col[3] = {kBlack, kRed + 1, kAzure + 2};
    printf("%-26s %10s %14s %10s\n", "sample", "net 6-10", "f(6-7.5/6-9)", "mean 7.5-9");
    for (int k = 0; k < 3; k++) {
        TH1D* h = hs[k]; if (!h) continue;
        double e1, e2, a1 = I(h, 6, 7.5, &e1), a2 = I(h, 7.5, 9, &e2), f = a1 / (a1 + a2);
        double ef = sqrt(pow(a2 * e1, 2) + pow(a1 * e2, 2)) / pow(a1 + a2, 2);
        h->GetXaxis()->SetRangeUser(7.5, 9); double m = h->GetMean(); h->GetXaxis()->SetRange(0, 0);
        printf("%-26s %10.0f %8.3f+-%.3f %10.3f\n", nm[k], I(h, 6, 10), f, ef, m);
        h->Scale(1. / I(h, 6, 10));
    }
    TCanvas* cv = new TCanvas("cSD", "", 1000, 750);
    cv->SetLeftMargin(0.13); cv->SetRightMargin(0.03); cv->SetBottomMargin(0.13); cv->SetTopMargin(0.05);
    double ym = 0; for (TH1D* h : hs) if (h) ym = std::max(ym, h->GetMaximum());
    bool first = true;
    for (int k : {1, 2, 0}) { TH1D* h = hs[k]; if (!h) continue;
        h->SetLineColor(col[k]); h->SetMarkerColor(col[k]); h->SetLineWidth(2);
        if (k) h->SetFillColorAlpha(col[k], 0.15);
        if (first) { h->GetXaxis()->SetTitle("Delayed energy [MeV]"); h->GetYaxis()->SetTitle("(Candidate #minus Acci), area 6-10 MeV = 1 / 0.2 MeV");
            h->SetMinimum(-0.01); h->SetMaximum(ym * 1.5); h->Draw("hist e"); first = false; } else h->Draw("hist e same"); }
    for (double x : {6.0, 10.0}) { TLine* l = new TLine(x, -0.01, x, ym * 1.5); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
    TLegend* lg = new TLegend(0.15, 0.78, 0.60, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    for (int k = 0; k < 3; k++) if (hs[k]) lg->AddEntry(hs[k], nm[k], k ? "f" : "le");
    lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/SourceDelayed_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/SourceDelayed_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/SourceDelayed_nGd.pdf\n");
}

void SourceDelayed(int run = 0, TString dir = ".") {
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

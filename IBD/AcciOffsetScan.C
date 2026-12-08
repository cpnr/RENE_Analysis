// AcciOffsetScan.C
//   nGd IBD: does the accidental subtraction depend on where the off-time window sits?
//   Same pairing, echo removal, muon veto and multiplicity as RunBothChannels (step4), but the
//   accidental window [off, off+100) us is moved to off = 200, 500, 1000, 2000, 5000 us.
//
// Usage:   root -l -b -q 'IBD/AcciOffsetScan.C+(4237, "outdir")'   one run -> outdir/acci_Run<run>.root
//          root -l -b -q 'IBD/AcciOffsetScan.C+(0, "outdir")'      sum the runs, draw
// Output:  results/ibd_background/AcciOffsetScan_nGd.pdf

#include <cstdio>
#include <fstream>
#include <vector>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TGaxis.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step2Reader.h"

static const int NOFF = 5;
static const double OFF[NOFF] = {200, 500, 1000, 2000, 5000};
static const int NB = 49;   // 2 us bins over [2,100) us

static void processRun(int run, TString outDir) {
    SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US);
    if (!tIn || tIn->GetEntries() == 0) { printf("[ERROR] no Step2 for run %d\n", run); return; }
    double liveSec = 0, deadSec = MuonVetoDeadSec(rs, MUON_VETO_US, &liveSec);
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, std::min(S1_MIN_NPE, S2_MIN_NPE), "Load Step2", MUON_VETO_US);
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
    auto isS1 = [&](Long64_t i) { return ev[i]._pe_sum >= S1_MIN_NPE && ev[i]._pe_sum <= S1_MAX_NPE; };
    auto isS2 = [&](Long64_t i) { return ev[i]._pe_sum >= S2_MIN_NPE && ev[i]._pe_sum <= S2_MAX_NPE; };
    auto windowEnd = [&](Long64_t i1) { Long64_t w = i1; while (w + 1 < n && ev[w + 1]._t_us <= ev[i1]._t_us + DT_MAX_US) ++w; return w; };
    // multiplicity of a pair (i1, i2), same as passMult in RunBothChannels
    auto pass = [&](Long64_t i1, Long64_t i2) {
        if (i1 > 0 && ev[i1 - 1]._pe_sum >= LOWER_LIMIT && ev[i1]._t_us - ev[i1 - 1]._t_us < ISO_PRE_US) return false;
        if (i2 + 1 < n && ev[i2 + 1]._pe_sum >= LOWER_LIMIT && ev[i2 + 1]._t_us - ev[i2]._t_us < ISO_POST_US) return false;
        Long64_t w = windowEnd(i1);
        return (double)(w - i1) - (i2 <= w ? 1.0 : 0.0) <= 0;
    };
    // delayed-first, nearest preceding prompt inside [lo, hi); returns dT if the pair passes multiplicity, else -1
    auto pairDt = [&](Long64_t i2, double lo, double hi, Long64_t* ip = nullptr) {
        for (Long64_t i1 = i2 - 1; i1 >= 0; --i1) {
            double dt = ev[i2]._t_us - ev[i1]._t_us;
            if (dt > hi) break;
            if (dt < lo || !isS1(i1)) continue;
            if (ip) *ip = i1;
            return pass(i1, i2) ? dt : -1.0;
        }
        return -1.0;
    };

    TFile fo(Form("%s/acci_Run%s.root", outDir.Data(), rs), "RECREATE");
    TH1D hc("hc", "", NB, 2, 100);
    TH1D* ha[NOFF]; TH1D* hw[NOFF];
    for (int k = 0; k < NOFF; k++) {
        ha[k] = new TH1D(Form("ha%d", k), "", NB, 2, 100);    // accidental dT - off, matching the [2,100) window
        hw[k] = new TH1D(Form("hw%d", k), "", 1, 0, 1);       // full [off, off+100) window count
    }
    // prompt energy (0.2 MeV, 1.2-10 MeV) and dT (2 us bins, 0-100 us) of candidates and of each accidental window
    TH1D hcE("hcE", "", 44, 1.2, 10), hcT("hcT", "", 50, 0, 100), hcD("hcD", "", 20, 6, 10); TH1D *haE[NOFF], *haT[NOFF], *haD[NOFF];
    for (int k = 0; k < NOFF; k++) { haE[k] = new TH1D(Form("haE%d", k), "", 44, 1.2, 10); haT[k] = new TH1D(Form("haT%d", k), "", 50, 0, 100); haD[k] = new TH1D(Form("haD%d", k), "", 20, 6, 10); }
    for (Long64_t i2 = 0; i2 < n; ++i2) {
        if (!isS2(i2)) continue;
        Long64_t ip = -1;
        double dt = pairDt(i2, DT_MIN_US, DT_MAX_US, &ip); if (dt >= 0) { hc.Fill(dt); hcT.Fill(dt); hcE.Fill(NpeToMeV(ev[ip]._pe_sum)); hcD.Fill(NpeToMeV(ev[i2]._pe_sum)); }
        for (int k = 0; k < NOFF; k++) {
            double da = pairDt(i2, OFF[k], OFF[k] + DT_MAX_US, &ip); if (da < 0) continue;
            hw[k]->Fill(0.5); if (da - OFF[k] >= DT_MIN_US) { ha[k]->Fill(da - OFF[k]); haT[k]->Fill(da - OFF[k]); haE[k]->Fill(NpeToMeV(ev[ip]._pe_sum)); haD[k]->Fill(NpeToMeV(ev[i2]._pe_sum)); }
        }
    }
    hc.Write(); hcE.Write(); hcT.Write(); hcD.Write(); for (int k = 0; k < NOFF; k++) { ha[k]->Write(); hw[k]->Write(); haE[k]->Write(); haT[k]->Write(); haD[k]->Write(); }
    TParameter<double>("live", liveSec - deadSec).Write();
    fo.Close();
    printf("[DONE] run %d: cand %.0f, acci(1000) %.0f, live %.2f d\n", run, hc.GetEntries(), hw[2]->GetEntries(), (liveSec - deadSec) / 86400);
}

static void draw(TString inDir) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.045, "xyz"); gStyle->SetTitleSize(0.05, "xyz");
    TH1D* hc = new TH1D("Hc", "", NB, 2, 100); hc->Sumw2();
    TH1D* ha[NOFF]; double nw[NOFF] = {0}; double live = 0; int nr = 0;
    for (int k = 0; k < NOFF; k++) { ha[k] = new TH1D(Form("Ha%d", k), "", NB, 2, 100); ha[k]->Sumw2(); }
    for (int r = 4237; r <= 4363; r++) {
        TString fn = Form("%s/acci_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) continue;
        TFile f(fn); nr++;
        hc->Add((TH1D*)f.Get("hc")); live += ((TParameter<double>*)f.Get("live"))->GetVal();
        for (int k = 0; k < NOFF; k++) { ha[k]->Add((TH1D*)f.Get(Form("ha%d", k))); nw[k] += ((TH1D*)f.Get(Form("hw%d", k)))->GetEntries(); }
    }
    double day = live / 86400, nc = hc->GetEntries();
    printf("%d runs, live %.2f d, candidates %.0f (%.2f /day)\n", nr, day, nc, nc / day);
    printf("%6s %10s %10s %14s %10s %8s %10s\n", "off", "acci/day", "net/day", "net(hist)/day", "tau[us]", "flat", "chi2/ndf");

    const int col[NOFF] = {kRed + 1, kOrange + 7, kBlack, kAzure + 2, kGreen + 2};
    TH1D* hn[NOFF];
    TGraphErrors* gNet = new TGraphErrors; TGraphErrors* gFlat = new TGraphErrors;
    FILE* tx = fopen(Form("%s/acci_offset_summary.txt", inDir.Data()), "w");
    for (int k = 0; k < NOFF; k++) {
        hn[k] = (TH1D*)hc->Clone(Form("net%d", k)); hn[k]->Add(ha[k], -1);
        TF1* f = new TF1(Form("f%d", k), "[0]*exp(-x/[1])+[2]", 5, 100);
        f->SetParameters(hn[k]->GetBinContent(3) * 1.5, 30, hn[k]->GetBinContent(NB) * 0.8); f->SetParLimits(1, 3, 500);
        hn[k]->Fit(f, "QRN0");
        double A = f->GetParameter(0), tau = f->GetParameter(1), C = f->GetParameter(2), w = hn[k]->GetBinWidth(1);
        double iE = A * tau * (exp(-DT_MIN_US / tau) - exp(-DT_MAX_US / tau)) / w, iC = C * (DT_MAX_US - DT_MIN_US) / w;
        double flat = iC / (iE + iC);
        // flat-fraction error from the C and A errors (correlations neglected)
        double eFlat = flat * (1 - flat) * sqrt(pow(f->GetParError(2) / C, 2) + pow(f->GetParError(0) / A, 2));
        double acc = 0.98 * nw[k], net = (nc - acc) / day, eNet = sqrt(nc + 0.98 * 0.98 * nw[k]) / day;
        double netH = hn[k]->Integral() / day;
        printf("%6.0f %10.2f %6.2f+-%.2f %14.2f %6.1f+-%.1f %8.3f %6.1f/%d\n", OFF[k], acc / day, net, eNet, netH, tau, f->GetParError(1), flat, f->GetChisquare(), f->GetNDF());
        fprintf(tx, "%.0f %.3f %.3f %.3f %.3f %.2f %.2f %.4f %.4f %.2f %d\n", OFF[k], acc / day, net, eNet, netH, tau, f->GetParError(1), flat, eFlat, f->GetChisquare(), f->GetNDF());
        gNet->SetPoint(k, OFF[k], net); gNet->SetPointError(k, 0, eNet);
        gFlat->SetPoint(k, OFF[k], 100 * flat); gFlat->SetPointError(k, 0, 100 * eFlat);
        hn[k]->Scale(1. / day);
    }
    fclose(tx);

    TCanvas* cv = new TCanvas("cAO", "", 1800, 750); cv->Divide(2, 1, 0.004, 0.004);
    cv->cd(1); gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.05);
    double ymax = 0; for (int k = 0; k < NOFF; k++) ymax = std::max(ymax, hn[k]->GetMaximum());
    for (int k = 0; k < NOFF; k++) {
        hn[k]->SetLineColor(col[k]); hn[k]->SetMarkerColor(col[k]); hn[k]->SetLineWidth(1); hn[k]->SetMarkerStyle(1);
        if (k == 0) { hn[k]->GetXaxis()->SetTitle("#Deltat (prompt-delayed) [#mus]"); hn[k]->GetYaxis()->SetTitle("net candidates / day / 2 #mus");
                      hn[k]->SetMinimum(-0.2); hn[k]->SetMaximum(ymax * 1.6); hn[k]->Draw("hist e"); }
        else hn[k]->Draw("hist e same");
    }
    TLegend* lg = new TLegend(0.55, 0.69, 0.95, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
    for (int k = 0; k < NOFF; k++) lg->AddEntry(hn[k], Form("[%.0f, %.0f) #mus", OFF[k], OFF[k] + 100), "l");
    lg->Draw();

    cv->cd(2); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.13); gPad->SetTopMargin(0.05); gPad->SetLogx(); gPad->SetTicky(0);
    TH1D* fr = new TH1D("frAO", ";accidental window start [#mus];net rate [/day]", 10, 120, 8000);
    double lo = 1e9, hi = -1e9; for (int k = 0; k < NOFF; k++) { lo = std::min(lo, gNet->GetY()[k] - gNet->GetEY()[k]); hi = std::max(hi, gNet->GetY()[k] + gNet->GetEY()[k]); }
    double y0 = floor(lo - 2), y1 = ceil(hi + 4);
    fr->SetMinimum(y0); fr->SetMaximum(y1); fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); fr->Draw();
    gNet->SetMarkerStyle(20); gNet->SetMarkerSize(1.6); gNet->SetLineWidth(2); gNet->Draw("P same");
    // flat fraction on a right-hand axis mapped to [0, 100] %
    TGraphErrors* gF = (TGraphErrors*)gFlat->Clone();
    for (int k = 0; k < NOFF; k++) { gF->SetPoint(k, OFF[k] * 1.06, y0 + (y1 - y0) * gFlat->GetY()[k] / 100); gF->SetPointError(k, 0, (y1 - y0) * gFlat->GetEY()[k] / 100); }
    gF->SetMarkerStyle(25); gF->SetMarkerSize(1.6); gF->SetMarkerColor(kRed + 1); gF->SetLineColor(kRed + 1); gF->SetLineWidth(2); gF->Draw("P same");
    TGaxis* ax = new TGaxis(8000, y0, 8000, y1, 0, 100, 510, "+L");
    ax->SetLabelFont(132); ax->SetTitleFont(132); ax->SetLabelSize(0.045); ax->SetTitleSize(0.05); ax->SetLabelColor(kRed + 1); ax->SetLineColor(kRed + 1);
    ax->SetTitle("flat fraction of net (fit 5-100 #mus) [%]"); ax->SetTitleColor(kRed + 1); ax->SetTitleOffset(1.1); ax->Draw();
    TLegend* l2 = new TLegend(0.16, 0.82, 0.84, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.042);
    l2->AddEntry(gNet, "net rate = candidates #minus 0.98 #times acci.", "pe"); l2->AddEntry(gF, "flat fraction (right axis)", "pe"); l2->Draw();

    TString svg = "results/ibd_background/AcciOffsetScan_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/AcciOffsetScan_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/AcciOffsetScan_nGd.pdf\n");
}

// conference figures: prompt energy and dT of (candidates - accidental) for each window, runs from a list
static void drawPoster(TString inDir, TString runlist) {
    TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TH1D *cE = new TH1D("CE", "", 44, 1.2, 10), *cT = new TH1D("CT", "", 50, 0, 100), *aE[NOFF], *aT[NOFF], *aD[NOFF]; double nw[NOFF] = {0};
    for (int k = 0; k < NOFF; k++) { aE[k] = new TH1D(Form("AE%d", k), "", 44, 1.2, 10); aT[k] = new TH1D(Form("AT%d", k), "", 50, 0, 100); aD[k] = new TH1D(Form("AD%d", k), "", 20, 6, 10); }
    double live = 0; int nr = 0; std::ifstream in(runlist.Data()); int r;
    while (in >> r) {
        TString fn = Form("%s/acci_Run%06d.root", inDir.Data(), r); if (gSystem->AccessPathName(fn)) { printf("[WARN] missing %s\n", fn.Data()); continue; }
        TFile f(fn); if (!f.Get("hcE")) { printf("[WARN] %s has no energy histograms\n", fn.Data()); continue; }
        nr++; live += ((TParameter<double>*)f.Get("live"))->GetVal();
        cE->Add((TH1D*)f.Get("hcE")); cT->Add((TH1D*)f.Get("hcT"));
        for (int k = 0; k < NOFF; k++) { aE[k]->Add((TH1D*)f.Get(Form("haE%d", k))); aT[k]->Add((TH1D*)f.Get(Form("haT%d", k))); aD[k]->Add((TH1D*)f.Get(Form("haD%d", k)));
            nw[k] += ((TH1D*)f.Get(Form("hw%d", k)))->GetEntries(); }
    }
    double day = live / 86400;
    printf("%d runs, live %.2f d, candidates %.0f (%.2f /day)\n", nr, day, cT->Integral(), cT->Integral() / day);
    const int col[NOFF] = {kRed + 1, kOrange + 7, kBlack, kAzure + 2, kGreen + 2};
    // accidental prompt / delayed spectra: the accidental pairs at [off+2, off+100) us match the [2, 100) us candidate window
    // (= 0.98 x the full [off, off+100) window), per day
    TH1D *dE[NOFF], *dT[NOFF], *dD[NOFF];
    for (int k = 0; k < NOFF; k++) {
        dE[k] = (TH1D*)aE[k]->Clone(Form("dE%d", k)); dE[k]->Scale(1. / day);
        dD[k] = (TH1D*)aD[k]->Clone(Form("dD%d", k)); dD[k]->Scale(1. / day);
        dT[k] = (TH1D*)cT->Clone(Form("dT%d", k)); dT[k]->Add(aT[k], -1); dT[k]->Scale(1. / day);
        double e; double v = dT[k]->IntegralAndError(1, 50, e);
        printf("window [%5.0f, %5.0f) us: accidental %.2f +- %.2f /day (0.98 x full window: %.2f /day), candidates - accidental %.2f +- %.2f /day\n",
            OFF[k], OFF[k] + 100, aT[k]->Integral() / day, sqrt(aT[k]->Integral()) / day, 0.98 * nw[k] / day, v, e);
    }
    auto one = [&](TH1D** h, const char* xt, const char* yt, const char* out, double xlo, double xhi) {
        TCanvas* c = new TCanvas(Form("c_%s", out), "", 1000, 800);
        gPad->SetLeftMargin(0.14); gPad->SetBottomMargin(0.14); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.05);
        double ym = 0, yl = 0; for (int k = 0; k < NOFF; k++) for (int b = 1; b <= h[k]->GetNbinsX(); b++) { ym = std::max(ym, h[k]->GetBinContent(b) + h[k]->GetBinError(b)); yl = std::min(yl, h[k]->GetBinContent(b) - h[k]->GetBinError(b)); }
        TH1D* f = new TH1D(Form("fr_%s", out), "", 10, xlo, xhi); f->GetXaxis()->SetTitle(xt); f->GetYaxis()->SetTitle(yt);
        f->GetXaxis()->SetTitleSize(0.06); f->GetYaxis()->SetTitleSize(0.06); f->GetXaxis()->SetLabelSize(0.055); f->GetYaxis()->SetLabelSize(0.055);
        f->GetXaxis()->SetTitleOffset(1.05); f->GetYaxis()->SetTitleOffset(1.15); f->GetXaxis()->SetNdivisions(xhi - xlo <= 10 ? (int)(xhi - xlo) : 505);
        f->SetMinimum(std::min(0., yl * 1.1)); f->SetMaximum(ym * 1.3); f->Draw("AXIS");
        for (int k = 0; k < NOFF; k++) { h[k]->SetLineColor(col[k]); h[k]->SetMarkerColor(col[k]); h[k]->SetLineWidth(1); h[k]->Draw("hist e same"); }
        TLegend* lg = new TLegend(0.50, 0.62, 0.95, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        for (int k = 0; k < NOFF; k++) { TH1D* le = (TH1D*)h[k]->Clone(Form("le_%s_%d", out, k)); le->SetLineWidth(2);   // thicker legend line, same colour
            lg->AddEntry(le, Form("[%.0f, %.0f) µs", OFF[k], OFF[k] + 100), "l"); }
        lg->Draw(); gPad->RedrawAxis();
        TString svg = Form("results/ibd_background/%s.svg", out); c->Print(svg, "svg");
        gSystem->Exec(Form("sed -i -e 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' -e 's/&#8722;/&#8211;/g' %s && rsvg-convert -f pdf -o results/ibd_background/%s.pdf %s && rm -f %s", svg.Data(), out, svg.Data(), svg.Data()));
        printf("-> results/ibd_background/%s.pdf\n", out);
    };
    one(dE, "Prompt energy [MeV]", "Accidentals / day / 0.2 MeV", "AcciWindow_Prompt_nGd", 1, 10);
    one(dD, "Delayed energy [MeV]", "Accidentals / day / 0.2 MeV", "AcciWindow_Delayed_nGd", 6, 10);
    one(dT, "dT [µs]", "Pairs / day / 2 µs", "AcciWindow_dT_nGd", 0, 100);
}

void AcciOffsetScan(int run = 0, TString dir = ".", TString runlist = "") {
    if (runlist != "") { TH1::AddDirectory(false); drawPoster(dir, runlist); return; }
    TH1::AddDirectory(false);
    if (run > 0) processRun(run, dir); else draw(dir);
}

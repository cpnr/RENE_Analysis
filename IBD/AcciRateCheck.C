#include <vector>
#include <algorithm>
#include <cmath>
#include <numeric>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

// Accidental background of the nGd selection from singles rates, compared with the off-time window ([1000,1100) us x 0.98).
// Same singles as RunBothChannels (150 us veto, echo removal). In 60 s slices: R_p (prompt 1.2-10 MeV), R_d (delayed 6-10 MeV), R (all singles).
// Isolation + _veto_extra require no other single in (S1-200, S2+400] -> on-time:  R_p R_d T int_2^100 exp(-R (600 + x)) dx
// off-time window also needs no later prompt in [1000, x) (nearest preceding S1): R_p R_d T int_1000^1100 exp(-R 700 - R_p (x - 1000)) dx
// AcciRateCheckRun(run) -> results/misc/acci_rate/arc_<run>.root; AcciRateCheckDraw() -> results/ibd_background/AcciRateCheck_nGd.pdf
static const char* ARC_DIR = "results/misc/acci_rate/";

void AcciRateCheckRun(int run) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    char rs[16]; sprintf(rs, "%06d", run);
    TChain* tIn = OpenStep2Clean(rs, MUON_VETO_US); if (!tIn || tIn->GetEntries() == 0) { printf("missing %d\n", run); return; }
    double liveSec = 0, deadSec = MuonVetoDeadSec(rs, MUON_VETO_US, &liveSec); if (deadSec < 0) { printf("no T_MuonTime %d\n", run); return; }
    const double liveFrac = 1.0 - deadSec / liveSec;
    std::vector<S1S2_Candidate> ev = LoadCleanSingles(tIn, std::min(S1_MIN_NPE, S2_MIN_NPE), "Load", MUON_VETO_US); delete tIn;
    std::sort(ev.begin(), ev.end());
    { std::vector<S1S2_Candidate> kept; kept.reserve(ev.size());   // echo removal as in RunBothChannels
      for (const auto& e : ev) { if (!kept.empty()) { double d = e._t_us - kept.back()._t_us; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * kept.back()._pe_sum) continue; } kept.push_back(e); }
      ev.swap(kept); }
    // 60 s slices
    const double slice = 60e6; double t0 = ev.front()._t_us;
    int ns = (int)((ev.back()._t_us - t0) / slice) + 1;
    std::vector<double> np(ns, 0), nd(ns, 0), na(ns, 0);
    for (const auto& e : ev) { int k = (int)((e._t_us - t0) / slice); na[k]++;
        if (e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE) np[k]++; if (e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE) nd[k]++; }
    // empirical isolation: S1 with no single in (t-200, t) and (t, t+100]; S2 with no single in (t, t+400]
    std::vector<double> i1(ns, 0), i2(ns, 0);
    for (size_t j = 0; j < ev.size(); j++) { const auto& e = ev[j]; int k = (int)((e._t_us - t0) / slice);
        bool pre = (j == 0 || e._t_us - ev[j - 1]._t_us >= ISO_PRE_US), p100 = (j + 1 == ev.size() || ev[j + 1]._t_us - e._t_us > DT_MAX_US), p400 = (j + 1 == ev.size() || ev[j + 1]._t_us - e._t_us >= ISO_POST_US);
        if (e._pe_sum >= S1_MIN_NPE && e._pe_sum <= S1_MAX_NPE && pre && p100) i1[k]++;
        if (e._pe_sum >= S2_MIN_NPE && e._pe_sum <= S2_MAX_NPE && p400) i2[k]++; }
    double on = 0, off = 0, offE = 0;
    for (int k = 0; k < ns; k++) {
        double T = slice * liveFrac; if (k == ns - 1) T = (ev.back()._t_us - (t0 + k * slice)) * liveFrac; if (T <= 0) continue;
        double Rp = np[k] / T, Rd = nd[k] / T, R = na[k] / T;   // per us
        on  += Rp * Rd * T * std::exp(-R * 600) * (std::exp(-R * DT_MIN_US) - std::exp(-R * DT_MAX_US)) / R;
        double r2 = R + Rp;   // exp(-R 700) exp(-Rp (x - 1000)) over x in [1000, 1100)
        off += Rp * Rd * T * std::exp(-R * 700) * (1 - std::exp(-Rp * DT_MAX_US)) / Rp; (void)r2;
        offE += (i1[k] / T) * (i2[k] / T) * T * DT_MAX_US;   // isolated-singles rates, no Poisson isolation factor
    }
    // measured: step4 pair counts
    TFile f4(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, rs)); double nc = -1, nac = -1;
    if (!f4.IsZombie()) { nc = ((TTree*)f4.Get("T_IBD"))->GetEntries(); nac = ((TTree*)f4.Get("T_IBD_Acci"))->GetEntries(); }
    TFile fo(Form("%sarc_%d.root", ARC_DIR, run), "RECREATE");
    TParameter<double>("on_pred", on).Write(); TParameter<double>("off_pred", off).Write(); TParameter<double>("off_emp", offE).Write(); TParameter<double>("cand", nc).Write(); TParameter<double>("acci", nac).Write();
    TParameter<double>("live_d", liveSec * liveFrac / 86400.).Write();
    TParameter<double>("Rp_Hz", 1e6 * std::accumulate(np.begin(), np.end(), 0.0) / ((ev.back()._t_us - t0) * liveFrac)).Write();
    TParameter<double>("Rd_Hz", 1e6 * std::accumulate(nd.begin(), nd.end(), 0.0) / ((ev.back()._t_us - t0) * liveFrac)).Write();
    printf("[AcciRateCheckRun] %d  on_pred %.1f  off_pred %.1f  off_emp %.1f  off_meas %.0f  cand %.0f\n", run, on, off, offE, nac, nc);
}

void AcciRateCheckDraw() {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TGraphErrors *gR = new TGraphErrors(), *gO = new TGraphErrors();
    double S[6] = {0}; int nr = 0;   // on_pred, off_pred, off_meas, cand, live, off_emp
    for (int r = 4237; r <= 4363; r++) {
        TFile f(Form("%sarc_%d.root", ARC_DIR, r)); if (f.IsZombie()) continue;
        auto P = [&](const char* n) { return ((TParameter<double>*)f.Get(n))->GetVal(); };
        double on = P("on_pred"), off = P("off_pred"), am = P("acci"), c = P("cand"), lv = P("live_d"); if (am < 0) continue;
        double oe = f.Get("off_emp") ? P("off_emp") : 0; S[0] += on; S[1] += off; S[2] += am; S[3] += c; S[4] += lv; S[5] += oe; nr++;
        int i = gR->GetN();
        gR->SetPoint(i, r - 0.4, off / am); gR->SetPointError(i, 0, off / am / std::sqrt(std::max(1., am)));         // Poisson rate model / measured off-time
        gO->SetPoint(i, r + 0.4, oe / am); gO->SetPointError(i, 0, oe / am / std::sqrt(std::max(1., am)));            // isolated-singles rates / measured off-time
    }
    TCanvas* cv = new TCanvas("cARC", "", 1400, 800); cv->cd();
    gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.12); gPad->SetTopMargin(0.04);
    TH1D* fr = new TH1D("fr", ";Run number;Predicted / measured accidental pairs, [1000, 1100) #mus", 1, 4232, 4368); fr->SetMinimum(0.6); fr->SetMaximum(1.7);
    fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetXaxis()->SetNoExponent(); fr->Draw();
    TLine* l = new TLine(4232, 1, 4368, 1); l->SetLineStyle(2); l->Draw();
    gO->SetMarkerStyle(24); gO->SetMarkerColor(kGray + 2); gO->SetLineColor(kGray + 2); gO->SetMarkerSize(1.2); gO->Draw("P SAME");
    gR->SetMarkerStyle(20); gR->SetMarkerColor(kAzure + 2); gR->SetLineColor(kAzure + 2); gR->SetMarkerSize(1.2); gR->Draw("P SAME");
    TLegend* lg = new TLegend(0.14, 0.82, 0.80, 0.95); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
    lg->AddEntry(gR, "Poisson: R_{p} R_{d} #Deltat T e^{#minusR #times 700 #mus} / measured", "p");
    lg->AddEntry(gO, "isolated-singles rates: R_{p}^{iso} R_{d}^{iso} #Deltat T / measured", "p"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/AcciRateCheck_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/AcciRateCheck_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("%d runs, live %.2f d\n", nr, S[4]);
    printf("off-time window estimate (x%.2f): %.2f +- %.2f /day\n", sc, sc * S[2] / S[4], sc * std::sqrt(S[2]) / S[4]);
    printf("rate-based on-time accidental  : %.2f /day   ratio %.4f\n", S[0] / S[4], S[0] / (sc * S[2]));
    printf("rate-based off-time pairs      : %.2f /day vs measured %.2f /day   ratio %.4f\n", S[1] / S[4], S[2] / S[4], S[1] / S[2]);
    printf("isolated-singles rate model     : %.2f /day vs measured %.2f /day   ratio %.4f\n", S[5] / S[4], S[2] / S[4], S[5] / S[2]);
    printf("net with window method %.2f /day, with rate method %.2f /day\n", (S[3] - sc * S[2]) / S[4], (S[3] - S[0]) / S[4]);
}

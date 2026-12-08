#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"

namespace bkg {

struct Single { double t, pe, q0, q1, tail; };

const double kBand[] = {1.2, 2, 3, 4, 6, 8, 10, 12, 30};
const int nBand = 8;
const double TAU_MU = 2.197;

static std::vector<TString> partFiles(const char* run_str) {
    std::vector<TString> v;
    TString dir = SAMPLE_DIR "Step2/parts";
    TString pref = Form("step2_Run%s_sub", run_str);
    TSystemDirectory d("d", dir);
    TList* files = d.GetListOfFiles();
    if (!files) return v;
    TIter next(files); TSystemFile* sf;
    while ((sf = (TSystemFile*)next())) {
        TString nm = sf->GetName();
        if (sf->IsDirectory() || !nm.BeginsWith(pref) || !nm.EndsWith(".root") || nm.Contains("_veto")) continue;
        v.push_back(dir + "/" + nm);
    }
    return v;
}

static int band(double mev) {
    for (int b = 0; b < nBand; ++b) if (mev >= kBand[b] && mev < kBand[b + 1]) return b;
    return -1;
}

}

void BkgStudy(TString runs, TString chTag = "_nGd", double veto_cut_us = MUON_VETO_US, TString outTag = "") {
    using namespace bkg;
    StepProfiler prof; prof.Start();
    SetChannel(chTag == "_nH" ? CH_NH : CH_NGD);
    gStyle->SetOptStat(0);

    std::vector<int> list;
    {
        std::ifstream fin(runs.Data());
        std::string tok;
        if (fin) { while (fin >> tok) list.push_back(std::stoi(tok)); }
        else { std::stringstream ss(runs.Data()); while (std::getline(ss, tok, ',')) list.push_back(std::stoi(tok)); }
    }
    if (outTag == "") outTag = Form("%dto%d", list.front(), list.back());

    const double dtHi = DT_MAX_US;
    TH1D* hDt[2];  TH1D* hEp[2][2]; TH1D* hEd[2][2]; TH1D* hPsdP[2]; TH1D* hPsdD[2];
    TH1D* hAsP[2]; TH1D* hAsD[2]; TH1D* hMu1[2]; TH1D* hMu2[2]; TH2D* hPsdE[2];
    std::vector<double> lb; for (double x = 1e3; x <= 1.0001e7; x *= std::pow(10, 0.1)) lb.push_back(x);
    const char* on[2] = {"on", "off"};
    for (int o = 0; o < 2; ++o) {
        hDt[o]   = new TH1D(Form("dt_%s", on[o]), ";#DeltaT [#mus];pairs / 1 #mus", (int)dtHi, 0, dtHi);
        for (int s = 0; s < 2; ++s) {
            hEp[o][s] = new TH1D(Form("ep_%s_%d", on[o], s), ";Prompt energy [MeV];pairs / 0.5 MeV", 24, 0, 12);
            hEd[o][s] = new TH1D(Form("ed_%s_%d", on[o], s), ";Delayed energy [MeV];pairs / 0.25 MeV", 48, 0, 12);
        }
        hPsdP[o] = new TH1D(Form("psdp_%s", on[o]), ";prompt p_{PSD} [#sigma from #gamma band];pairs", 36, -6, 12);
        hPsdD[o] = new TH1D(Form("psdd_%s", on[o]), ";delayed p_{PSD} [#sigma from #gamma band];pairs", 36, -6, 12);
        hAsP[o]  = new TH1D(Form("asp_%s", on[o]), ";prompt (q_{0}-q_{1})/(q_{0}+q_{1});pairs", 20, -1, 1);
        hAsD[o]  = new TH1D(Form("asd_%s", on[o]), ";delayed (q_{0}-q_{1})/(q_{0}+q_{1});pairs", 20, -1, 1);
        hMu1[o]  = new TH1D(Form("mu1_%s", on[o]), ";prompt time since last SADC muon [#mus];pairs", lb.size() - 1, lb.data());
        hMu2[o]  = new TH1D(Form("mu2_%s", on[o]), ";prompt time since last saturated event [#mus];pairs", lb.size() - 1, lb.data());
        hPsdE[o] = new TH2D(Form("psde_%s", on[o]), ";prompt energy [MeV];prompt p_{PSD}", 24, 0, 12, 36, -6, 12);
    }
    TH1D* hSingPsd = new TH1D("sing_psd", ";p_{PSD} (1.2-12 MeV singles);singles", 36, -6, 12);

    double liveTot = 0, deadTot = 0;
    long nMiss = 0;
    for (int run : list) {
        char rs[16]; sprintf(rs, "%06d", run);
        TString f4n = Form(SAMPLE_DIR "Step3/step4_Run%s%s%s.root", rs, chTag.Data(), VetoTag(veto_cut_us).Data());
        TFile* f4 = TFile::Open(f4n, "READ");
        if (!f4 || f4->IsZombie()) { printf("[WARN] %s missing\n", f4n.Data()); continue; }
        auto* pl = (TParameter<double>*)f4->Get("live_sec");
        auto* pd = (TParameter<double>*)f4->Get("veto_dead_sec");
        if (!pl || !pd) { printf("[WARN] %s has no live_sec (old format), skipped\n", f4n.Data()); f4->Close(); continue; }
        liveTot += pl->GetVal(); deadTot += pd->GetVal();

        std::vector<Single> sg; std::vector<double> mu1, mu2;
        const double thr = MeVToNpe(1.2);
        for (const TString& fn : partFiles(rs)) {
            TFile* f = TFile::Open(fn, "READ");
            if (!f || f->IsZombie()) continue;
            TTree* t = (TTree*)f->Get("T_Event");
            TTree* tm = (TTree*)f->Get("T_MuonTime");
            if (t) {
                Double_t tu, dm; Float_t q0, q1, tb0, tb1;
                t->SetBranchStatus("*", 0);
                for (auto b : {"t_us", "dt_mu", "q0", "q1", "qtB0", "qtB1"}) t->SetBranchStatus(b, 1);
                t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dm);
                t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
                t->SetBranchAddress("qtB0", &tb0); t->SetBranchAddress("qtB1", &tb1);
                for (Long64_t i = 0; i < t->GetEntries(); ++i) {
                    t->GetEntry(i);
                    if (veto_cut_us >= 0 && dm >= 0 && dm < veto_cut_us) continue;
                    if (q0 < 5 && q1 < 5) continue;
                    double pe = std::max(0.f, q0) + std::max(0.f, q1);
                    if (pe <= thr) continue;
                    double tail = (tb0 >= 0 && tb1 >= 0) ? (tb0 + tb1) / pe : -1;
                    sg.push_back({tu, pe, q0, q1, tail});
                }
            }
            if (tm) {
                Double_t tu; Int_t ty;
                tm->SetBranchAddress("t_us", &tu); tm->SetBranchAddress("type", &ty);
                for (Long64_t i = 0; i < tm->GetEntries(); ++i) { tm->GetEntry(i); (ty == 1 ? mu1 : mu2).push_back(tu); }
            }
            f->Close();
        }
        std::sort(sg.begin(), sg.end(), [](const Single& a, const Single& b) { return a.t < b.t; });
        std::sort(mu1.begin(), mu1.end()); std::sort(mu2.begin(), mu2.end());

        double S1[nBand] = {0}, S2[nBand] = {0}, N[nBand] = {0};
        for (auto& s : sg) {
            int b = band(NpeToMeV(s.pe));
            if (b < 0 || s.tail < 0) continue;
            S1[b] += s.tail; S2[b] += s.tail * s.tail; N[b]++;
        }
        double bm[nBand], bs[nBand];
        for (int b = 0; b < nBand; ++b) {
            bm[b] = N[b] > 100 ? S1[b] / N[b] : 0;
            bs[b] = N[b] > 100 ? std::sqrt(std::max(0.0, S2[b] / N[b] - bm[b] * bm[b])) : 0;
        }
        auto pPsd = [&](const Single& s) {
            int b = band(NpeToMeV(s.pe));
            if (b < 0 || s.tail < 0 || bs[b] <= 0) return -99.0;
            return (s.tail - bm[b]) / bs[b];
        };
        for (size_t i = 0; i < sg.size(); i += 50) { double p = pPsd(sg[i]); if (p > -50) hSingPsd->Fill(std::max(-5.99, std::min(11.99, p))); }

        auto findT = [&](double t) -> const Single* {
            auto it = std::lower_bound(sg.begin(), sg.end(), t, [](const Single& a, double v) { return a.t < v; });
            if (it != sg.end() && std::fabs(it->t - t) < 1e-3) return &*it;
            return nullptr;
        };
        auto since = [](const std::vector<double>& v, double t) {
            auto it = std::lower_bound(v.begin(), v.end(), t);
            if (it == v.begin()) return -1.0;
            return t - *(it - 1);
        };

        for (int o = 0; o < 2; ++o) {
            TTree* t = (TTree*)f4->Get(o ? "T_IBD_Acci" : "T_IBD");
            IBD_Pair p; t->SetBranchAddress("pair", &p);
            for (Long64_t i = 0; i < t->GetEntries(); ++i) {
                t->GetEntry(i);
                double dt = p._dt_coinc - (o ? DT_ACCI_US : 0.0);
                const Single* sp = findT(p._s1_abs_time);
                const Single* sd = findT(p._s2_abs_time);
                if (!sp || !sd) { nMiss++; continue; }
                double ep = NpeToMeV(p._s1_energy), ed = NpeToMeV(p._s2_energy);
                int fast = dt < 6.0 ? 0 : 1;
                hDt[o]->Fill(dt);
                hEp[o][fast]->Fill(ep); hEd[o][fast]->Fill(ed);
                double pp = pPsd(*sp), pdd = pPsd(*sd);
                if (pp > -50)  { hPsdP[o]->Fill(std::max(-5.99, std::min(11.99, pp))); hPsdE[o]->Fill(ep, std::max(-5.99, std::min(11.99, pp))); }
                if (pdd > -50) hPsdD[o]->Fill(std::max(-5.99, std::min(11.99, pdd)));
                hAsP[o]->Fill((sp->q0 - sp->q1) / (sp->q0 + sp->q1));
                hAsD[o]->Fill((sd->q0 - sd->q1) / (sd->q0 + sd->q1));
                double m1 = since(mu1, p._s1_abs_time), m2 = since(mu2, p._s1_abs_time);
                if (m1 > 0) hMu1[o]->Fill(std::min(m1, 9.99e6));
                if (m2 > 0) hMu2[o]->Fill(std::min(m2, 9.99e6));
            }
        }
        f4->Close();
        printf("[%s] singles %zu  SADC-mu %zu  sat-mu %zu\n", rs, sg.size(), mu1.size(), mu2.size());
    }
    if (nMiss) printf("[WARN] %ld pair members not found in Step2 singles\n", nMiss);

    const double live = liveTot - deadTot;
    const double scale = 1.0;
    auto net = [&](TH1* a, TH1* b, const char* nm) { TH1* h = (TH1*)a->Clone(nm); h->Sumw2(); h->Add(b, -scale); return h; };

    TH1* nDt = net(hDt[0], hDt[1], "net_dt");
    TF1 fDt("fDt", Form("[0]*exp(-x/%f)+[1]*exp(-x/[2])+[3]", TAU_MU), DT_MIN_US, dtHi);
    fDt.SetParNames("A_mu", "A_cap", "tau_cap", "C");
    fDt.SetParameters(50, 10, 30, 0);
    fDt.SetParLimits(0, 0, 1e6); fDt.SetParLimits(1, 0, 1e6); fDt.SetParLimits(2, 5, 500);
    nDt->Fit(&fDt, "QR0");
    TF1 fMu("fMu", Form("[0]*exp(-x/%f)", TAU_MU), DT_MIN_US, dtHi); fMu.SetParameter(0, fDt.GetParameter(0));
    TF1 fCap("fCap", "[0]*exp(-x/[1])", DT_MIN_US, dtHi); fCap.SetParameters(fDt.GetParameter(1), fDt.GetParameter(2));
    double nMuDecay = fMu.Integral(DT_MIN_US, dtHi);
    double nCap = fCap.Integral(DT_MIN_US, dtHi);
    double nFlat = fDt.GetParameter(3) * (dtHi - DT_MIN_US);
    double nNet = hDt[0]->GetEntries() - scale * hDt[1]->GetEntries();

    TString pdf = ResultDir() + Form("BkgStudy_%s%s%s.pdf", outTag.Data(), chTag.Data(), VetoTag(veto_cut_us).Data());
    TCanvas c("c", "", 1200, 850);
    auto style = [](TH1* h, int col) { h->SetLineColor(col); h->SetMarkerColor(col); h->SetLineWidth(2); };

    c.Clear(); c.Divide(2, 1);
    c.cd(1); gPad->SetLogy();
    style(hDt[0], kBlack); style(hDt[1], kOrange + 7);
    hDt[0]->SetTitle(Form("%s  #DeltaT  (on vs acci)", chTag.Data())); hDt[0]->Draw("hist"); hDt[1]->Draw("hist same");
    { TLegend* l = new TLegend(0.5, 0.75, 0.88, 0.88); l->AddEntry(hDt[0], "on-time", "l"); l->AddEntry(hDt[1], "accidental", "l"); l->Draw(); }
    c.cd(2);
    style(nDt, kRed + 1); nDt->SetTitle("on - acci, fit: #mu-decay(2.2 #mus) + capture + flat"); nDt->Draw("e");
    fDt.SetLineColor(kGreen + 2); fDt.Draw("same");
    fMu.SetLineColor(kBlue); fMu.SetLineStyle(2); fMu.Draw("same");
    fCap.SetLineColor(kMagenta); fCap.SetLineStyle(2); fCap.Draw("same");
    { TLatex l; l.SetNDC(); l.SetTextSize(0.03);
      l.DrawLatex(0.4, 0.84, Form("N_{#mu-decay} = %.0f", nMuDecay));
      l.DrawLatex(0.4, 0.80, Form("N_{capture} = %.0f,  #tau = %.1f #pm %.1f #mus", nCap, fDt.GetParameter(2), fDt.GetParError(2)));
      l.DrawLatex(0.4, 0.76, Form("N_{flat} = %.0f", nFlat));
      l.DrawLatex(0.4, 0.72, Form("#chi^{2}/ndf = %.1f/%d", fDt.GetChisquare(), fDt.GetNDF())); }
    c.Print(pdf + "(");

    c.Clear(); c.Divide(2, 2);
    const char* sl[2] = {"#DeltaT < 6 #mus", "#DeltaT 6-100 #mus"};
    for (int s = 0; s < 2; ++s) {
        c.cd(1 + s); TH1* h = net(hEp[0][s], hEp[1][s], Form("nep%d", s)); style(h, kBlue + 1);
        h->SetTitle(Form("net prompt, %s  (N=%.0f)", sl[s], h->Integral())); h->Draw("e");
        c.cd(3 + s); TH1* g = net(hEd[0][s], hEd[1][s], Form("ned%d", s)); style(g, kRed + 1);
        g->SetTitle(Form("net delayed, %s", sl[s])); g->GetXaxis()->SetRangeUser(S2_E_MIN_MEV - 0.5, S2_E_MAX_MEV + 0.5); g->Draw("e");
    }
    c.Print(pdf);

    c.Clear(); c.Divide(2, 2);
    c.cd(1); { TH1* h = net(hPsdP[0], hPsdP[1], "npsdp"); style(h, kRed + 1);
        TH1* r = (TH1*)hSingPsd->Clone("rsing"); r->Scale(h->Integral() / std::max(1.0, r->Integral())); style(r, kGray + 2);
        h->SetTitle("prompt PSD: net pairs vs singles (shape)"); h->Draw("e"); r->Draw("hist same");
        TLegend* l = new TLegend(0.55, 0.75, 0.88, 0.88); l->AddEntry(h, "net pairs", "l"); l->AddEntry(r, "1.2-12 MeV singles", "l"); l->Draw(); }
    c.cd(2); { TH1* h = net(hPsdD[0], hPsdD[1], "npsdd"); style(h, kRed + 1);
        TH1* r = (TH1*)hSingPsd->Clone("rsing2"); r->Scale(h->Integral() / std::max(1.0, r->Integral())); style(r, kGray + 2);
        h->SetTitle("delayed PSD: net pairs vs singles (shape)"); h->Draw("e"); r->Draw("hist same"); }
    c.cd(3); hPsdE[0]->SetTitle("prompt PSD vs energy (on-time)"); hPsdE[0]->Draw("colz");
    c.cd(4); hPsdE[1]->SetTitle("prompt PSD vs energy (accidental)"); hPsdE[1]->Draw("colz");
    c.Print(pdf);

    c.Clear(); c.Divide(2, 2);
    c.cd(1); { TH1* h = net(hAsP[0], hAsP[1], "nasp"); style(h, kBlue + 1); h->SetTitle("net prompt PMT asymmetry"); h->Draw("e"); }
    c.cd(2); { TH1* h = net(hAsD[0], hAsD[1], "nasd"); style(h, kRed + 1); h->SetTitle("net delayed PMT asymmetry"); h->Draw("e"); }
    c.cd(3); gPad->SetLogx(); style(hMu1[0], kBlack); style(hMu1[1], kOrange + 7);
    hMu1[0]->SetTitle("prompt: time since last SADC muon"); hMu1[0]->Draw("hist"); hMu1[1]->Draw("hist same");
    c.cd(4); gPad->SetLogx(); style(hMu2[0], kBlack); style(hMu2[1], kOrange + 7);
    hMu2[0]->SetTitle("prompt: time since last saturated event"); hMu2[0]->Draw("hist"); hMu2[1]->Draw("hist same");
    c.Print(pdf + ")");

    auto cnt = [&](TH1* h, double lo, double hi) { return h->Integral(h->FindBin(lo * 1.0001), h->FindBin(hi * 0.9999)); };
    printf("\n========== BkgStudy %s %s  veto %.0f us ==========\n", outTag.Data(), chTag.Data(), veto_cut_us);
    printf("live %.2f d   on %.0f  acci %.0f  net %.0f  (%.1f +- %.1f /day)\n", live / 86400, hDt[0]->GetEntries(), hDt[1]->GetEntries(),
            nNet, nNet / live * 86400, std::sqrt(hDt[0]->GetEntries() + hDt[1]->GetEntries()) / live * 86400);
    printf("dT fit: mu-decay %.0f (%.1f/day) | capture %.0f (%.1f/day, tau %.1f+-%.1f us) | flat %.0f | chi2/ndf %.1f/%d\n",
            nMuDecay, nMuDecay / live * 86400, nCap, nCap / live * 86400, fDt.GetParameter(2), fDt.GetParError(2), nFlat, fDt.GetChisquare(), fDt.GetNDF());
    printf("net prompt PSD > 3 sigma (n-like): %.0f of %.0f\n", cnt(hPsdP[0], 3, 12) - cnt(hPsdP[1], 3, 12), cnt(hPsdP[0], -6, 12) - cnt(hPsdP[1], -6, 12));
    printf("net pairs within 1-10 ms of SADC muon: %.0f | of saturated: %.0f\n",
            cnt(hMu1[0], 1e3, 1e4) - cnt(hMu1[1], 1e3, 1e4), cnt(hMu2[0], 1e3, 1e4) - cnt(hMu2[1], 1e3, 1e4));
    printf("PDF: %s\n", pdf.Data());
    prof.Stop("BkgStudy", "", pdf.Data());
}

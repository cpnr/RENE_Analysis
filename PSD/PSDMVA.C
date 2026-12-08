// PSDMVA.C
//   Multivariate PSD on a neutron-source run: Fisher discriminant (and a TMVA BDT as an upper bound) on
//   (f40_A, f80_A, f40_B, f80_B, A, log q0, log q1) per energy slice; trained on even events, FOM on odd events.
//   n-like: prompt of n-Gd pairs (delayed 6-10 MeV, nearest preceding single in dT 2-30 us) minus off-time (1002-1030 us).
//   gamma-like: isolated singles (no other single within 300 us). Same single selection as PSDRef.C.
//   Also writes unit-area templates per slice for a statistical n / gamma fit, and a toy for the fraction precision.
//
// Usage:   root -l -b -q 'PSD/PSDMVA.C+(4234, 0, "outdir")'   extract -> outdir/mva_Run<run>.root (event trees)
//          root -l -b -q 'PSD/PSDMVA.C+(4234, 1, "outdir")'   train, FOM, templates, figure
// Output:  results/ibd_background/PSD_MVA_Cf<run>.pdf, results/misc/psd/templates_<run>.root

#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include <map>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TRandom3.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMVA/Factory.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"
#include "../Essential/AnalysisCondition.h"

struct Ev { double t, q0, q1, a0, b0, a1, b1; double q() const { return q0 + q1; } };
static const int NS = 5;
static const double SL[NS + 1] = {1.2, 2, 3, 4, 6, 10};
static const int NV = 7;
static const char* VN[NV] = {"f40A", "f80A", "f40B", "f80B", "A", "lq0", "lq1"};

static std::vector<Ev> loadSub(int run, int sub) {
    std::vector<Ev> ev;
    TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%06d_sub%05d.root", run, sub);
    if (gSystem->AccessPathName(fn)) return ev;
    TFile f(fn); TTree* t = (TTree*)f.Get("T_Event"); if (!t) return ev;
    Double_t tu, dmu; Float_t q0, q1, a0, b0, a1, b1;
    t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dmu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
    t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtB0", &b0); t->SetBranchAddress("qtA1", &a1); t->SetBranchAddress("qtB1", &b1);
    ev.reserve(t->GetEntries());
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (dmu >= 0 && dmu < MUON_VETO_US) continue;
        if (q0 < 5.0 && q1 < 5.0) continue;
        ev.push_back({tu, std::max(0.f, q0), std::max(0.f, q1), a0, b0, a1, b1});
    }
    std::sort(ev.begin(), ev.end(), [](const Ev& x, const Ev& y) { return x.t < y.t; });
    // DAQ re-trigger echoes, as in RunBothChannels
    std::vector<Ev> k; k.reserve(ev.size());
    for (const auto& e : ev) {
        if (!k.empty()) { double d = e.t - k.back().t; if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e.q() < ECHO_FRAC * k.back().q()) continue; }
        k.push_back(e);
    }
    return k;
}

static void extract(int run, TString outDir) {
    TFile fo(Form("%s/mva_Run%06d.root", outDir.Data(), run), "RECREATE");
    TTree tr("T", "PSD features");
    Float_t v[NV], E; Int_t cls, par; Float_t w;   // cls 0 gamma-like, 1 n-like; w = -1 for off-time pairs; par = event parity
    for (int i = 0; i < NV; i++) tr.Branch(VN[i], &v[i]);
    tr.Branch("E", &E); tr.Branch("cls", &cls); tr.Branch("w", &w); tr.Branch("par", &par);
    long cnt = 0;
    auto fill = [&](const Ev& e, int c, float wt) {
        if (e.q0 <= 0 || e.q1 <= 0) return; E = NpeToMeV(e.q()); if (E < SL[0] || E >= SL[NS]) return;
        v[0] = e.a0 / e.q0; v[1] = e.b0 / e.q0; v[2] = e.a1 / e.q1; v[3] = e.b1 / e.q1; v[4] = (e.q1 - e.q0) / e.q(); v[5] = log(e.q0); v[6] = log(e.q1);
        cls = c; w = wt; par = (cnt++) % 2; tr.Fill(); };
    for (int sub = 0; sub < 20000; sub++) {
        TString fn = Form(SAMPLE_DIR "Step2/parts/step2_Run%06d_sub%05d.root", run, sub);
        if (gSystem->AccessPathName(fn)) { if (sub > 10) break; else continue; }
        std::vector<Ev> ev = loadSub(run, sub); const long n = ev.size();
        for (long i2 = 0; i2 < n; i2++) {
            double e2 = NpeToMeV(ev[i2].q()); if (e2 < 6 || e2 > 10) continue;
            // nearest preceding single in the on-time [2,30] and off-time [1002,1030] us windows
            for (int k = 0; k < 2; k++) { double lo = k ? 1002 : 2, hi = k ? 1030 : 30;
                for (long i1 = i2 - 1; i1 >= 0; i1--) { double dt = ev[i2].t - ev[i1].t; if (dt > hi) break; if (dt < lo) continue; fill(ev[i1], 1, k ? -1 : 1); break; } }
        }
        for (long i = 0; i < n; i++)
            if ((i == 0 || ev[i].t - ev[i - 1].t > 300) && (i == n - 1 || ev[i + 1].t - ev[i].t > 300)) fill(ev[i], 0, 1);
    }
    fo.cd(); tr.Write(); fo.Close();
    printf("[DONE] run %d: %ld entries\n", run, cnt);
}

static void peak(TH1D* h, double& mu, double& fwhm) {
    double c = h->GetBinCenter(h->GetMaximumBin()), rms = std::max(2 * h->GetBinWidth(1), h->GetRMS());
    TF1 g("g", "gaus", c - rms, c + rms); g.SetParameters(h->GetMaximum(), c, rms * 0.6);
    h->Fit(&g, "QRN0"); mu = g.GetParameter(1); fwhm = 2.3548 * std::fabs(g.GetParameter(2));
}
static double fomOf(TH1D* n, TH1D* g) { double mn, fn, mg, fg; peak(n, mn, fn); peak(g, mg, fg); return std::fabs(mn - mg) / (fn + fg); }

static void analyse(int run, TString inDir) {
    setvbuf(stdout, nullptr, _IONBF, 0);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetLabelSize(0.05, "xyz"); gStyle->SetTitleSize(0.055, "xyz");
    TFile fi(Form("%s/mva_Run%06d.root", inDir.Data(), run)); TTree* t = (TTree*)fi.Get("T");
    Float_t v[NV], E, w; Int_t cls, par;
    for (int i = 0; i < NV; i++) t->SetBranchAddress(VN[i], &v[i]);
    t->SetBranchAddress("E", &E); t->SetBranchAddress("cls", &cls); t->SetBranchAddress("w", &w); t->SetBranchAddress("par", &par);
    const Long64_t N = t->GetEntries();
    gSystem->mkdir("results/misc/psd", true);
    TFile ft(Form("results/misc/psd/templates_%d.root", run), "RECREATE");
    // single variables kept for comparison: f40 combined, f40 per PMT, middle (f40 - f80) and late (f80) combined fractions
    auto comb40 = [&]() { double q0 = exp(v[5]), q1 = exp(v[6]); return (v[0] * q0 + v[2] * q1) / (q0 + q1); };
    auto comb80 = [&]() { double q0 = exp(v[5]), q1 = exp(v[6]); return (v[1] * q0 + v[3] * q1) / (q0 + q1); };
    double fF[NS], f4[NS], f1[NS], f2[NS], fA[NS], fB[NS], fBDT[NS], fBDT4[NS];
    TH1D *tN[NS], *tG[NS];   // Fisher test outputs for the figure
    std::map<TString, TH1D*> keep;
    printf("slice     N_n(net, test)  N_g(test)   FOM: f40comb  f40A   f40B   2D(mid,late)  Fisher(4 shape)  Fisher(7)\n");
    for (int s = 0; s < NS; s++) {
        // Fisher: w = (S_n + S_g)^-1 (mu_n - mu_g) from weighted moments of the even (training) half
        auto train = [&](std::vector<int> idx) {
            int k = idx.size(); TVectorD mn(k), mg(k); TMatrixD sn(k, k), sg(k, k); double wn = 0, wg = 0; std::vector<double> x(k);
            auto feat = [&](int j) { return idx[j] < NV ? (double)v[idx[j]] : idx[j] == 7 ? comb80() : idx[j] == 8 ? comb40() : comb40() - comb80(); };
            for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); if (par || E < SL[s] || E >= SL[s + 1]) continue;
                if (cls) { wn += w; for (int j = 0; j < k; j++) mn(j) += w * feat(j); } else { wg += 1; for (int j = 0; j < k; j++) mg(j) += feat(j); } }
            mn *= 1. / wn; mg *= 1. / wg;
            for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); if (par || E < SL[s] || E >= SL[s + 1]) continue;
                for (int j = 0; j < k; j++) x[j] = feat(j);
                TMatrixD& S = cls ? sn : sg; TVectorD& m = cls ? mn : mg; double ww = cls ? w : 1;
                for (int a = 0; a < k; a++) for (int b = 0; b < k; b++) S(a, b) += ww * (x[a] - m(a)) * (x[b] - m(b)); }
            sn *= 1. / wn; sg *= 1. / wg; TMatrixD sw = sn + sg; sw.Invert(); TVectorD c = sw * (mn - mg); return c;
        };
        // apply a linear combination on the odd (test) half; returns the FOM and keeps the histograms
        auto test = [&](std::vector<int> idx, const TVectorD& c, const char* tag, TH1D** hn = nullptr, TH1D** hg = nullptr) {
            int k = idx.size(); std::vector<double> o; double lo = 1e9, hi = -1e9;
            auto feat = [&](int j) { return idx[j] < NV ? (double)v[idx[j]] : idx[j] == 7 ? comb80() : idx[j] == 8 ? comb40() : comb40() - comb80(); };
            for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); if (!par || E < SL[s] || E >= SL[s + 1] || cls) continue;
                double y = 0; for (int j = 0; j < k; j++) y += c(j) * feat(j); o.push_back(y); }
            std::sort(o.begin(), o.end()); lo = o[o.size() / 1000]; hi = o[o.size() - 1 - o.size() / 1000]; double pad = 0.5 * (hi - lo); lo -= pad; hi += pad;
            TH1D *n = new TH1D(Form("n_%s_%d", tag, s), "", 200, lo, hi), *g = new TH1D(Form("g_%s_%d", tag, s), "", 200, lo, hi); n->SetDirectory(0); g->SetDirectory(0); n->Sumw2(); g->Sumw2(); keep[n->GetName()] = n; keep[g->GetName()] = g;
            for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); if (!par || E < SL[s] || E >= SL[s + 1]) continue;
                double y = 0; for (int j = 0; j < k; j++) y += c(j) * feat(j); (cls ? n : g)->Fill(y, cls ? w : 1); }
            double f = fomOf(n, g); if (hn) { *hn = n; *hg = g; } return f;
        };
        TVectorD one(1); one(0) = 1;
        f1[s] = test({8}, one, "c40");   // f40 combined
        fA[s] = test({0}, one, "a40"); fB[s] = test({2}, one, "b40");
        TVectorD c2 = train({9, 7}); f2[s] = test({9, 7}, c2, "mid");
        std::vector<int> all = {0, 1, 2, 3, 4, 5, 6};
        TVectorD cF = train(all); TH1D *hn, *hg; fF[s] = test(all, cF, "fis", &hn, &hg); tN[s] = hn; tG[s] = hg;
        // pulse shape only: no position (A) or charge (log q) inputs
        TVectorD c4 = train({0, 1, 2, 3}); f4[s] = test({0, 1, 2, 3}, c4, "fis4");
        // templates: unit area, for the statistical n / gamma fit
        ft.cd();
        for (TH1D* h : {hn, hg}) { TH1D* c = (TH1D*)h->Clone(Form("tmpl_%s_fisher_%d", h == hn ? "n" : "g", s)); double a = c->Integral(); c->Scale(1. / a); c->Write(); }
        TParameter<double>(Form("N_n_%d", s), hn->Integral()).Write(); TParameter<double>(Form("N_g_%d", s), hg->Integral()).Write();
        TVectorD cw(cF); cw.Write(Form("fisher_coef_%d", s));
        for (const char* tg : {"c40", "a40", "b40"}) for (const char* k : {"n", "g"}) {
            TH1D* h = keep[Form("%s_%s_%d", k, tg, s)]; if (!h) continue;
            TH1D* c = (TH1D*)h->Clone(Form("tmpl_%s_%s_%d", k, tg, s)); c->Scale(1. / c->Integral()); ft.cd(); c->Write(); }
        fBDT[s] = -1;
        printf("%.1f-%.1f  %10.0f  %10.0f      %6.3f  %6.3f  %6.3f   %6.3f        %6.3f      %6.3f\n", SL[s], SL[s + 1], hn->Integral(), hg->Integral(), f1[s], fA[s], fB[s], f2[s], f4[s], fF[s]);
        printf("   Fisher coefficients (%s):", "f40A f80A f40B f80B A lq0 lq1"); for (int j = 0; j < NV; j++) printf(" %.3g", cF(j)); printf("\n");
    }
    ft.Close();

    // TMVA BDT upper bound, on-time n-like vs gamma-like per slice (off-time weights ignored: on-time is >95% n-Gd above 3 MeV)
    TString cwd = gSystem->WorkingDirectory(); gSystem->ChangeDirectory(inDir);
    for (int s = 0; s < NS; s++) {
        TString dn = Form("dl%d", s);
        TFile* fo = TFile::Open(Form("tmva_%d.root", s), "RECREATE");
        TMVA::Factory fac("psd", fo, "Silent:!V:AnalysisType=Classification:!DrawProgressBar");
        TMVA::DataLoader dl(dn), dl4(dn + "s");
        for (int j = 0; j < NV; j++) { dl.AddVariable(VN[j], 'F'); if (j < 4) dl4.AddVariable(VN[j], 'F'); }
        TString cut = Form("E>=%f && E<%f", SL[s], SL[s + 1]);
        for (TMVA::DataLoader* d : {&dl, &dl4}) {
            d->AddSignalTree(t, 1.0); d->AddBackgroundTree(t, 1.0);
            d->PrepareTrainingAndTestTree(TCut(cut + " && cls==1 && w>0"), TCut(cut + " && cls==0"), "nTrain_Signal=0:nTrain_Background=0:SplitMode=Random:NormMode=EqualNumEvents:!V");
            fac.BookMethod(d, TMVA::Types::kBDT, "BDT", "!H:!V"); }
        fac.TrainAllMethods(); fac.TestAllMethods();
        fBDT4[s] = -1;
        for (int k = 0; k < 2; k++) { TTree* tt = (TTree*)fo->Get((k ? dn + "s" : dn) + "/TestTree"); if (!tt) continue;
            TH1D n(Form("bn%d", k), "", 200, -1, 1), g(Form("bg%d", k), "", 200, -1, 1);
            tt->Project(n.GetName(), "BDT", "classID==0"); tt->Project(g.GetName(), "BDT", "classID==1");
            (k ? fBDT4[s] : fBDT[s]) = fomOf(&n, &g); }
        fo->Close();
        printf("BDT %.1f-%.1f MeV: FOM %.3f (7 inputs), %.3f (4 shape inputs); on-time n-like, not acci-subtracted\n", SL[s], SL[s + 1], fBDT[s], fBDT4[s]);
    }
    gSystem->ChangeDirectory(cwd);

    // toy: precision of the n-like fraction from a template fit, Gaussian templates with a given FOM, N net pairs
    TRandom3 rnd(1);
    printf("\ntoy: sigma(f_n) for a two-Gaussian template fit, true f_n = 0.5\n");
    for (double fom : {0.1, 0.2, 0.3, 0.5}) for (int Np : {5000}) {
        double d = fom * 2 * 2.3548;   // separation in units of sigma for equal widths
        TH1D tn("tn", "", 120, -6, 6 + d), tg("tg", "", 120, -6, 6 + d);
        for (int b = 1; b <= 120; b++) { double x = tn.GetBinCenter(b); tg.SetBinContent(b, TMath::Gaus(x, 0, 1, true)); tn.SetBinContent(b, TMath::Gaus(x, d, 1, true)); }
        tn.Scale(1. / tn.Integral()); tg.Scale(1. / tg.Integral());
        std::vector<double> fs;
        for (int it = 0; it < 400; it++) {
            TH1D hd("hd", "", 120, -6, 6 + d);
            for (int e = 0; e < Np; e++) hd.Fill(rnd.Rndm() < 0.5 ? rnd.Gaus(d, 1) : rnd.Gaus(0, 1));
            // binned Poisson likelihood scan of f
            double best = 0, bl = -1e30;
            for (int k = 0; k <= 400; k++) { double f = k / 400.0, ll = 0;
                for (int b = 1; b <= 120; b++) { double mu = Np * (f * tn.GetBinContent(b) + (1 - f) * tg.GetBinContent(b)); if (mu > 0) ll += hd.GetBinContent(b) * log(mu) - mu; }
                if (ll > bl) { bl = ll; best = f; } }
            fs.push_back(best);
        }
        double m = 0, s2 = 0; for (double f : fs) m += f; m /= fs.size(); for (double f : fs) s2 += (f - m) * (f - m);
        printf("  FOM %.1f, N %d: sigma(f_n) = %.3f (mean %.3f)\n", fom, Np, sqrt(s2 / (fs.size() - 1)), m);
    }

    // figure: Fisher output, n-like vs gamma-like, per slice (test half)
    TCanvas* cv = new TCanvas("cMVA", "", 1800, 500); cv->Divide(NS, 1, 0.003, 0.003);
    TLatex tl; tl.SetTextFont(132); tl.SetNDC(); tl.SetTextSize(0.06);
    for (int s = 0; s < NS; s++) { cv->cd(s + 1); gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.09);
        TH1D *n = (TH1D*)tN[s]->Clone(), *g = (TH1D*)tG[s]->Clone(); n->Scale(1. / n->Integral()); g->Scale(1. / g->Integral());
        n->SetLineColor(kRed + 1); n->SetLineWidth(2); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); g->SetFillColorAlpha(kAzure + 2, 0.2);
        g->GetXaxis()->SetTitle("Fisher output"); g->GetYaxis()->SetTitle("fraction / bin"); g->SetMaximum(std::max(n->GetMaximum(), g->GetMaximum()) * 1.6); g->SetMinimum(0);
        g->Draw("hist e"); n->Draw("hist e same");
        tl.SetTextAlign(11); tl.DrawLatex(0.17, 0.935, Form("%.1f-%.1f MeV", SL[s], SL[s + 1]));
        tl.SetTextAlign(31); tl.DrawLatex(0.95, 0.82, Form("Fisher(7) FOM %.2f", fF[s])); tl.DrawLatex(0.95, 0.74, Form("Fisher(shape) FOM %.2f", f4[s])); tl.DrawLatex(0.95, 0.66, Form("f_{40} FOM %.2f", f1[s]));
        if (fBDT[s] >= 0) tl.DrawLatex(0.95, 0.58, Form("BDT(7) FOM %.2f", fBDT[s]));
        if (s == 0) { TLegend* lg = new TLegend(0.19, 0.70, 0.60, 0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.055);
            lg->AddEntry(n, "n-like (acci-sub.)", "l"); lg->AddEntry(g, "#gamma-like", "f"); lg->Draw(); } }
    TString svg = Form("results/ibd_background/PSD_MVA_Cf%d.svg", run); cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_MVA_Cf%d.pdf %s && rm -f %s", svg.Data(), run, svg.Data(), svg.Data()));
    printf("-> results/ibd_background/PSD_MVA_Cf%d.pdf, results/misc/psd/templates_%d.root\n", run, run);
}

void PSDMVA(int run = 4234, int mode = 1, TString dir = ".") {
    TH1::AddDirectory(mode == 1);
    if (mode == 0) extract(run, dir); else analyse(run, dir);
}

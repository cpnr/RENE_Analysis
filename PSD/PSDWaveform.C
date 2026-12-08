#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <deque>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PSD from PRD raw waveforms of one run (default Cf 4234, IBD-era detector state).
// neutron-like: n-Gd prompt (delayed 6.5-10 MeV at 2-30 us) minus off-time (1002-1030 us), |A| < 0.2
// gamma-like:   singles with no other event within 100 us before or after, |A| < 0.2
// Pulses are aligned at CFD 50 % with linear sub-sample interpolation and normalised to their charge.
// The record is 496 samples with the pulse at sample ~230, so at most ~520 ns after the CFD point exist.
static const int PRE = 10, POST = 255, NS = PRE + POST;      // 2 ns samples: -20 ns .. +510 ns
static const int NST = 7, NEN = 2;
static const double kSt[NST] = {40, 80, 120, 160, 200, 300, 400}, kEn[NEN] = {480, 510};
static const int NEB = 5;
static const double kEb[NEB + 1] = {1.2, 2, 3, 4, 6, 10};

struct P { float w[3][NS]; float E; int sgn; };   // [A, B, A+B]; sgn +1 on-time / gamma, -1 off-time

// aligned, charge-normalised pulse; false if clipped, too close to the record end, or no pulse
static bool Align(const std::vector<unsigned short>& v, float* out, double& q, double* cfdOut = nullptr) {
    int n = v.size(); double ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k;
    if (v[im] >= 4095 || v[im] - ped < 30) return false;
    double half = 0.5 * (v[im] - ped); int c = im; while (c > 0 && v[c - 1] - ped >= half) c--;
    if (c < 1) return false;
    double y0 = v[c - 1] - ped, y1 = v[c] - ped, cfd = (y1 > y0) ? (c - 1) + (half - y0) / (y1 - y0) : c;
    if (cfd - PRE < 0 || cfd + POST + 1 >= n) return false;
    q = 0;
    for (int k = 0; k < NS; k++) { double x = cfd - PRE + k; int i = (int)x; double f = x - i; out[k] = (1 - f) * (v[i] - ped) + f * (v[i + 1] - ped); q += out[k]; }
    if (q <= 0) return false;
    for (int k = 0; k < NS; k++) out[k] /= q;
    if (cfdOut) *cfdOut = cfd;
    return true;
}

static double Tail(const float* w, double st, double en) {
    int a = PRE + (int)std::lround(st / 2), b = std::min(NS, PRE + (int)std::lround(en / 2));
    double t = 0, all = 0; for (int k = 0; k < b; k++) { all += w[k]; if (k >= a) t += w[k]; }
    return all > 0 ? t / all : -9;
}

// FOM from a weighted (net) distribution: Gaussian core of gamma and of net neutron-like
static double FOMw(const std::vector<std::pair<double, int>>& g, const std::vector<std::pair<double, int>>& n, double lo = -0.5, double hi = 1.5, double* mu = nullptr) {
    // histogram range from the gamma sample's 0.5-99.5 % quantiles, widened to hold the neutron-like peak
    std::vector<double> q; for (auto& v : g) q.push_back(v.first); std::sort(q.begin(), q.end());
    if (q.size() > 10) { double a = q[q.size() / 200], b = q[q.size() - 1 - q.size() / 200], w = b - a; lo = a - 0.75 * w; hi = b + 0.75 * w; }
    auto fit = [&](const std::vector<std::pair<double, int>>& x, double& m, double& fw) {
        TH1D h("h", "", 300, lo, hi); for (auto& v : x) h.Fill(v.first, v.second);
        double c = h.GetBinCenter(h.GetMaximumBin()), r = h.GetRMS();
        TF1 f("f", "gaus", c - 1.5 * r, c + 1.5 * r); f.SetParameters(h.GetMaximum(), c, r); h.Fit(&f, "QRN0");
        m = f.GetParameter(1); fw = 2.355 * std::fabs(f.GetParameter(2)); };
    if (g.size() < 100 || n.size() < 100) return -1;
    double a, fa, b, fb; fit(g, a, fa); fit(n, b, fb); if (mu) { mu[0] = a; mu[1] = b; }
    return std::fabs(b - a) / (fa + fb);
}

void PSDWaveform(int run = 4234, int nsub = 61, double dlo = 6.5, double dhi = 10, double elo = 3, double ehi = 10, const char* tag = "", const char* tmplOut = "") {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    char rs[16]; sprintf(rs, "%06d", run);
    std::vector<P> N, G;   // N holds on (+1) and off (-1) prompts
    double jitSum = 0, jitSum2 = 0; long jitN = 0;
    for (int s = 0; s < nsub; s++) {
        // selection from Step2 (energy, time), waveforms from the PRD entry
        TFile f2(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f2.IsZombie()) continue;
        TTree* t2 = (TTree*)f2.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1;
        t2->SetBranchAddress("evt_id", &ev); t2->SetBranchAddress("t_us", &tu); t2->SetBranchAddress("dt_mu", &dm); t2->SetBranchAddress("q0", &q0); t2->SetBranchAddress("q1", &q1);
        struct S { double t, E, A; int ev; bool mu; };
        std::vector<S> v; v.reserve(t2->GetEntries());
        for (Long64_t i = 0; i < t2->GetEntries(); i++) { t2->GetEntry(i); double a = std::max(0.f, q0), b = std::max(0.f, q1); if (a + b <= 10) continue;
            v.push_back({tu, NpeToMeV(a + b), (b - a) / (a + b), ev, dm >= 0 && dm < MUON_VETO_US}); }
        std::vector<std::pair<int, int>> pick;   // (PRD entry, sign) ; sign 2 = gamma
        size_t j0 = 0;
        for (size_t i = 0; i < v.size(); i++) {
            const S& p = v[i]; if (p.mu || p.E < kEb[0] || p.E >= kEb[NEB] || std::fabs(p.A) >= 0.2) continue;
            int on = 0, off = 0; bool iso = true;
            for (size_t j = i + 1; j < v.size() && v[j].t - p.t < 1031; j++) { double d = v[j].t - p.t;
                if (d < 100) iso = false;
                if (v[j].E >= dlo && v[j].E < dhi) { if (d >= 2 && d < 30) on++; if (d >= 1002 && d < 1030) off++; } }
            while (j0 < i && p.t - v[j0].t > 100) j0++;
            if (j0 < i) iso = false;
            if (on) pick.push_back({p.ev, 1}); if (off) pick.push_back({p.ev, -1}); if (iso && on == 0) pick.push_back({p.ev, 2});
        }
        if (pick.empty()) continue;
        TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (fr.IsZombie()) continue;
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* w[2] = {nullptr, nullptr};
        t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1);
        t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]);
        for (auto& pk : pick) {
            if (pk.second == 2 && G.size() > 400000) continue;
            t->GetEntry(pk.first); P p; double q[2], cf[2];
            if (!Align(*w[0], p.w[0], q[0], &cf[0]) || !Align(*w[1], p.w[1], q[1], &cf[1])) continue;
            for (int k = 0; k < NS; k++) p.w[2][k] = (p.w[0][k] * q[0] + p.w[1][k] * q[1]) / (q[0] + q[1]);
            p.E = NpeToMeV((q[0] + q[1]) / 45.87);
            double d = 2 * (cf[1] - cf[0]); jitSum += d; jitSum2 += d * d; jitN++;
            if (pk.second == 2) { p.sgn = 1; G.push_back(p); } else { p.sgn = pk.second; N.push_back(p); }
        }
    }
    long non = 0, noff = 0; for (auto& p : N) (p.sgn > 0 ? non : noff)++;
    double jm = jitSum / jitN, jr = sqrt(jitSum2 / jitN - jm * jm);
    printf("run %d: neutron-like on %ld, off %ld (net %ld); gamma-like isolated %zu\n", run, non, noff, non - noff, G.size());
    printf("alignment: CFD 50%% with linear sub-sample interpolation; CFD(B) - CFD(A) mean %.2f ns, rms %.2f ns (upper bound on per-channel jitter x sqrt2)\n", jm, jr);

    // templates (all, and even-index halves for Gatti)
    const char* chn[3] = {"PMT A", "PMT B", "A+B"};
    auto tmpl = [&](const std::vector<P>& v, int c, int par, double elo, double ehi) {
        TH1D* h = new TH1D(Form("t%p%d%d", (void*)&v, c, par), ";Time after CFD 50% [ns];Fraction of charge / 2 ns", NS, -2 * PRE - 1, 2 * POST - 1);
        double sw = 0;
        for (size_t i = 0; i < v.size(); i++) { if (par >= 0 && (int)(i % 2) != par) continue; if (v[i].E < elo || v[i].E >= ehi) continue;
            for (int k = 0; k < NS; k++) h->AddBinContent(k + 1, v[i].sgn * v[i].w[c][k]); sw += v[i].sgn; }
        for (int k = 1; k <= NS; k++) { h->SetBinContent(k, h->GetBinContent(k) / sw); h->SetBinError(k, 0); }
        return h; };
    TH1D *tN[3], *tG[3], *tNe[3], *tGe[3];
    for (int c = 0; c < 3; c++) { tN[c] = tmpl(N, c, -1, elo, ehi); tG[c] = tmpl(G, c, -1, elo, ehi); tNe[c] = tmpl(N, c, 0, elo, ehi); tGe[c] = tmpl(G, c, 0, elo, ehi); }
    if (tmplOut[0]) { TFile fo(tmplOut, "RECREATE"); for (int c = 0; c < 3; c++) { tN[c]->Write(Form("tN%d", c)); tG[c]->Write(Form("tG%d", c)); tNe[c]->Write(Form("tNe%d", c)); tGe[c]->Write(Form("tGe%d", c)); } }
    // late-region baseline: mean fraction per 2 ns over 400-510 ns
    for (int c = 0; c < 2; c++) { double a = 0, b = 0; int n = 0; for (int k = PRE + 200; k < NS; k++) { a += tG[c]->GetBinContent(k + 1); b += tN[c]->GetBinContent(k + 1); n++; }
        int neg = 0; for (int k = PRE; k < NS; k++) if (tG[c]->GetBinContent(k + 1) < 0) neg++;
        printf("%s late region 400-510 ns: gamma %.2e, neutron %.2e per 2 ns; gamma template samples < 0 after CFD: %d\n", chn[c], a / n, b / n, neg); }

    // tail-fraction scan, 3-10 MeV
    printf("FOM tail fraction, %g-%g MeV (start-end ns after CFD):\n", elo, ehi);
    double best[3] = {0, 0, 0}; double bst[3], ben[3]; double fom[3][NST][NEN];
    for (int c = 0; c < 3; c++) {
        printf(" %s:", chn[c]);
        for (int a = 0; a < NST; a++) for (int b = 0; b < NEN; b++) {
            std::vector<std::pair<double, int>> g, n;
            for (auto& p : G) if (p.E >= elo && p.E < ehi) g.push_back({Tail(p.w[c], kSt[a], kEn[b]), 1});
            for (auto& p : N) if (p.E >= elo && p.E < ehi) n.push_back({Tail(p.w[c], kSt[a], kEn[b]), p.sgn});
            fom[c][a][b] = FOMw(g, n); printf(" %g-%g:%.3f", kSt[a], kEn[b], fom[c][a][b]);
            if (fom[c][a][b] > best[c]) { best[c] = fom[c][a][b]; bst[c] = kSt[a]; ben[c] = kEn[b]; } }
        { std::vector<std::pair<double, int>> g, n; double mu[2];
          for (auto& p : G) if (p.E >= elo && p.E < ehi) g.push_back({Tail(p.w[c], bst[c], ben[c]), 1});
          for (auto& p : N) if (p.E >= elo && p.E < ehi) n.push_back({Tail(p.w[c], bst[c], ben[c]), p.sgn});
          FOMw(g, n, -0.5, 1.5, mu);
          printf("\n   best %g-%g ns: %.3f  (peak gamma %.4f, neutron-like %.4f; gamma events %zu)\n", bst[c], ben[c], best[c], mu[0], mu[1], g.size()); }
    }
    // Gatti: weights from even events (1.2-10 MeV), FOM on odd events per energy bin
    double gat[3][NEB];
    for (int c = 0; c < 3; c++) {
        std::vector<double> wt(NS); for (int k = 0; k < NS; k++) { double n = tNe[c]->GetBinContent(k + 1), g = tGe[c]->GetBinContent(k + 1); wt[k] = std::fabs(n + g) > 1e-6 ? (n - g) / (n + g) : 0; if (wt[k] > 1) wt[k] = 1; if (wt[k] < -1) wt[k] = -1; }
        auto gs = [&](const P& p) { double s = 0; for (int k = 0; k < NS; k++) s += wt[k] * p.w[c][k]; return s; };
        printf(" Gatti %s (odd events):", chn[c]);
        for (int e = 0; e < NEB; e++) {
            std::vector<std::pair<double, int>> g, n;
            for (size_t i = 1; i < G.size(); i += 2) if (G[i].E >= kEb[e] && G[i].E < kEb[e + 1]) g.push_back({gs(G[i]), 1});
            for (size_t i = 1; i < N.size(); i += 2) if (N[i].E >= kEb[e] && N[i].E < kEb[e + 1]) n.push_back({gs(N[i]), N[i].sgn});
            gat[c][e] = FOMw(g, n, -1.5, 1.5); printf(" %g-%g MeV:%.3f", kEb[e], kEb[e + 1], gat[c][e]);
        }
        printf("\n");
    }

    // recoil rejection at 90 % / 95 % gamma acceptance (odd events, elo-ehi): best tail window and Gatti, per channel
    for (int c = 0; c < 3; c++) {
        std::vector<double> wt(NS); for (int k = 0; k < NS; k++) { double n = tNe[c]->GetBinContent(k + 1), g = tGe[c]->GetBinContent(k + 1); wt[k] = std::fabs(n + g) > 1e-6 ? std::max(-1., std::min(1., (n - g) / (n + g))) : 0; }
        for (int m = 0; m < 2; m++) {
            auto disc = [&](const P& p) { if (m == 0) return Tail(p.w[c], bst[c], ben[c]); double s = 0; for (int k = 0; k < NS; k++) s += wt[k] * p.w[c][k]; return s; };
            std::vector<double> g; std::vector<std::pair<double, int>> n;
            for (size_t i = 1; i < G.size(); i += 2) if (G[i].E >= elo && G[i].E < ehi) g.push_back(disc(G[i]));
            for (size_t i = 1; i < N.size(); i += 2) if (N[i].E >= elo && N[i].E < ehi) n.push_back({disc(N[i]), N[i].sgn});
            if (g.size() < 100) continue;
            double sw = 0, sx = 0; for (auto& v : n) { sw += v.second; sx += v.second * v.first; }
            double gm = 0; for (double v : g) gm += v; gm /= g.size();
            bool up = sx / sw > gm;   // neutron-like on the high side
            std::sort(g.begin(), g.end());
            printf(" %s %s:", chn[c], m ? "Gatti" : Form("tail %g-%g", bst[c], ben[c]));
            for (double acc : {0.90, 0.95}) {
                double cut = up ? g[(size_t)(acc * (g.size() - 1))] : g[(size_t)((1 - acc) * (g.size() - 1))];
                double keep = 0; for (auto& v : n) if (up ? v.first <= cut : v.first >= cut) keep += v.second;
                printf("  gamma acc %.0f%%: recoil rejection %.1f%%", 100 * acc, 100 * (1 - keep / sw));
            }
            printf("  (net n-like %.0f)\n", sw);
        }
    }
    // page 1: templates (log), page 2: ratio n/gamma and late baseline (linear), page 3: FOM
    auto pad = [](bool lg) { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); gPad->SetLogy(lg); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); h->GetXaxis()->SetNdivisions(505); };
    TCanvas* c1 = new TCanvas("c1", "", 2100, 700); c1->Divide(3, 1, 0.003, 0.003);
    for (int c = 0; c < 3; c++) {
        c1->cd(c + 1); pad(true);
        TH1D *g = (TH1D*)tG[c]->Clone(), *n = (TH1D*)tN[c]->Clone();
        for (auto* h : {g, n}) for (int k = 1; k <= NS; k++) if (h->GetBinContent(k) < 1e-6) h->SetBinContent(k, 1e-6);
        ax(g); g->SetMinimum(1e-5); g->SetMaximum(1.0); g->SetLineColor(kAzure + 2); g->SetLineWidth(2); n->SetLineColor(kRed + 1); n->SetLineWidth(2);
        g->Draw("HIST E"); n->Draw("HIST E same");
        TLegend* l = new TLegend(0.45, 0.80, 0.96, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.038);
        l->AddEntry(g, Form("%s, gamma-like", chn[c]), "l"); l->AddEntry(n, "neutron-like (net)", "l"); l->Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.036); tx.DrawLatex(0.45, 0.75, Form("run %d, %g-%g MeV, |A| < 0.2", run, elo, ehi)); gPad->RedrawAxis();
    }
    TCanvas* c2 = new TCanvas("c2", "", 2100, 700); c2->Divide(3, 1, 0.003, 0.003);
    for (int c = 0; c < 3; c++) {
        c2->cd(c + 1); pad(false);
        TH1D* r = (TH1D*)tN[c]->Clone(); r->Add(tG[c], -1); r->SetTitle(";Time after CFD 50% [ns];(neutron − gamma) fraction / 2 ns"); ax(r);
        double m = std::max(std::fabs(r->GetMaximum()), std::fabs(r->GetMinimum())); r->SetMaximum(m * 1.6); r->SetMinimum(-m * 1.2);
        r->SetLineColor(kRed + 1); r->SetLineWidth(2); r->Draw("HIST");
        TH1D* gb = (TH1D*)tG[c]->Clone(); gb->Scale(0.1); gb->SetLineColor(kGray + 1); gb->SetLineWidth(2); gb->Draw("HIST same");
        TLine* z = new TLine(-2 * PRE - 1, 0, 2 * POST - 1, 0); z->SetLineStyle(2); z->Draw();
        TLegend* l = new TLegend(0.55, 0.80, 0.96, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.038);
        l->AddEntry(r, Form("%s: n − gamma", chn[c]), "l"); l->AddEntry(gb, "gamma × 0.1", "l"); l->Draw(); gPad->RedrawAxis();
    }
    TCanvas* c3 = new TCanvas("c3", "", 2100, 700); c3->Divide(3, 1, 0.003, 0.003);
    for (int c = 0; c < 3; c++) {
        c3->cd(c + 1); pad(false);
        double ym = 0.3; for (int a = 0; a < NST; a++) for (int b = 0; b < NEN; b++) ym = std::max(ym, fom[c][a][b]); for (int e = 0; e < NEB; e++) ym = std::max(ym, gat[c][e]);
        TH1D* fr = new TH1D(Form("fr%d", c), ";Tail start after CFD [ns];FOM", 10, 0, 440); ax(fr); fr->SetMinimum(0); fr->SetMaximum(ym * 1.7); fr->Draw("AXIS");
        int ce[NEN] = {kOrange + 7, kBlack};
        TLegend* l = new TLegend(0.40, 0.72, 0.96, 0.93); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.036);
        for (int b = 0; b < NEN; b++) { TGraph* g = new TGraph(); for (int a = 0; a < NST; a++) g->SetPoint(a, kSt[a], fom[c][a][b]);
            g->SetMarkerStyle(20 + b); g->SetMarkerColor(ce[b]); g->SetLineColor(ce[b]); g->SetLineWidth(2); g->Draw("LP same"); l->AddEntry(g, Form("tail, end %g ns", kEn[b]), "lp"); }
        int eg = elo < 3 ? 1 : 2; TGraph* gg = new TGraph(); gg->SetPoint(0, 10, gat[c][eg]); gg->SetPoint(1, 430, gat[c][eg]); gg->SetLineStyle(2); gg->SetLineColor(kRed + 1); gg->SetLineWidth(2); gg->Draw("L same");
        l->AddEntry(gg, Form("Gatti, %g-%g MeV", kEb[eg], kEb[eg + 1]), "l"); l->Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.038); tx.DrawLatex(0.40, 0.66, Form("%s, %g-%g MeV", chn[c], elo, ehi)); gPad->RedrawAxis();
    }
    TString s[3] = {"results/ibd_background/PSD_Waveforms_p1.svg", "results/ibd_background/PSD_Waveforms_p2.svg", "results/ibd_background/PSD_Waveforms_p3.svg"};
    c1->Print(s[0], "svg"); c2->Print(s[1], "svg"); c3->Print(s[2], "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s %s %s && rsvg-convert -f pdf -o results/ibd_background/PSD_Waveforms%s.pdf %s %s %s && rm -f %s %s %s",
        s[0].Data(), s[1].Data(), s[2].Data(), tag, s[0].Data(), s[1].Data(), s[2].Data(), s[0].Data(), s[1].Data(), s[2].Data()));
}

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMatrixDSym.h"
#include "TVectorD.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TParameter.h"
#include <vector>
#include <array>
#include <map>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PSD discriminants of other reactor experiments (results/misc/psd/psd_literature.md), applied to our raw waveforms.
// Times in ns relative to CFD 50 % (sub-sample interpolated) unless noted; thr = first crossing of the 80 ADC trigger
// threshold before the peak. Our record ends ~520 ns after the CFD point.
static const int PRE = 40, POST = 255, NS = PRE + POST;   // 2 ns samples, -80 .. +510 ns
static const double FTHR = 80;                            // F_THR [ADC]
enum { NV = 22 };
static const char* kName[NV] = {
    "ours: CFD+80..480 / -20..480",
    "NEOS-II thr: +100..340 / 0..340", "NEOS-II tp: +42..290 / -50..290", "NEOS-II sigma_tail (thr)",
    "PROSPECT NIM: +44..100 / -12..100", "PROSPECT P-50: +40..120 / -12..120", "Nucifer thr: +40..150 / 0..150",
    "STEREO: +40..240 / 0..240", "STEREO: +80..240 / 0..240", "STEREO: +120..240 / 0..240",
    "Gatti (Borexino)", "peak / charge", "rise time 10-90 %", "ToT 10 %", "ToT 50 %", "Q(0..40) / Q(40..480)",
    "fprompt -20..20", "fprompt -20..40", "fprompt -20..60", "fprompt -20..100", "LLR -20..480", "LLR short -20..120"};
static const char* kKey[NV] = {"ours", "neos_thr", "neos_tp", "neos_sig", "prospect_nim", "prospect_p50", "nucifer",
    "stereo40", "stereo80", "stereo120", "gatti", "pk_q", "rise", "tot10", "tot50", "q040", "fp20", "fp40", "fp60", "fp100", "llr", "llr_short"};

struct Ev { float E; int sgn, par; float v[3][NV]; };

// aligned (CFD at index PRE), charge-normalised pulse; tThr = threshold crossing [ns] relative to CFD
static bool Align(const std::vector<unsigned short>& v, float* out, double& q, double& tThr) {
    int n = v.size(); double ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k;
    if (v[im] >= 4095 || v[im] - ped < FTHR) return false;
    double half = 0.5 * (v[im] - ped); int c = im; while (c > 0 && v[c - 1] - ped >= half) c--;
    if (c < 1) return false;
    double y0 = v[c - 1] - ped, y1 = v[c] - ped, cfd = (y1 > y0) ? (c - 1) + (half - y0) / (y1 - y0) : c;
    if (cfd - PRE < 0 || cfd + POST + 1 >= n) return false;
    int t = std::max(100, (int)cfd - PRE); while (t < im && v[t] - ped <= FTHR) t++;   // first threshold crossing in the kept window
    double th = (v[t] > v[t - 1]) ? (t - 1) + (FTHR - (v[t - 1] - ped)) / (double)(v[t] - v[t - 1]) : t;
    tThr = 2.0 * (th - cfd);
    q = 0;
    for (int k = 0; k < NS; k++) { double x = cfd - PRE + k; int i = (int)x; double f = x - i; out[k] = (1 - f) * (v[i] - ped) + f * (v[i + 1] - ped); q += out[k]; }
    if (q <= 0) return false;
    for (int k = 0; k < NS; k++) out[k] /= q;
    return true;
}

static int Idx(double t) { return std::max(0, std::min(NS, PRE + (int)std::lround(t / 2))); }
static double Sum(const float* w, double t0, double t1) { double s = 0; for (int k = Idx(t0); k < Idx(t1); k++) s += w[k]; return s; }
static double Ratio(const float* w, double a, double b, double t1) { double all = Sum(w, a, t1); return all > 0 ? Sum(w, b, t1) / all : -9; }

// lr = ln(P_n / P_g) per sample from the unit-area templates; qADC = channel charge [ADC x sample]
static void Vars(const float* w, const std::vector<double>& gw, const std::vector<double>& lr, double qADC, double tThr, float* o) {
    int ip = 0; for (int k = 1; k < NS; k++) if (w[k] > w[ip]) ip = k;
    double pk = w[ip];
    auto cross = [&](double frac) { double lv = frac * pk; for (int k = ip; k > 0; k--) if (w[k - 1] < lv && w[k] >= lv) return 2.0 * ((k - 1) + (lv - w[k - 1]) / (w[k] - w[k - 1]) - PRE); return -2.0 * PRE; };
    auto tot = [&](double frac) { double lv = frac * pk; int a = ip, b = ip; while (a > 0 && w[a - 1] >= lv) a--; while (b < NS - 1 && w[b + 1] >= lv) b++; return 2.0 * (b - a + 1); };
    o[0] = Ratio(w, -20, 80, 480);
    o[1] = Ratio(w, tThr, tThr + 100, tThr + 340);
    o[2] = Ratio(w, -50, 42, 290);
    { double s = 0, st = 0, st2 = 0; for (int k = Idx(tThr + 100); k < Idx(tThr + 340); k++) { double t = 2.0 * (k - PRE), x = std::max(0.f, w[k]); s += x; st += x * t; st2 += x * t * t; }   // positive samples only (undershoot)
      o[3] = s > 0 ? std::sqrt(std::max(0., st2 / s - (st / s) * (st / s))) : -9; }
    o[4] = Ratio(w, -12, 44, 100); o[5] = Ratio(w, -12, 40, 120); o[6] = Ratio(w, tThr, tThr + 40, tThr + 150);
    o[7] = Ratio(w, 0, 40, 240); o[8] = Ratio(w, 0, 80, 240); o[9] = Ratio(w, 0, 120, 240);
    double g = 0; for (int k = 0; k < NS; k++) g += gw[k] * w[k]; o[10] = g;
    o[11] = pk; o[12] = cross(0.9) - cross(0.1); o[13] = tot(0.1); o[14] = tot(0.5);
    { double b = Sum(w, 40, 480); o[15] = b > 0 ? Sum(w, 0, 40) / b : -9; }
    double all = Sum(w, -20, 510);
    o[16] = Sum(w, -20, 20) / all; o[17] = Sum(w, -20, 40) / all; o[18] = Sum(w, -20, 60) / all; o[19] = Sum(w, -20, 100) / all;
    double L = 0, Ls = 0; for (int k = Idx(-20); k < Idx(480); k++) { double q = std::max(0.0, (double)w[k] * qADC); L += q * lr[k]; if (k < Idx(120)) Ls += q * lr[k]; }
    o[20] = L; o[21] = Ls;
}

// Gatti weights and log-likelihood ratio from the PSDWaveform.C even-half templates (10 pre-samples), shifted to this window;
// LLR templates floored at 1e-4 of their peak
static void Gatti(const char* tmpl, std::vector<double>* gw, std::vector<double>* lr) {
    TFile f(tmpl);
    for (int c = 0; c < 3; c++) { TH1D *n = (TH1D*)f.Get(Form("tNe%d", c)), *g = (TH1D*)f.Get(Form("tGe%d", c)); gw[c].assign(NS, 0); lr[c].assign(NS, 0);
        double fn = 1e-4 * n->GetMaximum(), fg = 1e-4 * g->GetMaximum();
        for (int k = 0; k < n->GetNbinsX(); k++) { int j = k + (PRE - 10); if (j < 0 || j >= NS) continue; lr[c][j] = std::log(std::max(fn, n->GetBinContent(k + 1)) / std::max(fg, g->GetBinContent(k + 1))); }
        for (int k = 0; k < n->GetNbinsX(); k++) { int j = k + (PRE - 10); if (j < 0 || j >= NS) continue;
            double a = n->GetBinContent(k + 1), b = g->GetBinContent(k + 1); gw[c][j] = std::fabs(a + b) > 1e-6 ? std::max(-1., std::min(1., (a - b) / (a + b))) : 0; } }
}

static bool Shape3(std::vector<unsigned short>** w, float a[3][NS], double* q, double* th) {
    if (!w[0] || !w[1] || !Align(*w[0], a[0], q[0], th[0]) || !Align(*w[1], a[1], q[1], th[1])) return false;
    for (int k = 0; k < NS; k++) a[2][k] = (a[0][k] * q[0] + a[1][k] * q[1]) / (q[0] + q[1]);
    th[2] = std::min(th[0], th[1]); return true;
}

// AmBe / Cf selection as in PSDWaveform.C (same order -> same even/odd parity as the Gatti templates)
static void Collect(int run, int nsub, double dlo, double dhi, double elo, double ehi, const std::vector<double>* gw, const std::vector<double>* lr, std::vector<Ev>& N, std::vector<Ev>& G, bool gammaOnly) {
    char rs[16]; sprintf(rs, "%06d", run); long nN = 0, nG = 0;
    for (int s = 0; s < nsub; s++) {
        TFile f2(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f2.IsZombie()) continue;
        TTree* t2 = (TTree*)f2.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1;
        t2->SetBranchAddress("evt_id", &ev); t2->SetBranchAddress("t_us", &tu); t2->SetBranchAddress("dt_mu", &dm); t2->SetBranchAddress("q0", &q0); t2->SetBranchAddress("q1", &q1);
        struct S { double t, E, A; int ev; bool mu; };
        std::vector<S> v; v.reserve(t2->GetEntries());
        for (Long64_t i = 0; i < t2->GetEntries(); i++) { t2->GetEntry(i); double a = std::max(0.f, q0), b = std::max(0.f, q1); if (a + b <= 10) continue;
            v.push_back({tu, NpeToMeV(a + b), (b - a) / (a + b), ev, dm >= 0 && dm < MUON_VETO_US}); }
        std::vector<std::pair<int, int>> pick; size_t j0 = 0;
        for (size_t i = 0; i < v.size(); i++) {
            const S& p = v[i]; if (p.mu || p.E < 1.2 || p.E >= 10 || std::fabs(p.A) >= 0.2) continue;
            int on = 0, off = 0; bool iso = true;
            for (size_t j = i + 1; j < v.size() && v[j].t - p.t < 1031; j++) { double d = v[j].t - p.t;
                if (d < 100) iso = false;
                if (v[j].E >= dlo && v[j].E < dhi) { if (d >= 2 && d < 30) on++; if (d >= 1002 && d < 1030) off++; } }
            while (j0 < i && p.t - v[j0].t > 100) j0++;
            if (j0 < i) iso = false;
            if (on) pick.push_back({p.ev, 1}); if (off) pick.push_back({p.ev, -1});
            if (iso && on == 0) pick.push_back({p.ev, 2});
        }
        if (pick.empty()) continue;
        TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (fr.IsZombie()) continue;
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* w[2] = {nullptr, nullptr};
        t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1);
        t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]);
        for (auto& pk : pick) {
            if (pk.second == 2 && nG > 400000) continue;
            t->GetEntry(pk.first); float a[3][NS]; double q[2], th[3];
            if (!Shape3(w, a, q, th)) continue;
            double E = NpeToMeV((q[0] + q[1]) / 45.87);
            long idx = pk.second == 2 ? nG++ : nN++;
            if (E < elo || E >= ehi || (gammaOnly && pk.second != 2)) continue;
            Ev e; e.E = E; e.sgn = pk.second == 2 ? 1 : pk.second; e.par = idx % 2;
            double qa[3] = {q[0], q[1], q[0] + q[1]};
            for (int c = 0; c < 3; c++) Vars(a[c], gw[c], lr[c], qa[c], th[c], e.v[c]);
            for (int m = 20; m < 22; m++) e.v[2][m] = e.v[0][m] + e.v[1][m];   // LLR of A+B = sum of the two channels
            (pk.second == 2 ? G : N).push_back(e);
        }
    }
}

// FOM: Gaussian core of gamma and of net neutron-like; returns dmu/(FWHM_n + FWHM_g), sets the quadrature version
static double FOMw(const std::vector<std::pair<double, int>>& g, const std::vector<std::pair<double, int>>& n, double& fomQ) {
    fomQ = -1; std::vector<double> q; for (auto& v : g) q.push_back(v.first); std::sort(q.begin(), q.end());
    if (q.size() < 100 || n.size() < 100) return -1;
    double a = q[q.size() / 200], b = q[q.size() - 1 - q.size() / 200], w = b - a, lo = a - 0.75 * w, hi = b + 0.75 * w;
    if (w <= 0) { fomQ = 0; return 0; }
    auto fit = [&](const std::vector<std::pair<double, int>>& x, double& m, double& sg) {
        TH1D h("h", "", 300, lo, hi); for (auto& v : x) h.Fill(v.first, v.second);
        double c = h.GetBinCenter(h.GetMaximumBin()), r = h.GetRMS();
        TF1 f("f", "gaus", c - 1.5 * r, c + 1.5 * r); f.SetParameters(h.GetMaximum(), c, r); h.Fit(&f, "QRN0");
        m = f.GetParameter(1); sg = std::fabs(f.GetParameter(2)); };
    double ma, sa, mb, sb; fit(g, ma, sa); fit(n, mb, sb);
    fomQ = std::fabs(mb - ma) / std::sqrt(sa * sa + sb * sb);
    return std::fabs(mb - ma) / (2.355 * (sa + sb));
}

static double Reject(const std::vector<std::pair<double, int>>& g, const std::vector<std::pair<double, int>>& n, double acc) {
    std::vector<double> q; double gm = 0; for (auto& v : g) { q.push_back(v.first); gm += v.first; } gm /= q.size(); std::sort(q.begin(), q.end());
    double sw = 0, sx = 0; for (auto& v : n) { sw += v.second; sx += v.second * v.first; }
    bool up = sx / sw > gm; double cut = up ? q[(size_t)(acc * (q.size() - 1))] : q[(size_t)((1 - acc) * (q.size() - 1))];
    double keep = 0; for (auto& v : n) if (up ? v.first <= cut : v.first >= cut) keep += v.second;
    return 1 - keep / sw;
}
static double Median(std::vector<double> x) { std::sort(x.begin(), x.end()); return x.empty() ? 0 : x[x.size() / 2]; }
static double WMedian(std::vector<std::pair<double, int>> x) { std::sort(x.begin(), x.end()); double t = 0; for (auto& v : x) t += v.second; double c = 0;
    for (auto& v : x) { c += v.second; if (c >= 0.5 * t) return v.first; } return 0; }

// main: AmBe acceptance curves, FOM table (both definitions), rejection, PMT B transfer, figure
void PSDMethods(const char* tmpl, const char* accOut, int nsub4221 = 800, int nsub4234 = 61) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    std::vector<double> gw[3], lr[3]; Gatti(tmpl, gw, lr);
    std::vector<Ev> N, G, N2, G2;
    Collect(4221, nsub4221, 6.2, 8.6, 1.2, 4.0, gw, lr, N, G, false);
    Collect(4234, nsub4234, 6.5, 10, 1.2, 3.0, gw, lr, N2, G2, true);
    printf("AmBe 4221: n-like entries %zu, gamma %zu (1.2-4 MeV); Cf 4234 gamma %zu (1.2-3 MeV); |A| < 0.2\n", N.size(), G.size(), G2.size());
    const char* cs[3] = {"A", "B", "AB"};
    // Fisher combination of NEOS-II f_tail (thr) and sigma_tail, trained on even events at 1.2-3 MeV, per channel
    double fw[3][2];
    for (int c = 0; c < 3; c++) {
        double mn[2] = {0, 0}, mg[2] = {0, 0}, wn = 0, wg = 0; TMatrixDSym S(2); S.Zero();
        for (auto& x : N) if (x.par == 0 && x.E < 3) { mn[0] += x.sgn * x.v[c][1]; mn[1] += x.sgn * x.v[c][3]; wn += x.sgn; }
        for (auto& x : G) if (x.par == 0 && x.E < 3) { mg[0] += x.v[c][1]; mg[1] += x.v[c][3]; wg++; }
        for (int i = 0; i < 2; i++) { mn[i] /= wn; mg[i] /= wg; }
        for (auto& x : G) if (x.par == 0 && x.E < 3) { double d[2] = {x.v[c][1] - mg[0], x.v[c][3] - mg[1]}; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) S(i, j) += d[i] * d[j] / wg; }
        TMatrixDSym Si(S); Si.Invert(); TVectorD dm(2); dm(0) = mn[0] - mg[0]; dm(1) = mn[1] - mg[1]; TVectorD wv = Si * dm;
        double nrm = std::hypot(wv(0), wv(1)); fw[c][0] = wv(0) / nrm; fw[c][1] = wv(1) / nrm;
    }
    auto val = [&](const Ev& x, int c, int m) -> double { return m < NV ? x.v[c][m] : fw[c][0] * x.v[c][1] + fw[c][1] * x.v[c][3]; };
    const int NM = NV + 1; std::vector<TString> names, keys;
    for (int m = 0; m < NV; m++) { names.push_back(kName[m]); keys.push_back(kKey[m]); }
    names.push_back("NEOS-II f_tail + sigma_tail (Fisher)"); keys.push_back("neos_fisher");

    // acceptance curves per method, channel, energy slice
    { TFile fa(accOut, "RECREATE"); double el[4] = {1.2, 2, 3, 4};
      for (int c = 0; c < 3; c++) { TVectorD v(2); v(0) = fw[c][0]; v(1) = fw[c][1]; v.Write(Form("fisher_neos_%s", cs[c])); }
      for (int m = 0; m < NM; m++) for (int c = 0; c < 3; c++) {
          std::vector<double> q; for (auto& x : G) q.push_back(val(x, c, m)); std::sort(q.begin(), q.end());
          double a = q[q.size() / 1000], b = q[q.size() - 1 - q.size() / 1000], w = b - a; a -= 0.75 * w; b += 0.75 * w;
          TString base = keys[m] + "_" + cs[c];
          for (int e = 0; e < 3; e++) {
              TH1D hn(base + Form("_n_E%d", e), names[m] + Form(" PMT %s, AmBe net n-like, %.1f-%.1f MeV;value;fraction", cs[c], el[e], el[e + 1]), 2000, a, b);
              TH1D hg(base + Form("_g_E%d", e), names[m] + Form(" PMT %s, AmBe gamma-like, %.1f-%.1f MeV;value;fraction", cs[c], el[e], el[e + 1]), 2000, a, b);
              for (auto& x : N) if (x.E >= el[e] && x.E < el[e + 1]) hn.Fill(val(x, c, m), x.sgn);
              for (auto& x : G) if (x.E >= el[e] && x.E < el[e + 1]) hg.Fill(val(x, c, m));
              double tn = hn.Integral(0, 2001), tg = hg.Integral(0, 2001);
              TH1D an(base + Form("_nAccAbove_E%d", e), names[m] + Form(" PMT %s: net n-like fraction with value >= x, %.1f-%.1f MeV;x;fraction", cs[c], el[e], el[e + 1]), 2000, a, b);
              TH1D ag(base + Form("_gAccAbove_E%d", e), names[m] + Form(" PMT %s: gamma fraction with value >= x, %.1f-%.1f MeV;x;fraction", cs[c], el[e], el[e + 1]), 2000, a, b);
              for (int k = 1; k <= 2000; k++) { an.SetBinContent(k, hn.Integral(k, 2001) / tn); ag.SetBinContent(k, hg.Integral(k, 2001) / tg); an.SetBinError(k, 0); ag.SetBinError(k, 0); }
              hn.Scale(1. / tn); hg.Scale(1. / tg); hn.Write(); hg.Write(); an.Write(); ag.Write();
          } }
      fa.Close(); printf("acceptance curves -> %s\n", accOut); }

    // FOM (odd events), rejection (odd, 1.2-3 MeV), PMT B transfer
    std::vector<std::array<std::array<double, 4>, 3>> F(NM); std::vector<std::array<std::array<double, 2>, 3>> R(NM); std::vector<double> T(NM);
    for (int m = 0; m < NM; m++) for (int c = 0; c < 3; c++) {
        for (int e = 0; e < 2; e++) { double lo = e ? 2.0 : 1.2, hi = e ? 3.0 : 2.0; std::vector<std::pair<double, int>> g, n;
            for (auto& x : G) if (x.par == 1 && x.E >= lo && x.E < hi) g.push_back({val(x, c, m), 1});
            for (auto& x : N) if (x.par == 1 && x.E >= lo && x.E < hi) n.push_back({val(x, c, m), x.sgn});
            double fq; F[m][c][e] = FOMw(g, n, fq); F[m][c][2 + e] = fq; }
        std::vector<std::pair<double, int>> g, n;
        for (auto& x : G) if (x.par == 1 && x.E < 3) g.push_back({val(x, c, m), 1});
        for (auto& x : N) if (x.par == 1 && x.E < 3) n.push_back({val(x, c, m), x.sgn});
        R[m][c][0] = Reject(g, n, 0.90); R[m][c][1] = Reject(g, n, 0.95);
        if (c == 1) { std::vector<double> ga, gb; for (auto& x : G) if (x.E < 3) ga.push_back(val(x, 1, m)); for (auto& x : G2) gb.push_back(val(x, 1, m));
            double mg = Median(ga), mn = WMedian(n), mg2 = Median(gb); T[m] = (mn != mg) ? (mg2 - mg) / (mn - mg) : 0; }
    }
    printf("\nFOM_FWHM = dmu/(FWHM_n+FWHM_g), FOM_sig = dmu/sqrt(sig_n^2+sig_g^2); odd events; rejection at 90/95%% gamma acceptance, 1.2-3 MeV; transfer = PMT B gamma median shift (Cf 4234 - AmBe 4221) / (n - gamma)\n");
    printf("%-38s | %-30s | %-30s | %-22s | %s\n", "method", "FOM_FWHM 1.2-2/2-3: A B A+B", "FOM_sig 1.2-2/2-3: A B A+B", "rej 90/95 [%]: A B A+B", "B transfer");
    for (int m = 0; m < NM; m++) {
        printf("%-38s |", names[m].Data());
        for (int c = 0; c < 3; c++) printf(" %.2f/%.2f", F[m][c][0], F[m][c][1]); printf("  |");
        for (int c = 0; c < 3; c++) printf(" %.2f/%.2f", F[m][c][2], F[m][c][3]); printf("  |");
        for (int c = 0; c < 3; c++) printf(" %2.0f/%2.0f", 100 * R[m][c][0], 100 * R[m][c][1]); printf("  | %+.2f\n", T[m]);
    }
    printf("Fisher weights (f_tail, sigma_tail): A %.3f %.3f | B %.3f %.3f | A+B %.3f %.3f\n", fw[0][0], fw[0][1], fw[1][0], fw[1][1], fw[2][0], fw[2][1]);

    // page 1: PMT B distributions, 1.2-3 MeV
    TCanvas* c1 = new TCanvas("c1", "", 2100, 1750); c1->Divide(5, 5, 0.002, 0.002);
    for (int m = 0; m < NM; m++) {
        c1->cd(m + 1); gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.16); gPad->SetTopMargin(0.12);
        std::vector<double> q; for (auto& x : G) if (x.E < 3) q.push_back(val(x, 1, m)); std::sort(q.begin(), q.end());
        double a = q[q.size() / 200], b = q[q.size() - 1 - q.size() / 200], w = b - a;
        TH1D *hg = new TH1D(Form("hg%d", m), ";;Normalized", 60, a - 0.6 * w, b + 0.6 * w), *hn = (TH1D*)hg->Clone(Form("hn%d", m)), *h2 = (TH1D*)hg->Clone(Form("h2%d", m));
        for (auto& x : G) if (x.E < 3) hg->Fill(val(x, 1, m)); for (auto& x : N) if (x.E < 3) hn->Fill(val(x, 1, m), x.sgn); for (auto& x : G2) h2->Fill(val(x, 1, m));
        for (auto* h : {hg, hn, h2}) h->Scale(1. / h->Integral());
        hg->GetXaxis()->SetLabelSize(0.06); hg->GetYaxis()->SetLabelSize(0.06); hg->GetYaxis()->SetTitleSize(0.065); hg->GetYaxis()->SetTitleOffset(1.0); hg->GetXaxis()->SetNdivisions(504);
        hg->SetMaximum(std::max({hg->GetMaximum(), hn->GetMaximum(), h2->GetMaximum()}) * 1.5); hg->SetMinimum(0);
        hg->SetLineColor(kAzure + 2); hg->SetLineWidth(2); hn->SetLineColor(kRed + 1); hn->SetLineWidth(2); h2->SetLineColor(kBlack); h2->SetLineStyle(2); h2->SetLineWidth(2);
        hg->Draw("HIST E"); hn->Draw("HIST E same"); h2->Draw("HIST same");
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.062); tx.DrawLatex(0.15, 0.91, names[m]);
        tx.SetTextSize(0.058); tx.DrawLatex(0.17, 0.80, Form("FOM %.2f / %.2f", F[m][1][0], F[m][1][1])); gPad->RedrawAxis();
    }
    c1->cd(NM + 1); TLegend* l = new TLegend(0.05, 0.15, 0.95, 0.95); l->SetBorderSize(0); l->SetTextSize(0.07);
    TH1D* d1 = new TH1D("d1", "", 1, 0, 1); d1->SetLineColor(kAzure + 2); d1->SetLineWidth(2); TH1D* d2 = (TH1D*)d1->Clone("d2"); d2->SetLineColor(kRed + 1); TH1D* d3 = (TH1D*)d1->Clone("d3"); d3->SetLineColor(kBlack); d3->SetLineStyle(2);
    l->AddEntry(d1, "gamma-like, AmBe 4221", "l"); l->AddEntry(d2, "neutron-like (net), AmBe 4221", "l"); l->AddEntry(d3, "gamma-like, Cf 4234", "l");
    l->AddEntry((TObject*)0, "PMT B, 1.2-3 MeV, |A| < 0.2", ""); l->AddEntry((TObject*)0, "FOM (FWHM sum): 1.2-2 / 2-3 MeV", ""); l->Draw();
    // page 2: FOM (FWHM sum) at 2-3 MeV and rejection at 90 %
    TCanvas* c2 = new TCanvas("c2", "", 2100, 1100); c2->Divide(2, 1, 0.003, 0.003);
    int col[3] = {kBlack, kAzure + 2, kRed + 1}, mk[3] = {24, 20, 21};
    for (int p = 0; p < 2; p++) {
        c2->cd(p + 1); gPad->SetLeftMargin(0.09); gPad->SetRightMargin(0.02); gPad->SetBottomMargin(0.36); gPad->SetTopMargin(0.08);
        TH1D* fr = new TH1D(Form("fs%d", p), p ? ";;Recoil rejection at 90 % gamma acceptance [%]" : ";;FOM (FWHM sum), 2-3 MeV", NM, 0, NM);
        for (int m = 0; m < NM; m++) fr->GetXaxis()->SetBinLabel(m + 1, names[m]);
        double ym = 0; for (int c = 0; c < 3; c++) for (int m = 0; m < NM; m++) ym = std::max(ym, p ? 100 * R[m][c][0] : F[m][c][1]);
        fr->SetMinimum(0); fr->SetMaximum(ym * 1.3); fr->GetXaxis()->LabelsOption("v"); fr->GetXaxis()->SetLabelSize(0.030); fr->GetXaxis()->SetLabelOffset(0.01); fr->GetYaxis()->SetTitleSize(0.04); fr->GetYaxis()->SetLabelSize(0.035); fr->Draw("AXIS");
        TLegend* lg = new TLegend(0.40, 0.93, 0.97, 0.99); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035); lg->SetNColumns(3);
        for (int c = 0; c < 3; c++) { TGraph* g = new TGraph(); for (int m = 0; m < NM; m++) g->SetPoint(m, m + 0.3 + 0.2 * c, p ? 100 * R[m][c][0] : F[m][c][1]);
            g->SetMarkerStyle(mk[c]); g->SetMarkerSize(1.4); g->SetMarkerColor(col[c]); g->Draw("P same"); lg->AddEntry(g, c == 2 ? "PMT A+B" : Form("PMT %s", cs[c]), "p"); }
        lg->Draw(); gPad->RedrawAxis();
    }
    TString s1 = "results/ibd_background/PSD_Methods_p1.svg", s2 = "results/ibd_background/PSD_Methods_p2.svg";
    c1->Print(s1, "svg"); c2->Print(s2, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s %s && rsvg-convert -f pdf -o results/ibd_background/PSD_Methods.pdf %s %s && rm -f %s %s",
        s1.Data(), s2.Data(), s1.Data(), s2.Data(), s1.Data(), s2.Data()));
}

// per pair of one IBD run: all discriminants (A, B, A+B) of prompt [0] and delayed [1], from PRD waveforms
// ch = "nGd" or "nH"; every k-th pair of both trees; presel: read waveforms only for prompts at 1.2-4 MeV with |A| < 0.2
void PSDMethodsPairs(int run, const char* out, const char* tmpl, const char* ch = "nGd", int k = 1, bool presel = false) {
    TH1::AddDirectory(false); SetChannel(TString(ch) == "nH" ? CH_NH : CH_NGD);
    std::vector<double> gw[3], lr[3]; Gatti(tmpl, gw, lr);
    char rs[16]; sprintf(rs, "%06d", run);
    struct Hit { int ev; float q0, q1; };
    std::map<int, std::map<long long, Hit>> tmap;
    auto sub = [&](int s) -> std::map<long long, Hit>& {
        auto it = tmap.find(s); if (it != tmap.end()) return it->second;
        auto& m = tmap[s];
        TFile f(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f.IsZombie()) return m;
        TTree* t = (TTree*)f.Get("T_Event"); Double_t tu; Int_t ev; Float_t q0, q1;
        t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("evt_id", &ev); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); m[std::llround(tu * 100)] = {ev, q0, q1}; }
        return m;
    };
    auto find = [&](int s0, double t, int& s, Hit& h) { for (int d = 0; d <= 1; d++) { auto& m = sub(s0 + d); auto it = m.find(std::llround(t * 100)); if (it != m.end()) { s = s0 + d; h = it->second; return true; } } return false; };
    TFile fo(out, "RECREATE"); TTree* to = new TTree("T_PairsMethods", "nGd pairs: PSD discriminants of prompt [0] and delayed [1]");
    Int_t o_run = run, o_acci, o_ok[2]; Double_t o_dt, o_t1, o_t2; Float_t o_E[2], o_A[2], o_v[NV][3][2];
    to->Branch("run", &o_run); to->Branch("acci", &o_acci); to->Branch("dt", &o_dt); to->Branch("t1", &o_t1); to->Branch("t2", &o_t2);
    to->Branch("E", o_E, "E[2]/F"); to->Branch("A", o_A, "A[2]/F"); to->Branch("ok", o_ok, "ok[2]/I");
    const char* cs[3] = {"A", "B", "AB"};
    for (int m = 0; m < NV; m++) for (int c = 0; c < 3; c++) { TString nm = TString(kKey[m]) + "_" + cs[c]; to->Branch(nm, o_v[m][c], nm + "[2]/F"); }
    TFile fs(Form("%sStep3/step4_Run%s_%s.root", SAMPLE_DIR, rs, ch));
    int curS = -1; TFile* fr = nullptr; TTree* tr = nullptr; std::vector<unsigned short>* w[2] = {nullptr, nullptr};
    auto raw = [&](int s, int ev) { if (s != curS) { delete fr; curS = s; fr = TFile::Open(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); tr = (TTree*)fr->Get("Event");
            tr->SetBranchStatus("*", 0); tr->SetBranchStatus("F_Waveform_0", 1); tr->SetBranchStatus("F_Waveform_1", 1);
            tr->SetBranchAddress("F_Waveform_0", &w[0]); tr->SetBranchAddress("F_Waveform_1", &w[1]); }
        tr->GetEntry(ev); };
    for (int ac = 0; ac < 2; ac++) {
        TTree* tp = (TTree*)fs.Get(ac ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; tp->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < tp->GetEntries(); i += k) {
            tp->GetEntry(i);
            o_acci = ac; o_dt = ac ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
            if (presel && (NpeToMeV(p._s1_energy) < 1.2 || NpeToMeV(p._s1_energy) >= 4)) continue; o_t1 = p._s1_abs_time; o_t2 = p._s2_abs_time;
            o_E[0] = NpeToMeV(p._s1_energy); o_E[1] = NpeToMeV(p._s2_energy);
            double tt[2] = {p._s1_abs_time, p._s2_abs_time};
            for (int j = 0; j < 2; j++) {
                o_ok[j] = 0; o_A[j] = -9; for (int m = 0; m < NV; m++) for (int c = 0; c < 3; c++) o_v[m][c][j] = -9;
                int s; Hit h; if (!find(p._s1_subrun, tt[j], s, h)) continue;
                o_A[j] = (h.q1 - h.q0) / (h.q0 + h.q1);
                if (presel && std::fabs(o_A[0]) >= 0.2) break;
                raw(s, h.ev); float a[3][NS]; double q[2], th[3];
                if (!Shape3(w, a, q, th)) continue;
                float v[NV]; double qa[3] = {q[0], q[1], q[0] + q[1]};
                for (int c = 0; c < 3; c++) { Vars(a[c], gw[c], lr[c], qa[c], th[c], v); for (int m = 0; m < NV; m++) o_v[m][c][j] = v[m]; }
                for (int m = 20; m < 22; m++) o_v[m][2][j] = o_v[m][0][j] + o_v[m][1][j];
                o_ok[j] = 1;
            }
            if (presel && std::fabs(o_A[0]) >= 0.2) continue;
            to->Fill();
            if (tmap.size() > 4) tmap.clear();
        }
    }
    delete fr; fo.cd(); to->Write();
    TParameter<int>("k_stride", k).Write(); TParameter<int>("presel_prompt_1p2_4MeV_absA_0p2", presel).Write(); fo.Close();
}

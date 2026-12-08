#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <deque>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PSD alignment check: Step1 CFD/threshold offset (pkOff) vs raw-waveform CFD with sub-sample interpolation.
// gamma-like: IBD-run singles 1.5-3 MeV, |A| < 0.2; neutron-like: Cf prompt 1.5-3 MeV, |A| < 0.2, delayed 6-10 MeV at 2-30 us.
struct Ev { int sub, evt; double q0, q1, tA0, tA1, pk0, pk1; };

static void Pick(int run, int s0, int ns, bool pairs, std::vector<Ev>& out) {
    for (int s = s0; s < s0 + ns; s++) {
        TFile f(Form("%sStep2/parts/step2_Run%06d_sub%05d.root", SAMPLE_DIR, run, s)); if (f.IsZombie()) continue;
        TTree* t = (TTree*)f.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1, a0, a1, p0, p1;
        t->SetBranchAddress("evt_id", &ev); t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("dt_mu", &dm);
        t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("qtA0", &a0); t->SetBranchAddress("qtA1", &a1);
        t->SetBranchAddress("pkOff0", &p0); t->SetBranchAddress("pkOff1", &p1);
        std::deque<std::pair<double, Ev>> pend;
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); if (dm >= 0 && dm < MUON_VETO_US) continue;
            if (q0 <= 5 || q1 <= 5) continue;
            double E = NpeToMeV(q0 + q1), A = (q1 - q0) / (q0 + q1);
            Ev e{s, ev, q0, q1, a0, a1, p0, p1};
            bool pr = E >= 1.5 && E < 3 && std::fabs(A) < 0.2;
            if (!pairs) { if (pr) out.push_back(e); continue; }
            while (!pend.empty() && tu - pend.front().first > 30) pend.pop_front();
            if (E >= 6 && E < 10) for (auto it = pend.begin(); it != pend.end(); ++it) if (tu - it->first >= 2) { out.push_back(it->second); pend.erase(it); break; }
            if (pr) pend.push_back({tu, e});
        }
    }
}

// raw tail fraction with CFD 50 % interpolated between samples; start/end in ns after CFD; total from CFD - 20 ns
static bool RawTail(const std::vector<unsigned short>& v, bool interp, double st, double en, double& tf, double& cfd, int& im) {
    int n = v.size(); double ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
    im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k;
    if (v[im] >= 4095) return false;
    double half = 0.5 * (v[im] - ped); int c = im; while (c > 0 && v[c - 1] - ped >= half) c--;
    cfd = c; if (interp && c > 0) { double y0 = v[c - 1] - ped, y1 = v[c] - ped; if (y1 > y0) cfd = (c - 1) + (half - y0) / (y1 - y0); }
    auto cum = [&](double x) {   // integral of (v - ped) from sample 0 to x (linear in the last sample)
        if (x <= 0) return 0.0; int k = std::min(n - 1, (int)x); double s = 0; for (int j = 0; j < k; j++) s += v[j] - ped; return s + (x - k) * (v[k] - ped); };
    double x0 = cfd - 10, xa = cfd + st / 2, xe = std::min((double)n - 1, cfd + en / 2);
    if (x0 < 0) return false;
    double all = cum(xe) - cum(x0), tl = cum(xe) - cum(xa); if (all <= 0) return false;
    tf = tl / all; return true;
}

static double FOM(const std::vector<double>& g, const std::vector<double>& n) {
    auto fit = [](const std::vector<double>& x, double& mu, double& fw) {
        TH1D h("h", "", 400, -0.5, 1.5); for (double v : x) h.Fill(v);
        double m = h.GetBinCenter(h.GetMaximumBin()), r = h.GetRMS();
        TF1 f("f", "gaus", m - 1.5 * r, m + 1.5 * r); f.SetParameters(h.GetMaximum(), m, r); h.Fit(&f, "QRN0");
        mu = f.GetParameter(1); fw = 2.355 * std::fabs(f.GetParameter(2)); };
    if (g.size() < 50 || n.size() < 50) return -1;
    double a, fa, b, fb; fit(g, a, fa); fit(n, b, fb); return std::fabs(b - a) / (fa + fb);
}

void PSDAlign(int gRun = 4331, int nRun = 4234, int nsub = 20) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    std::vector<Ev> G, N; Pick(gRun, 10, nsub, false, G); Pick(nRun, 0, nsub, true, N);
    printf("gamma-like %zu (run %d), neutron-like %zu (run %d)\n", G.size(), gRun, N.size(), nRun);
    // per event: raw CFD (integer / interpolated), raw max index, Step1 pkOff, tail fractions
    struct R { double tfS[2], tfI[2], tfN[2], pk[2], dCfd[2], imOff[2]; bool ok; };
    auto raw = [&](int run, std::vector<Ev>& v) {
        std::vector<R> out(v.size()); char rs[16]; sprintf(rs, "%06d", run); int cur = -1; TFile* f = nullptr; TTree* t = nullptr;
        std::vector<unsigned short>* w[2] = {nullptr, nullptr};
        for (size_t i = 0; i < v.size(); i++) {
            if (v[i].sub != cur) { delete f; cur = v[i].sub; f = TFile::Open(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, cur));
                t = (TTree*)f->Get("Event"); t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1);
                t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]); }
            t->GetEntry(v[i].evt); R& r = out[i]; r.ok = true;
            double qt[2] = {v[i].tA0, v[i].tA1}, q[2] = {v[i].q0, v[i].q1}, pko[2] = {v[i].pk0, v[i].pk1};
            for (int c = 0; c < 2; c++) {
                double cfdI, cfdN; int im;
                bool a = RawTail(*w[c], true, 40, 480, r.tfI[c], cfdI, im), b = RawTail(*w[c], false, 40, 480, r.tfN[c], cfdN, im);
                r.ok = r.ok && a && b; r.tfS[c] = qt[c] / q[c]; r.pk[c] = pko[c]; r.dCfd[c] = 2 * (cfdI - cfdN); r.imOff[c] = 2 * (im - cfdI);
            }
        }
        delete f; return out;
    };
    auto RG = raw(gRun, G), RN = raw(nRun, N);
    // pkOff classes of the gamma-like sample
    TH1D* hp[2]; for (int c = 0; c < 2; c++) hp[c] = new TH1D(Form("hp%d", c), ";Step1 pkOff = CFD index #minus threshold index [samples];Events / sample", 120, -60, 60);
    for (size_t i = 0; i < G.size(); i++) for (int c = 0; c < 2; c++) hp[c]->Fill(RG[i].pk[c]);
    for (int c = 0; c < 2; c++) { double q[3] = {0.1, 0.5, 0.9}, x[3]; hp[c]->GetQuantiles(3, x, q);
        printf("PMT %s pkOff (samples): q10 %.1f median %.1f q90 %.1f; fraction < 0: %.3f; 0-5: %.3f; 5-40: %.3f; > 40: %.3f\n", c ? "B" : "A", x[0], x[1], x[2],
            hp[c]->Integral(1, 60) / hp[c]->Integral(), hp[c]->Integral(61, 65) / hp[c]->Integral(), hp[c]->Integral(66, 100) / hp[c]->Integral(), hp[c]->Integral(101, 120) / hp[c]->Integral()); }
    // FOM: Step2 tail (as stored), Step2 excluding pkOff < 0, raw integer CFD, raw interpolated CFD
    for (int c = 0; c < 2; c++) {
        std::vector<double> gS, nS, gX, nX, gN, nN, gI, nI;
        for (size_t i = 0; i < G.size(); i++) { gS.push_back(RG[i].tfS[c]); if (RG[i].pk[c] >= 0) gX.push_back(RG[i].tfS[c]); if (RG[i].ok) { gN.push_back(RG[i].tfN[c]); gI.push_back(RG[i].tfI[c]); } }
        for (size_t i = 0; i < N.size(); i++) { nS.push_back(RN[i].tfS[c]); if (RN[i].pk[c] >= 0) nX.push_back(RN[i].tfS[c]); if (RN[i].ok) { nN.push_back(RN[i].tfN[c]); nI.push_back(RN[i].tfI[c]); } }
        printf("PMT %s FOM (tail 40-480 ns): Step2 %.3f | Step2, pkOff >= 0 %.3f | raw CFD integer %.3f | raw CFD interpolated %.3f\n", c ? "B" : "A", FOM(gS, nS), FOM(gX, nX), FOM(gN, nN), FOM(gI, nI));
        TH1D d("d", "", 200, -3, 3), m("m", "", 400, -100, 300); for (auto& r : RG) if (r.ok) { d.Fill(r.dCfd[c]); m.Fill(r.imOff[c]); }
        printf("   interpolated - integer CFD: mean %.2f ns, rms %.2f ns; raw max index - CFD: median ", d.GetMean(), d.GetRMS());
        double q = 0.5, x; m.GetQuantiles(1, &x, &q); printf("%.1f ns\n", x);
    }
    // what the pkOff < 0 events look like: Step2 tail fraction distribution split by pkOff class (PMT A, gamma-like)
    TH1D* ht[3]; const char* lab[3] = {"pkOff < 0", "0 #leq pkOff < 10", "pkOff #geq 10"};
    for (int k = 0; k < 3; k++) ht[k] = new TH1D(Form("ht%d", k), ";Step2 tail fraction, PMT A;Normalized / 0.01", 100, 0, 1);
    for (size_t i = 0; i < G.size(); i++) { double p = RG[i].pk[0]; int k = p < 0 ? 0 : p < 10 ? 1 : 2; ht[k]->Fill(RG[i].tfS[0]); }
    for (int k = 0; k < 3; k++) printf("PMT A gamma-like, %s: %.0f events, tail fraction mean %.3f rms %.3f\n", lab[k], ht[k]->GetEntries(), ht[k]->GetMean(), ht[k]->GetRMS());

    TCanvas* cv = new TCanvas("cA", "", 1400, 700); cv->Divide(2, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); h->GetXaxis()->SetNdivisions(505); };
    cv->cd(1); pad(); gPad->SetLogy();
    hp[0]->SetTitle(";Step1 pkOff = CFD index − threshold index [samples];Events / sample"); ax(hp[0]);
    hp[0]->SetLineColor(kBlack); hp[1]->SetLineColor(kAzure + 2); for (int c = 0; c < 2; c++) hp[c]->SetLineWidth(2);
    hp[0]->SetMaximum(std::max(hp[0]->GetMaximum(), hp[1]->GetMaximum()) * 30); hp[0]->SetMinimum(0.5); hp[0]->Draw("HIST E"); hp[1]->Draw("HIST E same");
    TLegend* l1 = new TLegend(0.18, 0.80, 0.70, 0.93); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.040);
    l1->AddEntry(hp[0], Form("PMT A, IBD %d, 1.5-3 MeV", gRun), "l"); l1->AddEntry(hp[1], "PMT B", "l"); l1->Draw(); gPad->RedrawAxis();
    cv->cd(2); pad();
    int col[3] = {kRed + 1, kGreen + 2, kBlack}; double ym = 0;
    const char* labU[3] = {"pkOff < 0", "0 ≤ pkOff < 10", "pkOff ≥ 10"};
    for (int k = 0; k < 3; k++) { if (ht[k]->Integral() > 0) ht[k]->Scale(1. / ht[k]->Integral()); ym = std::max(ym, ht[k]->GetMaximum()); }
    ax(ht[0]); ht[0]->SetMaximum(ym * 1.5); ht[0]->SetMinimum(0);
    TLegend* l2 = new TLegend(0.18, 0.78, 0.70, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.040);
    for (int k = 0; k < 3; k++) { ht[k]->SetLineColor(col[k]); ht[k]->SetMarkerColor(col[k]); ht[k]->SetLineWidth(2); ht[k]->Draw(k ? "HIST E same" : "HIST E");
        l2->AddEntry(ht[k], Form("%s (%.0f%%)", labU[k], 100 * ht[k]->GetEntries() / G.size()), "l"); }
    l2->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/PSD_Alignment.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PSD_Alignment.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

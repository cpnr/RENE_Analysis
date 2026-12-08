#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <fstream>
#include <vector>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PMT A / B pulse shape per run from raw waveforms (first subrun, gamma-like singles 1.5-3 MeV, |A| < 0.2, isolated, <= nMax pulses):
// per run the mean CFD-50% minus threshold-crossing time, the early-pickup / main-peak amplitude ratio of PMT A, and the mean
// CFD-aligned normalised pulse. PMTAShapeRunsScan(list) -> results/misc/pmt_shape/shape_runs.root; PMTAShapeRunsDraw() -> results/ibd_background/PMTAShape_Runs.pdf
static const char* SH_DIR = "results/misc/pmt_shape/";
static const double THR = 80;
static const int PRE = 30, POST = 120;   // samples about the CFD point kept in the mean pulse (-60 .. +240 ns)

static bool Ana(const std::vector<unsigned short>& v, double& ped, double& amp, double& thr, double& cfd, double& pick) {
    int n = v.size(); ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k; amp = v[im] - ped; if (amp <= THR || v[im] >= 4095) return false;
    int c = -1; for (int i = 0; i < n; i++) { if (v[i] - ped <= THR) continue; if (im >= i - 10 && im < i + 240) { c = i; break; } while (i < n && v[i] - ped > THR) i++; }
    if (c < 0) return false; thr = c; double half = 0.5 * amp; cfd = im;
    for (int k = im; k > c - 10 && k > 0; k--) { double y1 = v[k] - ped, y0 = v[k - 1] - ped; if (y0 < half && y1 >= half) { cfd = (y1 > y0) ? (k - 1) + (half - y0) / (y1 - y0) : k; break; } }
    // early pickup: highest sample in the first 12 samples after the threshold crossing, if a dip follows before the main peak
    double pk1 = 0; for (int k = c; k < std::min(n, c + 12); k++) pk1 = std::max(pk1, v[k] - ped); pick = (im > c + 12) ? pk1 / amp : 0;
    return true;
}

void PMTAShapeRunsScan(const char* runlist = "results/misc/AllRuns75_runlist.txt", int nMax = 600) {
    SetChannel(CH_NGD); gSystem->mkdir(SH_DIR, true);
    std::vector<int> runs = {4221, 4230, 4234}; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    TFile fo(Form("%sshape_runs.root", SH_DIR), "RECREATE"); TTree* T = new TTree("T", "per-run pulse shape"); int run, nP; double dA, dB, sdA, sdB, pick, spick, gA, gB;
    T->Branch("run", &run); T->Branch("n", &nP); T->Branch("dA", &dA); T->Branch("dB", &dB); T->Branch("sdA", &sdA); T->Branch("sdB", &sdB); T->Branch("pick", &pick); T->Branch("spick", &spick); T->Branch("gA", &gA); T->Branch("gB", &gB);
    for (int r : runs) { run = r; char rs[16]; sprintf(rs, "%06d", r);
        TFile f2(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, 0)); if (f2.IsZombie()) { printf("%d: no step2\n", r); continue; }
        TTree* t2 = (TTree*)f2.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1;
        t2->SetBranchAddress("evt_id", &ev); t2->SetBranchAddress("t_us", &tu); t2->SetBranchAddress("dt_mu", &dm); t2->SetBranchAddress("q0", &q0); t2->SetBranchAddress("q1", &q1);
        Long64_t N = t2->GetEntries(); std::vector<double> tall(N); for (Long64_t i = 0; i < N; i++) { t2->GetEntry(i); tall[i] = tu; }
        std::vector<int> pick_ev; std::vector<double> qs0, qs1;
        for (Long64_t i = 0; i < N && (int)pick_ev.size() < nMax; i++) { t2->GetEntry(i); if (dm >= 0 && dm < MUON_VETO_US) continue; double a = std::max(0.f, q0), b = std::max(0.f, q1); if (a + b <= 10) continue;
            double E = NpeToMeV(a + b), A = (b - a) / (a + b); if (E < 1.5 || E >= 3 || std::fabs(A) >= 0.2) continue;
            if ((i > 0 && tu - tall[i - 1] < 100) || (i + 1 < N && tall[i + 1] - tu < 100)) continue; pick_ev.push_back(ev); qs0.push_back(a); qs1.push_back(b); }
        TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, 0)); if (fr.IsZombie()) { printf("%d: no raw\n", r); continue; }
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* wv[2] = {nullptr, nullptr};
        t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1); t->SetBranchAddress("F_Waveform_0", &wv[0]); t->SetBranchAddress("F_Waveform_1", &wv[1]);
        TH1D* m[2]; for (int c = 0; c < 2; c++) { m[c] = new TH1D(Form("m%d_%d", c, r), ";Time after the CFD-50% point [ns];Fraction of charge / 2 ns", PRE + POST, -2 * PRE, 2 * POST); m[c]->Sumw2(); }
        double s1[2] = {0, 0}, s2[2] = {0, 0}, sp = 0, sp2 = 0, sg[2] = {0, 0}; nP = 0;
        for (size_t j = 0; j < pick_ev.size(); j++) { t->GetEntry(pick_ev[j]); double ped[2], amp[2], thr[2], cfd[2], pk[2]; bool ok = true;
            for (int c = 0; c < 2; c++) ok &= Ana(*wv[c], ped[c], amp[c], thr[c], cfd[c], pk[c]); if (!ok) continue; nP++;
            for (int c = 0; c < 2; c++) { double d = 2 * (cfd[c] - thr[c]); s1[c] += d; s2[c] += d * d; sg[c] += (c ? qs1[j] : qs0[j]);
                const std::vector<unsigned short>& v = *wv[c]; int th = (int)thr[c]; double Q = 0; for (int k = std::max(0, th - 10); k < std::min((int)v.size(), th + 240); k++) Q += v[k] - ped[c];
                for (int b = 0; b < PRE + POST; b++) { double x = cfd[c] - PRE + b; int i = (int)x; double f = x - i; if (i < 0 || i + 1 >= (int)v.size()) continue; m[c]->AddBinContent(b + 1, ((1 - f) * (v[i] - ped[c]) + f * (v[i + 1] - ped[c])) / Q); } }
            sp += pk[0]; sp2 += pk[0] * pk[0]; }
        if (nP < 20) { printf("%d: only %d pulses\n", r, nP); continue; }
        dA = s1[0] / nP; dB = s1[1] / nP; sdA = std::sqrt(std::max(0., s2[0] / nP - dA * dA)); sdB = std::sqrt(std::max(0., s2[1] / nP - dB * dB)); pick = sp / nP; spick = std::sqrt(std::max(0., sp2 / nP - pick * pick)); gA = sg[0] / nP; gB = sg[1] / nP;
        for (int c = 0; c < 2; c++) { m[c]->Scale(1. / nP); for (int b = 1; b <= PRE + POST; b++) m[c]->SetBinError(b, 0); fo.cd(); m[c]->Write(); }
        T->Fill(); printf("%d: %d pulses, CFD-thr A %.1f +- %.1f, B %.1f +- %.1f ns, pickup/main A %.2f, <q> A %.0f B %.0f\n", r, nP, dA, sdA, dB, sdB, pick, gA, gB); }
    fo.cd(); T->Write(); fo.Close();
}

void PMTAShapeRunsDraw() {
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    TFile f(Form("%sshape_runs.root", SH_DIR)); TTree* T = (TTree*)f.Get("T"); int run, nP; double dA, dB, sdA, sdB, pick, spick, gA, gB;
    T->SetBranchAddress("run", &run); T->SetBranchAddress("n", &nP); T->SetBranchAddress("dA", &dA); T->SetBranchAddress("dB", &dB); T->SetBranchAddress("sdA", &sdA); T->SetBranchAddress("sdB", &sdB); T->SetBranchAddress("pick", &pick); T->SetBranchAddress("spick", &spick); T->SetBranchAddress("gA", &gA); T->SetBranchAddress("gB", &gB);
    TGraphErrors *gdA = new TGraphErrors(), *gdB = new TGraphErrors(), *gp = new TGraphErrors(), *gr = new TGraphErrors(); std::vector<int> runs;
    for (Long64_t i = 0; i < T->GetEntries(); i++) { T->GetEntry(i); runs.push_back(run); int k = gdA->GetN(); double x = run < 4237 ? 4236 - 3 * (4234 - run) / 2.0 : run;   // source runs squeezed left of the IBD runs
        gdA->SetPoint(k, x, dA); gdA->SetPointError(k, 0, sdA); gdB->SetPoint(k, x, dB); gdB->SetPointError(k, 0, sdB); gp->SetPoint(k, x, pick); gp->SetPointError(k, 0, spick); gr->SetPoint(k, x, gB / gA); }
    TCanvas* cv = new TCanvas("cSR", "", 2100, 1400); cv->Divide(2, 2, 0.003, 0.003);
    auto frame = [&](int ip, const char* ttl, double lo, double hi) { cv->cd(ip); gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09);
        TH1D* fr = new TH1D(Form("fr%d", ip), ttl, 1, 4212, 4375); fr->SetMinimum(lo); fr->SetMaximum(hi); fr->GetXaxis()->SetTitleSize(0.05); fr->GetYaxis()->SetTitleSize(0.05); fr->GetXaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetLabelSize(0.045); fr->GetYaxis()->SetTitleOffset(1.0); fr->Draw();
        TLine* l = new TLine(4236, lo, 4236, hi); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); return fr; };
    frame(1, "CFD-50 % point #minus threshold crossing;Run  (left of the line: 4221 AmBe, 4230 Cf, 4234 Cf);t_{CFD} #minus t_{thr} [ns]", -5, 80);
    gdA->SetMarkerStyle(20); gdA->SetMarkerColor(kAzure + 2); gdA->SetLineColor(kAzure + 2); gdA->Draw("P SAME"); gdB->SetMarkerStyle(21); gdB->SetMarkerColor(kRed + 1); gdB->SetLineColor(kRed + 1); gdB->Draw("P SAME");
    { TLegend* lg = new TLegend(0.14, 0.72, 0.60, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042); lg->AddEntry(gdA, "PMT A (mean #pm rms per run)", "p"); lg->AddEntry(gdB, "PMT B", "p"); lg->Draw(); }
    frame(2, "PMT A early pickup / main peak amplitude;Run;pickup / main", 0, 1.0); gp->SetMarkerStyle(20); gp->SetMarkerColor(kAzure + 2); gp->SetLineColor(kAzure + 2); gp->Draw("P SAME");
    frame(3, "Mean charge ratio Q_{B} / Q_{A} of the selected singles;Run;Q_{B} / Q_{A}", 0.6, 1.6); gr->SetMarkerStyle(20); gr->SetMarkerColor(kBlack); gr->Draw("P SAME");
    // mean PMT A pulses of a few runs
    cv->cd(4); gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.09); gPad->SetLogy();
    int sel[6] = {4230, 4237, 4290, 4331, 4363, 4369}; int cols[6] = {kBlack, kAzure + 2, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 1}; TLegend* lg = new TLegend(0.55, 0.60, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04); bool first = true;
    for (int i = 0; i < 6; i++) { TH1D* h = (TH1D*)f.Get(Form("m0_%d", sel[i])); if (!h) continue; h->SetLineColor(cols[i]); h->SetLineWidth(2); h->SetTitle("Mean PMT A pulse, CFD-aligned, charge-normalised;Time after the CFD-50% point [ns];Fraction of charge / 2 ns");
        if (first) { h->SetMinimum(2e-4); h->SetMaximum(0.3); h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.0); h->Draw("HIST"); first = false; } else h->Draw("HIST SAME");
        lg->AddEntry(h, Form("run %d%s", sel[i], sel[i] == 4230 ? " (Cf, before the HV cycle)" : ""), "l"); }
    lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/PMTAShape_Runs.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PMTAShape_Runs.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/PMTAShape_Runs.pdf (%zu runs)\n", runs.size());
}

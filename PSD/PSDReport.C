#include "TFile.h"
#include <fstream>
#include "TTree.h"
#include "TH1D.h"
#include "TLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PSD report figures from raw waveforms (gamma-like singles 1.5-3 MeV, |A| < 0.2, isolated 100 us, outside the muon veto):
//  PSDReport_Examples_<run>.pdf : 4 typical pulses per PMT with the F_THR crossing and the CFD-50 % point
//  PSDReport_Average_<run>.pdf  : average pulse (ADC above pedestal) aligned at the F_THR crossing vs at the CFD point, per PMT
// and prints the waveform-class fractions per PMT: single pulse (CFD - thr < 15 ns), early pickup + main pulse
// (CFD - thr 40-75 ns, pickup >= 30 % of the main peak), other.
static const double THRR = 80;   // F_THR, ADC above pedestal

struct Pulse { std::vector<unsigned short> v; double ped, amp, thr, cfd, pk, pick; };
static bool AnaR(const std::vector<unsigned short>& v, Pulse& p) {
    int n = v.size(); p.v = v; p.ped = 0; for (int k = 0; k < 100; k++) p.ped += v[k]; p.ped /= 100;
    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k; p.amp = v[im] - p.ped; if (p.amp <= THRR || v[im] >= 4095) return false;
    int c = -1; for (int i = 0; i < n; i++) { if (v[i] - p.ped <= THRR) continue; if (im >= i - 10 && im < i + 240) { c = i; break; } while (i < n && v[i] - p.ped > THRR) i++; }
    if (c < 0) return false; p.thr = c; p.pk = im; double half = 0.5 * p.amp; p.cfd = im;
    for (int k = im; k > c - 10 && k > 0; k--) { double y1 = v[k] - p.ped, y0 = v[k - 1] - p.ped; if (y0 < half && y1 >= half) { p.cfd = (y1 > y0) ? (k - 1) + (half - y0) / (y1 - y0) : k; break; } }
    double pk1 = 0; for (int k = c; k < std::min(n, c + 12); k++) pk1 = std::max(pk1, v[k] - p.ped); p.pick = (im > c + 12) ? pk1 / p.amp : 0;
    return true;
}
static int Cls(const Pulse& p) { double d = 2 * (p.cfd - p.thr); if (d < 15) return 0; if (d >= 40 && d <= 75 && p.pick >= 0.3) return 1; return 2; }   // 0 single, 1 pickup+main, 2 other

static void DrawReport(std::vector<std::pair<Pulse, Pulse>>& all, int run);
void PSDReport(int run = 4364, int nsub = 3) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    char rs[16]; sprintf(rs, "%06d", run); std::vector<std::pair<Pulse, Pulse>> all;
    for (int s = 0; s < nsub; s++) {
        TFile f2(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f2.IsZombie()) continue;
        TTree* t2 = (TTree*)f2.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1;
        t2->SetBranchAddress("evt_id", &ev); t2->SetBranchAddress("t_us", &tu); t2->SetBranchAddress("dt_mu", &dm); t2->SetBranchAddress("q0", &q0); t2->SetBranchAddress("q1", &q1);
        Long64_t N = t2->GetEntries(); std::vector<double> ta(N); for (Long64_t i = 0; i < N; i++) { t2->GetEntry(i); ta[i] = tu; }
        std::vector<int> pick;
        for (Long64_t i = 0; i < N; i++) { t2->GetEntry(i); if (dm >= 0 && dm < MUON_VETO_US) continue; double a = std::max(0.f, q0), b = std::max(0.f, q1); if (a + b <= 10) continue;
            double E = NpeToMeV(a + b), A = (b - a) / (a + b); if (E < 1.5 || E >= 3 || std::fabs(A) >= 0.2) continue;
            if ((i > 0 && tu - ta[i - 1] < 100) || (i + 1 < N && ta[i + 1] - tu < 100)) continue; pick.push_back(ev); }
        TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (fr.IsZombie()) continue;
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* w[2] = {nullptr, nullptr};
        t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1); t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]);
        for (int e : pick) { t->GetEntry(e); Pulse a, b; if (AnaR(*w[0], a) && AnaR(*w[1], b)) all.push_back({a, b}); }
    }
    DrawReport(all, run);
}

// raw-only selection (no Step2): FADC-only triggers, no saturation, 150 us after any VETO/saturated trigger, 1.5-3 MeV, |A| < 0.2, isolated 100 us
static void SelectRaw(int run, int nsub, const char* rawDir, std::vector<std::pair<Pulse, Pulse>>& all) {
    char rs[16]; sprintf(rs, "%06d", run); double lastMu = -1e18;
    for (int s = 0; s < nsub; s++) {
        TFile fr(Form("%s%s/PRD/PRD_%s.%05d.root", rawDir, rs, rs, s)); if (fr.IsZombie()) continue;
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* w[2] = {nullptr, nullptr}; Int_t et; Double_t tt;
        t->SetBranchStatus("*", 0); for (auto b : {"F_Waveform_0", "F_Waveform_1", "EventType", "TCBTRGTime"}) t->SetBranchStatus(b, 1);
        t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]); t->SetBranchAddress("EventType", &et); t->SetBranchAddress("TCBTRGTime", &tt);
        Long64_t N = t->GetEntries(); std::vector<double> tf; std::vector<int> ty; tf.reserve(N); ty.reserve(N);
        t->SetBranchStatus("F_Waveform_*", 0); for (Long64_t i = 0; i < N; i++) { t->GetEntry(i); tf.push_back(tt * 1e-3); ty.push_back(et); } t->SetBranchStatus("F_Waveform_*", 1);   // TCBTRGTime in ns -> us
        for (Long64_t i = 0; i < N; i++) {
            if (ty[i] != 1) { lastMu = tf[i]; continue; }   // SADC-involved trigger: treat as muon candidate
            t->GetEntry(i); bool sat = false; for (int c = 0; c < 2; c++) for (auto v : *w[c]) if (v >= 4095) sat = true; if (sat) { lastMu = tf[i]; continue; }
            if (tf[i] - lastMu < MUON_VETO_US) continue;
            if ((i > 0 && tf[i] - tf[i - 1] < 100) || (i + 1 < N && tf[i + 1] - tf[i] < 100)) continue;
            Pulse a, b; if (!AnaR(*w[0], a) || !AnaR(*w[1], b)) continue;
            auto q = [](const Pulse& p) { int c = (int)p.thr; double x = 0; for (int k = std::max(0, c - 10); k < std::min((int)p.v.size(), c + 240); k++) x += p.v[k] - p.ped; return x / 45.87; };
            double qa = q(a), qb = q(b); if (qa <= 0 || qb <= 0) continue; double E = NpeToMeV(qa + qb), A = (qb - qa) / (qa + qb);
            if (E < 1.5 || E >= 3 || std::fabs(A) >= 0.2) continue; all.push_back({a, b}); }
    }
}
void PSDReportRaw(int run = 4379, int nsub = 20, const char* rawDir = RAW_DIR) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    std::vector<std::pair<Pulse, Pulse>> all; SelectRaw(run, nsub, rawDir, all); DrawReport(all, run);
}
// per-run class fractions and CFD - F_THR over a run list -> results/misc/pmt_shape/psd_report_scan.csv
void PSDReportScan(const char* runlist = "results/misc/AllRuns75_runlist.txt", int nsub = 5, const char* rawDir = RAW_DIR) {
    SetChannel(CH_NGD); std::vector<int> runs; { std::ifstream in(runlist); int r; while (in >> r) runs.push_back(r); }
    FILE* fo = fopen("results/misc/pmt_shape/psd_report_scan.csv", "w"); fprintf(fo, "run,pulses,A_single,A_pickup,A_other,A_dt_mean,A_dt_rms,A_pick_mean,B_single,B_pickup,B_other,B_dt_mean,B_dt_rms\n");
    for (int run : runs) { std::vector<std::pair<Pulse, Pulse>> all; SelectRaw(run, nsub, rawDir, all); if (all.empty()) { printf("run %d: no pulses\n", run); continue; }
        fprintf(fo, "%d,%zu", run, all.size()); printf("run %d: %zu", run, all.size());
        for (int c = 0; c < 2; c++) { long n[3] = {0, 0, 0}; double s1 = 0, s2 = 0, sp = 0; for (auto& pr : all) { const Pulse& p = c ? pr.second : pr.first; n[Cls(p)]++; double d = 2 * (p.cfd - p.thr); s1 += d; s2 += d * d; sp += p.pick; }
            double m = s1 / all.size(), r = std::sqrt(std::max(0., s2 / all.size() - m * m)); fprintf(fo, ",%.4f,%.4f,%.4f,%.2f,%.2f", 1. * n[0] / all.size(), 1. * n[1] / all.size(), 1. * n[2] / all.size(), m, r); if (c == 0) fprintf(fo, ",%.3f", sp / all.size());
            printf("  %s single %.2f%% pickup %.2f%% other %.2f%% dt %.1f", c ? "B" : "A", 100. * n[0] / all.size(), 100. * n[1] / all.size(), 100. * n[2] / all.size(), m); }
        fprintf(fo, "\n"); printf("\n"); fflush(fo); fflush(stdout); }
    fclose(fo);
}

static void DrawReport(std::vector<std::pair<Pulse, Pulse>>& all, int run) {
    // class fractions
    long n[2][3] = {{0}}; for (auto& pr : all) { n[0][Cls(pr.first)]++; n[1][Cls(pr.second)]++; }
    const char* pn[2] = {"PMT A", "PMT B"};
    printf("run %d: %zu pulses (both PMTs analysed)\n", run, all.size());
    for (int c = 0; c < 2; c++) { double s1 = 0, s2 = 0; for (auto& pr : all) { const Pulse& p = c ? pr.second : pr.first; double d = 2 * (p.cfd - p.thr); s1 += d; s2 += d * d; }
        double m = s1 / all.size(); printf("%s: CFD - F_THR = %.1f ns (rms %.1f ns)\n", pn[c], m, std::sqrt(s2 / all.size() - m * m)); }
    for (int c = 0; c < 2; c++) printf("%s: single pulse %ld (%.2f %%), early pickup + main %ld (%.2f %%), other %ld (%.2f %%)\n", pn[c], n[c][0], 100. * n[c][0] / all.size(), n[c][1], 100. * n[c][1] / all.size(), n[c][2], 100. * n[c][2] / all.size());
    TString dir = TString(gSystem->TempDirectory()) + "/pr"; gSystem->mkdir(dir, true);
    auto save = [&](TCanvas* cv, TString out) { TString svg = dir + "/x.svg"; cv->Print(svg, "svg");
        gSystem->Exec("sed -i -e 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' -e 's/\\&#8722;/\\&#8211;/g' " + svg + " && rsvg-convert -f pdf -o " + out + " " + svg + " && rm -f " + svg); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.06); h->GetYaxis()->SetTitleSize(0.06); h->GetXaxis()->SetLabelSize(0.05); h->GetYaxis()->SetLabelSize(0.05); h->GetYaxis()->SetTitleOffset(1.3); h->GetXaxis()->SetTitleOffset(1.05); h->GetXaxis()->SetNdivisions(505); };
    // typical events: the PMT's majority class on both channels, amplitude 500-1500 ADC on PMT B
    std::vector<int> ex; for (size_t i = 0; i < all.size() && ex.size() < 4; i++) { if (Cls(all[i].first) != 1 || Cls(all[i].second) != 0) continue; if (all[i].second.amp < 500 || all[i].second.amp > 1500) continue; ex.push_back(i); }
    TString pdfs;
    for (int c = 1; c >= 0; c--) { TCanvas* cv = new TCanvas(Form("ce%d", c), "", 1400, 1200); cv->Divide(2, 2, 0.004, 0.004);
        for (size_t j = 0; j < ex.size(); j++) { const Pulse& p = c ? all[ex[j]].second : all[ex[j]].first; cv->cd(j + 1);
            gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.08);
            int ns = p.v.size(); TH1D* h = new TH1D(Form("h%d%zu", c, j), Form(";Time [ns];ADC"), ns, 0, 2 * ns); for (int k = 0; k < ns; k++) h->SetBinContent(k + 1, p.v[k] - p.ped);
            double lo = 2 * (p.thr - 40), hi = 2 * (p.thr + 200); h->GetXaxis()->SetRangeUser(lo, hi); h->SetMinimum(-0.08 * p.amp); h->SetMaximum(1.45 * p.amp); h->SetLineColor(kBlack); h->SetLineWidth(2); ax(h); h->Draw("HIST");
            TLine* lh = new TLine(lo, THRR, hi, THRR); lh->SetLineColor(kGray + 2); lh->SetLineStyle(2); lh->SetLineWidth(1); lh->Draw();
            TLine* lt = new TLine(2 * p.thr, -0.08 * p.amp, 2 * p.thr, 1.15 * p.amp); lt->SetLineColor(kRed + 1); lt->SetLineWidth(3); lt->Draw();
            TLine* lc = new TLine(2 * p.cfd, -0.08 * p.amp, 2 * p.cfd, 1.15 * p.amp); lc->SetLineColor(kAzure + 2); lc->SetLineWidth(3); lc->SetLineStyle(2); lc->Draw();
            TLegend* lg = new TLegend(0.60, 0.76, 0.95, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.055); TH1D* d1 = new TH1D(Form("dl1_%d%zu", c, j), "", 1, 0, 1); d1->SetLineColor(kRed + 1); d1->SetLineWidth(3); TH1D* d2 = new TH1D(Form("dl2_%d%zu", c, j), "", 1, 0, 1); d2->SetLineColor(kAzure + 2); d2->SetLineWidth(3); d2->SetLineStyle(2);   // legend markers
            lg->AddEntry(d1, "F_THR", "l"); lg->AddEntry(d2, "CFD", "l"); lg->Draw();
            TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.06); tx.SetTextAlign(11); tx.DrawLatex(0.20, 0.85, pn[c]); gPad->RedrawAxis(); }
        TString o = dir + Form("/ex%d.pdf", c); save(cv, o); pdfs += o + " "; }
    gSystem->Exec("pdfunite " + pdfs + Form("results/ibd_background/PSDReport_Examples_%d.pdf", run));
    // average pulse, aligned at the F_THR crossing and at the CFD point, plotted on the real time axis (shifted to the mean reference time)
    TCanvas* cv = new TCanvas("cav", "", 1600, 700); cv->Divide(2, 1, 0.004, 0.004);
    for (int c = 0; c < 2; c++) { cv->cd(c + 1); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.07);
        double mThr = 0, mCfd = 0; for (auto& pr : all) { const Pulse& p = c ? pr.second : pr.first; mThr += p.thr; mCfd += p.cfd; } mThr /= all.size(); mCfd /= all.size();
        TH1D* hA[2]; for (int m = 0; m < 2; m++) hA[m] = new TH1D(Form("av%d%d", c, m), ";Time [ns];ADC", 125, 2 * mThr - 100, 2 * mThr + 400);   // 4 ns bins
        TH1D* hN[2]; for (int m = 0; m < 2; m++) hN[m] = (TH1D*)hA[m]->Clone(Form("an%d%d", c, m));
        for (auto& pr : all) { const Pulse& p = c ? pr.second : pr.first; for (int m = 0; m < 2; m++) { double sh = m ? (mCfd - p.cfd) : (mThr - p.thr);
                for (size_t k = 0; k < p.v.size(); k++) { double t = 2 * (k + sh); hA[m]->Fill(t, p.v[k] - p.ped); hN[m]->Fill(t); } } }
        for (int m = 0; m < 2; m++) hA[m]->Divide(hN[m]);
        int col[2] = {kRed + 1, kAzure + 2}; double ym = std::max(hA[0]->GetMaximum(), hA[1]->GetMaximum());
        for (int m = 0; m < 2; m++) { hA[m]->SetLineColor(col[m]); hA[m]->SetLineWidth(2); }
        ax(hA[0]); hA[0]->SetMinimum(-0.05 * ym); hA[0]->SetMaximum(1.3 * ym); hA[0]->Draw("HIST"); hA[1]->Draw("HIST SAME");
        TLegend* lg = new TLegend(0.50, 0.74, 0.95, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.05); lg->AddEntry(hA[0], "Aligned at F_THR", "l"); lg->AddEntry(hA[1], "Aligned at CFD", "l"); lg->Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.06); tx.SetTextAlign(11); tx.DrawLatex(0.19, 0.84, pn[c]); gPad->RedrawAxis(); }
    save(cv, Form("results/ibd_background/PSDReport_Average_%d.pdf", run));
    printf("-> results/ibd_background/PSDReport_Examples_%d.pdf, PSDReport_Average_%d.pdf\n", run, run);
}

// Qtail / Q step 1: the charge window Q (F_THR - 20 .. + 480 ns) and the tail window Qtail (CFD + 80 ns .. gate end) on one typical pulse per PMT
void PSDReportQtail(int run = 4379, int nsub = 2, const char* rawDir = RAW_DIR) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    std::vector<std::pair<Pulse, Pulse>> all; SelectRaw(run, nsub, rawDir, all);
    int ex = -1; for (size_t i = 0; i < all.size(); i++) if (Cls(all[i].first) == 1 && Cls(all[i].second) == 0 && all[i].second.amp > 500 && all[i].second.amp < 1500) { ex = i; break; }
    if (ex < 0) { printf("no typical event\n"); return; }
    const char* pn[2] = {"PMT A", "PMT B"};
    TCanvas* cv = new TCanvas("cqt", "", 1600, 700); cv->Divide(2, 1, 0.004, 0.004);
    for (int c = 0; c < 2; c++) { const Pulse& p = c ? all[ex].second : all[ex].first; cv->cd(c + 1);
        gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.07);
        int ns = p.v.size(); TH1D* h = new TH1D(Form("hq%d", c), ";Time [ns];ADC", ns, 0, 2 * ns); for (int k = 0; k < ns; k++) h->SetBinContent(k + 1, p.v[k] - p.ped);
        double q0 = 2 * (p.thr - 10), q1 = std::min(2.0 * ns, 2 * (p.thr + 240)), t0 = 2 * p.cfd + 80;   // Q and Qtail windows [ns]
        double lo = q0 - 60, hi = std::min(2.0 * ns, q1 + 60), ymax = 1.45 * p.amp, ymin = -0.08 * p.amp;
        h->GetXaxis()->SetRangeUser(lo, hi); h->SetMinimum(ymin); h->SetMaximum(ymax); h->SetLineColor(kBlack); h->SetLineWidth(2);
        h->GetXaxis()->SetTitleSize(0.06); h->GetYaxis()->SetTitleSize(0.06); h->GetXaxis()->SetLabelSize(0.05); h->GetYaxis()->SetLabelSize(0.05); h->GetYaxis()->SetTitleOffset(1.2); h->GetXaxis()->SetTitleOffset(1.05); h->GetXaxis()->SetNdivisions(505);
        h->Draw("HIST");
        TBox* bq = new TBox(q0, ymin, q1, 1.15 * p.amp); bq->SetFillColorAlpha(kGray + 1, 0.25); bq->SetLineColor(kGray + 2); bq->SetLineWidth(2); bq->Draw("l");
        TBox* bt = new TBox(t0, ymin, q1, 1.15 * p.amp); bt->SetFillColorAlpha(kAzure + 2, 0.30); bt->SetLineColor(kAzure + 2); bt->SetLineWidth(2); bt->Draw("l");
        h->Draw("HIST SAME");
        TLegend* lg = new TLegend(0.62, 0.74, 0.95, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.055); lg->AddEntry(bq, "Q", "f"); lg->AddEntry(bt, "Qtail", "f"); lg->Draw();
        TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.06); tx.SetTextAlign(11); tx.DrawLatex(0.19, 0.84, pn[c]); gPad->RedrawAxis(); }
    TString dir = TString(gSystem->TempDirectory()) + "/pr"; gSystem->mkdir(dir, true); TString svg = dir + "/qt.svg"; cv->Print(svg, "svg");
    gSystem->Exec("sed -i -e 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' -e 's/\\&#8722;/\\&#8211;/g' " + svg + Form(" && rsvg-convert -f pdf -o results/ibd_background/PSDReport_QtailWindow_%d.pdf ", run) + svg + " && rm -f " + svg);
    printf("-> results/ibd_background/PSDReport_QtailWindow_%d.pdf\n", run);
}

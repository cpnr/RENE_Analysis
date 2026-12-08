#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include "../Essential/LangausFit.h"
#include <map>
#include <functional>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>

// VETO PMT summary figures (ROOT). Inputs: results/misc/veto_pmt_history/tables/ and the merged IBD-run files.
// Each figure: canvas -> SVG -> rsvg-convert PDF (keeps canvas size and alpha fills), written to results/ibd_background/.
static const char* TAB = "results/misc/veto_pmt_history/tables/";
static const char* OUT = "results/ibd_background/";
static const int PIDA[18] = {38, 27, 24, 9, 15, 30, 4, 5, 18, 2, 1, 3, 22, 12, 10, 7, 8, 19};
static const int PIDB[12] = {28, 29, 26, 11, 23, 25, 21, 13, 16, 17, 20, 6};
static const int VETOB[12] = {10, 10, 11, 11, 12, 12, 15, 15, 14, 14, 13, 13};
static std::map<int, double> HV_APR = {{38, 2023}, {27, 2064}, {24, 1966}, {9, 2184}, {15, 2140}, {30, 2002}, {4, 2008}, {5, 1884}, {18, 1814},
                                       {2, 1965}, {1, 1978}, {3, 1886}, {22, 2097}, {12, 2035}, {10, 2125}, {7, 1946}, {8, 2194}, {19, 2100}};
static std::map<int, double> HV_NOW = {{38, 1961}, {27, 2088}, {24, 2038}, {9, 2191}, {15, 2177}, {30, 2158}, {4, 2066}, {5, 1814}, {18, 2086},
                                       {2, 2015}, {1, 2022}, {3, 2018}, {33, 2168}, {12, 2093}, {10, 2184}, {7, 1999}, {8, 2212}, {19, 2093},
                                       {28, 1729}, {29, 1747}, {26, 1731}, {11, 1700}, {23, 2009}, {25, 1958}, {20, 1687}, {6, 1663},
                                       {16, 2015}, {17, 1829}, {21, 1902}, {13, 1874}};

struct Row { int ch, pid, thr; double N, mpv, sig, emp = 0, hv = 0; };
// Landau(x)Gauss MPVs per run and PID from tables/landau_fits.txt (VetoLandauTable.C); run 9999 = IBD runs C1 4288-4333, 9998 = C5 4347-4363
static std::map<std::string, std::map<int, Row>> readPeriodfit() {
    std::map<std::string, std::map<int, Row>> D; std::ifstream in(Form("%slandau_fits.txt", TAB)); std::string line;
    while (std::getline(in, line)) { if (line.empty() || line[0] == '#') continue; std::istringstream ss(line); std::string per; int run, ndf; double hv, emp, chi2; Row r;
        ss >> per >> run >> r.ch >> r.pid >> hv >> r.thr >> r.N >> r.mpv >> emp >> r.sig >> chi2 >> ndf; r.emp = emp; r.hv = hv; D[Form("r%d", run)][r.pid] = r; }
    return D;
}
static std::map<int, double> readN() { std::map<int, double> n; std::ifstream in(Form("%shvscan_n.txt", TAB)); int pid, np; std::string t; double v, e; while (in >> pid >> t >> v >> e >> np) n[pid] = v; return n; }
static std::map<int, Row> readNow() { return readPeriodfit()["r9999"]; }
// first-peak Landau(x)Gauss MPV of one PID in one surface run (stacked Type B panels show two peaks)
static double firstPeak(int run, int pid) {
    TFile f(Form("results/misc/veto_pmt_history/histograms_SADC_Data_%06d.root", run)); if (f.IsZombie()) return 0; TH1D* hp = (TH1D*)f.Get("pid"); int ch = -1;
    for (int c = 0; c < 30; c++) if ((int)hp->GetBinContent(c + 1) == pid) ch = c;
    TH1D* h0 = ch >= 0 ? (TH1D*)f.Get(Form("h_Qsum_S_%d", ch)) : nullptr; if (!h0 || h0->GetEntries() < 100) return 0;
    TH1D* h = (TH1D*)h0->Clone(Form("fp%d_%d", run, pid)); h->Rebin(2); LGFit r = firstPeakFit(h, h->GetName(), true); delete h;
    return r.ok ? r.mpv : 0;
}
// Type B 2025-01 HV scan, first-peak MPV per PID: VETO #10 #12 #14 (runs 1464 1453 1454 1455 1465), #11 #13 #15 (1461 1457-1460)
static std::map<int, std::vector<std::pair<double, double>>> readFirstPeakB() {
    static std::map<int, std::vector<std::pair<double, double>>> m; if (!m.empty()) return m;
    int r1[5] = {1464, 1453, 1454, 1455, 1465}, r2[5] = {1461, 1457, 1458, 1459, 1460}; double hv[5] = {2100, 2200, 2300, 2400, 2500};
    for (int k = 0; k < 12; k++) { bool g1 = VETOB[k] == 10 || VETOB[k] == 12 || VETOB[k] == 14;
        for (int i = 0; i < 5; i++) { double y = firstPeak(g1 ? r1[i] : r2[i], PIDB[k]); if (y > 0) m[PIDB[k]].push_back({hv[i], y}); } }
    return m;
}
static double slope(const std::vector<std::pair<double, double>>& p) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int n = 0;
    for (auto& q : p) if (q.second > 0) { double x = log(q.first), y = log(q.second); sx += x; sy += y; sxx += x * x; sxy += x * y; n++; }
    return n < 2 ? 0 : (n * sxy - sx * sy) / (n * sxx - sx * sx);
}
static void style() {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(1); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
}
static void save(TCanvas* cv, const char* name) {
    TString svg = Form("%s%s.svg", OUT, name); cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s", svg.Data()));
    gSystem->Exec(Form("rsvg-convert -f pdf -o %s%s.pdf %s && rm -f %s", OUT, name, svg.Data(), svg.Data()));
    printf("-> %s%s.pdf\n", OUT, name);
}
static void gridTo(double xmax, double ytop) { for (double y = 0.5; y <= ytop + 1e-6; y += 0.5) { TLine* l = new TLine(0, y, xmax, y); l->SetLineStyle(3); l->SetLineColor(kGray + 1); l->Draw(); } }
static TH1D* frame(const char* name, int nb, double ymin, double ymax, const char* title, double lab = 0.045) {
    TH1D* f = new TH1D(name, title, nb, 0, nb); f->SetMinimum(ymin); f->SetMaximum(ymax);
    f->GetXaxis()->SetLabelSize(lab); f->GetYaxis()->SetLabelSize(0.04); f->GetYaxis()->SetTitleSize(0.045); f->GetXaxis()->SetTitleSize(0.045); f->GetYaxis()->SetTitleOffset(1.15);
    return f;
}

// 1. response by period, HV corrected, per PMT (reference: 2025-01 run 1450, 2100 V)
void periodFig() {
    auto D = readPeriodfit(); auto NOW = readNow(); auto C5 = D["r9998"]; auto MB = readFirstPeakB();   // C5: same HV as C1
    TCanvas* cv = new TCanvas("cPeriod", "", 1800, 700); cv->Divide(2, 1, 0.004, 0.004);
    // Type A: legend lives in the band y > 2.0 (points are clipped at 1.95 and marked with an arrow)
    cv->cd(1); gPad->SetLeftMargin(0.10); gPad->SetBottomMargin(0.14); gPad->SetRightMargin(0.035);
    TH1D* fA = frame("fA", 18, -0.3, 3.2, ";PMT ID (Type A, VETO #1 ... #9);MPV / expected MPV");
    for (int k = 0; k < 18; k++) fA->GetXaxis()->SetBinLabel(k + 1, Form("%d", PIDA[k])); fA->Draw(); gridTo(18, 2.0);
    TLine* zA = new TLine(0, 0, 18, 0); zA->SetLineColor(kGray + 2); zA->Draw();
    TLine* one = new TLine(0, 1, 18, 1); one->SetLineWidth(2); one->Draw();
    TGraph *gJ = new TGraph, *gX = new TGraph, *gApr = new TGraph, *gNow = new TGraph, *gNowC = new TGraph, *gDec = new TGraph, *g5 = new TGraph, *g5C = new TGraph; TLatex t; t.SetTextFont(132); t.SetTextSize(0.032); t.SetTextAlign(22);
    for (int k = 0; k < 18; k++) {
        int pid = PIDA[k]; std::vector<std::pair<double, double>> sc;
        for (int r = 1446; r <= 1451; r++) if (D[Form("r%d", r)].count(pid)) sc.push_back({2500. - 100 * (r - 1446), D[Form("r%d", r)][pid].mpv});
        double n = sc.size() >= 3 ? slope(sc) : 8.4; double m2100 = D["r1450"][pid].mpv;
        auto pred = [&](double hv) { return m2100 * pow(hv / 2100., n); };
        double x = k + 0.5;
        gJ->SetPoint(gJ->GetN(), x, D["r1451"][pid].mpv / pred(2000));
        if (D["r1439"].count(pid)) { double rd = D["r1439"][pid].mpv / pred(2500); gDec->SetPoint(gDec->GetN(), x, rd);
        }
        if (D.count("r1466")) gX->SetPoint(gX->GetN(), x, std::min(D["r1466"][pid].mpv / pred(2200), 1.95));
        gApr->SetPoint(gApr->GetN(), x, std::min(D["r1950"][pid].mpv / pred(HV_APR[pid]), 1.95));
        if (D["r1950"][pid].mpv / pred(HV_APR[pid]) > 1.95) { t.SetTextColor(kGreen + 2); t.DrawLatex(x, 2.02, "#uparrow"); }
        if (pid == 22) continue;
        for (int c = 0; c < 2; c++) { auto& M = c ? C5 : NOW; if (!M.count(pid) || M[pid].mpv <= M[pid].thr) continue;
            double r = M[pid].mpv / pred(HV_NOW[pid]); bool cut = M[pid].thr >= M[pid].mpv - 2 * M[pid].sig; TGraph* g = c ? (cut ? g5C : g5) : (cut ? gNowC : gNow);
            g->SetPoint(g->GetN(), x, std::min(r, 1.95)); }
    }
    gJ->SetMarkerStyle(21); gJ->SetMarkerSize(1.0); gJ->SetMarkerColor(kGray + 2); gJ->Draw("P same");
    gX->SetMarkerStyle(5); gX->SetMarkerSize(1.5); gX->SetMarkerColor(kGray + 2); if (gX->GetN()) gX->Draw("P same");
    gApr->SetMarkerStyle(20); gApr->SetMarkerSize(1.5); gApr->SetMarkerColor(kGreen + 2); gApr->Draw("P same");
    gDec->SetMarkerStyle(25); gDec->SetMarkerSize(1.5); gDec->SetMarkerColor(kCyan + 2); gDec->Draw("P same");
    gNow->SetMarkerStyle(22); gNow->SetMarkerSize(1.9); gNow->SetMarkerColor(kOrange + 7); gNow->Draw("P same");
    gNowC->SetMarkerStyle(26); gNowC->SetMarkerSize(1.9); gNowC->SetMarkerColor(kRed); gNowC->Draw("P same");
    g5->SetMarkerStyle(33); g5->SetMarkerSize(2.2); g5->SetMarkerColor(kMagenta + 1); if (g5->GetN()) g5->Draw("P same");
    g5C->SetMarkerStyle(27); g5C->SetMarkerSize(2.2); g5C->SetMarkerColor(kMagenta + 1); if (g5C->GetN()) g5C->Draw("P same");
    TLegend* lg = new TLegend(0.125, 0.66, 0.965, 0.87); lg->SetBorderSize(1); lg->SetFillStyle(1001); lg->SetFillColor(kWhite); lg->SetTextSize(0.032); lg->SetNColumns(2);
    lg->AddEntry(gDec, "2024-12 run 1439", "p"); lg->AddEntry(gNow, "IBD runs C1", "p");
    lg->AddEntry(gJ, "2025-01 run 1451", "p"); lg->AddEntry(gNowC, "IBD runs C1, THR cut", "p");
    lg->AddEntry(gApr, "2025-04 run 1950", "p"); lg->AddEntry(g5, "IBD runs C5", "p");
    lg->AddEntry((TObject*)0, "", ""); lg->AddEntry(g5C, "IBD runs C5, THR cut", "p"); gPad->RedrawAxis(); lg->Draw();
    // Type B
    cv->cd(2); gPad->SetLeftMargin(0.10); gPad->SetBottomMargin(0.14); gPad->SetRightMargin(0.035);
    TH1D* fB = frame("fB", 12, -0.3, 3.2, ";PMT ID (Type B, VETO #);MPV / expected MPV", 0.04);
    for (int k = 0; k < 12; k++) fB->GetXaxis()->SetBinLabel(k + 1, Form("%d (#%d)", PIDB[k], VETOB[k])); fB->Draw(); gridTo(12, 2.0);
    TLine* zB = new TLine(0, 0, 12, 0); zB->SetLineColor(kGray + 2); zB->Draw();
    TLine* oneB = new TLine(0, 1, 12, 1); oneB->SetLineWidth(2); oneB->Draw();
    TGraph *gB = new TGraph, *gBC = new TGraph, *gBD = new TGraph, *gB5 = new TGraph, *gB5C = new TGraph;
    for (int k = 0; k < 12; k++) {
        int pid = PIDB[k]; double x = k + 0.5; double ref = 0; for (auto& q : MB[pid]) if (q.first == 2100) ref = q.second;
        if (ref <= 0 || !NOW.count(pid)) continue;
        double n = MB[pid].size() >= 3 ? slope(MB[pid]) : 8.4; double pr = ref * pow(HV_NOW[pid] / 2100., n);
        double m24 = firstPeak(1433, pid), m25 = firstPeak(1457, pid);
        if (m24 > 0 && m25 > 0) gBD->SetPoint(gBD->GetN(), x, m24 / m25);
        for (int c = 0; c < 2; c++) { auto& M = c ? C5 : NOW; if (!M.count(pid) || M[pid].mpv <= M[pid].thr) continue;
            double r = M[pid].mpv / pr; bool cut = M[pid].thr >= M[pid].mpv - 2 * M[pid].sig; TGraph* g = c ? (cut ? gB5C : gB5) : (cut ? gBC : gB);
            double xx = x; g->SetPoint(g->GetN(), xx, std::min(r, 1.95));
            if (r > 1.95) { t.SetTextColor(c ? kMagenta + 1 : (cut ? kRed : kOrange + 7)); t.DrawLatex(xx, 2.02, "#uparrow"); } }
    }
    gB->SetMarkerStyle(22); gB->SetMarkerSize(1.9); gB->SetMarkerColor(kOrange + 7); if (gB->GetN()) gB->Draw("P same");
    gBC->SetMarkerStyle(26); gBC->SetMarkerSize(1.9); gBC->SetMarkerColor(kRed); if (gBC->GetN()) gBC->Draw("P same");
    gBD->SetMarkerStyle(25); gBD->SetMarkerSize(1.5); gBD->SetMarkerColor(kCyan + 2); if (gBD->GetN()) gBD->Draw("P same");
    gB5->SetMarkerStyle(33); gB5->SetMarkerSize(2.2); gB5->SetMarkerColor(kMagenta + 1); if (gB5->GetN()) gB5->Draw("P same");
    gB5C->SetMarkerStyle(27); gB5C->SetMarkerSize(2.2); gB5C->SetMarkerColor(kMagenta + 1); if (gB5C->GetN()) gB5C->Draw("P same");
    TLegend* lb = new TLegend(0.125, 0.66, 0.965, 0.87); lb->SetBorderSize(1); lb->SetFillStyle(1001); lb->SetFillColor(kWhite); lb->SetTextSize(0.032); lb->SetNColumns(2);
    lb->AddEntry(gBD, "2024-12 run 1433", "p"); lb->AddEntry(gB, "IBD runs C1", "p");
    lb->AddEntry((TObject*)0, "", ""); lb->AddEntry(gBC, "IBD runs C1, THR cut", "p");
    lb->AddEntry((TObject*)0, "", ""); lb->AddEntry(gB5, "IBD runs C5", "p");
    lb->AddEntry((TObject*)0, "", ""); lb->AddEntry(gB5C, "IBD runs C5, THR cut", "p"); gPad->RedrawAxis(); lb->Draw();
    save(cv, "VetoPMT_PeriodComparison");
}

// one HV-scan panel for PMT index k (0-17 Type A, 18-29 Type B) in the current pad; big = single-PMT page
static void hvScanPanel(int k, bool big, std::map<std::string, std::map<int, Row>>& D, std::map<int, std::vector<std::pair<double, double>>>& MB) {
    std::map<std::string, double> hvA = {{"r1451", 2000}, {"r1450", 2100}, {"r1449", 2200}, {"r1448", 2300}, {"r1447", 2400}, {"r1446", 2500}};
    std::map<std::string, double> hv24 = {{"r1436", 2200}, {"r1437", 2300}, {"r1438", 2400}, {"r1439", 2500}, {"r1443", 2600}};
    double sc = big ? 0.75 : 1.0, ms = big ? 1.4 : 1.0;   // text and marker scale
    bool A = k < 18; int pid = A ? PIDA[k] : PIDB[k - 18]; std::vector<std::pair<double, double>> pts;
    if (A) { for (auto& kv : hvA) if (D.count(kv.first) && D[kv.first].count(pid) && D[kv.first][pid].mpv > 150) pts.push_back({kv.second, D[kv.first][pid].mpv}); }
    else if (MB.count(pid)) pts = MB[pid];
    std::sort(pts.begin(), pts.end());
    gPad->SetLogy(); gPad->SetLeftMargin(big ? 0.12 : 0.16); gPad->SetBottomMargin(big ? 0.12 : 0.15); gPad->SetRightMargin(0.03); gPad->SetTopMargin(big ? 0.08 : 0.1);
    double n = slope(pts); double sx = 0, sy = 0; int m = 0; for (auto& p : pts) { sx += log(p.first); sy += log(p.second); m++; }
    double c = m ? (sy - n * sx) / m : 0;
    TH1D* f = new TH1D(Form("hs%d%s", k, big ? "big" : ""), Form("PID %d  (VETO #%d, Type %s):  slope = %.2f;HV [V];%s", pid, A ? k / 2 + 1 : VETOB[k - 18], A ? "A" : "B", n, A ? "Landau MPV [ADC]" : "Landau MPV, first peak [ADC]"), 10, A ? 1750 : 1600, 2650);
    // 2024-12 scan (runs 1436-1439, 1443); run 1435 left out (unstable), PID 18 was a different PMT then
    std::vector<std::pair<double, double>> p24;
    if (A && pid != 18) for (auto& kv : hv24) if (D.count(kv.first) && D[kv.first].count(pid)) p24.push_back({kv.second, D[kv.first][pid].mpv});
    // IBD runs C1 (4288-4333) and C5 (4347-4363) at the present HV; PID 22 was replaced by PID 33 in IBD runs
    const char* ukey[2] = {"r9999", "r9998"};
    double uy[2] = {0, 0}; bool ucut[2] = {false, false};
    if (pid != 22 && HV_NOW.count(pid)) for (int u = 0; u < 2; u++) if (D[ukey[u]].count(pid)) {
        Row& r = D[ukey[u]][pid]; uy[u] = r.mpv; ucut[u] = uy[u] > 0 && r.thr >= r.mpv - 2 * r.sig; }
    double lo = 1e9, hi = 0; for (auto& p : pts) { lo = std::min(lo, p.second); hi = std::max(hi, p.second); } for (auto& p : p24) hi = std::max(hi, p.second);
    for (double y : uy) if (y > 0) { lo = std::min(lo, y); hi = std::max(hi, y); }
    bool leg = big || k == 0 || k == 18;
    f->SetMinimum(lo * 0.6); f->SetMaximum(hi * (leg ? (big ? 8 : 12) : 1.8)); f->GetXaxis()->SetNdivisions(506);
    f->GetXaxis()->SetTitleSize(0.06 * sc); f->GetYaxis()->SetTitleSize(0.055 * sc); f->GetXaxis()->SetLabelSize(0.05 * sc); f->GetYaxis()->SetLabelSize(0.05 * sc); f->GetYaxis()->SetTitleOffset(big ? 1.3 : 1.4); f->Draw();
    TGraph* g = new TGraph; for (auto& p : pts) g->SetPoint(g->GetN(), p.first, p.second);
    TF1* fit = new TF1(Form("fs%d%s", k, big ? "big" : ""), "exp([0])*pow(x,[1])", A ? 1750 : 1600, 2650); fit->SetParameters(c, n); fit->SetLineColor(kGray + 2); fit->SetLineWidth(big ? 2 : 1); fit->Draw("same");
    g->SetMarkerStyle(20); g->SetMarkerSize(1.6 * ms); g->SetMarkerColor(A ? kAzure + 2 : kRed + 1); g->Draw("P same");
    if (p24.size()) { TGraph* g4 = new TGraph; for (auto& p : p24) g4->SetPoint(g4->GetN(), p.first, p.second); g4->SetMarkerStyle(25); g4->SetMarkerSize((big ? 1.8 : 1.2) * ms); g4->SetMarkerColor(kCyan + 2); g4->Draw("P same"); }
    int ucol[2] = {kOrange + 7, kMagenta + 1};
    // C1 filled triangle, C5 open diamond, both at the real HV; gray = THR cuts the peak
    for (int u = 0; u < 2; u++) if (uy[u] > 0) { TGraph* gu = new TGraph; gu->SetPoint(0, HV_NOW[pid], uy[u]);
        gu->SetMarkerStyle(u ? 27 : 22); gu->SetMarkerSize((u ? 2.6 : 1.6) * ms); gu->SetMarkerColor(ucut[u] ? kGray + 1 : ucol[u]); gu->Draw("P same"); }
    if (leg) {
        TLegend* lg = big ? new TLegend(0.15, 0.62, 0.75, 0.90) : new TLegend(0.17, 0.60, 0.62, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(big ? 0.036 : 0.05); lg->SetMargin(0.15);
        lg->AddEntry(g, big ? "2025-01 HV scan (fit)" : "2025-01 (fit)", "p");
        if (A) { TGraph* m4 = new TGraph; m4->SetMarkerStyle(25); m4->SetMarkerSize((big ? 1.8 : 1.2) * ms); m4->SetMarkerColor(kCyan + 2); lg->AddEntry(m4, big ? "2024-12 HV scan" : "2024-12", "p"); }
        const char* ul[2] = {"IBD C1 (4288-4333)", "IBD C5 (4347-4363)"};
        const char* ulb[2] = {"IBD runs 4288-4333 (C1)", "IBD runs 4347-4363 (C5)"};
        for (int u = 0; u < 2; u++) { TGraph* mu = new TGraph; mu->SetMarkerStyle(u ? 27 : 22); mu->SetMarkerSize((u ? 2.6 : 1.6) * ms); mu->SetMarkerColor(ucol[u]); lg->AddEntry(mu, big ? ulb[u] : ul[u], "p"); }
        TGraph* mo = new TGraph; mo->SetMarkerStyle(22); mo->SetMarkerSize(1.6 * ms); mo->SetMarkerColor(kGray + 1);
        lg->AddEntry(mo, big ? "gray IBD marker: THR #geq MPV #minus 2#sigma (peak cut)" : "gray IBD: THR #geq MPV #minus 2#sigma", "p"); lg->Draw(); }
    gPad->RedrawAxis();
}

// run -> HV table for the HV-scan figure
static void hvScanTable() {
    struct R { const char* period; const char* run; const char* hv; const char* pmts; const char* use; };
    std::vector<R> rows = {
        {"2025-01 surface", "1451 / 1450 / 1449", "2000 / 2100 / 2200", "Type A, VETO #1-#9 (18 PMT)", "fit (filled)"},
        {"", "1448 / 1447 / 1446", "2300 / 2400 / 2500", "", ""},
        {"", "1464 / 1453 / 1454", "2100 / 2200 / 2300", "Type B, VETO #10 #12 #14", "fit (first peak)"},
        {"", "1455 / 1465", "2400 / 2500", "(PID 28 29 23 25 16 17)", ""},
        {"", "1461 / 1457 / 1458", "2100 / 2200 / 2300", "Type B, VETO #11 #13 #15", "fit (first peak)"},
        {"", "1459 / 1460", "2400 / 2500", "(PID 26 11 20 6 21 13)", ""},
        {"2024-12 surface", "1436 / 1437 / 1438", "2200 / 2300 / 2400", "Type A, VETO #1-#9", "shown (open square)"},
        {"", "1439 / 1443", "2500 / 2600", "", ""},
        {"", "1435", "2000", "", "not used (HV not stable)"},
        {"", "1441 / 1444 / 1445", "2500", "", "not used (2500 V repeats)"},
        {"", "1440", "not recorded", "", "not used"},
        {"IBD runs C1", "4288-4333 (22 runs)", "1663-2212, per PMT", "all 30 (PID 22 -> 33)", "shown (filled triangle)"},
        {"IBD runs C5", "4347-4363 (17 runs)", "same as C1", "all 30, higher THR", "shown (open diamond)"}};
    TCanvas* cv = new TCanvas("cScanTab", "", 1600, 900);
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextAlign(12);
    t.SetTextSize(0.040); t.DrawLatex(0.03, 0.94, "VETO PMT HV scan: runs and HV");
    std::vector<double> x = {0.03, 0.20, 0.38, 0.55, 0.79}; const char* head[5] = {"period", "run", "HV [V]", "PMTs", "in figure"};
    t.SetTextSize(0.030); for (int j = 0; j < 5; j++) t.DrawLatex(x[j], 0.86, head[j]);
    TLine* l = new TLine(0.03, 0.835, 0.98, 0.835); l->SetNDC(); l->Draw();
    t.SetTextSize(0.027);
    for (size_t i = 0; i < rows.size(); i++) {
        double y = 0.80 - i * 0.055; const char* v[5] = {rows[i].period, rows[i].run, rows[i].hv, rows[i].pmts, rows[i].use};
        if (rows[i].period[0] && i) { TLine* s = new TLine(0.03, y + 0.028, 0.98, y + 0.028); s->SetNDC(); s->SetLineColor(kGray); s->Draw(); }
        for (int j = 0; j < 5; j++) t.DrawLatex(x[j], y, v[j]);
    }
    t.SetTextSize(0.025); t.SetTextColor(kGray + 2);
    t.DrawLatex(0.03, 0.07, "IBD-run HV: CAEN record 2025-12-16, same for C1 and C5.   slope = d ln(MPV) / d ln(HV), fitted to the 2025-01 points only.");
    t.DrawLatex(0.03, 0.03, "gray IBD marker: THR above MPV - 2#sigma (peak cut by the threshold).");
    cv->Update(); cv->Print(Form("%sVetoPMT_HVScan2025_p3.svg", OUT), "svg");
}

// 2. HV scan: page 1 = all 30 PMTs (used by the slides), page 2 = first PMT (PID 38) large, page 3 = run -> HV table
void hvScanFig() {
    auto D = readPeriodfit(); auto MB = readFirstPeakB();
    gStyle->SetTitleFontSize(0.075); TCanvas* cv = new TCanvas("cScan", "", 2400, 1700); cv->Divide(6, 5, 0.003, 0.004);
    for (int k = 0; k < 30; k++) { cv->cd(k + 1); hvScanPanel(k, false, D, MB); }
    cv->Print(Form("%sVetoPMT_HVScan2025_p1.svg", OUT), "svg");
    TCanvas* c1 = new TCanvas("cScan1", "", 1400, 1000); gStyle->SetTitleFontSize(0.045); hvScanPanel(0, true, D, MB);
    c1->Print(Form("%sVetoPMT_HVScan2025_p2.svg", OUT), "svg"); gStyle->SetTitleFontSize(0.05);
    hvScanTable();
    gSystem->Exec(Form("cd %s && for i in 1 2 3; do f=VetoPMT_HVScan2025_p$i; sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' $f.svg && rsvg-convert -f pdf -o $f.pdf $f.svg; done && "
                       "pdfunite VetoPMT_HVScan2025_p1.pdf VetoPMT_HVScan2025_p2.pdf VetoPMT_HVScan2025_p3.pdf VetoPMT_HVScan2025.pdf && rm -f VetoPMT_HVScan2025_p*", OUT));
    printf("-> %sVetoPMT_HVScan2025.pdf (3 pages)\n", OUT);
}

// 3. muon-tag cross-check: MPV with other tags relative to the inner-saturation tag
void tagFig() {
    std::ifstream in(Form("%stagcmp.txt", TAB)); struct T { int ch, pid, veto; double thr, N[4], mpv[4], sig[4]; }; std::vector<T> v; T r;
    while (in >> r.ch >> r.pid >> r.veto >> r.thr >> r.N[0] >> r.mpv[0] >> r.sig[0] >> r.N[1] >> r.mpv[1] >> r.sig[1] >> r.N[2] >> r.mpv[2] >> r.sig[2] >> r.N[3] >> r.mpv[3] >> r.sig[3]) v.push_back(r);
    TCanvas* cv = new TCanvas("cTag", "", 1600, 900); cv->Divide(1, 2, 0.004, 0.004);
    const char* ttl[2] = {"saturation AND other panel > 1000 ADC, relative to saturation tag", "other panel > 1000 ADC only (no saturation), relative to saturation tag"};
    int tagIdx[2] = {3, 1}; int col[2] = {kGreen + 2, kViolet + 1};
    for (int p = 0; p < 2; p++) {
        cv->cd(p + 1); gPad->SetLeftMargin(0.07); gPad->SetBottomMargin(p ? 0.30 : 0.12); gPad->SetTopMargin(0.12); gPad->SetRightMargin(0.02);
        TH1D* f = frame(Form("ft%d", p), 30, 0, 2.8, Form("%s;%s;MPV(tag) / MPV(saturation)", ttl[p], p ? "PMT ID (VETO #)" : ""), 0.04);
        for (int i = 0; i < 30; i++) f->GetXaxis()->SetBinLabel(i + 1, p ? Form("%d (#%d)", v[i].pid, v[i].veto) : "");
        f->GetYaxis()->SetTitleOffset(0.7); f->GetYaxis()->SetTitleSize(0.05); f->GetYaxis()->SetLabelSize(0.045); if (p) { f->GetXaxis()->LabelsOption("v"); f->GetXaxis()->SetLabelSize(0.055); f->GetXaxis()->SetTitleOffset(2.4); f->GetXaxis()->SetTitleSize(0.05); } f->Draw(); gridTo(30, 2.0);
        TBox* band = new TBox(0, 0.95, 30, 1.05); band->SetFillColorAlpha(kGray, 0.3); band->Draw(); TLine* one = new TLine(0, 1, 30, 1); one->SetLineWidth(2); one->Draw();
        TLine* sep = new TLine(18, 0, 18, 1.6); sep->SetLineStyle(2); sep->Draw();
        TGraph *g = new TGraph, *gc = new TGraph; TLatex t; t.SetTextFont(132); t.SetTextSize(0.045); t.SetTextAlign(22);
        for (int i = 0; i < 30; i++) { double rr = v[i].mpv[tagIdx[p]] / v[i].mpv[0]; bool cut = v[i].thr >= v[i].mpv[0] - 2 * v[i].sig[0]; (cut ? gc : g)->SetPoint((cut ? gc : g)->GetN(), i + 0.5, std::min(rr, 1.55)); if (rr > 1.55) { t.SetTextColor(cut ? kRed : col[p]); t.DrawLatex(i + 0.5, 1.62, "#uparrow"); } }
        g->SetMarkerStyle(20); g->SetMarkerSize(1.6); g->SetMarkerColor(col[p]); g->Draw("P same"); gc->SetMarkerStyle(24); gc->SetMarkerSize(1.6); gc->SetMarkerColor(kRed); gc->Draw("P same");
        t.SetTextColor(kBlack); t.SetTextSize(0.05); t.DrawLatex(9, 1.85, "Type A"); t.DrawLatex(24, 1.85, "Type B"); sep->SetY2(1.75);
        TLegend* lg = new TLegend(0.08, 0.76, 0.70, 0.86); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045); lg->SetNColumns(2);
        lg->AddEntry(g, "THR < MPV #minus 2#sigma", "p"); lg->AddEntry(gc, "THR #geq MPV #minus 2#sigma", "p"); lg->Draw(); gPad->RedrawAxis();
    }
    save(cv, "VetoPMT_MuonTagCheck");
}

// 4. 2025-04 trigger-paddle position scan (runs 1966-1974): MPV vs position per panel, exponential fits
void posScanFig() {
    std::map<int, int> pos = {{1966, 0}, {1967, 30}, {1968, 60}, {1969, 120}, {1970, 150}, {1971, 210}, {1972, 240}, {1973, 90}, {1974, 180}};
    std::map<int, std::vector<double>> M; std::ifstream in(Form("%srunscan.txt", TAB)); std::string line;
    while (std::getline(in, line)) { std::istringstream ss(line); int run; if (!(ss >> run) || !pos.count(run)) continue; std::vector<double> v(18); for (auto& x : v) ss >> x; M[run] = v; }
    std::map<int, double> under = {{1, 210}, {2, 244}, {3, 266}, {4, 261}, {7, 251}, {9, 204}};
    TCanvas* cv = new TCanvas("cPos", "", 2100, 1500); cv->Divide(3, 3, 0.003, 0.004);
    for (int p = 0; p < 9; p++) {
        cv->cd(p + 1); gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetGridy();
        TGraph *g1 = new TGraph, *g2 = new TGraph, *gr = new TGraph; double lo = 1e9, hi = 0;
        for (auto& kv : M) { double x = pos[kv.first], a = kv.second[2 * p], b = kv.second[2 * p + 1];
            if (a > 150) { g1->SetPoint(g1->GetN(), x, a); lo = std::min(lo, a); hi = std::max(hi, a); } if (b > 150) { g2->SetPoint(g2->GetN(), x, b); lo = std::min(lo, b); hi = std::max(hi, b); }
            if (a > 150 && b > 150) gr->SetPoint(gr->GetN(), x, log(a / b)); }
        TF1 *f1 = new TF1(Form("e1_%d", p), "expo", 0, 250), *f2 = new TF1(Form("e2_%d", p), "expo", 0, 250), *fr = new TF1(Form("er_%d", p), "pol1", 0, 250);
        g1->Fit(f1, "QN"); g2->Fit(f2, "QN"); gr->Fit(fr, "QN"); double l1 = -1 / f1->GetParameter(1), l2 = 1 / f2->GetParameter(1), lr = 2 / fr->GetParameter(1);
        TH1D* f = new TH1D(Form("hp%d", p), Form("VETO #%d:  #lambda = %.0f cm (ln A/B slope)%s;trigger paddle position [cm];Landau MPV [ADC]", p + 1, lr, under.count(p + 1) ? Form(",  IBD run %.0f cm", under[p + 1]) : ""), 10, -10, 260);
        f->SetMinimum(lo * 0.45); f->SetMaximum(hi * 14); f->GetXaxis()->SetTitleSize(0.05); f->GetYaxis()->SetTitleSize(0.05); f->GetXaxis()->SetLabelSize(0.045); f->GetYaxis()->SetLabelSize(0.045); f->GetYaxis()->SetTitleOffset(1.2); f->Draw();
        f1->SetLineColor(kAzure + 2); f1->SetLineWidth(2); f1->Draw("same"); f2->SetLineColor(kRed + 1); f2->SetLineWidth(2); f2->Draw("same");
        g1->SetMarkerStyle(20); g1->SetMarkerSize(1.4); g1->SetMarkerColor(kAzure + 2); g1->Draw("P same"); g2->SetMarkerStyle(21); g2->SetMarkerSize(1.4); g2->SetMarkerColor(kRed + 1); g2->Draw("P same");
        TLegend* lg = new TLegend(0.16, 0.76, 0.95, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
        lg->AddEntry(g1, Form("PID %d (PMT1):  #lambda = %.0f cm", PIDA[2 * p], l1), "p"); lg->AddEntry(g2, Form("PID %d (PMT2):  #lambda = %.0f cm", PIDA[2 * p + 1], l2), "p"); lg->Draw(); gPad->RedrawAxis();
    }
    save(cv, "VetoPMT_PositionScan2025");
}

// 5. IBD run two-end asymmetry (C1), Type A panels with two healthy PMTs
void attenFig() {
    TFile f("results/misc/veto_pmt_history/underground_C1_4288_4333.root"); int panels[6] = {0, 1, 2, 3, 6, 8}; int vetoOf[15] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 14, 13};
    TCanvas* cv = new TCanvas("cAsym", "", 2100, 1300); cv->Divide(3, 2, 0.003, 0.004);
    for (int i = 0; i < 6; i++) {
        int p = panels[i]; TH1D* h = (TH1D*)f.Get(Form("asym_%d", p)); if (!h) continue; h = (TH1D*)h->Clone(Form("as%d", p));
        double rms = h->GetRMS(), lam = 2 * 250. / (sqrt(12.) * rms);
        cv->cd(i + 1); gPad->SetLeftMargin(0.15); gPad->SetBottomMargin(0.13); gPad->SetRightMargin(0.03);
        h->SetTitle(Form("VETO #%d:  RMS %.2f  #rightarrow  #lambda = %.0f cm;ln(ADC_{A} / ADC_{B});saturated muons", vetoOf[p], rms, lam));
        h->GetXaxis()->SetRangeUser(-3, 3); h->SetMaximum(h->GetMaximum() * 1.75); h->SetLineColor(kViolet + 1); h->SetLineWidth(2); h->SetFillColorAlpha(kViolet + 1, 0.25);
        h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.5); h->Draw("hist");
        TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextSize(0.042); t.DrawLatex(0.18, 0.85, "IBD runs 4288-4333 (C1)"); t.DrawLatex(0.18, 0.79, "#lambda = 2L / (#sqrt{12} RMS), L = 250 cm"); gPad->RedrawAxis();
    }
    save(cv, "VetoAttenuation");
}

// 6. MPV ratio (IBD run / 2025-04) vs HV ratio per PMT, power-law fit
void hvMpvFig() {
    std::ifstream in(Form("%spmtcompare_1950_9999.txt", TAB)); int pid, ch, thr, hv; double m25, s25, mn, sn; std::vector<std::pair<double, double>> pts; std::vector<int> lab;
    while (in >> pid >> ch >> m25 >> s25 >> mn >> sn >> thr >> hv) { if (m25 <= 0 || mn <= 0 || thr >= 900 || pid == 22 || !HV_NOW.count(pid)) continue; pts.push_back({HV_NOW[pid] / HV_APR[pid], mn / m25}); lab.push_back(pid); }
    double n = slope(pts), sx = 0, sy = 0; for (auto& p : pts) { sx += log(p.first); sy += log(p.second); } double c = (sy - n * sx) / pts.size();
    TCanvas* cv = new TCanvas("cHV", "", 1100, 850); gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.12); gPad->SetRightMargin(0.03); gPad->SetLogy(); gPad->SetGridx(); gPad->SetGridy();
    TH1D* f = new TH1D("fhv", "VETO PMT: MPV ratio vs HV ratio (IBD runs 4331-4333 / surface run 1950);HV ratio (2026-09 / 2025-04);Landau MPV ratio (2026-09 / 2025-04)", 10, 0.955, 1.095);
    f->SetMinimum(0.5); f->SetMaximum(6); f->GetYaxis()->SetMoreLogLabels(); f->GetYaxis()->SetNoExponent(); f->GetXaxis()->SetTitleSize(0.045); f->GetYaxis()->SetTitleSize(0.045); f->GetXaxis()->SetLabelSize(0.04); f->GetYaxis()->SetLabelSize(0.04); f->GetYaxis()->SetTitleOffset(1.2); f->Draw();
    TF1* fit = new TF1("fhvfit", "exp([0])*pow(x,[1])", 0.955, 1.095); fit->SetParameters(c, n); fit->SetLineColor(kRed); fit->SetLineWidth(2); fit->Draw("same");
    TF1* ref = new TF1("fhvref", "pow(x,8.37)", 0.955, 1.095); ref->SetLineColor(kGray + 2); ref->SetLineStyle(2); ref->SetLineWidth(2); ref->Draw("same");
    TGraph* g = new TGraph; for (auto& p : pts) g->SetPoint(g->GetN(), p.first, p.second); g->SetMarkerStyle(20); g->SetMarkerSize(1.5); g->SetMarkerColor(kAzure + 2); g->Draw("P same");
    TLatex t; t.SetTextFont(132); t.SetTextSize(0.03); for (size_t i = 0; i < pts.size(); i++) t.DrawLatex(pts[i].first + 0.002, pts[i].second * 1.06, Form("%d", lab[i]));
    TLegend* lg = new TLegend(0.14, 0.73, 0.62, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.035);
    lg->AddEntry(fit, Form("fit:  %.2f #times (HV ratio)^{%.1f}", exp(c), n), "l"); lg->AddEntry(ref, "(HV ratio)^{8.37}, no response change", "l"); lg->AddEntry(g, "per PMT (THR < 900, PID 22 excluded)", "p"); lg->Draw(); gPad->RedrawAxis();
    save(cv, "VetoPMT_HV_vs_MPV");
}


// 7. per-PMT HV, THR, MPV +- error for the reference, 2025-04 and IBD runs; HV blue = same as the IBD HV, red = different
void hvThrTable() {
    auto D = readPeriodfit();
    struct Col { const char* name; std::function<bool(int, double&, double&, double&, double&)> get; };
    auto fromTab = [&](const char* key, std::map<int, double>* hvm) { return [&, key, hvm](int pid, double& hv, double& thr, double& m, double& e) {
        if (!D[key].count(pid)) return false; Row& r = D[key][pid]; hv = hvm ? (*hvm)[pid] : r.hv; thr = r.thr; m = r.mpv; e = r.emp; return true; }; };
    // Type B reference: first peak of the 2025-01 stacked run at 2100 V
    auto refB = [&](int pid, double& hv, double& thr, double& m, double& e) {
        int k = -1; for (int i = 0; i < 12; i++) if (PIDB[i] == pid) k = i; if (k < 0) return false;
        int run = (VETOB[k] == 10 || VETOB[k] == 12 || VETOB[k] == 14) ? 1464 : 1461;
        TFile f(Form("results/misc/veto_pmt_history/histograms_SADC_Data_%06d.root", run)); if (f.IsZombie()) return false; TH1D* hp = (TH1D*)f.Get("pid"); int ch = -1;
        for (int c = 0; c < 30; c++) if ((int)hp->GetBinContent(c + 1) == pid) ch = c;
        TH1D* h0 = ch >= 0 ? (TH1D*)f.Get(Form("h_Qsum_S_%d", ch)) : nullptr; if (!h0 || h0->GetEntries() < 100) return false;
        TH1D* h = (TH1D*)h0->Clone(Form("tb%d", pid)); h->Rebin(2); LGFit r = firstPeakFit(h, h->GetName(), true); delete h;
        if (!r.ok) return false; hv = 2100; m = r.mpv; e = r.emp; thr = D[Form("r%d", run)].count(pid) ? D[Form("r%d", run)][pid].thr : 100; return true; };
    std::vector<Col> C = {{"2025-01 run 1450", fromTab("r1450", nullptr)}, {"2025-04 run 1950", fromTab("r1950", &HV_APR)},
                          {"IBD runs C1", fromTab("r9999", &HV_NOW)}, {"IBD runs C5", fromTab("r9998", &HV_NOW)}};
    TCanvas* cv = new TCanvas("cTab", "", 2400, 1900); cv->cd();
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextAlign(22);
    const double x0 = 0.075, gw = 0.225, sub[3] = {0.045, 0.105, 0.175}; const int NR = 31; const double top = 0.925, dy = 0.86 / NR;
    t.SetTextSize(0.0145);
    for (size_t g = 0; g < C.size(); g++) { double gx = 0.12 + g * gw; t.DrawLatex(gx + gw / 2 - 0.01, top + 0.035, C[g].name);
        t.DrawLatex(gx + sub[0], top + 0.012, "HV [V]"); t.DrawLatex(gx + sub[1], top + 0.012, "THR"); t.DrawLatex(gx + sub[2], top + 0.012, "MPV"); }
    t.DrawLatex(x0, top + 0.012, "PMT ID (VETO #)");
    TLine ln; ln.SetNDC(); ln.SetLineWidth(2); ln.DrawLineNDC(0.02, top - 0.002, 0.98, top - 0.002);
    int row = 0;
    auto draw = [&](int pid, int veto, bool typeB) {
        double y = top - (row + 0.6) * dy; row++;
        t.SetTextColor(kBlack); t.DrawLatex(x0, y, pid == 33 ? Form("22 / 33 (#%d)", veto) : Form("%d (#%d)", pid, veto));
        for (size_t g = 0; g < C.size(); g++) { double gx = 0.12 + g * gw, hv, thr, m, e; int pg = (g < 2 && pid == 33) ? 22 : pid;   // PID 22 was replaced by PID 33 before the IBD runs
            bool ok = (g == 0 && typeB) ? refB(pid, hv, thr, m, e) : C[g].get(pg, hv, thr, m, e);
            if (!ok) { t.SetTextColor(kGray + 1); t.DrawLatex(gx + sub[1], y, "-"); continue; }
            bool same = HV_NOW.count(pid) && std::lround(hv) == std::lround(HV_NOW[pid]);
            t.SetTextColor(same ? kBlue + 1 : kRed + 1); t.DrawLatex(gx + sub[0], y, Form("%.0f", hv));
            t.SetTextColor(kBlack); t.DrawLatex(gx + sub[1], y, Form("%.0f", thr));
            t.DrawLatex(gx + sub[2], y, m > thr ? (e < 9.95 ? Form("%.0f #pm %.1f", m, e) : Form("%.0f #pm %.0f", m, e)) : "n/a"); }
    };
    for (int k = 0; k < 18; k++) { int pid = PIDA[k] == 22 ? 33 : PIDA[k]; draw(pid, k / 2 + 1, false); }
    ln.SetLineWidth(1); ln.DrawLineNDC(0.02, top - row * dy, 0.98, top - row * dy); row++;
    for (int k = 0; k < 12; k++) draw(PIDB[k], VETOB[k], true);
    ln.SetLineWidth(2); ln.DrawLineNDC(0.02, top - row * dy, 0.98, top - row * dy);
    save(cv, "VetoPMT_HV_THR_MPV");
}

void VetoFigures() { style(); TH1::AddDirectory(false); periodFig(); hvScanFig(); tagFig(); posScanFig(); attenFig(); hvMpvFig(); hvThrTable(); }

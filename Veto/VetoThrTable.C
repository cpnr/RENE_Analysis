#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLine.h"
#include "TSystem.h"
#include "../Essential/LangausFit.h"
#include <fstream>
#include <sstream>
#include <map>
#include <string>
#include <vector>

// VETO PMT threshold rule THR = MPV - 2 sigma: set at the 2025-04 VETO test (run 1950, test HV), checked at the IBD-run HV.
// Columns: test-run MPV - 2 sigma, same scaled to the IBD-run HV with the 2025-01 slope, IBD-run (C1) MPV - 2 sigma,
// and C1 / C5 thresholds with O (THR < MPV - 2 sigma) / X and the muon fraction below THR from the C1 Landau(x)Gauss fit.
// Output: results/ibd_background/VetoPMT_THRCheck.pdf and tables/thr_check.txt
static const char* TAB = "results/misc/veto_pmt_history/tables/";
static const char* HIS = "results/misc/veto_pmt_history/";
static const int PIDS[30] = {38, 27, 24, 9, 15, 30, 4, 5, 18, 2, 1, 3, 33, 12, 10, 7, 8, 19, 28, 29, 26, 11, 23, 25, 21, 13, 16, 17, 20, 6};
static const int VETO[30] = {1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 15, 15, 14, 14, 13, 13};

struct Fit { bool ok = false; int ch = -1, thr = -1; double hv = 0, mpv = 0, sig = 0; };

// muon fraction below thr for the C1 IBD-run spectrum of channel ch, from its Landau(x)Gauss fit
static double lossBelow(TFile& f, int ch, double thr) {
    TH1D* h = (TH1D*)f.Get(Form("sat_%d", ch)); if (!h) return -1;
    h = (TH1D*)h->Clone(Form("loss_%d", ch)); h->Rebin(2);
    LGFit r = langausFit(h, Form("loss_%d", ch)); if (!r.ok || r.g <= 0) return -1;   // Landau fallback: no full shape
    double tot = r.f->Integral(0, 20 * r.mpv, 1e-6); return tot > 0 ? r.f->Integral(0, thr, 1e-6) / tot : -1;
}

void VetoThrTable() {
    TH1::AddDirectory(false);
    std::map<int, std::map<int, Fit>> F;   // run -> pid -> fit
    std::ifstream in(Form("%slandau_fits.txt", TAB)); std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line); std::string per; int run, ch, pid, ndf; double hv, thr, N, mpv, emp, sig, chi2;
        ss >> per >> run >> ch >> pid >> hv >> thr >> N >> mpv >> emp >> sig >> chi2 >> ndf;
        Fit x; x.ok = true; x.ch = ch; x.thr = (int)thr; x.hv = hv; x.mpv = mpv; x.sig = sig; F[run][pid] = x;
    }
    // slope of ln MPV vs ln HV from the 2025-01 scan (runs 1446-1451, Type A)
    std::map<int, double> slope; const int scan[6] = {1451, 1450, 1449, 1448, 1447, 1446};
    for (int k = 0; k < 18; k++) { int pid = PIDS[k] == 33 ? 22 : PIDS[k]; double sx = 0, sy = 0, sxx = 0, sxy = 0; int n = 0;
        for (int r : scan) if (F[r].count(pid) && F[r][pid].mpv > 150) { double x = log(F[r][pid].hv), y = log(F[r][pid].mpv); sx += x; sy += y; sxx += x * x; sxy += x * y; n++; }
        if (n >= 3) slope[PIDS[k]] = (n * sxy - sx * sy) / (n * sxx - sx * sx); }

    TFile fC1(Form("%sunderground_C1_4288_4333.root", HIS));
    std::ofstream o(Form("%sthr_check.txt", TAB));
    o << "# rule THR = MPV - 2 sigma (sigma = Landau width). test = 2025-04 run 1950; IBD C1 = runs 4288-4333 (22 runs), C5 = runs 4347-4363 (17 runs), same HV\n";
    o << "# veto pmt pid type HVtest lim_test HVibd lim_test_scaled lim_ibd THR_C1 ok_C1 loss_C1 THR_C5 ok_C5 loss_C5  (lim = MPV - 2 sigma; loss = muon fraction below THR, -1 = no fit)\n";

    TCanvas* cv = new TCanvas("cThr", "", 1900, 1300);
    TLatex t; t.SetNDC(); t.SetTextFont(132); t.SetTextAlign(22);
    t.SetTextSize(0.024); t.DrawLatex(0.5, 0.968, "VETO PMT threshold rule THR = MPV #minus 2#sigma:  2025-04 VETO test vs present IBD runs");
    std::vector<double> x = {0.035, 0.08, 0.125, 0.18, 0.255, 0.33, 0.405, 0.48, 0.555, 0.635, 0.715, 0.785, 0.865, 0.945};
    const char* h1[14] = {"VETO", "PMT", "PID", "HV", "MPV #minus 2#sigma", "HV", "scaled test", "MPV #minus 2#sigma", "THR", "THR/(MPV #minus 2#sigma)", "loss", "THR", "THR/(MPV #minus 2#sigma)", "loss"};
    const char* h0[4] = {"2025-04 test (1950)", "IBD run (C1 fit)", "C1 (4288-4333)", "C5 (4347-4363, now)"};
    double hx[4] = {0.22, 0.405, 0.635, 0.865};
    t.SetTextSize(0.019); for (int j = 0; j < 4; j++) t.DrawLatex(hx[j], 0.935, h0[j]);
    t.SetTextSize(0.018); for (int j = 0; j < 14; j++) t.DrawLatex(x[j], 0.91, h1[j]);
    TLine* l = new TLine(0.015, 0.895, 0.985, 0.895); l->SetNDC(); l->Draw();
    int nO1 = 0, nO5 = 0, nDef = 0;
    for (int k = 0; k < 30; k++) {
        int pid = PIDS[k]; bool A = k < 18; double y = 0.88 - (k + 0.5) * 0.027;
        if (k == 18) { TLine* s = new TLine(0.015, y + 0.0138, 0.985, y + 0.0138); s->SetNDC(); s->SetLineColor(kGray + 1); s->Draw(); }
        int tpid = pid == 33 ? 22 : pid;   // PID 33 replaced PID 22 after the test
        bool hT = A && F[1950].count(tpid) && pid != 33; Fit T = hT ? F[1950][tpid] : Fit();
        Fit c1 = F[9999].count(pid) ? F[9999][pid] : Fit(), c5 = F[9998].count(pid) ? F[9998][pid] : Fit();
        double limT = T.mpv - 2 * T.sig, limS = hT && slope.count(pid) ? limT * pow(c1.hv / T.hv, slope[pid]) : 0, lim = c1.mpv - 2 * c1.sig;
        bool na = !c1.ok || c1.mpv < c1.thr || lim <= 0;   // no usable C1 fit: MPV below THR or MPV - 2 sigma <= 0
        bool ok1 = !na && c1.thr < lim, ok5 = !na && c5.ok && c5.thr < lim;
        auto mark = [&](int thr, bool ok) { return na ? TString("n/a") : TString(Form("%s %.2f", ok ? "O" : "X", thr / lim)); };
        double ls1 = c1.ok ? lossBelow(fC1, c1.ch, c1.thr) : -1, ls5 = c1.ok && c5.ok ? lossBelow(fC1, c1.ch, c5.thr) : -1;
        auto pct = [](double v) { return v < 0 ? TString("#minus") : v < 0.0005 ? TString("<0.1%") : TString(Form("%.1f%%", 100 * v)); };
        std::vector<TString> v = {Form("#%d", VETO[k]), k % 2 ? "2" : "1", Form("%d", pid), hT ? Form("%.0f", T.hv) : "#minus", hT ? Form("%.0f", limT) : "#minus",
                                  Form("%.0f", c1.hv), limS > 0 ? Form("%.0f", limS) : "#minus", Form("%.0f", lim),
                                  Form("%d", c1.thr), mark(c1.thr, ok1), na ? TString("#minus") : pct(ls1), Form("%d", c5.thr), mark(c5.thr, ok5), na ? TString("#minus") : pct(ls5)};
        for (int j = 0; j < 14; j++) {
            t.SetTextSize(0.0175); t.SetTextColor(kBlack);
            if (j == 9) t.SetTextColor(na ? kGray + 1 : ok1 ? kGreen + 2 : kRed + 1);
            if (j == 12) t.SetTextColor(na ? kGray + 1 : ok5 ? kGreen + 2 : kRed + 1);
            t.DrawLatex(x[j], y, v[j]);
        }
        o << Form("%d %d %d %s %.0f %.1f %.0f %.1f %.1f %d %s %.4f %d %s %.4f\n", VETO[k], k % 2 + 1, pid, A ? "A" : "B", T.hv, hT ? limT : 0., c1.hv, limS, lim, c1.thr, ok1 ? "O" : "X", ls1, c5.thr, ok5 ? "O" : "X", ls5);
        nDef++; nO1 += ok1; nO5 += ok5;
    }
    t.SetTextColor(kGray + 2); t.SetTextSize(0.016); t.SetTextAlign(12);
    t.DrawLatex(0.02, 0.058, "MPV, #sigma (Landau width): Landau(x)Gauss fits.  test: 2025-04 run 1950 (Type A only; PID 22 replaced by PID 33 after the test).");
    t.DrawLatex(0.02, 0.036, "scaled to IBD HV: test-run MPV #minus 2#sigma multiplied by (HV_{IBD} / HV_{test})^{slope}, slope from the 2025-01 HV scan.");
    t.SetTextSize(0.0145); t.DrawLatex(0.02, 0.014, Form("O: THR < measured IBD-run MPV #minus 2#sigma (C1 fit); number = THR / (MPV #minus 2#sigma); n/a: C1 MPV < THR or MPV #minus 2#sigma #leq 0.  loss: muon fraction below THR from the C1 fit.   O: C1 %d/%d, C5 %d/%d", nO1, nDef, nO5, nDef));
    TString svg = "results/ibd_background/VetoPMT_THRCheck.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/VetoPMT_THRCheck.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("-> results/ibd_background/VetoPMT_THRCheck.pdf, %sthr_check.txt  (O: C1 %d/%d, C5 %d/%d)\n", TAB, nO1, nDef, nO5, nDef);
}

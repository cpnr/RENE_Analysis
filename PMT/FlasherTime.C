#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// Time correlation of ordinary events (Step2 T_Event, E > 0.5 MeV) with flashers (PMT B saturated alone, E < 6 MeV) and with
// A and B saturated muons: rate of events after / before a trigger, per trigger per us, divided by the singles rate.
// Page 2: raw waveforms of events 1-3 us after a flasher. Output: results/ibd_background/FlasherTime.pdf
void FlasherTime(int nWave = 6) {
    TH1D::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    const int runs[6] = {4288, 4289, 4290, 4331, 4332, 4333};
    std::vector<double> xb; for (int i = 0; i <= 50; i++) xb.push_back(std::pow(10., 5. * i / 50));   // 1 us - 100 ms
    TH1D* h[2][2]; for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++) h[k][d] = new TH1D(Form("h%d%d", k, d), "", 50, xb.data());
    double ntr[2] = {0}, nsing = 0, live = 0;
    struct W { int run, sub, evt; double dt; }; std::vector<W> wv;
    for (int r : runs) {
        TFile f(Form(SAMPLE_DIR "Step2/step2_Run%06d.root", r)); if (f.IsZombie()) continue;
        live += ((TTree*)f.Get("T_Counts"))->GetEntries() * 60.0;
        std::vector<double> trg[2];
        for (const char* tn : {"T_Saturated", "T_Muon"}) {
            TTree* u = (TTree*)f.Get(tn); EventID c0, c1; u->SetBranchStatus("*", 0); u->SetBranchStatus("ch0", 1); u->SetBranchStatus("ch1", 1);
            u->SetBranchAddress("ch0", &c0); u->SetBranchAddress("ch1", &c1);
            for (Long64_t i = 0; i < u->GetEntries(); i++) { u->GetEntry(i); double E = NpeToMeV(std::max(0.0, c0._qsum) + std::max(0.0, c1._qsum));
                if (!c0._saturate && c1._saturate && E < 6) trg[0].push_back(c0._timestamp * DAQ_NS_TO_US);
                else if (c0._saturate && c1._saturate) trg[1].push_back(c0._timestamp * DAQ_NS_TO_US); }
        }
        for (int k = 0; k < 2; k++) { std::sort(trg[k].begin(), trg[k].end()); ntr[k] += trg[k].size(); }
        TTree* t = (TTree*)f.Get("T_Event"); Double_t tu; Float_t q0, q1; Int_t ev, sb;
        t->SetBranchStatus("*", 0); for (auto b : {"t_us", "q0", "q1", "evt_id", "sub_id"}) t->SetBranchStatus(b, 1);
        t->SetBranchAddress("t_us", &tu); t->SetBranchAddress("q0", &q0); t->SetBranchAddress("q1", &q1); t->SetBranchAddress("evt_id", &ev); t->SetBranchAddress("sub_id", &sb);
        const double thr = MeVToNpe(0.5);
        for (Long64_t i = 0; i < t->GetEntries(); i++) {
            t->GetEntry(i); if (std::max(0.f, q0) + std::max(0.f, q1) < thr) continue; nsing++;
            for (int k = 0; k < 2; k++) {
                auto it = std::lower_bound(trg[k].begin(), trg[k].end(), tu);
                if (it != trg[k].begin()) { double dt = tu - *(it - 1); if (dt > 0) h[k][0]->Fill(dt);
                    if (k == 0 && dt > 1 && dt < 3 && (int)wv.size() < nWave) wv.push_back({r, sb, ev, dt}); }
                if (it != trg[k].end()) { double dt = *it - tu; if (dt > 0) h[k][1]->Fill(dt); }
            }
        }
    }
    const double rs = nsing / live * 1e-6;   // singles per us
    for (int k = 0; k < 2; k++) for (int d = 0; d < 2; d++) { TH1D* g = h[k][d]; g->Sumw2();
        for (int b = 1; b <= g->GetNbinsX(); b++) { double s = 1. / (ntr[k] * g->GetBinWidth(b) * rs); g->SetBinContent(b, g->GetBinContent(b) * s); g->SetBinError(b, g->GetBinError(b) * s); } }
    TCanvas* cv = new TCanvas("cFT", "", 2000, 750); cv->Divide(2, 1, 0.004, 0.004);
    const char* ttl[2] = {"Events after the trigger;#Deltat = t_{event} #minus t_{trigger} [#mus];Rate / singles rate", "Events before the trigger;#Deltat = t_{trigger} #minus t_{event} [#mus];Rate / singles rate"};
    for (int d = 0; d < 2; d++) {
        cv->cd(d + 1); gPad->SetLogx(); gPad->SetLogy(); gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.09);
        TH1D* a = h[1][d]; a->SetTitle(ttl[d]); a->SetMinimum(0.3); a->SetMaximum(5e4);
        a->GetXaxis()->SetTitleSize(0.05); a->GetYaxis()->SetTitleSize(0.05); a->GetXaxis()->SetLabelSize(0.045); a->GetYaxis()->SetLabelSize(0.045); a->GetXaxis()->SetTitleOffset(1.2);
        a->SetLineColor(kAzure + 2); a->SetMarkerColor(kAzure + 2); h[0][d]->SetLineColor(kRed + 1); h[0][d]->SetMarkerColor(kRed + 1);
        a->SetLineWidth(2); h[0][d]->SetLineWidth(2); a->Draw("HIST E"); h[0][d]->Draw("HIST E SAME");
        TLine* one = new TLine(1, 1, 1e5, 1); one->SetLineStyle(2); one->Draw();
        TLegend* lg = new TLegend(0.55, 0.76, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
        lg->AddEntry(h[0][d], "Flasher", "l"); lg->AddEntry(a, "Muon (A and B saturated)", "l"); lg->Draw(); gPad->RedrawAxis();
    }
    TString p1 = "results/ibd_background/FlasherTime_p1.svg"; cv->Print(p1, "svg");
    // page 2: waveforms of events 1-3 us after a flasher
    TCanvas* cw = new TCanvas("cFW", "", 2100, 1250); cw->Divide(3, 2, 0.004, 0.004); int k = 0;
    for (auto& w : wv) {
        char rs6[16]; sprintf(rs6, "%06d", w.run);
        TChain c("Event"); c.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs6).Data(), rs6, w.sub));
        std::vector<unsigned short> *w0 = nullptr, *w1 = nullptr; c.SetBranchStatus("*", 0); c.SetBranchStatus("F_Waveform_0", 1); c.SetBranchStatus("F_Waveform_1", 1);
        c.SetBranchAddress("F_Waveform_0", &w0); c.SetBranchAddress("F_Waveform_1", &w1); if (c.GetEntry(w.evt) <= 0 || !w0 || w0->empty()) continue;
        cw->cd(++k); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10);
        int n = w0->size(); TH1D* hA = new TH1D(Form("wA%d", k), Form("%.1f #mus after a flasher: run %d, subrun %d, event %d;Time [ns];ADC", w.dt, w.run, w.sub, w.evt), n, 0, 2. * n);
        TH1D* hB = (TH1D*)hA->Clone(Form("wB%d", k));
        for (int j = 0; j < n; j++) { hA->SetBinContent(j + 1, (*w0)[j]); hB->SetBinContent(j + 1, (*w1)[j]); }
        hA->SetLineColor(kAzure + 2); hB->SetLineColor(kRed + 1); hA->SetLineWidth(2); hB->SetLineWidth(2);
        double lo = std::min(hA->GetMinimum(), hB->GetMinimum()), hi = std::max(hA->GetMaximum(), hB->GetMaximum()); hA->SetMinimum(lo - 0.1 * (hi - lo)); hA->SetMaximum(hi + 0.3 * (hi - lo));
        hA->GetXaxis()->SetTitleSize(0.05); hA->GetYaxis()->SetTitleSize(0.05); hA->GetXaxis()->SetLabelSize(0.045); hA->GetYaxis()->SetLabelSize(0.045); hA->GetYaxis()->SetTitleOffset(1.4);
        hA->Draw("HIST"); hB->Draw("HIST SAME");
        if (k == 1) { TLegend* lg = new TLegend(0.60, 0.80, 0.95, 0.89); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
            lg->AddEntry(hA, "PMT A", "l"); lg->AddEntry(hB, "PMT B", "l"); lg->Draw(); }
        gPad->RedrawAxis();
    }
    TString p2 = "results/ibd_background/FlasherTime_p2.svg"; cw->Print(p2, "svg");
    for (TString p : {p1, p2}) gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", p.Data(), p.Data(), p.Data(), p.Data()));
    gSystem->Exec(Form("pdfunite %s.pdf %s.pdf results/ibd_background/FlasherTime.pdf && rm -f %s.pdf %s.pdf", p1.Data(), p2.Data(), p1.Data(), p2.Data()));
    // integrated excess per trigger
    const double lo[4] = {1, 10, 150, 1000}, hi[4] = {10, 150, 1000, 10000}; const char* nm[2] = {"flasher", "muon"}; const char* dn[2] = {"after", "before"};
    for (int kk = 0; kk < 2; kk++) for (int d = 0; d < 2; d++) { printf("%-7s %-6s:", nm[kk], dn[d]);
        for (int j = 0; j < 4; j++) { double ex = 0, e2 = 0; for (int b = 1; b <= 50; b++) { double c = h[kk][d]->GetBinCenter(b); if (c < lo[j] || c >= hi[j]) continue; double w = h[kk][d]->GetBinWidth(b) * rs;
                ex += (h[kk][d]->GetBinContent(b) - 1) * w; e2 += std::pow(h[kk][d]->GetBinError(b) * w, 2); }
            printf("  %g-%g us: %+.5f +- %.5f", lo[j], hi[j], ex, std::sqrt(e2)); } printf("   (excess events per trigger)\n"); }
    printf("-> results/ibd_background/FlasherTime.pdf  (%d waveforms)\n", k);
}

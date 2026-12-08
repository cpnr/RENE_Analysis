#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PMT A/B pulse peak and saturation vs charge from PRD raw waveforms (Step1 leaves _max = 0).
// Saturated events are tagged as muons (mu_type 2) in Step1, so a channel that clips at Gd energies biases B/A.
static const int NR = 2;
static const double ADC_PER_NPE = 45.87;   // Step1: integral [ADC x sample] / NPE (DT_NS, 2500 mV / 4096, 50 ohm, CHARGE_TO_NPE)

void PMTPeakADC(int srcRun = 4230, int ibdRun = 4331, int s0 = 10, int nsub = 20) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    int runs[NR] = {srcRun, ibdRun};
    TString nm[NR] = {TString::Format("Cf %d", srcRun), TString::Format("IBD %d", ibdRun)};
    TProfile *pPk[NR][2], *pSat[NR][2], *pRat[NR][2];   // [run][ch] peak vs Q, P(sat) vs Q; pRat[run][all, no-sat] B/A vs E
    for (int r = 0; r < NR; r++) {
        for (int c = 0; c < 2; c++) {
            pPk[r][c] = new TProfile(Form("pk%d%d", r, c), "", 30, 0, 3000);
            pSat[r][c] = new TProfile(Form("st%d%d", r, c), "", 30, 0, 3000);
            pRat[r][c] = new TProfile(Form("rt%d%d", r, c), "", 18, 1, 10);
        }
        char rs[16]; sprintf(rs, "%06d", runs[r]);
        for (int s = s0; s < s0 + nsub; s++) {
            TFile f(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (f.IsZombie()) continue;
            TTree* t = (TTree*)f.Get("Event"); if (!t) continue;
            std::vector<unsigned short>* w[2] = {nullptr, nullptr};
            t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1);
            t->SetBranchAddress("F_Waveform_0", &w[0]); t->SetBranchAddress("F_Waveform_1", &w[1]);
            for (Long64_t i = 0; i < t->GetEntries(); i++) {
                t->GetEntry(i);
                double q[2], pk[2]; bool sat[2];
                bool ok = true;
                for (int c = 0; c < 2; c++) {
                    if (!w[c] || w[c]->size() < 200) { ok = false; break; }
                    const auto& v = *w[c]; int n = v.size();
                    double ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
                    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k;
                    double sum = 0; for (int k = std::max(0, im - 30); k < std::min(n, im + 220); k++) sum += v[k] - ped;
                    q[c] = sum / ADC_PER_NPE; pk[c] = v[im]; sat[c] = v[im] >= 4095;
                }
                if (!ok || q[0] < 5 || q[1] < 5) continue;
                double E = NpeToMeV(q[0] + q[1]); if (E > 12) continue;   // drop muons through the target
                for (int c = 0; c < 2; c++) { pPk[r][c]->Fill(q[c], pk[c]); pSat[r][c]->Fill(q[c], sat[c] ? 1 : 0); }
                pRat[r][0]->Fill(E, q[1] / q[0]); if (!sat[0] && !sat[1]) pRat[r][1]->Fill(E, q[1] / q[0]);
            }
        }
        for (int c = 0; c < 2; c++) {
            printf("%s PMT %s:", nm[r].Data(), c ? "B" : "A");
            for (int b = 1; b <= 30; b += 2) if (pPk[r][c]->GetBinEntries(b) > 20) printf(" Q%.0f pk%.0f sat%.3f |", pPk[r][c]->GetBinCenter(b), pPk[r][c]->GetBinContent(b), pSat[r][c]->GetBinContent(b));
            printf("\n");
        }
        printf("%s B/A vs E (all / no-sat):", nm[r].Data());
        for (int b = 1; b <= 18; b++) if (pRat[r][0]->GetBinEntries(b) > 20) printf(" %.1f:%.3f/%.3f", pRat[r][0]->GetBinCenter(b), pRat[r][0]->GetBinContent(b), pRat[r][1]->GetBinContent(b));
        printf("\n");
    }

    TCanvas* cv = new TCanvas("cP", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    auto pad = []() { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.06); };
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.45); h->GetXaxis()->SetNdivisions(505); };
    int col[2] = {kBlack, kAzure + 2};
    auto st = [&](TProfile* p, int r, int c) { p->SetLineColor(col[c]); p->SetMarkerColor(col[c]); p->SetLineWidth(2); p->SetMarkerStyle(r ? 24 : 20); p->SetMarkerSize(1.0); };
    TLatex tx; tx.SetNDC(); tx.SetTextFont(132); tx.SetTextSize(0.036);
    // 1. mean pulse peak vs channel charge
    cv->cd(1); pad();
    TH1D* f1 = new TH1D("f1", ";Charge of one PMT [NPE];Mean pulse peak [ADC]", 10, 0, 3000); ax(f1); f1->SetMinimum(0); f1->SetMaximum(6200); f1->Draw("AXIS");
    TLegend* l1 = new TLegend(0.18, 0.76, 0.96, 0.93); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.036); l1->SetNColumns(2);
    for (int r = 0; r < NR; r++) for (int c = 0; c < 2; c++) { st(pPk[r][c], r, c); pPk[r][c]->Draw("E same"); l1->AddEntry(pPk[r][c], Form("%s, PMT %s", nm[r].Data(), c ? "B" : "A"), "lp"); }
    TLine* l4 = new TLine(0, 4095, 3000, 4095); l4->SetLineStyle(2); l4->SetLineColor(kGray + 2); l4->Draw(); l1->Draw();
    tx.DrawLatex(0.50, 0.17, "dashed: 4095 ADC (12-bit)"); gPad->RedrawAxis();
    // 2. saturated fraction vs channel charge
    cv->cd(2); pad();
    TH1D* f2 = new TH1D("f2", ";Charge of one PMT [NPE];Fraction with a sample at 4095", 10, 0, 3000); ax(f2); f2->SetMinimum(0); f2->SetMaximum(1.45); f2->Draw("AXIS");
    TLegend* l2 = new TLegend(0.18, 0.76, 0.96, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.036); l2->SetNColumns(2);
    for (int r = 0; r < NR; r++) for (int c = 0; c < 2; c++) { st(pSat[r][c], r, c); pSat[r][c]->Draw("E same"); l2->AddEntry(pSat[r][c], Form("%s, PMT %s", nm[r].Data(), c ? "B" : "A"), "lp"); }
    l2->Draw(); gPad->RedrawAxis();
    // 3. B/A vs total energy, all and without saturated events
    cv->cd(3); pad();
    TH1D* f3 = new TH1D("f3", ";Total energy [MeV];<Q(B) / Q(A)>", 10, 1, 10); ax(f3); f3->SetMinimum(0.6); f3->SetMaximum(3.2); f3->Draw("AXIS");
    TLegend* l3 = new TLegend(0.18, 0.76, 0.96, 0.93); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.036); l3->SetNColumns(2);
    int cr[NR] = {kRed + 1, kAzure + 2};
    for (int r = 0; r < NR; r++) for (int k = 0; k < 2; k++) { TProfile* p = pRat[r][k]; p->SetLineColor(cr[r]); p->SetMarkerColor(cr[r]); p->SetLineWidth(2); p->SetMarkerStyle(k ? 24 : 20); p->Draw("E same");
        l3->AddEntry(p, Form("%s, %s", nm[r].Data(), k ? "no saturation" : "all"), "lp"); }
    l3->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/PMTPeakADC.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/PMTPeakADC.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
}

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
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// Raw FADC waveforms (PRD) of inner PMT A and B for flasher candidates (B saturated alone, E < 6 MeV)
// and, for comparison, muons with A and B saturated. Output: results/ibd_background/FlasherWaveforms.pdf
void FlasherWaveform(int run = 4331, int nFl = 6, int nMu = 3) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, "");
    gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    char rs[16]; sprintf(rs, "%06d", run);
    struct Ev { int sub; Long64_t i; double E; bool fl; };
    std::vector<Ev> ev; int nf = 0, nm = 0;
    for (int s = 0; s < 1441 && (nf < nFl || nm < nMu); s++) {
        TFile f1(Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", rs, s)); if (f1.IsZombie()) continue;
        TTree* t = (TTree*)f1.Get("T_Event"); EventID c0, c1; t->SetBranchAddress("ch0", &c0); t->SetBranchAddress("ch1", &c1);
        for (Long64_t i = 0; i < t->GetEntries() && (nf < nFl || nm < nMu); i++) { t->GetEntry(i);
            double E = NpeToMeV(std::max(0.0, c0._qsum) + std::max(0.0, c1._qsum));
            if (!c0._saturate && c1._saturate && E < 6 && nf < nFl) { ev.push_back({s, i, E, true}); nf++; }
            else if (c0._saturate && c1._saturate && nm < nMu) { ev.push_back({s, i, E, false}); nm++; } }
    }
    std::vector<TString> pages;
    for (int pg = 0; pg < 2; pg++) {
        TCanvas* cv = new TCanvas(Form("cW%d", pg), "", 2100, pg ? 650 : 1250); cv->Divide(3, pg ? 1 : 2, 0.004, 0.004);
        int k = 0;
        for (auto& e : ev) { if (e.fl != (pg == 0)) continue;
            TChain c("Event"); c.Add(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, e.sub));
            std::vector<unsigned short> *w0 = nullptr, *w1 = nullptr;
            c.SetBranchStatus("*", 0); c.SetBranchStatus("F_Waveform_0", 1); c.SetBranchStatus("F_Waveform_1", 1);
            c.SetBranchAddress("F_Waveform_0", &w0); c.SetBranchAddress("F_Waveform_1", &w1); c.GetEntry(e.i);
            if (!w0 || !w1 || w0->empty()) continue;
            cv->cd(++k); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10);
            int n = w0->size(); TH1D* hA = new TH1D(Form("A%d%d", pg, k), Form("%s: run %d, subrun %d, event %lld, E = %.1f MeV;Time [ns];ADC", e.fl ? "Flasher candidate" : "Muon (A and B saturated)", run, e.sub, e.i, e.E), n, 0, 2. * n);
            TH1D* hB = (TH1D*)hA->Clone(Form("B%d%d", pg, k));
            for (int j = 0; j < n; j++) { hA->SetBinContent(j + 1, (*w0)[j]); hB->SetBinContent(j + 1, (*w1)[j]); }
            hA->SetLineColor(kAzure + 2); hB->SetLineColor(kRed + 1); hA->SetLineWidth(2); hB->SetLineWidth(2);
            hA->SetMinimum(0); hA->SetMaximum(4096 * 1.25); hA->GetXaxis()->SetRangeUser(250, 900);
            for (TH1* h : {(TH1*)hA}) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.4); }
            hA->Draw("HIST"); hB->Draw("HIST SAME");
            TLine* l = new TLine(250, 4095, 900, 4095); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw();
            if (k == 1) { TLegend* lg = new TLegend(0.60, 0.80, 0.95, 0.89); lg->SetNColumns(2); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
                lg->AddEntry(hA, "PMT A", "l"); lg->AddEntry(hB, "PMT B", "l"); lg->Draw(); }
            gPad->RedrawAxis();
        }
        TString svg = Form("results/ibd_background/FlasherWaveforms_p%d.svg", pg); cv->Print(svg, "svg");
        gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o %s.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data(), svg.Data()));
        pages.push_back(svg + ".pdf");
    }
    gSystem->Exec(Form("pdfunite %s %s results/ibd_background/FlasherWaveforms.pdf && rm -f %s %s", pages[0].Data(), pages[1].Data(), pages[0].Data(), pages[1].Data()));
    printf("-> results/ibd_background/FlasherWaveforms.pdf (%d flasher, %d muon)\n", nf, nm);
}

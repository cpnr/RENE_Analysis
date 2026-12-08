#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cmath>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"

// Our nGd candidates (<tag> runs, candidate - acci) against the expected IBD signal (results/misc/ibd_status/ibd_signal_shape.root, Vogel-Engel):
// (a) prompt spectrum with the expected IBD at sExp /day, (b) prompt shape of the fast dT component vs the IBD shape,
// (c) dT with the fast (tau 26 us) + slow (tau 183 us) decomposition and the IBD expectation. -> results/ibd_background/IBDvsExpected_nGd.pdf
void IBDvsExpected(const char* tag = "AllRuns75", double days = 107.75, double sExp = 0.6, double sLo = 0.5, double sHi = 0.7, double sTDR = 1.1, double tauF = 26, double tauS = 183) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetErrorX(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    const double sc = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    TFile f(Form("%sStep3/step4_Run%s_nGd.root", SAMPLE_DIR, tag)); TFile fs("results/misc/ibd_status/ibd_signal_shape.root");
    TH1D* sigF = (TH1D*)fs.Get("hPrompt");   // unit area, 0.05 MeV bins 1.0-10
    TH1D* sig = new TH1D("sig", "", 36, 1.2, 10.2); for (int b = 1; b <= sigF->GetNbinsX(); b++) sig->Fill(sigF->GetBinCenter(b), sigF->GetBinContent(b)); sig->Scale(1. / sig->Integral());   // 0.25 MeV bins from the 1.2 MeV threshold (last bin reaches 10.2, empty above 10)
    TH1D *hP[2], *hF[2], *hS[2], *hT[2];
    for (int o = 0; o < 2; o++) { hP[o] = new TH1D(Form("P%d", o), "", 36, 1.2, 10.2); hF[o] = new TH1D(Form("F%d", o), "", 36, 1.2, 10.2); hS[o] = new TH1D(Form("S%d", o), "", 36, 1.2, 10.2); hT[o] = new TH1D(Form("T%d", o), "", 20, 0, 100);
        for (TH1D* h : {hP[o], hF[o], hS[o], hT[o]}) h->Sumw2();
        TTree* t = (TTree*)f.Get(o ? "T_IBD_Acci" : "T_IBD"); IBD_Pair p; t->SetBranchAddress("pair", &p);
        for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); double ep = NpeToMeV(p._s1_energy), dt = o ? p._dt_coinc - DT_ACCI_US : p._dt_coinc;
            hP[o]->Fill(ep); hT[o]->Fill(dt); if (dt >= 2 && dt < 30) hF[o]->Fill(ep); else if (dt >= 30 && dt < 100) hS[o]->Fill(ep); } }
    auto net = [&](TH1D* c, TH1D* a) { TH1D* h = (TH1D*)c->Clone(); h->Add(a, -sc); h->Scale(1. / days); return h; };
    TH1D *P = net(hP[0], hP[1]), *T = net(hT[0], hT[1]), *F = net(hF[0], hF[1]), *S = net(hS[0], hS[1]);
    auto ax = [](TH1* h) { h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetYaxis()->SetTitleOffset(1.4); };
    auto pad = [] { gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.13); gPad->SetTopMargin(0.05); };
    TCanvas* cv = new TCanvas("cIE", "", 2100, 700); cv->Divide(3, 1, 0.003, 0.003);
    // (a) prompt spectrum, log y, with the expected IBD
    cv->cd(1); pad(); gPad->SetLogy();
    double nP = P->Integral(); TH1D* Pd = (TH1D*)P->Clone("Pd"); Pd->Scale(1, "width");   // per MeV, so panels with different bins share one scale
    Pd->SetLineColor(kBlack); Pd->SetMarkerColor(kBlack); Pd->SetLineWidth(2); ax(Pd); Pd->SetTitle(";Prompt energy [MeV];(Candidate #minus Acci) / day / MeV"); Pd->SetMinimum(5e-3); Pd->SetMaximum(Pd->GetMaximum() * 80); Pd->GetXaxis()->SetRangeUser(1.2, 10); Pd->Draw("HIST E");
    TH1D* sE = (TH1D*)sig->Clone("sE"); sE->Scale(sExp); TH1D* sT = (TH1D*)sig->Clone("sT"); sT->Scale(sTDR);
    TH1D* sB = (TH1D*)sig->Clone("sB"); sB->Scale(sHi); TH1D* sBl = (TH1D*)sig->Clone("sBl"); sBl->Scale(sLo);   // band
    for (TH1D* h : {sE, sT, sB, sBl}) h->Scale(1, "width");
    sB->SetFillColorAlpha(kRed + 1, 0.25); sB->SetLineColor(kRed + 1); sB->SetLineWidth(1); sBl->SetFillColor(kWhite); sBl->SetLineColor(kRed + 1); sBl->SetLineWidth(1);
    sB->Draw("HIST SAME"); sBl->Draw("HIST SAME"); sE->SetLineColor(kRed + 1); sE->SetLineWidth(2); sE->Draw("HIST SAME"); sT->SetLineColor(kRed + 1); sT->SetLineStyle(2); sT->SetLineWidth(2); sT->Draw("HIST SAME"); Pd->Draw("HIST E SAME");
    TLegend* l1 = new TLegend(0.36, 0.62, 0.96, 0.93); l1->SetBorderSize(0); l1->SetFillStyle(0); l1->SetTextSize(0.036);
    l1->AddEntry(Pd, Form("candidates: %.1f / day", nP), "l"); l1->AddEntry(sB, Form("expected IBD %.1f-%.1f /day", sLo, sHi), "f"); l1->AddEntry((TObject*)0, "   (11.3 GW_{th}, with efficiency)", ""); l1->AddEntry(sT, Form("expected IBD %.1f /day", sTDR), "l"); l1->AddEntry((TObject*)0, "   (TDR, 16.8 GW_{th})", ""); l1->Draw(); gPad->RedrawAxis();
    // (b) fast-component prompt spectrum (absolute rate) vs all candidates and the expected IBD: fast = N(2-30) - r N(30-100), r = slow(2-30)/slow(30-100) for tau_S
    cv->cd(2); pad(); gPad->SetLogy();
    double r = (std::exp(-2 / tauS) - std::exp(-30 / tauS)) / (std::exp(-30 / tauS) - std::exp(-100 / tauS));
    double q = (std::exp(-30 / tauF) - std::exp(-100 / tauF)) / (std::exp(-2 / tauF) - std::exp(-30 / tauF));   // fast content beyond 30 us, also removed by the subtraction
    TH1D* Fs = (TH1D*)F->Clone("Fs"); Fs->Add(S, -r); Fs->Scale(1. / (1 - r * q)); double nF = Fs->Integral(); TH1D* Fb = (TH1D*)Fs->Clone("Fb"); Fb->Rebin(2);   // 0.5 MeV for display
    TH1D* Ps = (TH1D*)P->Clone("Ps"); Ps->Rebin(2); TH1D* sg2 = (TH1D*)sig->Clone("sg2"); sg2->Scale(sExp); sg2->Rebin(2);
    for (TH1D* h : {Ps, Fb, sg2}) h->Scale(1, "width");
    Fb->SetLineColor(kAzure + 2); Fb->SetMarkerColor(kAzure + 2); Fb->SetLineWidth(2); Ps->SetLineColor(kGray + 2); Ps->SetLineWidth(2); sg2->SetLineColor(kRed + 1); sg2->SetLineWidth(2);
    ax(Ps); Ps->SetTitle(";Prompt energy [MeV];(Candidate #minus Acci) / day / MeV"); Ps->SetMinimum(5e-3); Ps->SetMaximum(Ps->GetMaximum() * 80); Ps->GetXaxis()->SetRangeUser(1.2, 10); Ps->Draw("HIST"); Fb->Draw("HIST E SAME"); sg2->Draw("HIST SAME");
    TLegend* l2 = new TLegend(0.36, 0.70, 0.96, 0.93); l2->SetBorderSize(0); l2->SetFillStyle(0); l2->SetTextSize(0.036);
    l2->AddEntry(Ps, Form("all candidates: %.1f / day", nP), "l"); l2->AddEntry(Fb, Form("fast #DeltaT component: %.1f / day", nF), "l"); l2->AddEntry((TObject*)0, Form("   (%.0f #mus part subtracted)", tauS), ""); l2->AddEntry(sg2, Form("expected IBD %.1f / day", sExp), "l"); l2->Draw(); gPad->RedrawAxis();
    // (c) dT with fast + slow fit (taus fixed) and the IBD expectation
    cv->cd(3); pad(); gPad->SetLogy();
    T->SetLineColor(kBlack); T->SetMarkerColor(kBlack); T->SetLineWidth(2); ax(T); T->SetTitle(";#DeltaT [#mus];(Candidate #minus Acci) / day / 5 #mus"); T->SetMinimum(5e-3); T->SetMaximum(T->GetMaximum() * 80); T->Draw("HIST E");
    TF1* fe = new TF1("fe", Form("[0]*exp(-x/%g)+[1]*exp(-x/%g)", tauF, tauS), 5, 100); fe->SetParameters(1, 0.5); T->Fit(fe, "QRN");
    TF1* ff = new TF1("ff", Form("[0]*exp(-x/%g)", tauF), 2, 100); ff->SetParameter(0, fe->GetParameter(0)); TF1* fsl = new TF1("fsl", Form("[0]*exp(-x/%g)", tauS), 2, 100); fsl->SetParameter(0, fe->GetParameter(1));
    double fastD = fe->GetParameter(0) * tauF / 5 * (std::exp(-2 / tauF) - std::exp(-100 / tauF)), slowD = fe->GetParameter(1) * tauS / 5 * (std::exp(-2 / tauS) - std::exp(-100 / tauS));
    fe->SetLineColor(kBlack); fe->SetLineWidth(2); fe->SetNpx(300); fe->Draw("SAME"); ff->SetLineColor(kAzure + 2); ff->SetLineStyle(2); ff->SetLineWidth(2); ff->Draw("SAME"); fsl->SetLineColor(kGreen + 2); fsl->SetLineStyle(2); fsl->SetLineWidth(2); fsl->Draw("SAME");
    TF1* fi = new TF1("fi", Form("[0]*exp(-x/%g)", tauF), 2, 100); fi->SetParameter(0, sExp * 5 / tauF / (std::exp(-2 / tauF) - std::exp(-100 / tauF))); fi->SetLineColor(kRed + 1); fi->SetLineWidth(2); fi->Draw("SAME");
    TLegend* l3 = new TLegend(0.28, 0.70, 0.96, 0.93); l3->SetBorderSize(0); l3->SetFillStyle(0); l3->SetTextSize(0.036);
    l3->AddEntry(T, "candidates", "l"); l3->AddEntry(ff, Form("fast, #tau = %.0f #mus: %.1f / day", tauF, fastD), "l"); l3->AddEntry(fsl, Form("slow, #tau = %.0f #mus: %.1f / day", tauS, slowD), "l"); l3->AddEntry(fi, Form("expected IBD %.1f / day", sExp), "l"); l3->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/IBDvsExpected_nGd.svg"; cv->Print(svg, "svg");
    gSystem->Exec(Form("sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' %s && rsvg-convert -f pdf -o results/ibd_background/IBDvsExpected_nGd.pdf %s && rm -f %s", svg.Data(), svg.Data(), svg.Data()));
    printf("candidates %.2f /day; fast %.1f, slow %.1f /day (2-100 us, taus fixed, chi2/ndf %.1f/%d); fast-component shape: %.0f pairs/day, mean %.2f MeV; IBD shape mean %.2f MeV; all-candidate mean %.2f MeV\n",
           P->Integral(), fastD, slowD, fe->GetChisquare(), fe->GetNDF(), nF, Fs->GetMean(), sig->GetMean(), P->GetMean());
    // shape test fast component vs IBD
    double chi = 0; int nd = 0; for (int b = 1; b <= Fs->GetNbinsX(); b++) { double e = Fs->GetBinError(b); if (e <= 0) continue; chi += std::pow(Fs->GetBinContent(b) - nF * sig->GetBinContent(b), 2) / (e * e); nd++; }   // shape only: IBD scaled to the fast-component rate
    printf("fast component vs IBD shape: chi2/ndf = %.1f/%d\n", chi, nd - 1);
}

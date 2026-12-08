#include "VetoTagSpectra.C"

// Poster figure: VETO PMT charge spectra of the three muon tags (inner PMT saturated, >= 2 panels, another panel > 1000 ADC)
// for one PMT, IBD runs C1, unit area, with a Landau (x) Gauss fit of the saturated-tag spectrum. -> results/ibd_background/VetoLandau.pdf
void VetoLandauPoster(int pid = 38) {
    TH1::AddDirectory(false);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetEndErrorSize(0);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132);
    TagSet C1; tgLoad(C1, 4237, 4334);
    int c = -1; for (int k = 0; k < 30; k++) if ((int)C1.pid->GetBinContent(k + 1) == pid) c = k; if (c < 0) { printf("PID %d not found\n", pid); return; }
    const int NT = 3; const char* name[NT] = {"Inner PMT saturated", "2 or more VETO panels", "Other panel > 1000 ADC"}; int col[NT] = {kBlack, kAzure + 2, kGreen + 2};
    TH1D* d[NT]; double ymax = 0;
    for (int t = 0; t < NT; t++) { d[t] = (TH1D*)C1.h[t][c]->Clone(Form("d%d", t)); d[t]->Rebin(4); d[t]->Scale(1. / d[t]->Integral()); ymax = std::max(ymax, d[t]->GetMaximum()); }
    LGFit r = langausFit(d[0], "lgp");
    TCanvas* cv = new TCanvas("cVL", "", 1000, 800); gPad->SetLeftMargin(0.15); gPad->SetRightMargin(0.04); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.05);
    for (int t = 0; t < NT; t++) { d[t]->SetLineColor(col[t]); d[t]->SetLineWidth(3); }
    d[0]->SetTitle(";VETO PMT charge [ADC];Fraction of events"); d[0]->GetXaxis()->SetRangeUser(0, 2000); d[0]->SetMinimum(0); d[0]->SetMaximum(ymax * 1.45);
    d[0]->GetXaxis()->SetTitleSize(0.06); d[0]->GetYaxis()->SetTitleSize(0.06); d[0]->GetXaxis()->SetLabelSize(0.05); d[0]->GetYaxis()->SetLabelSize(0.05); d[0]->GetYaxis()->SetTitleOffset(1.25); d[0]->GetXaxis()->SetNdivisions(505);
    d[0]->Draw("HIST"); for (int t = 1; t < NT; t++) d[t]->Draw("HIST SAME");
    TF1* f = r.f; if (f) { f->SetLineColor(kRed + 1); f->SetLineWidth(2); f->SetNpx(400); f->Draw("SAME"); }
    TLegend* lg = new TLegend(0.45, 0.66, 0.96, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.045);
    for (int t = 0; t < NT; t++) lg->AddEntry(d[t], name[t], "l"); if (f) lg->AddEntry(f, "Landau fit", "l"); lg->Draw(); gPad->RedrawAxis();
    TString svg = "results/ibd_background/VetoLandau.svg"; cv->Print(svg, "svg");
    gSystem->Exec("sed -i -e 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' -e 's/\\&#8722;/\\&#8211;/g' " + svg + " && rsvg-convert -f pdf -o results/ibd_background/VetoLandau.pdf " + svg + " && rm -f " + svg);
    printf("PID %d (channel %d), MPV %.0f, entries %.0f / %.0f / %.0f\n", pid, c, r.mpv, C1.h[0][c]->GetEntries(), C1.h[1][c]->GetEntries(), C1.h[2][c]->GetEntries());
}

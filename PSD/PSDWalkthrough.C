#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TGraph.h"
#include "TBox.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include <vector>
#include <cmath>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/PathCondition.h"

// PSD walkthrough on raw waveforms of one IBD run: (1) pedestal, threshold crossing and CFD-50 % point on example pulses,
// (2) pulses aligned at the threshold crossing vs at the CFD point, (3) why CFD: time walk of the threshold crossing vs amplitude,
// (4) the Qtail / Q windows (ours CFD+80..gate end; PROSPECT CFD+40..120 / -12..120) drawn on example pulses, with the Step2 values.
// Events: gamma-like singles 1.5-3 MeV, |A| < 0.2, no neighbour within 100 us, outside the muon veto.
// Pages are written as single PDFs and merged with the later-step figures into results/ibd_background/PSD_Walkthrough.pdf.
static const double THR = 80;   // F_THR (ADC above pedestal) of both FADC channels

struct W { std::vector<unsigned short> v[2]; double ped[2], amp[2], thr[2], cfd[2], pk[2]; float q[2], qtB[2], qtS[2], qsS[2]; int sub, ev; };

// Step1 logic on one waveform: pedestal (first 100 samples), threshold crossing whose gate holds the maximum, CFD-50 % walking back from the peak
static bool Analyse(const std::vector<unsigned short>& v, double& ped, double& amp, double& thr, double& cfd, double& pk) {
    int n = v.size(); ped = 0; for (int k = 0; k < 100; k++) ped += v[k]; ped /= 100;
    int im = 0; for (int k = 1; k < n; k++) if (v[k] > v[im]) im = k; amp = v[im] - ped; if (amp <= THR || v[im] >= 4095) return false;
    int c = -1; for (int i = 0; i < n; i++) { if (v[i] - ped <= THR) continue; if (im >= i - 10 && im < i + 240) { c = i; break; } while (i < n && v[i] - ped > THR) i++; }
    if (c < 0) return false; thr = c; pk = im;
    double half = 0.5 * amp; cfd = im;
    for (int k = im; k > c - 10 && k > 0; k--) { double y1 = v[k] - ped, y0 = v[k - 1] - ped; if (y0 < half && y1 >= half) { cfd = (y1 > y0) ? (k - 1) + (half - y0) / (y1 - y0) : k; break; } }
    return true;
}
static double Qs(const std::vector<unsigned short>& v, double ped, int a, int b) { double s = 0; for (int k = std::max(0, a); k < std::min((int)v.size(), b); k++) s += v[k] - ped; return s; }

void PSDWalkthrough(int run = 4364, int nsub = 3, int nShow = 10) {
    TH1::AddDirectory(false); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetFrameLineWidth(2); gStyle->SetNumberContours(60);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132, "xyz"); gStyle->SetTitleFont(132, "xyz"); gStyle->SetLegendFont(132); gStyle->SetTitleFont(132, ""); gStyle->SetTitleBorderSize(0); gStyle->SetTitleX(0.5); gStyle->SetTitleAlign(23);
    char rs[16]; sprintf(rs, "%06d", run); std::vector<W> all;
    for (int s = 0; s < nsub; s++) {
        TFile f2(Form("%sStep2/parts/step2_Run%s_sub%05d.root", SAMPLE_DIR, rs, s)); if (f2.IsZombie()) continue;
        TTree* t2 = (TTree*)f2.Get("T_Event"); Int_t ev; Double_t tu, dm; Float_t q0, q1, b0, b1, s0, s1, u0, u1;
        t2->SetBranchAddress("evt_id", &ev); t2->SetBranchAddress("t_us", &tu); t2->SetBranchAddress("dt_mu", &dm); t2->SetBranchAddress("q0", &q0); t2->SetBranchAddress("q1", &q1);
        t2->SetBranchAddress("qtB0", &b0); t2->SetBranchAddress("qtB1", &b1); t2->SetBranchAddress("qtS0", &s0); t2->SetBranchAddress("qtS1", &s1); t2->SetBranchAddress("qsS0", &u0); t2->SetBranchAddress("qsS1", &u1);
        struct S { double t; int i; }; std::vector<S> tt; std::vector<W> cand; std::vector<double> tcand;
        Long64_t N = t2->GetEntries(); std::vector<double> tall(N); for (Long64_t i = 0; i < N; i++) { t2->GetEntry(i); tall[i] = tu; }
        for (Long64_t i = 0; i < N; i++) { t2->GetEntry(i); if (dm >= 0 && dm < MUON_VETO_US) continue; double a = std::max(0.f, q0), b = std::max(0.f, q1); if (a + b <= 10) continue;
            double E = NpeToMeV(a + b), A = (b - a) / (a + b); if (E < 1.5 || E >= 3 || std::fabs(A) >= 0.2) continue;
            if ((i > 0 && tu - tall[i - 1] < 100) || (i + 1 < N && tall[i + 1] - tu < 100)) continue;   // isolated
            W w; w.sub = s; w.ev = ev; w.q[0] = q0; w.q[1] = q1; w.qtB[0] = b0; w.qtB[1] = b1; w.qtS[0] = s0; w.qtS[1] = s1; w.qsS[0] = u0; w.qsS[1] = u1; cand.push_back(w); }
        TFile fr(Form("%s/PRD/PRD_%s.%05d.root", RawRunDir(rs).Data(), rs, s)); if (fr.IsZombie()) continue;
        TTree* t = (TTree*)fr.Get("Event"); std::vector<unsigned short>* wv[2] = {nullptr, nullptr};
        t->SetBranchStatus("*", 0); t->SetBranchStatus("F_Waveform_0", 1); t->SetBranchStatus("F_Waveform_1", 1); t->SetBranchAddress("F_Waveform_0", &wv[0]); t->SetBranchAddress("F_Waveform_1", &wv[1]);
        for (auto& w : cand) { t->GetEntry(w.ev); bool ok = true; for (int c = 0; c < 2; c++) { w.v[c] = *wv[c]; ok &= Analyse(w.v[c], w.ped[c], w.amp[c], w.thr[c], w.cfd[c], w.pk[c]); } if (ok) all.push_back(w); }
    }
    printf("run %d: %zu gamma-like singles with both waveforms\n", run, all.size());
    const char* pn[2] = {"PMT A", "PMT B"}; int col[2] = {kAzure + 2, kRed + 1};
    TString dir = TString(gSystem->TempDirectory()) + "/pw"; gSystem->mkdir(dir, true); std::vector<TString> pages;
    auto save = [&](TCanvas* cv, const char* name) { TString svg = dir + "/" + name + ".svg", pdf = dir + "/" + name + ".pdf"; cv->Print(svg, "svg");
        TString cmd = "sed -i 's/font-family=\"[^\"]*\"/font-family=\"Times New Roman\"/g' " + svg + " && rsvg-convert -f pdf -o " + pdf + " " + svg + " && rm -f " + svg;   // TString, not Form: the paths exceed Form's buffer
        gSystem->Exec(cmd); pages.push_back(pdf); };
    auto ax = [](TH1* h, double ts = 0.055) { h->GetXaxis()->SetTitleSize(ts); h->GetYaxis()->SetTitleSize(ts); h->GetXaxis()->SetLabelSize(ts * 0.9); h->GetYaxis()->SetLabelSize(ts * 0.9); h->GetYaxis()->SetTitleOffset(1.1); };
    auto pad = [] { gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.03); gPad->SetBottomMargin(0.14); gPad->SetTopMargin(0.10); };

    // ---- page 0: index
    { TCanvas* cv = new TCanvas("c0", "", 2100, 1400); TLatex tx; tx.SetTextFont(132); tx.SetTextSize(0.036); tx.SetTextAlign(13);
      tx.DrawLatex(0.05, 0.93, Form("PSD walkthrough, IBD run %d (current PMT state), #gamma-like singles 1.5-3 MeV, |A| < 0.2", run)); tx.SetTextSize(0.030);
      const char* L[] = {"p. 2-3   Step 1   pedestal (first 200 ns), threshold crossing (ped + 80 ADC), CFD-50 % point: 10 pulses, PMT B / PMT A",
                         "p. 4     Step 2   all selected pulses aligned at the threshold crossing vs at the CFD point (density)",
                         "p. 5     Step 3   why CFD: pulse-shape spread after each alignment, and CFD #minus threshold per PMT",
                         "p. 6-7   Step 4   Qtail / Q windows on 10 pulses: total gate, ours (CFD+80..end), PROSPECT (-12..+120, tail +40..+120)",
                         "p. 8-9   Step 5   tail fraction on the IBD runs: candidate vs accidental prompts, cut at the accidental 90 % line",
                         "p. 10-11 Step 6   calibration on AmBe 4221: neutron vs gamma for every method, FOM and rejection",
                         "p. 12    Step 7   all methods on the IBD runs: recoil-like excess per method",
                         "p. 13    Step 8   gamma band per run (stability of the reference)",
                         "p. 14    Step 9   capture time of gamma-like vs recoil-like prompts (fast / slow components)"};
      for (int i = 0; i < 9; i++) tx.DrawLatex(0.05, 0.82 - 0.075 * i, L[i]); save(cv, "pw_00"); }

    // ---- pages 1-2: example pulses with lines
    for (int c = 1; c >= 0; c--) { TCanvas* cv = new TCanvas(Form("c1%d", c), "", 2100, 1400); cv->Divide(5, 2, 0.003, 0.003);
        for (int i = 0; i < nShow && i < (int)all.size(); i++) { W& w = all[i]; cv->cd(i + 1); pad(); int n = w.v[c].size();
            TH1D* h = new TH1D(Form("h%d%d", c, i), Form("%s, event %d;Time [ns];ADC #minus pedestal", pn[c], w.ev), n, 0, 2 * n); for (int k = 0; k < n; k++) h->SetBinContent(k + 1, w.v[c][k] - w.ped[c]);
            double lo = std::max(0., 2 * (w.thr[c] - 50)), hi = std::min(2. * n, 2 * (w.thr[c] + 250)); h->GetXaxis()->SetRangeUser(lo, hi); h->SetMinimum(-0.08 * w.amp[c]); h->SetMaximum(1.75 * w.amp[c]);
            h->SetLineColor(kBlack); h->SetLineWidth(2); ax(h); h->Draw("HIST");
            TLine* lt = new TLine(lo, THR, hi, THR); lt->SetLineStyle(2); lt->SetLineColor(kGray + 2); lt->Draw();
            TLine* l1 = new TLine(2 * w.thr[c], -0.08 * w.amp[c], 2 * w.thr[c], 1.1 * w.amp[c]); l1->SetLineColor(kRed + 1); l1->SetLineWidth(2); l1->Draw();
            TLine* l2 = new TLine(2 * w.cfd[c], -0.08 * w.amp[c], 2 * w.cfd[c], 1.1 * w.amp[c]); l2->SetLineColor(kAzure + 2); l2->SetLineWidth(2); l2->SetLineStyle(7); l2->Draw();
            TLine* lh = new TLine(2 * (w.cfd[c] - 15), 0.5 * w.amp[c], 2 * (w.cfd[c] + 15), 0.5 * w.amp[c]); lh->SetLineColor(kAzure + 2); lh->Draw();
            TLegend* lg = new TLegend(0.36, 0.60, 0.97, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
            lg->AddEntry((TObject*)0, Form("amp %.0f ADC, E %.2f MeV", w.amp[c], NpeToMeV(std::max(0.f, w.q[0]) + std::max(0.f, w.q[1]))), "");
            lg->AddEntry(lt, "threshold: ped + 80 ADC", "l"); lg->AddEntry(l1, Form("thr crossing %.0f ns", 2 * w.thr[c]), "l"); lg->AddEntry(l2, Form("CFD 50 %%: %.1f ns (#Delta %.1f)", 2 * w.cfd[c], 2 * (w.cfd[c] - w.thr[c])), "l"); lg->Draw(); gPad->RedrawAxis(); }
        save(cv, Form("pw_%02d", c == 1 ? 1 : 2)); }

    // ---- page 3: alignment density, threshold vs CFD
    { TCanvas* cv = new TCanvas("c3", "", 2100, 1400); cv->Divide(2, 2, 0.003, 0.003); int ip = 1;
      for (int c = 0; c < 2; c++) for (int m = 0; m < 2; m++) { cv->cd(ip++); pad(); gPad->SetRightMargin(0.12); gPad->SetLogz();
          TH2D* d = new TH2D(Form("d%d%d", c, m), Form("%s, %zu pulses aligned at the %s;Time after the %s [ns];Amplitude / peak", pn[c], all.size(), m ? "CFD-50 % point" : "threshold crossing", m ? "CFD point" : "threshold crossing"), 100, -40, 160, 60, -0.1, 1.1);
          for (auto& w : all) { double t0 = m ? w.cfd[c] : w.thr[c]; int n = w.v[c].size(); for (int k = 0; k < n; k++) { double t = 2 * (k - t0); if (t < -40 || t >= 160) continue; d->Fill(t, (w.v[c][k] - w.ped[c]) / w.amp[c]); } }
          ax(d, 0.05); d->GetZaxis()->SetLabelSize(0.04); d->Draw("COLZ");
          TLine* l0 = new TLine(0, -0.1, 0, 1.1); l0->SetLineColor(kBlack); l0->SetLineStyle(2); l0->Draw(); gPad->RedrawAxis(); }
      save(cv, "pw_03"); }

    // ---- page 4: why CFD: pulse-shape spread per time bin after each alignment, and CFD - threshold per PMT
    { TCanvas* cv = new TCanvas("c4", "", 2100, 1400); cv->Divide(2, 2, 0.003, 0.003);
      for (int c = 0; c < 2; c++) { cv->cd(c + 1); pad();
          TProfile* pr[2]; for (int m = 0; m < 2; m++) { pr[m] = new TProfile(Form("pr%d%d", c, m), "", 100, -40, 160, -1, 2, "s");
              for (auto& w : all) { double t0 = m ? w.cfd[c] : w.thr[c]; int n = w.v[c].size(); for (int k = 0; k < n; k++) { double t = 2 * (k - t0); if (t < -40 || t >= 160) continue; pr[m]->Fill(t, (w.v[c][k] - w.ped[c]) / w.amp[c]); } } }
          TH1D* hs[2]; for (int m = 0; m < 2; m++) { hs[m] = new TH1D(Form("hs%d%d", c, m), Form("%s: spread of the normalised pulse across events;Time after the reference point [ns];rms of amplitude / peak", pn[c]), 100, -40, 160); for (int b = 1; b <= 100; b++) hs[m]->SetBinContent(b, pr[m]->GetBinError(b)); }
          ax(hs[0], 0.05); hs[0]->SetMinimum(0); hs[0]->SetMaximum(0.5); hs[0]->SetLineColor(kRed + 1); hs[0]->SetLineWidth(2); hs[1]->SetLineColor(kAzure + 2); hs[1]->SetLineWidth(2); hs[0]->Draw("HIST"); hs[1]->Draw("HIST SAME");
          double a0 = 0, a1 = 0; for (int b = 1; b <= 100; b++) { a0 += hs[0]->GetBinContent(b); a1 += hs[1]->GetBinContent(b); }
          TLegend* lg = new TLegend(0.40, 0.68, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
          lg->AddEntry(hs[0], Form("threshold alignment, mean rms %.3f", a0 / 100), "l"); lg->AddEntry(hs[1], Form("CFD alignment, mean rms %.3f", a1 / 100), "l"); lg->Draw(); gPad->RedrawAxis(); }
      for (int c = 0; c < 2; c++) { cv->cd(c + 3); pad();
          TH1D* hd = new TH1D(Form("hd%d", c), Form("%s: CFD point #minus threshold crossing;t_{CFD} #minus t_{thr} [ns];Pulses / 2 ns", pn[c]), 70, -20, 120); for (auto& w : all) hd->Fill(2 * (w.cfd[c] - w.thr[c]));
          ax(hd, 0.05); hd->SetLineColor(kBlack); hd->SetLineWidth(2); hd->SetMaximum(hd->GetMaximum() * 1.5); hd->Draw("HIST");
          TLegend* lg = new TLegend(0.45, 0.70, 0.96, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
          lg->AddEntry(hd, Form("mean %.1f ns, rms %.1f ns", hd->GetMean(), hd->GetRMS()), "l"); lg->AddEntry((TObject*)0, c ? "B: a few ns, set by the rise time" : "A: early pickup crosses the threshold first", ""); lg->Draw(); gPad->RedrawAxis(); }
      save(cv, "pw_04"); }

    // ---- pages 5-6: Qtail / Q windows
    for (int c = 1; c >= 0; c--) { TCanvas* cv = new TCanvas(Form("c5%d", c), "", 2100, 1400); cv->Divide(5, 2, 0.003, 0.003);
        for (int i = 0; i < nShow && i < (int)all.size(); i++) { W& w = all[i]; cv->cd(i + 1); pad(); gPad->SetLogy(); int n = w.v[c].size();
            int thr = (int)w.thr[c], s = std::max(0, thr - 10), e = std::min(n, thr + 240), cf = (int)std::lround(w.cfd[c]);
            double Q = Qs(w.v[c], w.ped[c], s, e), f80 = Qs(w.v[c], w.ped[c], cf + 40, e) / Q, fP = Qs(w.v[c], w.ped[c], cf + 20, cf + 60) / Qs(w.v[c], w.ped[c], cf - 6, cf + 60);
            TH1D* h = new TH1D(Form("g%d%d", c, i), Form("%s, event %d;Time [ns];ADC #minus pedestal", pn[c], w.ev), n, 0, 2 * n); for (int k = 0; k < n; k++) h->SetBinContent(k + 1, std::max(0.3, w.v[c][k] - w.ped[c]));
            double lo = std::max(0., 2. * (s - 15)), hi = std::min(2. * n, 2. * (e + 15)); h->GetXaxis()->SetRangeUser(lo, hi); h->SetMinimum(0.5); h->SetMaximum(3e4 * w.amp[c]); h->SetLineColor(kBlack); h->SetLineWidth(2); ax(h); h->Draw("HIST");
            TBox* bq = new TBox(2 * s, 0.5, 2 * e, 1.6 * w.amp[c]); bq->SetFillColorAlpha(kGray, 0.25); bq->SetLineColor(kGray + 2); bq->Draw("l");
            TBox* b80 = new TBox(2 * (cf + 40), 0.5, 2 * e, 1.6 * w.amp[c]); b80->SetFillColorAlpha(kRed, 0.25); b80->SetLineColor(kRed + 1); b80->Draw("l");
            TBox* bPt = new TBox(2 * (cf - 6), 1.8 * w.amp[c], 2 * (cf + 60), 4 * w.amp[c]); bPt->SetFillColorAlpha(kAzure + 1, 0.20); bPt->SetLineColor(kAzure + 2); bPt->Draw("l");
            TBox* bPs = new TBox(2 * (cf + 20), 1.8 * w.amp[c], 2 * (cf + 60), 4 * w.amp[c]); bPs->SetFillColorAlpha(kAzure + 2, 0.45); bPs->SetLineColor(kAzure + 2); bPs->Draw("l");
            TLine* lc = new TLine(2 * w.cfd[c], 0.5, 2 * w.cfd[c], 4 * w.amp[c]); lc->SetLineStyle(7); lc->SetLineColor(kAzure + 2); lc->Draw(); h->Draw("HIST SAME");
            TLegend* lg = new TLegend(0.16, 0.60, 0.97, 0.89); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.036);
            lg->AddEntry(bq, "total gate thr#minus20..+480 ns: Q", "f"); lg->AddEntry(b80, Form("ours CFD+80..end: %.3f (S2 %.3f)", f80, w.qtB[c] / w.q[c]), "f");
            lg->AddEntry(bPt, "PROSPECT total #minus12..+120", "f"); lg->AddEntry(bPs, Form("PROSPECT tail +40..+120: %.3f (S2 %.3f)", fP, w.qsS[c] > 0 ? w.qtS[c] / w.qsS[c] : -1), "f"); lg->Draw(); gPad->RedrawAxis(); }
        save(cv, Form("pw_%02d", c == 1 ? 5 : 6)); }

    // ---- merge with the later-step figures
    TString merged = "results/ibd_background/PSD_Walkthrough.pdf", list; for (auto& p : pages) list += p + " ";
    const char* later[] = {"PSD_IBDpairs_prospect_p50_AB", "PSD_IBDpairs", "PSD_Methods", "PSD_MethodsIBD", "PSD_GammaBand_perRun", "PSD_dT_nGd"};
    for (auto f : later) list += Form("results/ibd_background/%s.pdf ", f);
    gSystem->Exec("pdfunite " + list + merged); printf("-> %s\n", merged.Data());
}

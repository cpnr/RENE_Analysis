// root -l -b -q 'RateMonitor.C("4237,4238,4239")'
#include <TFile.h>
#include <TTree.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLeaf.h>
#include <map>
#include <TCanvas.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <vector>
#include <algorithm>
#include <sstream>
#include <iostream>
#include <cstdio>
#include <cmath>
#include "./essential/PathCondition.h"
#include <TStopwatch.h>
#include "./essential/StepProfiler.h"   // printProgress

// A run's final subrun is flushed with a full buffer of events at run-stop,
// but its recorded duration is truncated to whatever fraction of the normal
// ~60s window elapsed before the stop -- so nEvents/duration spikes to
// several-1000x the real rate. Normal subruns run ~55-65s; only these
// truncated last-subrun artifacts fall much below that (checked: exactly one
// such outlier per run, all <15s), so a floor well under the normal range
// but above jitter is enough to drop just the artifacts.
static const double MIN_SUBRUN_DUR_S = 30.0;

struct SubrunInfo {
    int id; double start_ns, end_ns, dur_s;
    Long64_t nEvents, nVeto, nTarget, nBoth;
    // EventType-based (real TCB hardware trigger decision), vs nVeto/nTarget/nBoth
    // which are the same-panel/OR software proxy computed from F_/S_Triggered.
    // -1 when not available (older monitor summary predates these columns).
    Long64_t nVetoHW, nTargetHW, nBothHW;
    Double_t epoch;      // acquisition time (Unix s), raw FADC mtime
    Double_t gap_s;      // start[i+1]-start[i]; -1 on the last subrun
    Long64_t nClean;     // Step2 T_Event entries
    Long64_t nMuon;      // Step2 T_Muon entries
};

static double GetSubrunEpoch(const char* run_str, int subrunId) {
    TString path = Form("%s%s/FADC_%s.root.%05d", RAW_DIR, run_str, run_str, subrunId);
    Long64_t size; Long_t id, flags, modtime;
    if (gSystem->GetPathInfo(path, &id, &size, &flags, &modtime) != 0) return -1;
    return (double)modtime;
}

static std::vector<int> ParseRunList(const char* runList) {
    std::vector<int> runs;
    std::stringstream ss(runList);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) runs.push_back(std::stoi(tok));
    return runs;
}

void RateMonitor(const char* runList) {
    gStyle->SetTextFont(132);
    gStyle->SetTitleFont(132, "xyz"); gStyle->SetTitleFont(132, "t");
    gStyle->SetLabelFont(132, "xyz"); gStyle->SetLegendFont(132);
    gStyle->SetOptStat(0); gStyle->SetFrameLineWidth(2);

    std::vector<int> runs = ParseRunList(runList);
    if (runs.empty()) { std::cerr << "[ERROR] empty run list" << std::endl; return; }

    TString runTag;
    {
        std::vector<int> sorted = runs;
        std::sort(sorted.begin(), sorted.end());
        if (sorted.front() == sorted.back()) runTag = Form("%d", sorted.front());
        else                                  runTag = Form("%d-%d", sorted.front(), sorted.back());
    }

    std::vector<double> dayMuon, muonRate, dayEvt, evtRate, dayEff, eff;
    std::vector<double> dayCumEff, cumEff;  
    double cumDur = 0, cumGap = 0;          
    std::vector<double> dayRawTot, rawTotRate, dayRawVeto, rawVetoRate;
    std::vector<double> dayTgtOnly, tgtOnlyRate, dayVetoOnly, vetoOnlyRate;
    std::vector<double> dayBoth, bothRate, dayNeither, neitherRate;
    std::vector<double> dayVetoHW, vetoHWRate, dayBothHW, bothHWRate;
    std::vector<double> dayIBDGd, ibdGdRate, dayIBDH, ibdHRate;

    // Per-calendar-day IBD binning. Step3/Step4 pairing is done per run, and a
    // run spans 4-9 days, so the per-run rate is a single point over a week --
    // useless for spotting a day-scale excursion. T_IBD carries _s1_subrun, and
    // the monitor summary carries each subrun's epoch and duration, so both the
    // candidate count and the livetime can be re-binned onto calendar days.
    // Keyed by day index = floor(epoch / 86400), shared across runs so a run
    // boundary falling mid-day merges into one bin instead of splitting it.
    std::map<long, double>   dayLive;                // livetime [s] per calendar day
    std::map<long, Long64_t> dayCntGd, dayCntH;      // IBD candidates per calendar day
    // A day at a run edge can hold only a few minutes of livetime; dividing by
    // it turns Poisson noise into a spike far off scale. Require a few hours.
    const double MIN_DAY_LIVE_S = 4 * 3600.0;

    for (int run : runs) {
        char run_str[16]; sprintf(run_str, "%06d", run);

        std::vector<SubrunInfo> subs;

        TString monName = Form("%sMonitor/monitor_Run%s.root", SAMPLE_DIR, run_str);
        // one stat per run, and it keeps TFile::Open from printing a scary
        // "does not exist" Error when we mean to fall back to Step1 scanning
        TFile *fM = gSystem->AccessPathName(monName) ? nullptr
            : TFile::Open(monName, "READ");
        bool haveSummary = false;
        if (fM && !fM->IsZombie()) {
            TTree *tM = (TTree*)fM->Get("T_Monitor");
            if (tM) {
                Int_t m_sid; Double_t m_start, m_epoch, m_dur, m_gap;
                Long64_t m_nEv, m_nVt, m_nTg, m_nBo, m_nClean, m_nMuon, m_nAfter;
                Long64_t m_nVtHW = -1, m_nTgHW = -1, m_nBoHW = -1;
                tM->SetBranchAddress("subrun_id",    &m_sid);
                tM->SetBranchAddress("start_ns",     &m_start);
                tM->SetBranchAddress("epoch",        &m_epoch);
                tM->SetBranchAddress("duration_sec", &m_dur);
                tM->SetBranchAddress("gap_sec",      &m_gap);
                tM->SetBranchAddress("n_events",     &m_nEv);
                tM->SetBranchAddress("n_veto",       &m_nVt);
                tM->SetBranchAddress("n_target",     &m_nTg);
                tM->SetBranchAddress("n_both",       &m_nBo);
                tM->SetBranchAddress("n_clean",      &m_nClean);
                tM->SetBranchAddress("n_muon",       &m_nMuon);
                tM->SetBranchAddress("n_aftermu",    &m_nAfter);
                bool haveHW = tM->GetBranch("n_veto_hw");
                if (haveHW) {
                    tM->SetBranchAddress("n_veto_hw",   &m_nVtHW);
                    tM->SetBranchAddress("n_target_hw", &m_nTgHW);
                    tM->SetBranchAddress("n_both_hw",   &m_nBoHW);
                }
                for (Long64_t i = 0; i < tM->GetEntries(); ++i) {
                    tM->GetEntry(i);
                    subs.push_back({m_sid, m_start, 0.0, m_dur,
                            m_nEv, m_nVt, m_nTg, m_nBo,
                            m_nVtHW, m_nTgHW, m_nBoHW,
                            m_epoch, m_gap, m_nClean, m_nMuon});
                }
                haveSummary = true;
                printf("[%s] using monitor summary (%zu subruns)\n", run_str, subs.size());
            }
        }
        if (fM) fM->Close();

        if (!haveSummary) {
            TFile *fL = TFile::Open(Form("%sStep1/step1_Run%s.root", SAMPLE_DIR, run_str));
            if (!fL || fL->IsZombie()) { std::cerr << "[ERROR] missing Step1 for " << run_str << std::endl; continue; }
            TTree *tL = (TTree*)fL->Get("T_LiveTime");
            int sid; Double_t st, en, dur;
            tL->SetBranchAddress("subrun_id", &sid);
            tL->SetBranchAddress("start_time", &st);
            tL->SetBranchAddress("end_time", &en);
            tL->SetBranchAddress("duration_sec", &dur);
            Long64_t nEv = -1, nVt = -1, nTg = -1, nBo = -1;
            if (tL->GetBranch("n_events")) tL->SetBranchAddress("n_events", &nEv);
            if (tL->GetBranch("n_veto"))   tL->SetBranchAddress("n_veto",   &nVt);
            if (tL->GetBranch("n_target")) tL->SetBranchAddress("n_target", &nTg);
            if (tL->GetBranch("n_both"))   tL->SetBranchAddress("n_both",   &nBo);
            for (Long64_t i = 0; i < tL->GetEntries(); ++i) {
                tL->GetEntry(i);
                subs.push_back({sid, st, en, dur, nEv, nVt, nTg, nBo, -1, -1, -1, -1, -1, -1, -1});
            }
            fL->Close();
            printf("[%s] no monitor summary; scanning Step2 parts directly "
                    "(slow -- run BuildMonitorSummary.C+(%d) to speed this up)\n", run_str, run);
        }
        std::sort(subs.begin(), subs.end(), [](auto&a, auto&b){ return a.id < b.id; });

        double runLivetime = 0;
        for (auto& s : subs) runLivetime += s.dur_s;
        printf("[%s] subruns=%zu  livetime=%.2f d\n", run_str, subs.size(), runLivetime / 86400.0);

        double totalDead = 0;
        double sumEpoch = 0; int nEpoch = 0;
        Long64_t nPartOpen = 0;   // NFS part-file opens actually needed (should be ~0)
        std::map<int, double> subEpoch;   // subrun_id -> epoch, for the IBD day binning below
        for (size_t i = 0; i < subs.size(); ++i) {
            {
                static TStopwatch swScan;
                if (i == 0) swScan.Start();
                Long64_t nAll = (Long64_t)subs.size();
                Long64_t step = nAll / 100; if (step == 0) step = 1;
                if (i % step == 0 || i + 1 == (size_t)nAll) {
                    int pct = (int)(100.0 * i / nAll);
                    TString bar;
                    for (int k = 0; k < 20; k++) bar += (k < pct / 5 ? "#" : ".");
                    double el = swScan.RealTime(); swScan.Continue();
                    double eta = (i > 0) ? el * (nAll - i) / i : 0;
                    printf("\r  %s %s [%s] %3d%%  (%zu/%lld)  %.0fs elapsed, ~%.0fs left   ",
                            haveSummary ? "read " : "scan ", run_str, bar.Data(), pct,
                            i, nAll, el, eta);
                    fflush(stdout);
                    if (i + 1 == (size_t)nAll) printf("\n");
                }
            }

            double tEpoch = (subs[i].epoch > 0) ? subs[i].epoch
                : GetSubrunEpoch(run_str, subs[i].id);
            if (tEpoch > 0) { sumEpoch += tEpoch; ++nEpoch; }

            if (tEpoch > 0 && subs[i].dur_s > 0) {
                subEpoch[subs[i].id] = tEpoch;
                dayLive[(long)(tEpoch / 86400.0)] += subs[i].dur_s;
            }

            {
                double d = subs[i].dur_s;
                if (d >= MIN_SUBRUN_DUR_S && tEpoch > 0) {
                    if (subs[i].nEvents >= 0) { dayRawTot.push_back(tEpoch);  rawTotRate.push_back(subs[i].nEvents / d); }
                    if (subs[i].nVeto   >= 0) { dayRawVeto.push_back(tEpoch); rawVetoRate.push_back(subs[i].nVeto / d); }
                    if (subs[i].nVetoHW >= 0) { dayVetoHW.push_back(tEpoch); vetoHWRate.push_back(subs[i].nVetoHW / d); }
                    if (subs[i].nBothHW >= 0) { dayBothHW.push_back(tEpoch); bothHWRate.push_back(subs[i].nBothHW / d); }
                    if (subs[i].nTarget >= 0 && subs[i].nBoth >= 0 &&
                            subs[i].nVeto   >= 0 && subs[i].nEvents >= 0) {
                        Long64_t tgtOnly  = subs[i].nTarget - subs[i].nBoth;
                        Long64_t vetoOnly = subs[i].nVeto   - subs[i].nBoth;
                        Long64_t neither  = subs[i].nEvents - tgtOnly - vetoOnly - subs[i].nBoth;
                        dayTgtOnly.push_back(tEpoch);  tgtOnlyRate.push_back(tgtOnly  / d);
                        dayVetoOnly.push_back(tEpoch); vetoOnlyRate.push_back(vetoOnly / d);
                        dayBoth.push_back(tEpoch);     bothRate.push_back(subs[i].nBoth / d);
                        dayNeither.push_back(tEpoch);  neitherRate.push_back(neither  / d);
                    }
                }
            }

            // Step2 per-subrun counts. BuildMonitorSummary already stored these
            // as n_muon/n_clean (identical to T_Muon/T_Event GetEntries), so the
            // part file only has to be opened when the summary lacks them --
            // otherwise this loop would do one NFS TFile::Open per subrun
            // (~40k over a 4-run list) purely to re-read numbers we already hold.
            Long64_t nMuon = subs[i].nMuon, nClean = subs[i].nClean;
            if (nMuon < 0 || nClean < 0) {
                TFile *fP = TFile::Open(Form("%sStep2/parts/step2_Run%s_sub%05d_veto150.root",
                            SAMPLE_DIR, run_str, subs[i].id));
                if (fP && !fP->IsZombie()) {
                    TTree *tM = (TTree*)fP->Get("T_Muon");
                    TTree *tE = (TTree*)fP->Get("T_Event");
                    if (tM) nMuon  = tM->GetEntries();
                    if (tE) nClean = tE->GetEntries();
                    fP->Close();
                }
                ++nPartOpen;
            }
            {
                double d = subs[i].dur_s;
                if (d >= MIN_SUBRUN_DUR_S && tEpoch > 0) {
                    if (nMuon  >= 0) { dayMuon.push_back(tEpoch); muonRate.push_back(nMuon  / d); }
                    if (nClean >= 0) { dayEvt.push_back(tEpoch);  evtRate.push_back(nClean / d); }
                }
            }
            if (i + 1 < subs.size()) {
                double gap_s = (subs[i + 1].start_ns - subs[i].start_ns) * 1e-9;
                double dead_s = gap_s - subs[i].dur_s;
                if (dead_s > 0) totalDead += dead_s;
                if (gap_s > 0 && tEpoch > 0) { dayEff.push_back(tEpoch); eff.push_back(dead_s > 0 ? dead_s : 0.0); }
                cumDur += subs[i].dur_s; cumGap += gap_s;
                if (cumGap > 0 && tEpoch > 0) { dayCumEff.push_back(tEpoch); cumEff.push_back(cumDur / cumGap); }
            }
        }
        printf("[%s] total dead time = %.2fs (%.5f%% of livetime)  -> DAQ efficiency = %.4f%%\n",
                run_str, totalDead, totalDead / runLivetime * 100.0, 100.0 * runLivetime / (runLivetime + totalDead));
        printf("[%s] Step2 part files opened over NFS: %lld / %zu subruns\n",
                run_str, nPartOpen, subs.size());

        // IBD candidate rate: Step3/Step4 pairing is done once per run (not
        // per subrun), so this is one point per run at the run's mean epoch.
        double meanEpoch = (nEpoch > 0) ? sumEpoch / nEpoch : -1.0;
        if (meanEpoch > 0 && runLivetime > 0) {
            struct { const char* tag; std::vector<double>* dx; std::vector<double>* dy;
                     std::map<long, Long64_t>* cnt; } ibdTags[2] = {
                { "_nGd", &dayIBDGd, &ibdGdRate, &dayCntGd },
                { "_nH",  &dayIBDH,  &ibdHRate,  &dayCntH  }
            };
            for (auto& it : ibdTags) {
                TFile *f4 = TFile::Open(Form("%sStep3/step4_Run%s%s.root", SAMPLE_DIR, run_str, it.tag));
                if (f4 && !f4->IsZombie()) {
                    TTree *tIBD = (TTree*)f4->Get("T_IBD");
                    if (tIBD) {
                        double rate = tIBD->GetEntries() / (runLivetime / 86400.0);   // events/day
                        it.dx->push_back(meanEpoch); it.dy->push_back(rate);

                        // Re-bin the same candidates onto calendar days. All 13
                        // members live in one unsplit "pair" branch, so the leaf
                        // has to be read through TLeaf rather than its own
                        // SetBranchAddress. One sequential pass per file -- NFS
                        // streams this far better than per-subrun random opens.
                        TLeaf *lfSub = tIBD->GetLeaf("_s1_subrun");
                        if (lfSub) {
                            Long64_t nEnt = tIBD->GetEntries(), nOrphan = 0;
                            for (Long64_t e = 0; e < nEnt; ++e) {
                                tIBD->GetEntry(e);
                                auto se = subEpoch.find((int)lfSub->GetValue());
                                if (se == subEpoch.end()) { ++nOrphan; continue; }
                                (*it.cnt)[(long)(se->second / 86400.0)]++;
                            }
                            if (nOrphan)
                                printf("[%s]%s %lld/%lld IBD candidates had no subrun epoch "
                                       "(dropped from the daily binning)\n",
                                       run_str, it.tag, nOrphan, nEnt);
                        }
                    }
                    f4->Close();
                }
            }
        }
    }

    TString pdfName = RESULT_DIR "RateMonitor_Run" + runTag + ".pdf";
    int pageNo = 0;

    gStyle->SetGridColor(kGray + 1);
    gStyle->SetGridStyle(3);
    gStyle->SetGridWidth(1);

    auto drawOne = [&](std::vector<double>& x, std::vector<double>& y,
            const char* title, const char* yTitle, int color,
            const char* pageMode, const char* opt = "AP",
            double markerSize = 0.5) {
        TCanvas *cc = new TCanvas(Form("cMon%d", ++pageNo), title, 1400, 700);
        cc->SetLeftMargin(0.11); cc->SetBottomMargin(0.16);
        cc->SetGridx(); cc->SetGridy();
        TGraph *g = new TGraph((int)x.size(), x.data(), y.data());
        g->SetTitle(Form("%s;Date [YY/MM/DD];%s", title, yTitle));
        g->SetMarkerStyle(20); g->SetMarkerSize(markerSize); g->SetMarkerColor(color);
        g->SetLineColor(color); g->SetLineWidth(2);
        g->Draw(opt);
        g->GetXaxis()->SetTimeDisplay(1);
        g->GetXaxis()->SetTimeOffset(0, "gmt");
        g->GetXaxis()->SetTimeFormat("%y/%m/%d");
        g->GetXaxis()->SetNdivisions(507);
        g->GetXaxis()->SetTitleSize(0.05); g->GetXaxis()->SetLabelSize(0.055);
        g->GetYaxis()->SetTitleSize(0.05); g->GetYaxis()->SetLabelSize(0.045);
        g->GetXaxis()->CenterTitle(); g->GetYaxis()->CenterTitle();
        g->GetXaxis()->SetTitleOffset(1.6); g->GetYaxis()->SetTitleOffset(1.0);
        if (title == TString("Cumulative DAQ efficiency")) g->GetYaxis()->SetRangeUser(0.90, 1.01);
        cc->Print(pdfName + pageMode);
    };


    drawOne(dayRawTot,  rawTotRate,  "Total event rate", "Rate [Hz]", kBlack, "(", "AP", 0.25);
    drawOne(dayRawVeto, rawVetoRate, "VETO tagging rate (SADC)", "Rate [Hz]", kBlue + 1, "", "AP", 0.25);
    if (!dayVetoHW.empty()) {
        drawOne(dayVetoHW, vetoHWRate, "VETO hardware trigger rate (EventType, real TCB decision, #geq2/30 any panel)",
                "Rate [Hz]", kBlue + 2, "", "AP", 0.25);

        TCanvas *cc = new TCanvas(Form("cMon%d", ++pageNo), "VETO: software proxy vs hardware trigger", 1400, 700);
        cc->SetLeftMargin(0.11); cc->SetBottomMargin(0.16);
        cc->SetGridx(); cc->SetGridy();
        TGraph *gSW = new TGraph((int)dayRawVeto.size(), dayRawVeto.data(), rawVetoRate.data());
        TGraph *gHW = new TGraph((int)dayVetoHW.size(),  dayVetoHW.data(),  vetoHWRate.data());
        gSW->SetTitle(";Date [YY/MM/DD];Rate [Hz]");
        gSW->SetMarkerStyle(20); gSW->SetMarkerSize(0.25); gSW->SetMarkerColor(kBlue + 1);
        gSW->SetLineColor(kBlue + 1); gSW->SetLineWidth(2);
        gHW->SetMarkerStyle(20); gHW->SetMarkerSize(0.25); gHW->SetMarkerColor(kRed + 1);
        gHW->SetLineColor(kRed + 1); gHW->SetLineWidth(2);
        gSW->Draw("AP");
        gSW->GetXaxis()->SetTimeDisplay(1);
        gSW->GetXaxis()->SetTimeOffset(0, "gmt");
        gSW->GetXaxis()->SetTimeFormat("%y/%m/%d");
        gSW->GetXaxis()->SetNdivisions(507);
        gSW->GetXaxis()->SetTitleSize(0.05); gSW->GetXaxis()->SetLabelSize(0.055);
        gSW->GetYaxis()->SetTitleSize(0.05); gSW->GetYaxis()->SetLabelSize(0.045);
        gSW->GetXaxis()->CenterTitle(); gSW->GetYaxis()->CenterTitle();
        gSW->GetXaxis()->SetTitleOffset(1.6); gSW->GetYaxis()->SetTitleOffset(1.0);
        double yMaxV = 0;
        for (double v : rawVetoRate) if (v > yMaxV) yMaxV = v;
        for (double v : vetoHWRate)  if (v > yMaxV) yMaxV = v;
        gSW->SetMaximum(yMaxV * 1.2); gSW->SetMinimum(0);
        gHW->Draw("P SAME");
        TLegend *legV = new TLegend(0.15, 0.78, 0.5, 0.89);
        legV->SetBorderSize(0); legV->SetFillStyle(0); legV->SetTextFont(132); legV->SetTextSize(0.035);
        legV->AddEntry(gSW, "same-panel (software proxy)", "lp");
        legV->AddEntry(gHW, "EventType (real HW trigger)", "lp");
        legV->Draw();
        cc->Print(pdfName);
    }
    if (!dayTgtOnly.empty()) {
        drawOne(dayTgtOnly,  tgtOnlyRate,  "Target only rate (FADC hit, no VETO)", "Rate [Hz]", kRed + 1,     "", "AP", 0.25);
        drawOne(dayVetoOnly, vetoOnlyRate, "VETO only rate (VETO hit, no Target)", "Rate [Hz]", kBlue + 1,    "", "AP", 0.25);
        drawOne(dayBoth,     bothRate,     "Both (Target AND VETO)",               "Rate [Hz]", kMagenta + 1, "", "AP", 0.25);

        {
            TCanvas *cc = new TCanvas(Form("cMon%d", ++pageNo), "Event categories (overlay)", 1400, 700);
            cc->SetLeftMargin(0.11); cc->SetBottomMargin(0.16); cc->SetTopMargin(0.14); cc->SetLogy();
            cc->SetGridx(); cc->SetGridy();

            struct Cat { std::vector<double>* x; std::vector<double>* y; const char* label; int color; };
            std::vector<Cat> cats = {
                {&dayRawTot,   &rawTotRate,   "Event rate",     kGray + 2},
                {&dayTgtOnly,  &tgtOnlyRate,  "Target-only",     kOrange + 7},
                {&dayVetoOnly, &vetoOnlyRate, "VETO-only",       kAzure + 2},
                {&dayBoth,     &bothRate,     "VETO && Target",  kMagenta + 1},
            };
            // Opaque fill, so drawing must go largest-range first / smallest
            // last -- otherwise a big category (e.g. Event rate, floor to
            // ~1000) would opaquely bury a smaller one (e.g. Target-only,
            // floor to ~200) that happens to be drawn after it. Sorting by
            // each category's own peak value turns the nested nested floor
            // fills into clean stacked slices instead of one solid blob.
            std::vector<size_t> drawOrder(cats.size());
            for (size_t i = 0; i < cats.size(); ++i) drawOrder[i] = i;
            std::vector<double> catMax(cats.size(), 0.0);
            for (size_t i = 0; i < cats.size(); ++i)
                for (double v : *cats[i].y) catMax[i] = std::max(catMax[i], v);
            std::sort(drawOrder.begin(), drawOrder.end(),
                    [&](size_t a, size_t b) { return catMax[a] > catMax[b]; });

            double yMax = 0;
            for (auto& c : cats) for (double v : *c.y) if (v > yMax) yMax = v;
            double xMin = 1e18, xMax = -1e18;
            for (auto& c : cats) for (double v : *c.x) { xMin = std::min(xMin, v); xMax = std::max(xMax, v); }

            TLegend *leg = new TLegend(0.15, 0.90, 0.95, 0.98);
            leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(132); leg->SetTextSize(0.035);
            leg->SetNColumns((int)cats.size());

            double yLo = std::max(1e-4, yMax * 1e-5), yHi = yMax * 3.0;

            // Empty frame first, so the filled bands below don't have to
            // double as axis-setters (a closed polygon's own auto-range
            // would include the yLo baseline point, which is fine here,
            // but keeping axis setup on one dedicated object is simpler).
            TH1F *hFrame = cc->DrawFrame(xMin, yLo, xMax, yHi);
            hFrame->SetTitle(";Date [YY/MM/DD];Rate [Hz]");
            hFrame->GetXaxis()->SetTimeDisplay(1);
            hFrame->GetXaxis()->SetTimeOffset(0, "gmt");
            hFrame->GetXaxis()->SetTimeFormat("%y/%m/%d");
            hFrame->GetXaxis()->SetNdivisions(507);
            hFrame->GetXaxis()->SetTitleSize(0.05); hFrame->GetXaxis()->SetLabelSize(0.055);
            hFrame->GetYaxis()->SetTitleSize(0.05); hFrame->GetYaxis()->SetLabelSize(0.045);
            hFrame->GetXaxis()->CenterTitle(); hFrame->GetYaxis()->CenterTitle();
            hFrame->GetXaxis()->SetTitleOffset(1.6); hFrame->GetYaxis()->SetTitleOffset(1.0);

            // Filled area from the axis floor up to each category's curve,
            // semi-transparent so overlapping bands blend instead of hiding
            // each other. Drawn largest-range first so the thin bands (e.g.
            // VETO && Target) stay visible on top.
            // Normal subrun spacing is ~60-70s; a gap much larger than that
            // means DAQ downtime or a run boundary with no data, and must
            // NOT be bridged by the fill -- otherwise the polygon draws a
            // false flat floor straight across days with no livetime.
            const double GAP_SPLIT_S = 600.0;
            for (size_t ci : drawOrder) {
                auto& c = cats[ci];
                size_t n = c.x->size();
                if (n == 0) continue;

                size_t segStart = 0;
                for (size_t i = 1; i <= n; ++i) {
                    bool atGap = (i == n) || ((*c.x)[i] - (*c.x)[i - 1] > GAP_SPLIT_S);
                    if (!atGap) continue;
                    size_t segEnd = i;              // segment is [segStart, segEnd)
                    size_t m = segEnd - segStart;
                    std::vector<double> px(m + 2), py(m + 2);
                    px[0] = (*c.x)[segStart]; py[0] = yLo;
                    for (size_t k = 0; k < m; ++k) { px[k + 1] = (*c.x)[segStart + k]; py[k + 1] = (*c.y)[segStart + k]; }
                    px[m + 1] = (*c.x)[segEnd - 1]; py[m + 1] = yLo;
                    TGraph *g = new TGraph((int)px.size(), px.data(), py.data());
                    g->SetFillColor(c.color);
                    g->SetLineColor(c.color); g->SetLineWidth(1);
                    g->Draw("F SAME");
                    segStart = i;
                }
            }
            for (auto& c : cats) {
                TGraph *gLeg = new TGraph(); // swatch matching the fill, for the legend
                gLeg->SetFillColor(c.color);
                gLeg->SetLineColor(c.color);
                leg->AddEntry(gLeg, c.label, "f");
            }
            leg->Draw();
            cc->RedrawAxis();
            cc->Print(pdfName);
        }
    }

    drawOne(dayMuon, muonRate, "VETO tagging rate (Step2, after cuts)", "Rate [Hz]", kBlue + 1, "");
    drawOne(dayEvt,  evtRate,  "Clean event rate (Step2: no muon tag, no veto window, no saturation)",
            "Rate [Hz]", kGreen + 2, "");
    drawOne(dayEff,  eff,      "DAQ dead time per subrun", "Dead time [s]", kBlack, "", "AP", 0.8);
    // ---- IBD candidate rate, one point per calendar day ----
    // rate = candidates that day / that day's livetime, so a day the DAQ only
    // ran part of is normalised the same way a full day is. Error is Poisson on
    // the count alone; the livetime is known to far better than sqrt(N).
    auto buildDaily = [&](std::map<long, Long64_t>& cnt, std::vector<double>& x,
                          std::vector<double>& y, std::vector<double>& ey) {
        for (auto& kv : cnt) {
            auto lv = dayLive.find(kv.first);
            if (lv == dayLive.end() || lv->second < MIN_DAY_LIVE_S) continue;
            double liveDays = lv->second / 86400.0;
            x .push_back(kv.first * 86400.0 + 43200.0);      // plot at midday of the bin
            y .push_back(kv.second / liveDays);
            ey.push_back(std::sqrt((double)kv.second) / liveDays);
        }
    };
    std::vector<double> gdX, gdY, gdE, hX, hY, hE;
    buildDaily(dayCntGd, gdX, gdY, gdE);
    buildDaily(dayCntH,  hX,  hY,  hE);

    {
        int nShort = 0;
        for (auto& kv : dayLive) if (kv.second < MIN_DAY_LIVE_S) ++nShort;
        printf("\n[IBD/day] %zu calendar days with data; %d dropped for <%.0fh livetime\n",
                dayLive.size(), nShort, MIN_DAY_LIVE_S / 3600.0);
        printf("  %-12s %8s  %10s %10s  %10s %10s\n",
                "date", "live[h]", "nGd", "nGd/day", "nH", "nH/day");
        for (auto& kv : dayLive) {
            if (kv.second < MIN_DAY_LIVE_S) continue;
            double liveDays = kv.second / 86400.0;
            Long64_t cGd = dayCntGd.count(kv.first) ? dayCntGd[kv.first] : 0;
            Long64_t cH  = dayCntH .count(kv.first) ? dayCntH [kv.first] : 0;
            TDatime d((UInt_t)(kv.first * 86400));
            printf("  %04d-%02d-%02d   %8.2f  %10lld %10.1f  %10lld %10.1f\n",
                    d.GetYear(), d.GetMonth(), d.GetDay(), kv.second / 3600.0,
                    cGd, cGd / liveDays, cH, cH / liveDays);
        }
    }

    auto drawDaily = [&](std::vector<double>& x, std::vector<double>& y, std::vector<double>& ey,
                         const char* title, int color, const char* pageMode) {
        TCanvas *cc = new TCanvas(Form("cMon%d", ++pageNo), title, 1400, 700);
        cc->SetLeftMargin(0.11); cc->SetBottomMargin(0.16);
        cc->SetGridx(); cc->SetGridy();
        TGraphErrors *g = new TGraphErrors((int)x.size(), x.data(), y.data(), nullptr, ey.data());
        g->SetTitle(Form("%s;Date [YY/MM/DD];Rate [/day]", title));
        g->SetMarkerStyle(20); g->SetMarkerSize(0.9); g->SetMarkerColor(color);
        g->SetLineColor(color); g->SetLineWidth(2);
        g->Draw("AP");
        g->GetXaxis()->SetTimeDisplay(1);
        g->GetXaxis()->SetTimeOffset(0, "gmt");
        g->GetXaxis()->SetTimeFormat("%y/%m/%d");
        g->GetXaxis()->SetNdivisions(507);
        g->GetXaxis()->SetTitleSize(0.05); g->GetXaxis()->SetLabelSize(0.055);
        g->GetYaxis()->SetTitleSize(0.05); g->GetYaxis()->SetLabelSize(0.045);
        g->GetXaxis()->CenterTitle(); g->GetYaxis()->CenterTitle();
        g->GetXaxis()->SetTitleOffset(1.6); g->GetYaxis()->SetTitleOffset(1.0);

        cc->Print(pdfName + pageMode);
    };

    bool haveIBD = !gdX.empty() || !hX.empty();
    drawOne(dayCumEff, cumEff, "Cumulative DAQ efficiency", "Efficiency", kBlack, haveIBD ? "" : ")");
    if (!gdX.empty())
        drawDaily(gdX, gdY, gdE, "IBD candidate rate per day (n-Gd, Step4)", kRed + 1, hX.empty() ? ")" : "");
    if (!hX.empty())
        drawDaily(hX, hY, hE, "IBD candidate rate per day (n-H, Step4)", kOrange + 7, ")");

    printf("[SAVED] %s  (%d pages)\n", pdfName.Data(), pageNo);
}

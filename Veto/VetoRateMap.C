// root -l -b -q 'Veto/VetoRateMap.C+(4330)'
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include "TFile.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TBranch.h"
#include "TCanvas.h"
#include "TBox.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TColor.h"
#include "TError.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/PathCondition.h"
#include "../Essential/AnalysisCondition.h"

namespace vrm {

const int NP = 15, NC = 30;

struct Slot { int panel; double x1, y1, x2, y2; bool vertical; };

const Slot kSlots[NP] = {
    {3,  0.24, 0.875, 0.64, 0.935, false}, {4,  0.24, 0.805, 0.64, 0.865, false}, {5,  0.24, 0.735, 0.64, 0.795, false},
    {2,  0.24, 0.655, 0.64, 0.715, false}, {1,  0.24, 0.585, 0.64, 0.645, false}, {0,  0.24, 0.515, 0.64, 0.575, false},
    {9,  0.02, 0.215, 0.09, 0.495, true},  {10, 0.10, 0.215, 0.17, 0.495, true},  {11, 0.18, 0.215, 0.25, 0.495, true},
    {14, 0.63, 0.215, 0.70, 0.495, true},  {13, 0.71, 0.215, 0.78, 0.495, true},  {12, 0.79, 0.215, 0.86, 0.495, true},
    {6,  0.24, 0.135, 0.64, 0.195, false}, {7,  0.24, 0.065, 0.64, 0.125, false}, {8,  0.24, -0.005, 0.64, 0.055, false},
};

static bool readThr(const char* rs, int thr[NC], int pid[NC]) {
    TString dir = RawRunDir(rs) + "/PRD";
    TSystemDirectory d("d", dir);
    TList* fl = d.GetListOfFiles();
    if (!fl) return false;
    TIter next(fl); TSystemFile* sf; TString log;
    while ((sf = (TSystemFile*)next())) { TString nm = sf->GetName(); if (nm.EndsWith("_DLY_THR.log")) log = dir + "/" + nm; }
    if (log == "") return false;
    std::ifstream in(log.Data()); std::string line; bool okT = false, okP = false;
    while (std::getline(in, line)) {
        auto grab = [&](const char* key, int* out) {
            if (line.find(key) == std::string::npos) return false;
            std::stringstream ss(line.substr(line.find('=') + 1));
            for (int c = 0; c < NC; ++c) ss >> out[c];
            return true;
        };
        if (grab("SADC THR", thr)) okT = true;
        if (grab("SADC PID", pid)) okP = true;
    }
    return okT && okP;
}

}

void VetoRateMap(int run, int maxFiles = 100000) {
    using namespace vrm;
    gErrorIgnoreLevel = kError;
    gStyle->SetOptStat(0);
    char rs[16]; sprintf(rs, "%06d", run);

    int thr[NC] = {0}, pid[NC] = {0};
    if (!readThr(rs, thr, pid)) { std::cerr << "[ERROR] no DLY_THR log for run " << run << std::endl; return; }

    TString dir = RawRunDir(rs);
    std::vector<TString> files;
    {
        TSystemDirectory d("d", dir);
        TList* fl = d.GetListOfFiles();
        TIter next(fl); TSystemFile* sf;
        while ((sf = (TSystemFile*)next())) { TString nm = sf->GetName(); if (nm.BeginsWith(Form("SADC_%s.root.", rs))) files.push_back(dir + "/" + nm); }
        std::sort(files.begin(), files.end());
        if ((int)files.size() > maxFiles) files.resize(maxFiles);
    }

    double live = 0;
    Long64_t single[NC] = {0}, pairN[NP] = {0}, pairMu[NP] = {0};
    for (const TString& fn : files) {
        TFile* f = TFile::Open(fn, "READ");
        if (!f || f->IsZombie()) { if (f) f->Close(); continue; }
        TTree* t = (TTree*)f->Get("AbsEvent");
        TLeaf* lT = t ? t->GetLeaf("fTCBTrgTime") : nullptr;
        TLeaf* lB = t ? t->GetLeaf("fColl.fBit") : nullptr;
        TLeaf* lA = t ? t->GetLeaf("fColl.fADC") : nullptr;
        if (!lT || !lB || !lA) { f->Close(); continue; }
        TBranch* bN = lB->GetLeafCount() ? lB->GetLeafCount()->GetBranch() : nullptr;
        t->SetBranchStatus("*", 0);
        for (TBranch* b : {lT->GetBranch(), lB->GetBranch(), lA->GetBranch(), bN}) if (b) t->SetBranchStatus(b->GetName(), 1);
        t->SetCacheSize(8 * 1024 * 1024);
        for (TBranch* b : {lT->GetBranch(), lB->GetBranch(), lA->GetBranch(), bN}) if (b) t->AddBranchToCache(b, kFALSE);
        t->StopCacheLearningPhase();
        Long64_t n = t->GetEntries();
        double tFirst = 0, tPrev = 0, off = 0, tLast = 0;
        for (Long64_t i = 0; i < n; ++i) {
            if (bN) bN->GetEntry(i);
            lT->GetBranch()->GetEntry(i); lB->GetBranch()->GetEntry(i); lA->GetBranch()->GetEntry(i);
            double tt = lT->GetValue();
            if (i == 0) tFirst = tt; else if (tt < tPrev) off += tPrev;
            tPrev = tt; tLast = tt + off;
            int len = std::min(lB->GetLen(), NC);
            for (int c = 0; c < len; ++c) if (lB->GetValue(c) > 0) single[c]++;
            for (int p = 0; p < NP && 2 * p + 1 < len; ++p)
                if (lB->GetValue(2 * p) > 0 && lB->GetValue(2 * p + 1) > 0) {
                    pairN[p]++;
                    if (lA->GetValue(2 * p) + lA->GetValue(2 * p + 1) > SADC_MU_ADC) pairMu[p]++;
                }
        }
        live += (tLast - tFirst) * 1e-9;
        f->Close();
    }
    if (live <= 0) { std::cerr << "[ERROR] no live time" << std::endl; return; }

    printf("run %d: %zu SADC files, live %.0f s\n", run, files.size(), live);
    printf("panel  PMTa(THR)   rate[Hz] | PMTb(THR)   rate[Hz] | AND[Hz]  AND ADC>%.0f[Hz]\n", SADC_MU_ADC);
    for (int p = 0; p < NP; ++p)
        printf("  %2d   PMT%-2d(%4d) %8.2f | PMT%-2d(%4d) %8.2f | %7.2f  %7.3f\n", p, pid[2 * p], thr[2 * p], single[2 * p] / live,
                pid[2 * p + 1], thr[2 * p + 1], single[2 * p + 1] / live, pairN[p] / live, pairMu[p] / live);

    double rmin = 1e9, rmax = 0;
    for (int c = 0; c < NC; ++c) { double r = single[c] / live; if (r > 0) { rmin = std::min(rmin, r); rmax = std::max(rmax, r); } }
    const int ncol = 255;
    gStyle->SetPalette(kBird);
    auto colOf = [&](double r) {
        if (r <= 0) return (int)kGray;
        double u = (std::log(r) - std::log(rmin)) / std::max(1e-9, std::log(rmax) - std::log(rmin));
        return TColor::GetColorPalette(std::min(ncol - 1, std::max(0, (int)(u * (ncol - 1)))));
    };

    TCanvas c("c", "", 1800, 1250);
    c.Range(0, -0.02, 1, 1.02);
    TLatex tx; tx.SetTextFont(42);
    tx.SetTextSize(0.03); tx.SetTextAlign(22);
    tx.DrawLatex(0.44, 0.99, Form("VETO Rate Map  run %d  (%.1f h)", run, live / 3600));
    for (const Slot& s : kSlots) {
        int p = s.panel, ca = 2 * p + 1, cb = 2 * p;
        if (!s.vertical) {
            double w = (s.x2 - s.x1) * 0.22;
            TBox* ba = new TBox(s.x1, s.y1, s.x1 + w, s.y2); ba->SetFillColor(colOf(single[ca] / live)); ba->SetLineColor(kBlack); ba->Draw("l");
            TBox* bb = new TBox(s.x2 - w, s.y1, s.x2, s.y2); bb->SetFillColor(colOf(single[cb] / live)); bb->Draw("l");
            TBox* bm = new TBox(s.x1 + w, s.y1, s.x2 - w, s.y2); bm->SetFillColor(kWhite); bm->SetLineColor(kBlack); bm->Draw("l");
            TBox* frame = new TBox(s.x1, s.y1, s.x2, s.y2); frame->SetFillStyle(0); frame->SetLineColor(kBlack); frame->Draw("l");
            double ym = 0.5 * (s.y1 + s.y2);
            tx.SetTextSize(0.016);
            tx.DrawLatex(s.x1 + w / 2, ym + 0.012, Form("PMT%d", pid[ca]));
            tx.DrawLatex(s.x1 + w / 2, ym - 0.012, Form("THR%d  %.3g Hz", thr[ca], single[ca] / live));
            tx.DrawLatex(s.x2 - w / 2, ym + 0.012, Form("PMT%d", pid[cb]));
            tx.DrawLatex(s.x2 - w / 2, ym - 0.012, Form("THR%d  %.3g Hz", thr[cb], single[cb] / live));
            tx.SetTextSize(0.019);
            tx.DrawLatex(0.5 * (s.x1 + s.x2), ym + 0.012, Form("Panel %d   AND %.3g Hz", p, pairN[p] / live));
            tx.DrawLatex(0.5 * (s.x1 + s.x2), ym - 0.013, Form("ADC>%.0f: %.3g Hz", SADC_MU_ADC, pairMu[p] / live));
        } else {
            double h = (s.y2 - s.y1) * 0.22;
            TBox* ba = new TBox(s.x1, s.y2 - h, s.x2, s.y2); ba->SetFillColor(colOf(single[ca] / live)); ba->Draw("l");
            TBox* bb = new TBox(s.x1, s.y1, s.x2, s.y1 + h); bb->SetFillColor(colOf(single[cb] / live)); bb->Draw("l");
            TBox* bm = new TBox(s.x1, s.y1 + h, s.x2, s.y2 - h); bm->SetFillColor(kWhite); bm->Draw("l");
            TBox* frame = new TBox(s.x1, s.y1, s.x2, s.y2); frame->SetFillStyle(0); frame->SetLineColor(kBlack); frame->Draw("l");
            double xm = 0.5 * (s.x1 + s.x2);
            tx.SetTextSize(0.014);
            tx.DrawLatex(xm, s.y2 - h * 0.3, Form("PMT%d", pid[ca]));
            tx.DrawLatex(xm, s.y2 - h * 0.7, Form("THR%d", thr[ca]));
            tx.DrawLatex(xm, s.y2 - h - 0.012, Form("%.3g Hz", single[ca] / live));
            tx.DrawLatex(xm, s.y1 + h * 0.7, Form("PMT%d", pid[cb]));
            tx.DrawLatex(xm, s.y1 + h * 0.3, Form("THR%d", thr[cb]));
            tx.DrawLatex(xm, s.y1 + h + 0.012, Form("%.3g Hz", single[cb] / live));
            tx.SetTextSize(0.016);
            double ym = 0.5 * (s.y1 + s.y2);
            tx.DrawLatex(xm, ym + 0.035, Form("Panel %d", p));
            tx.DrawLatex(xm, ym + 0.005, Form("AND %.3g", pairN[p] / live));
            tx.DrawLatex(xm, ym - 0.025, Form(">%.0f: %.2g", SADC_MU_ADC, pairMu[p] / live));
        }
    }
    TBox* tgt = new TBox(0.30, 0.235, 0.58, 0.475); tgt->SetFillStyle(0); tgt->SetLineStyle(2); tgt->Draw("l");
    tx.SetTextSize(0.025); tx.DrawLatex(0.44, 0.355, "TARGET");
    for (int k = 0; k <= 40; ++k) {
        double u = k / 40.0, r = std::exp(std::log(rmin) + u * (std::log(rmax) - std::log(rmin)));
        TBox* b = new TBox(0.90, 0.25 + u * 0.6, 0.93, 0.25 + (k + 1) / 40.0 * 0.6 * 0.999); b->SetFillColor(colOf(r)); b->Draw();
    }
    tx.SetTextSize(0.018); tx.SetTextAlign(12);
    tx.DrawLatex(0.935, 0.25, Form("%.3g Hz", rmin));
    tx.DrawLatex(0.935, 0.85, Form("%.3g Hz", rmax));
    tx.SetTextAngle(90); tx.SetTextAlign(22); tx.DrawLatex(0.885, 0.55, "PMT single rate (log)"); tx.SetTextAngle(0);

    gSystem->mkdir(RESULT_DIR "ibd_background", kTRUE);
    TString out = Form(RESULT_DIR "ibd_background/VetoRateMap_Run%d.pdf", run);
    c.SaveAs(out);
    printf("PDF: %s\n", out.Data());
}

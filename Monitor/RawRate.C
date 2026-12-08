// root -l -b -q 'Monitor/RawRate.C+("4340-4358")'
#include <iostream>
#include <sstream>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <cmath>
#include <ctime>
#include "TFile.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TBranch.h"
#include "TGraph.h"
#include "TParameter.h"
#include "TCanvas.h"
#include "TLine.h"
#include "TLatex.h"
#include "TAxis.h"
#include "TStyle.h"
#include "TError.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "../Essential/PathCondition.h"
#include "../Essential/AnalysisCondition.h"

namespace rawrate {

const int NP = 15;
const double MIN_AGE_S = 120;
const double DONE_AGE_S = 3600;
const int SCHEMA = 4;
const Long64_t TRG_WRAP = 1LL << 26;

enum { S_PRESENT = 1, S_PAIR = 2, S_M2 = 4, F_TGT = 8, S_M1 = 16 };

struct Row {
    Int_t kind, sub;
    Double_t epoch, dur;
    Long64_t lo, hi, n, nTarget, nPair, nM2, nMu, nWrap;
    Long64_t bothPair, bothM2, missing;
    Long64_t pair[NP], mu[NP];
};

struct TrgList { Long64_t lo = 0, hi = -1; std::vector<std::pair<Long64_t, UChar_t>> v; };

static std::vector<int> parseRuns(const TString& s) {
    std::vector<int> v;
    std::stringstream ss(s.Data()); std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (tok.empty()) continue;
        size_t d = tok.find('-');
        if (d == std::string::npos) v.push_back(std::stoi(tok));
        else for (int r = std::stoi(tok.substr(0, d)); r <= std::stoi(tok.substr(d + 1)); ++r) v.push_back(r);
    }
    return v;
}

static double mtime(const TString& f) {
    Long64_t sz; Long_t id, fl, mt;
    return gSystem->GetPathInfo(f, &id, &sz, &fl, &mt) == 0 ? (double)mt : -1;
}

static bool scanFile(const TString& fn, int kind, int sub, Row& r, TrgList& tl) {
    TFile* f = TFile::Open(fn, "READ");
    if (!f || f->IsZombie()) { if (f) f->Close(); return false; }
    TTree* t = (TTree*)f->Get("AbsEvent");
    if (!t) { f->Close(); return false; }
    TLeaf* lT = t->GetLeaf("fTCBTrgTime");
    TLeaf* lG = t->GetLeaf("fTrgNum");
    TLeaf* lB = t->GetLeaf("fColl.fBit");
    TLeaf* lA = kind ? t->GetLeaf("fColl.fADC") : nullptr;
    if (!lT || !lG || !lB || (kind && !lA)) { f->Close(); return false; }
    TBranch* bT = lT->GetBranch(); TBranch* bG = lG->GetBranch(); TBranch* bB = lB->GetBranch();
    TBranch* bA = lA ? lA->GetBranch() : nullptr;
    TBranch* bN = lB->GetLeafCount() ? lB->GetLeafCount()->GetBranch() : nullptr;
    t->SetBranchStatus("*", 0);
    for (TBranch* b : {bT, bG, bB, bA, bN}) if (b) t->SetBranchStatus(b->GetName(), 1);
    t->SetCacheSize(8 * 1024 * 1024);
    for (TBranch* b : {bT, bG, bB, bA, bN}) if (b) t->AddBranchToCache(b, kFALSE);
    t->StopCacheLearningPhase();

    r = Row{}; r.kind = kind; r.sub = sub; r.epoch = mtime(fn); r.lo = -1; r.hi = -1;
    tl = TrgList{};
    Long64_t n = t->GetEntries();
    tl.v.reserve(n);
    double tFirst = 0, tPrev = 0, off = 0, tLast = 0;
    Long64_t trgPrev = 0;
    for (Long64_t i = 0; i < n; ++i) {
        if (bN) bN->GetEntry(i);
        bT->GetEntry(i); bG->GetEntry(i); bB->GetEntry(i); if (bA) bA->GetEntry(i);
        double tt = lT->GetValue();
        if (i == 0) tFirst = tt;
        else if (tt < tPrev) off += tPrev;
        tPrev = tt; tLast = tt + off;
        Long64_t raw = (Long64_t)lG->GetValue();
        if (i > 0 && raw + r.nWrap * TRG_WRAP < trgPrev - TRG_WRAP / 2) r.nWrap++;
        Long64_t trg = raw + r.nWrap * TRG_WRAP;
        trgPrev = trg;
        UChar_t fl = 0;
        int len = lB->GetLen();
        if (!kind) {
            for (int k = 0; k < len && k < 2; ++k) if (lB->GetValue(k) > 0) fl = F_TGT;
            if (fl) r.nTarget++;
        } else {
            fl = S_PRESENT;
            int np = 0, nh = 0; double amax = 0; bool mu[NP] = {false};
            for (int k = 0; k < len; ++k) if (lB->GetValue(k) > 0) nh++;
            for (int p = 0; p < NP && 2 * p + 1 < len; ++p) {
                if (lB->GetValue(2 * p) > 0 && lB->GetValue(2 * p + 1) > 0) {
                    np++; r.pair[p]++;
                    double a = lA->GetValue(2 * p) + lA->GetValue(2 * p + 1);
                    if (a > SADC_MU_ADC) mu[p] = true;
                    amax = std::max(amax, a);
                }
            }
            if (np > 0) { r.nPair++; fl |= S_PAIR; }
            if (nh >= 1) fl |= S_M1;
            if (nh >= 2) { r.nM2++; fl |= S_M2; }
            if (np >= 2 || amax > SADC_MU_ADC) {
                r.nMu++;
                for (int p = 0; p < NP; ++p) if (mu[p] || (np >= 2 && lB->GetValue(2 * p) > 0 && lB->GetValue(2 * p + 1) > 0)) r.mu[p]++;
            }
        }
        tl.v.push_back({trg, fl});
    }
    std::sort(tl.v.begin(), tl.v.end());
    if (!tl.v.empty()) { tl.lo = tl.v.front().first; tl.hi = tl.v.back().first; }
    r.lo = tl.lo; r.hi = tl.hi;
    r.n = n;
    r.dur = (tLast - tFirst) * 1e-9;
    f->Close();
    return r.dur > 0;
}

static void matchFadc(Row& rf, const TrgList& fl, const std::vector<const TrgList*>& sl) {
    std::map<Long64_t, UChar_t> s;
    for (auto* x : sl) for (auto& e : x->v) if (e.first >= fl.lo && e.first <= fl.hi) s[e.first] |= e.second;
    rf.bothPair = rf.bothM2 = 0;
    Long64_t nUnion = 0;
    std::set<Long64_t> fset;
    rf.nPair = rf.nM2 = 0;
    for (auto& e : fl.v) {
        fset.insert(e.first);
        auto it = s.find(e.first);
        UChar_t sf = it == s.end() ? 0 : it->second;
        if (e.second & F_TGT) {
            if (sf & S_PAIR) rf.bothPair++;
            if (sf & S_M1)   rf.bothM2++;
            if ((sf & S_M1) && !(sf & S_M2)) rf.nM2++;
        }
    }
    for (auto& kv : s) {
        if (kv.second & S_PAIR) rf.nPair++;
        if (kv.second & S_M2)   rf.nM2++;
    }
    nUnion = fset.size();
    for (auto& kv : s) if (!fset.count(kv.first)) nUnion++;
    rf.missing = (fl.hi - fl.lo + 1) - nUnion;
}

static void setBranches(TTree* t, Row& r, bool write) {
    auto B = [&](const char* nm, void* a, const char* leaf) { if (write) t->Branch(nm, a, leaf); else t->SetBranchAddress(nm, a); };
    B("kind", &r.kind, "kind/I"); B("sub", &r.sub, "sub/I");
    B("epoch", &r.epoch, "epoch/D"); B("dur", &r.dur, "dur/D");
    B("lo", &r.lo, "lo/L"); B("hi", &r.hi, "hi/L"); B("n_wrap", &r.nWrap, "n_wrap/L");
    B("n", &r.n, "n/L"); B("n_target", &r.nTarget, "n_target/L");
    B("n_pair", &r.nPair, "n_pair/L"); B("n_m2", &r.nM2, "n_m2/L"); B("n_mu", &r.nMu, "n_mu/L");
    B("both_pair", &r.bothPair, "both_pair/L"); B("both_m2", &r.bothM2, "both_m2/L"); B("missing", &r.missing, "missing/L");
    B("pair", r.pair, Form("pair[%d]/L", NP)); B("mu", r.mu, Form("mu[%d]/L", NP));
}

static std::vector<Row> loadRun(int run, int& nNew, bool& done) {
    char rs[16]; sprintf(rs, "%06d", run);
    TString cacheName = Form("%sMonitor/rawrate_Run%s.root", SAMPLE_DIR, rs);
    std::vector<Row> rows;
    std::set<std::pair<int, int>> have;
    Row r;
    done = false; nNew = 0;
    if (!gSystem->AccessPathName(cacheName)) {
        TFile* fc = TFile::Open(cacheName, "READ");
        auto* ps = fc ? (TParameter<int>*)fc->Get("schema") : nullptr;
        TTree* tc = (fc && ps && ps->GetVal() == SCHEMA) ? (TTree*)fc->Get("T_Raw") : nullptr;
        if (tc) {
            setBranches(tc, r, false);
            for (Long64_t i = 0; i < tc->GetEntries(); ++i) { tc->GetEntry(i); rows.push_back(r); have.insert({r.kind, r.sub}); }
            auto* pd = (TParameter<int>*)fc->Get("complete");
            done = pd && pd->GetVal() == 1;
        }
        if (fc) fc->Close();
    }
    if (done) return rows;

    TString dir = RawRunDir(rs);
    std::map<int, std::pair<TString, double>> files[2];
    TSystemDirectory d("d", dir);
    TList* fls = d.GetListOfFiles();
    double newest = 0;
    if (fls) {
        TIter next(fls); TSystemFile* sf;
        while ((sf = (TSystemFile*)next())) {
            TString nm = sf->GetName();
            int kind = nm.BeginsWith(Form("FADC_%s.root.", rs)) ? 0 : nm.BeginsWith(Form("SADC_%s.root.", rs)) ? 1 : -1;
            if (kind < 0) continue;
            int sub = TString(nm(nm.Last('.') + 1, 10)).Atoi();
            TString full = dir + "/" + nm;
            double mt = mtime(full);
            newest = std::max(newest, mt);
            files[kind][sub] = {full, mt};
        }
    }
    const double now = (double)time(nullptr);
    auto aged = [&](int k, int sub) { auto it = files[k].find(sub); return it != files[k].end() && now - it->second.second >= MIN_AGE_S; };

    auto advance = [](Long64_t& W, Long64_t& prevHi, const Row& x) {
        Long64_t lo = x.lo + W * TRG_WRAP;
        if (lo < prevHi - TRG_WRAP / 2) { W++; lo += TRG_WRAP; }
        Long64_t off = W * TRG_WRAP;
        W += x.nWrap;
        prevHi = x.hi + off;
        return off;
    };
    auto shift = [](TrgList& tl, Long64_t off) { for (auto& e : tl.v) e.first += off; tl.lo += off; tl.hi += off; };

    std::map<int, Row> sRow;
    for (auto& x : rows) if (x.kind == 1) sRow[x.sub] = x;
    std::map<int, TrgList> sTrg;
    for (auto& kv : files[1]) {
        if (have.count({1, kv.first}) || !aged(1, kv.first)) continue;
        TrgList tl;
        if (scanFile(kv.second.first, 1, kv.first, r, tl)) { rows.push_back(r); sRow[kv.first] = r; sTrg[kv.first] = std::move(tl); nNew++; }
    }
    std::map<int, std::pair<Long64_t, Long64_t>> sG;
    std::map<int, Long64_t> sOff;
    {
        Long64_t W = 0, prev = -TRG_WRAP;
        for (auto& x : sRow) { Long64_t off = advance(W, prev, x.second); sOff[x.first] = off; sG[x.first] = {x.second.lo + off, x.second.hi + off}; }
    }
    for (auto& kv : sTrg) shift(kv.second, sOff[kv.first]);
    auto sadcList = [&](int sub) -> const TrgList* {
        auto it = sTrg.find(sub);
        if (it != sTrg.end()) return &it->second;
        if (!aged(1, sub)) return nullptr;
        TrgList tl; Row tmp;
        if (!scanFile(files[1][sub].first, 1, sub, tmp, tl)) return nullptr;
        shift(tl, sOff[sub]);
        return &(sTrg[sub] = std::move(tl));
    };
    std::map<int, Row> fRow;
    for (auto& x : rows) if (x.kind == 0) fRow[x.sub] = x;
    Long64_t fW = 0, fPrev = -TRG_WRAP;
    const int lastF = files[0].empty() ? -1 : files[0].rbegin()->first;
    const int lastS = files[1].empty() ? -1 : files[1].rbegin()->first;
    for (auto& kv : files[0]) {
        int sub = kv.first;
        if (have.count({0, sub})) { advance(fW, fPrev, fRow[sub]); continue; }
        if (!aged(0, sub)) break;
        TrgList fl;
        if (!scanFile(kv.second.first, 0, sub, r, fl)) continue;
        Long64_t fW0 = fW, fPrev0 = fPrev;
        shift(fl, advance(fW, fPrev, r));
        Long64_t sMaxHi = -1;
        for (auto& g : sG) sMaxHi = std::max(sMaxHi, g.second.second);
        bool runOver = sub == lastF && lastS >= sub && aged(1, lastS);
        if (sMaxHi < fl.hi && !runOver) { fW = fW0; fPrev = fPrev0; break; }
        std::vector<const TrgList*> sl;
        for (auto& g : sG)
            if (g.second.second >= fl.lo && g.second.first <= fl.hi) { auto* p = sadcList(g.first); if (p) sl.push_back(p); }
        matchFadc(r, fl, sl);
        rows.push_back(r); nNew++;
        if (nNew % 200 == 0) { printf("\r  [%s] %d new raw files", rs, nNew); fflush(stdout); }
    }
    if (nNew) printf("\r  [%s] %d new raw files\n", rs, nNew);

    int nF = 0; for (auto& x : rows) if (x.kind == 0) nF++;
    done = (now - newest >= DONE_AGE_S) && nF == (int)files[0].size() && (int)sRow.size() == (int)files[1].size();

    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.kind != b.kind ? a.kind < b.kind : a.sub < b.sub; });
    if (nNew || done) {
        gSystem->mkdir(SAMPLE_DIR "Monitor", kTRUE);
        TFile fo(cacheName, "RECREATE");
        TTree to("T_Raw", "per raw file trigger counts (kind 0 FADC, 1 SADC)");
        setBranches(&to, r, true);
        for (auto& x : rows) { r = x; to.Fill(); }
        to.Write();
        TParameter<int>("schema", SCHEMA).Write();
        TParameter<int>("complete", done ? 1 : 0).Write();
    }
    return rows;
}

static void timeAxis(TAxis* a) {
    a->SetTimeDisplay(1);
    a->SetTimeFormat("%m/%d");
    a->SetTimeOffset(9 * 3600, "gmt");
    a->SetNdivisions(510);
}

}

void RawRate(TString runs, TString outTag = "", double binSec = -1) {
    using namespace rawrate;
    gErrorIgnoreLevel = kError;
    gStyle->SetOptStat(0);
    std::vector<int> list = parseRuns(runs);
    if (list.empty()) return;
    if (outTag == "") outTag = Form("%dto%d", list.front(), list.back());
    if (binSec < 0) binSec = list.size() > 3 ? 3600 : 0;

    enum { G_TOT, G_TGT, G_VM2, G_VPAIR, G_TONLY, G_VONLY, G_BOTH, G_BOTHP, G_MU, G_MISS, NG };
    std::vector<TGraph*> g(NG);
    for (auto& x : g) x = new TGraph();
    std::vector<TGraph*> gP(NP), gM(NP);
    for (int p = 0; p < NP; ++p) { gP[p] = new TGraph(); gM[p] = new TGraph(); }
    std::vector<std::pair<double, int>> runStart;

    printf("%6s %7s %8s %8s %8s %8s %8s %8s %8s %7s %9s\n", "run", "live[h]", "tot", "target", "vetoTCB", "vetoPair", "tgtOnly", "vetoOnly", "both", "mu", "missing");
    for (int run : list) {
        int nNew = 0; bool done = false;
        std::vector<Row> rows = loadRun(run, nNew, done);
        if (rows.empty()) continue;
        double dF = 0, dS = 0, e0 = 1e30;
        double sT = 0, sG = 0, sV = 0, sP = 0, sB = 0, sM = 0, sX = 0, sR = 0;
        std::map<std::pair<int, long>, std::pair<Row, double>> bins;
        for (auto& x : rows) {
            if (x.dur < 30 || x.epoch <= 0) continue;
            e0 = std::min(e0, x.epoch - x.dur);
            long b = binSec > 0 ? (long)(x.epoch / binSec) : x.sub;
            auto& bk = bins[{x.kind, b}];
            Row& a = bk.first;
            if (bk.second == 0) { a = x; a.epoch = 0; a.dur = 0; a.lo = 0; a.hi = -1; a.n = a.nTarget = a.nPair = a.nM2 = a.nMu = a.bothPair = a.bothM2 = a.missing = 0; for (int p = 0; p < NP; ++p) a.pair[p] = a.mu[p] = 0; }
            a.dur += x.dur; a.epoch += x.epoch * x.dur; bk.second += 1;
            a.n += x.n; a.nTarget += x.nTarget; a.nPair += x.nPair; a.nM2 += x.nM2; a.nMu += x.nMu;
            a.bothPair += x.bothPair; a.bothM2 += x.bothM2; a.missing += x.missing; a.hi += x.hi - x.lo + 1;
            for (int p = 0; p < NP; ++p) { a.pair[p] += x.pair[p]; a.mu[p] += x.mu[p]; }
        }
        for (auto& kv : bins) {
            Row& r = kv.second.first;
            r.epoch /= r.dur;
            double d = r.dur;
            if (r.kind == 0) {
                Long64_t range = r.hi + 1;
                g[G_TOT]->AddPoint(r.epoch, r.n / d);        g[G_TGT]->AddPoint(r.epoch, r.nTarget / d);
                g[G_VM2]->AddPoint(r.epoch, r.nM2 / d);      g[G_VPAIR]->AddPoint(r.epoch, r.nPair / d);
                g[G_TONLY]->AddPoint(r.epoch, (r.nTarget - r.bothM2) / d);
                g[G_VONLY]->AddPoint(r.epoch, (r.nM2 - r.bothM2) / d);
                g[G_BOTH]->AddPoint(r.epoch, r.bothM2 / d);  g[G_BOTHP]->AddPoint(r.epoch, r.bothPair / d);
                if (range > 0) g[G_MISS]->AddPoint(r.epoch, 100.0 * r.missing / range);
                dF += d; sT += r.n; sG += r.nTarget; sV += r.nM2; sP += r.nPair; sB += r.bothM2; sX += r.missing; sR += range;
            } else {
                g[G_MU]->AddPoint(r.epoch, r.nMu / d);
                for (int p = 0; p < NP; ++p) { gP[p]->AddPoint(r.epoch, r.pair[p] / d); gM[p]->AddPoint(r.epoch, r.mu[p] / d); }
                dS += d; sM += r.nMu;
            }
        }
        runStart.push_back({e0, run});
        if (dF > 0)
            printf("%6d %7.2f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %8.2f %7.3f %8.3f%%%s\n", run, dF / 3600, sT / dF, sG / dF, sV / dF, sP / dF,
                    (sG - sB) / dF, (sV - sB) / dF, sB / dF, dS > 0 ? sM / dS : 0, sR > 0 ? 100 * sX / sR : 0, done ? "" : "  (in progress)");
    }

    TString pdf = ResultDir() + Form("RawRate_%s.pdf", outTag.Data());
    TCanvas c("c", "", 1400, 900);
    auto one = [&](TGraph* gr, const char* title, const char* yt, int col) {
        gr->SetTitle(Form("%s;Date (KST);%s", title, yt));
        gr->SetMarkerStyle(20); gr->SetMarkerSize(0.25); gr->SetMarkerColor(col);
        gr->Draw("AP"); timeAxis(gr->GetXaxis());
        gPad->Update();
        double ylo = gPad->GetUymin(), yhi = gPad->GetUymax();
        TLine l; l.SetLineStyle(3); l.SetLineColor(kGray + 1);
        TLatex t; t.SetTextSize(0.025); t.SetTextAngle(90); t.SetTextColor(kGray + 2);
        for (auto& rs : runStart) {
            l.DrawLine(rs.first, ylo, rs.first, yhi);
            if (runStart.size() <= 40) t.DrawLatex(rs.first, ylo + 0.03 * (yhi - ylo), Form("%d", rs.second));
        }
    };
    c.Divide(3, 2);
    c.cd(1); one(g[G_TOT],  "Total trigger rate", "Rate [Hz]", kBlack);
    c.cd(2); one(g[G_TGT],  "Target (FADC ch0|ch1 hit)", "Rate [Hz]", kRed + 1);
    c.cd(3); one(g[G_VM2],  "VETO (TCB rule: SADC >=2 ch, or >=1 ch with target)", "Rate [Hz]", kBlue + 1);
    c.cd(4); one(g[G_TONLY], "Target only", "Rate [Hz]", kOrange + 7);
    c.cd(5); one(g[G_VONLY], "VETO only", "Rate [Hz]", kAzure + 1);
    c.cd(6); one(g[G_BOTH], "Both (Target AND VETO, matched by TrgNum)", "Rate [Hz]", kMagenta + 1);
    c.Print(pdf + "(");
    c.Clear(); c.Divide(2, 2);
    c.cd(1); one(g[G_VPAIR], "VETO (>=1 panel with both PMTs)", "Rate [Hz]", kBlue + 2);
    c.cd(2); one(g[G_BOTHP], "Both, panel-pair VETO", "Rate [Hz]", kMagenta + 2);
    c.cd(3); one(g[G_MU], Form("Muon (>=2 panels or panel ADC>%.0f)", SADC_MU_ADC), "Rate [Hz]", kGreen + 2);
    c.cd(4); one(g[G_MISS], "Missing triggers (TrgNum in neither FADC nor SADC)", "Fraction [%]", kBlack);
    c.Print(pdf);

    auto panels = [&](std::vector<TGraph*>& gg, const char* title, bool close) {
        c.Clear(); c.Divide(5, 3);
        for (int p = 0; p < NP; ++p) {
            c.cd(p + 1); gPad->SetLogy();
            gg[p]->SetTitle(Form("panel %d;;Rate [Hz]", p));
            gg[p]->SetMarkerStyle(20); gg[p]->SetMarkerSize(0.2); gg[p]->SetMarkerColor(kBlue + 1);
            gg[p]->Draw("AP"); timeAxis(gg[p]->GetXaxis());
            gPad->Update();
            double ylo = std::pow(10, gPad->GetUymin()), yhi = std::pow(10, gPad->GetUymax());
            TLine l; l.SetLineStyle(3); l.SetLineColor(kGray + 1);
            for (auto& rs : runStart) l.DrawLine(rs.first, ylo, rs.first, yhi);
        }
        c.cd(0); TLatex t; t.SetNDC(); t.SetTextSize(0.02); t.DrawLatex(0.01, 0.985, title);
        c.Print(close ? pdf + ")" : pdf);
    };
    panels(gP, "Per-panel pair rate (both PMTs of the panel)", false);
    panels(gM, Form("Per-panel muon rate (panel in a >=2-panel event, or panel ADC>%.0f)", SADC_MU_ADC), true);
    printf("PDF: %s\n", pdf.Data());
}

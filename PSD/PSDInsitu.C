#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1D.h"
#include "TParameter.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include <vector>
#include <map>
#include <fstream>
#include <algorithm>
#include "../Essential/AnalysisCondition.h"

// In-situ fast-neutron reference for PSD in the IBD-era PMT state: nGd pair prompts 150 us - 2 ms after a tagged muon
// (cosmogenic recoil enriched) vs prompts > 10 ms after the last muon, both net of accidentals (cand - 0.98 acci), |A| < 0.2.
// Also the per-run gamma band: median of accidental prompts (1.2-3 MeV, |A| < 0.2) for ours_B and prospect_p50_AB.
static const char* kKeys[] = {"ours", "neos_thr", "neos_tp", "neos_sig", "prospect_nim", "prospect_p50", "nucifer", "stereo40", "stereo80", "stereo120",
    "gatti", "pk_q", "rise", "tot10", "tot50", "q040", "fp20", "fp40", "fp60", "fp100", "llr", "llr_short"};
static const int NK = sizeof(kKeys) / sizeof(kKeys[0]);

static std::vector<double> MuonTimes(int run) {
    TChain ch("T_MuonTime");
    TString dir = Form("%sStep2/parts", SAMPLE_DIR), pref = Form("step2_Run%06d_sub", run);
    TSystemDirectory d("d", dir); TList* fl = d.GetListOfFiles(); TIter nx(fl); TSystemFile* sf;
    while ((sf = (TSystemFile*)nx())) { TString nm = sf->GetName(); if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root") && !nm.Contains("_veto")) ch.Add(dir + "/" + nm); }
    Double_t t; ch.SetBranchStatus("*", 0); ch.SetBranchStatus("t_us", 1); ch.SetBranchAddress("t_us", &t);
    std::vector<double> mu; mu.reserve(ch.GetEntries()); for (Long64_t i = 0; i < ch.GetEntries(); i++) { ch.GetEntry(i); mu.push_back(t); }
    std::sort(mu.begin(), mu.end()); return mu;
}

void PSDInsitu(const char* pairs, const char* ambeAcc, const char* out, const char* bandTxt) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    TFile fp(pairs); TTree* t = (TTree*)fp.Get("T_PairsMethods");
    Int_t run, acci, ok[2]; Double_t t1; Float_t E[2], A[2]; Float_t v[NK][3][2];
    t->SetBranchAddress("run", &run); t->SetBranchAddress("acci", &acci); t->SetBranchAddress("t1", &t1); t->SetBranchAddress("ok", ok);
    t->SetBranchAddress("E", E); t->SetBranchAddress("A", A);
    const char* cs[3] = {"A", "B", "AB"};
    for (int m = 0; m < NK; m++) for (int c = 0; c < 3; c++) t->SetBranchAddress(Form("%s_%s", kKeys[m], cs[c]), v[m][c]);
    // per prompt: class 0 = muon-tagged (150 us - 2 ms), 1 = far (> 10 ms); store values
    struct R { int cls, acci, e; float val[NK][3]; };
    std::vector<R> rows;
    std::map<int, std::vector<double>> bandOurs, bandP50;
    std::map<int, std::vector<double>> mus; int cur = -1; std::vector<double>* mu = nullptr;
    double el[4] = {1.2, 2, 3, 4};
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
        t->GetEntry(i);
        if (!ok[0] || std::fabs(A[0]) >= 0.2 || E[0] < 1.2 || E[0] >= 4) continue;
        if (acci && E[0] < 3) { bandOurs[run].push_back(v[0][1][0]); bandP50[run].push_back(v[5][2][0]); }
        if (run != cur) { cur = run; mus[run] = MuonTimes(run); mu = &mus[run]; printf("run %d: %zu muons\n", run, mu->size()); }
        auto it = std::upper_bound(mu->begin(), mu->end(), t1); double dmu = (it == mu->begin()) ? 1e12 : t1 - *(it - 1);
        int cls = (dmu >= 150 && dmu < 2000) ? 0 : (dmu > 10000 ? 1 : -1); if (cls < 0) continue;
        R r; r.cls = cls; r.acci = acci; r.e = E[0] < 2 ? 0 : E[0] < 3 ? 1 : 2;
        for (int m = 0; m < NK; m++) for (int c = 0; c < 3; c++) r.val[m][c] = v[m][c][0];
        rows.push_back(r);
    }
    // gamma band per run
    { std::ofstream o(bandTxt); o << "# run  N_acci_prompts  median ours_B  median prospect_p50_AB   (accidental prompts, 1.2-3 MeV, |A| < 0.2)\n";
      for (auto& kv : bandOurs) { auto a = kv.second, b = bandP50[kv.first]; std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
          o << Form("%d %zu %.5f %.5f\n", kv.first, a.size(), a.empty() ? -9. : a[a.size() / 2], b.empty() ? -9. : b[b.size() / 2]); } }
    // histograms: net (cand - 0.98 acci) per class, method, channel, slice
    TFile fa(ambeAcc); TFile fo(out, "RECREATE");
    printf("\nPMT B: fraction of prompts above the AmBe 90 %% gamma cut (net). AmBe n-like acceptance | in-situ muon-tagged | far from muon\n");
    for (int m = 0; m < NK; m++) for (int c = 0; c < 3; c++) {
        std::vector<double> q; for (auto& r : rows) if (r.cls == 1 && r.acci) q.push_back(r.val[m][c]); if (q.size() < 20) continue; std::sort(q.begin(), q.end());
        double a = q[q.size() / 200], b = q[q.size() - 1 - q.size() / 200], w = b - a; a -= 0.75 * w; b += 0.75 * w;
        for (int e = 0; e < 3; e++) for (int cls = 0; cls < 2; cls++) {
            TString nm = Form("%s_%s_%s_E%d", kKeys[m], cs[c], cls ? "far" : "mutag", e);
            TH1D h(nm, Form("%s PMT %s, %s, net prompt, %.1f-%.1f MeV, |A| < 0.2;value;unit area", kKeys[m], cs[c], cls ? "> 10 ms after muon" : "150 us - 2 ms after muon", el[e], el[e + 1]), 120, a, b);
            double nC = 0, nA = 0;
            for (auto& r : rows) if (r.cls == cls && r.e == e) { h.Fill(r.val[m][c], r.acci ? -0.98 : 1.0); (r.acci ? nA : nC) += 1; }
            double net = nC - 0.98 * nA;
            if (h.Integral() > 0) h.Scale(1. / h.Integral());
            fo.cd(); h.Write(); TParameter<double>(nm + "_Nnet", net).Write(); TParameter<double>(nm + "_Ncand", nC).Write(); TParameter<double>(nm + "_Nacci", nA).Write();
            // PMT B: compare with AmBe at the AmBe 90 % gamma cut (high side = neutron-like if the n mean is above the gamma mean)
            if (c == 1 && cls == 1) {
                TH1D *ga = (TH1D*)fa.Get(Form("%s_B_gAccAbove_E%d", kKeys[m], e)), *na = (TH1D*)fa.Get(Form("%s_B_nAccAbove_E%d", kKeys[m], e));
                TH1D *gd = (TH1D*)fa.Get(Form("%s_B_g_E%d", kKeys[m], e)), *nd = (TH1D*)fa.Get(Form("%s_B_n_E%d", kKeys[m], e));
                if (!ga || !na) continue;
                bool up = nd->GetMean() > gd->GetMean(); int kb = 1;
                for (int k = 1; k <= ga->GetNbinsX(); k++) if (up ? ga->GetBinContent(k) <= 0.10 : ga->GetBinContent(k) <= 0.90) { kb = k; break; }
                double cut = ga->GetBinLowEdge(kb), accN = up ? na->GetBinContent(kb) : 1 - na->GetBinContent(kb);
                double f[2];
                for (int cl = 0; cl < 2; cl++) { double above = 0, tot = 0;
                    for (auto& r : rows) if (r.cls == cl && r.e == e) { double wgt = r.acci ? -0.98 : 1.0; tot += wgt; if (up ? r.val[m][1] >= cut : r.val[m][1] < cut) above += wgt; }
                    f[cl] = tot > 0 ? above / tot : -1; }
                printf("  %-13s %.1f-%.1f MeV: cut %.4g  AmBe n %.2f | mu-tagged %.2f | far %.2f  (net N mu-tagged %.0f)\n", kKeys[m], el[e], el[e + 1], cut, accN, f[0], f[1],
                    [&] { double n = 0; for (auto& r : rows) if (r.cls == 0 && r.e == e) n += r.acci ? -0.98 : 1; return n; }());
            }
        }
    }
    fo.Close();
}

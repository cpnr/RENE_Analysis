#include "TFile.h"
#include "TTree.h"
#include "TObjArray.h"
#include "TBranch.h"
#include "TLeaf.h"
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdio>

// PSD methods (results/misc/psd/pairs_methods.root, RENE4) applied to the IBD pairs: for every method and channel, the fraction of net
// candidate prompts beyond the accidental-prompt 90 % quantile (upper tail) and 10 % quantile (lower tail), |A_prompt| < 0.2, per
// prompt-energy slice; the delayed n-Gd gammas (6-10 MeV) are the control. Prints a table; PSDMethodsIBD(csv) also writes it.
void PSDMethodsIBD(const char* csv = "results/misc/psd/psd_methods_ibd.csv") {
    TFile f("results/misc/psd/pairs_methods.root"); TTree* t = (TTree*)f.Get("T_PairsMethods");
    Int_t acci, ok[2]; Float_t E[2], A[2]; t->SetBranchAddress("acci", &acci); t->SetBranchAddress("ok", ok); t->SetBranchAddress("E", E); t->SetBranchAddress("A", A);
    // discover method branches: name_<A|B|AB>[2]
    std::vector<std::string> keys; std::map<std::string, Float_t*> val; TObjArray* bl = t->GetListOfBranches();
    for (int i = 0; i < bl->GetEntries(); i++) { std::string n = bl->At(i)->GetName(); if (n == "run" || n == "acci" || n == "dt" || n == "t1" || n == "t2" || n == "E" || n == "A" || n == "ok") continue;
        TLeaf* lf = ((TBranch*)bl->At(i))->GetLeaf(n.c_str()); if (!lf || lf->GetLen() != 2 || std::string(lf->GetTypeName()) != "Float_t") continue;
        val[n] = new Float_t[2]; t->SetBranchAddress(n.c_str(), val[n]); keys.push_back(n); }
    struct Row { int acci, ok[2]; float E[2], A[2]; std::map<std::string, float> v[2]; }; std::vector<Row> rows;
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); Row r; r.acci = acci; for (int k = 0; k < 2; k++) { r.ok[k] = ok[k]; r.E[k] = E[k]; r.A[k] = A[k]; for (auto& kv : val) r.v[k][kv.first] = kv.second[k]; } rows.push_back(r); }
    const double sc = 0.98; struct Sl { int s; double lo, hi; const char* n; }; const Sl sl[4] = {{0, 1.2, 2, "p1.2-2"}, {0, 2, 3, "p2-3"}, {0, 3, 4, "p3-4"}, {1, 6, 10, "d6-10"}};
    FILE* fo = fopen(csv, "w"); fprintf(fo, "method,slice,net,acci,q10,q90,frac_below_q10,frac_above_q90,err,excess_low,excess_high\n");
    printf("%-18s %-7s %6s %6s | %-22s | %-22s\n", "method", "slice", "net", "acci", "below acci-q10: net (exc)", "above acci-q90: net (exc)");
    for (auto& k : keys) for (auto& q : sl) {
        std::vector<double> xa, xc; for (auto& r : rows) { if (r.E[q.s] < q.lo || r.E[q.s] >= q.hi || std::fabs(r.A[q.s]) > 0.2) continue; if (!r.ok[q.s]) continue; float x = r.v[q.s][k]; if (x == -9.f) continue; (r.acci ? xa : xc).push_back(x); }   // -9 = waveform not usable
        if (xa.size() < 30) continue; std::vector<double> s = xa; std::sort(s.begin(), s.end()); double q10 = s[(size_t)(0.1 * s.size())], q90 = s[(size_t)(0.9 * s.size())];
        auto cnt = [&](std::vector<double>& x, bool hi) { return (double)std::count_if(x.begin(), x.end(), [&](double y) { return hi ? y > q90 : y < q10; }); };
        double na = xa.size(), nc = xc.size(), net = nc - sc * na; double fa[2], fn[2], er[2];
        for (int h = 0; h < 2; h++) { double aa = cnt(xa, h), cc = cnt(xc, h); fa[h] = aa / na; fn[h] = (cc - sc * aa) / net; er[h] = std::sqrt(cc + sc * sc * aa) / net; }
        printf("%-18s %-7s %6.0f %6.0f | %5.3f (%+.3f +- %.3f) | %5.3f (%+.3f +- %.3f)\n", k.c_str(), q.n, net, na, fn[0], fn[0] - fa[0], er[0], fn[1], fn[1] - fa[1], er[1]);
        fprintf(fo, "%s,%s,%.0f,%.0f,%g,%g,%.4f,%.4f,%.4f,%.4f,%.4f\n", k.c_str(), q.n, net, na, q10, q90, fn[0], fn[1], er[1], fn[0] - fa[0], fn[1] - fa[1]);
    }
    fclose(fo); printf("-> %s\n", csv);
}

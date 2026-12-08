#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TKey.h"
#include "TIterator.h"
#include <set>
#include <string>
#include <cstdio>
#include <cmath>

// AmBe (run 4221, pre HV cycle) PSD method table from results/misc/psd/ambe_methods_acceptance.root (RENE4): unit-area n / g
// distributions and acceptance-above-cut curves per method, channel (A, B, AB) and prompt-energy slice (E0 1.2-2, E1 2-3, E2 3-4 MeV).
// FOM = |mu_n - mu_g| / (FWHM_n + FWHM_g) from Gaussian cores; rejection = neutron fraction cut away at 90 % gamma acceptance (best side).
// -> results/misc/psd/psd_methods_ambe.csv
void PSDMethodsTable(const char* csv = "results/misc/psd/psd_methods_ambe.csv") {
    TFile f("results/misc/psd/ambe_methods_acceptance.root"); std::set<std::string> keys;
    TIter it(f.GetListOfKeys()); TKey* k; while ((k = (TKey*)it())) { std::string s = k->GetName(); size_t p = s.find("_n_E"); if (p != std::string::npos) keys.insert(s.substr(0, s.rfind('_', p - 1))); }
    auto core = [](TH1D* h, double& mu, double& fwhm) {   // Gaussian core: iterate the fit range about the peak
        mu = h->GetBinCenter(h->GetMaximumBin()); double sg = h->GetRMS(); TF1 g("g", "gaus", mu - 1.5 * sg, mu + 1.5 * sg);
        for (int i = 0; i < 3; i++) { g.SetRange(mu - 1.5 * sg, mu + 1.5 * sg); h->Fit(&g, "QNR"); mu = g.GetParameter(1); sg = std::fabs(g.GetParameter(2)); } fwhm = 2.355 * sg; };
    FILE* fo = fopen(csv, "w"); fprintf(fo, "method,ch,slice,mu_n,mu_g,fwhm_n,fwhm_g,fom_fwhm,side,rej_90,sep_sigma\n");
    printf("%-14s %-3s %-5s %7s %7s %6s | %4s %6s\n", "method", "ch", "slice", "mu_n", "mu_g", "FOM", "side", "rej90");
    const char* chs[3] = {"A", "B", "AB"}; const char* sls[3] = {"1.2-2", "2-3", "3-4"};
    for (auto& key : keys) for (int c = 0; c < 3; c++) for (int e = 0; e < 3; e++) {
        TH1D* hn = (TH1D*)f.Get(Form("%s_%s_n_E%d", key.c_str(), chs[c], e)), *hg = (TH1D*)f.Get(Form("%s_%s_g_E%d", key.c_str(), chs[c], e));
        TH1D* an = (TH1D*)f.Get(Form("%s_%s_nAccAbove_E%d", key.c_str(), chs[c], e)), *ag = (TH1D*)f.Get(Form("%s_%s_gAccAbove_E%d", key.c_str(), chs[c], e));
        if (!hn || !hg || !an || !ag || hn->Integral() <= 0 || hg->Integral() <= 0) continue;
        double mn, mg, wn, wg; core(hn, mn, wn); core(hg, mg, wg); double fom = std::fabs(mn - mg) / (wn + wg);
        // upper side: keep gammas below x where gAccAbove = 0.1; lower side: keep gammas above x where gAccAbove = 0.9
        double rejU = 0, rejL = 0; for (int b = 1; b <= ag->GetNbinsX(); b++) { if (ag->GetBinContent(b) <= 0.1) { rejU = an->GetBinContent(b); break; } }
        for (int b = ag->GetNbinsX(); b >= 1; b--) { if (ag->GetBinContent(b) >= 0.9) { rejL = 1 - an->GetBinContent(b); break; } }
        bool up = rejU >= rejL; double rej = up ? rejU : rejL;
        printf("%-14s %-3s %-5s %7.3f %7.3f %6.2f | %4s %6.2f\n", key.c_str(), chs[c], sls[e], mn, mg, fom, up ? "up" : "low", rej);
        fprintf(fo, "%s,%s,%s,%g,%g,%g,%g,%.3f,%s,%.3f,%.2f\n", key.c_str(), chs[c], sls[e], mn, mg, wn, wg, fom, up ? "up" : "low", rej, 2.355 * fom);
    }
    fclose(fo); printf("-> %s\n", csv);
}

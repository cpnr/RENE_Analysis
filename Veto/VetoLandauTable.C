#include "VetoPMTPeriod.C"
#include <fstream>

// Landau(x)Gauss fit table per dataset and PMT (same fitLandau as VetoPMTPeriod.C): PID, HV, THR, MPV, chi2.
// Output: results/misc/veto_pmt_history/tables/landau_fits.txt
struct DS { const char* period; int run; const char* file; const char* hpre; double hv; };   // hv: uniform HV, 0 = per-PID map or unknown

static double hvFor(const DS& d, int pid) {
    if (d.run == 1434 && pid == 6) return 2300;
    if (d.run == 1950) return HV_APR.count(pid) ? HV_APR[pid] : 0;
    if (d.run >= 9998) return HV_NOW.count(pid) ? HV_NOW[pid] : 0;
    return d.hv;
}

void VetoLandauTable() {
    TH1::AddDirectory(false);
    std::vector<DS> L;
    for (int r : {1432, 1433, 1434}) L.push_back({"2024-12", r, nullptr, "h_Qsum_S_", r == 1432 ? 0. : 2200.});
    for (auto& x : DEC24A) L.push_back({"2024-12", x.run, nullptr, "h_Qsum_S_", x.hv});
    L.push_back({"2024-12", 1440, nullptr, "h_Qsum_S_", 0});
    for (auto& x : SCAN_A) L.push_back({"2025-01", x.run, nullptr, "h_Qsum_S_", x.hv});
    for (auto& x : SCAN_B1) L.push_back({"2025-01", x.run, nullptr, "h_Qsum_S_", x.hv});
    for (auto& x : SCAN_B2) L.push_back({"2025-01", x.run, nullptr, "h_Qsum_S_", x.hv});
    L.push_back({"2025-04", 1950, nullptr, "h_Qsum_S_", 0});
    L.push_back({"2026-09", 9999, "underground_C1_4288_4333.root", "sat_", 0});
    L.push_back({"2026-09", 9998, "underground_C5_4347_4363.root", "sat_", 0});
    std::sort(L.begin(), L.end(), [](const DS& a, const DS& b) { return a.run < b.run; });

    std::ofstream o(Form("%stables/landau_fits.txt", IN));
    o << "# fit: Landau(x)Gauss (langaus), seeded by a pure Landau; Rebin(2) -> 20 ADC bins, range [0.6,4]x MPV, chi2 fit (QRN)\n";
    o << "# MPV = most probable value of the Landau(x)Gauss; sigma = Landau width. HV 0 = unknown. run 9999 = IBD runs C1 4288-4333 (22 runs, 506 h), 9998 = C5 4347-4363 (17 runs, 408 h, higher THR); saturation-tagged muons\n";
    o << "# period run ch pid HV THR N MPV MPVerr sigma chi2 ndf\n";
    int nfit = 0;
    for (auto& d : L) {
        TString fn = d.file ? TString(d.file) : TString(Form("histograms_SADC_Data_%06d.root", d.run));
        TFile* f = TFile::Open(Form("%s%s", IN, fn.Data())); if (!f || f->IsZombie()) continue;
        TH1D* hp = (TH1D*)f->Get("pid"); TH1D* ht = (TH1D*)f->Get("thr");
        for (int c = 0; c < 30; c++) {
            int pid = (int)hp->GetBinContent(c + 1); double thr = ht->GetBinContent(c + 1);
            TH1D* h = (TH1D*)f->Get(Form("%s%d", d.hpre, c));
            if (!h || thr >= 40000 || h->GetEntries() < 100) continue;
            Meas m = fitLandau(h, Form("t%d_%d", d.run, c)); if (!m.ok) continue;
            o << Form("%s %d %2d %2d %4.0f %4.0f %8.0f %7.1f %5.1f %6.1f %8.1f %3d\n", d.period, d.run, c, pid, hvFor(d, pid), thr, m.N, m.mpv, m.emp, m.sig, m.chi2, m.ndf);
            nfit++;
        }
        f->Close();
    }
    printf("-> %stables/landau_fits.txt (%d fits)\n", IN, nfit);
}

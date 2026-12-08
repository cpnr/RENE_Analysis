#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TRandom3.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include <vector>
#include <algorithm>
#include <fstream>
#include "../Essential/AnalysisCondition.h"
#include "../Essential/Step2Reader.h"

// IBD signal loss from each timing veto: random prompt times + delayed at dT ~ exp(-dT/tau) in [DT_MIN, DT_MAX],
// checked against the real muon times and clean singles (>= 1.2 MeV) of one run
void TimingVetoLoss(int run, const char* out, double vetoUs = MUON_VETO_US, long nRand = 2000000, double tau = 26.0) {
    SetChannel(CH_NGD);
    TString rs = Form("%06d", run);
    // muon times
    TChain cm("T_MuonTime");
    { TString dir = Form("%sStep2/parts", SAMPLE_DIR), pref = Form("step2_Run%s_sub", rs.Data());
      TSystemDirectory d("d", dir); TList* l = d.GetListOfFiles(); TIter nx(l); TSystemFile* sf;
      while ((sf = (TSystemFile*)nx())) { TString nm = sf->GetName();
          if (!sf->IsDirectory() && nm.BeginsWith(pref) && nm.EndsWith(".root") && !nm.Contains("_veto")) cm.Add(dir + "/" + nm); } }
    Double_t tm; cm.SetBranchStatus("*", 0); cm.SetBranchStatus("t_us", 1); cm.SetBranchAddress("t_us", &tm);
    std::vector<double> mu; mu.reserve(cm.GetEntries());
    for (Long64_t i = 0; i < cm.GetEntries(); i++) { cm.GetEntry(i); mu.push_back(tm); }
    std::sort(mu.begin(), mu.end());
    // clean singles after the muon veto, with echo removal as in RunBothChannels
    TChain* ts = OpenStep2Clean(rs.Data(), vetoUs);
    std::vector<S1S2_Candidate> all = LoadCleanSingles(ts, LOWER_LIMIT, "load", vetoUs);
    std::sort(all.begin(), all.end());
    std::vector<double> sg; sg.reserve(all.size());
    double lastT = -1e30, lastQ = 0;
    for (auto& e : all) {
        double d = e._t_us - lastT;
        if (d >= ECHO_DT_MIN_US && d <= ECHO_DT_MAX_US && e._pe_sum < ECHO_FRAC * lastQ) continue;
        sg.push_back(e._t_us); lastT = e._t_us; lastQ = e._pe_sum;
    }
    if (sg.size() < 2) return;
    double t0 = sg.front() + 2000, t1 = sg.back() - 2000;
    auto sinceMu = [&](double x) { auto it = std::upper_bound(mu.begin(), mu.end(), x); return it == mu.begin() ? 1e30 : x - *(it - 1); };
    auto anyIn = [&](double a, double b) { auto it = std::upper_bound(sg.begin(), sg.end(), a); return it != sg.end() && *it < b; };  // single in (a, b)
    auto anyInClosed = [&](double a, double b) { auto it = std::lower_bound(sg.begin(), sg.end(), a); return it != sg.end() && *it < b; }; // [a, b)
    TRandom3 rnd(run);
    long n = 0, cMu = 0, cPre = 0, cPost = 0, cIn = 0, cAll = 0;
    while (n < nRand) {
        double dt = -tau * log(rnd.Uniform()); if (dt < DT_MIN_US || dt > DT_MAX_US) continue;
        double tp = rnd.Uniform(t0, t1), td = tp + dt; n++;
        bool vMu = sinceMu(tp) < vetoUs || sinceMu(td) < vetoUs;
        bool vPre = anyInClosed(tp - ISO_PRE_US, tp);
        bool vPost = anyIn(td, td + ISO_POST_US + 1e-9);
        bool vIn = anyIn(tp, tp + DT_MAX_US + 1e-9);
        cMu += vMu; cPre += vPre; cPost += vPost; cIn += vIn; cAll += (vMu || vPre || vPost || vIn);
    }
    std::ofstream o(out);
    o << run << " " << n << " " << cMu << " " << cPre << " " << cPost << " " << cIn << " " << cAll << " "
      << mu.size() << " " << sg.size() << " " << (t1 - t0) * 1e-6 << "\n";
}

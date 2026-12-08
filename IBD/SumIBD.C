#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include "TFile.h"
#include "TTree.h"
#include "TParameter.h"
#include "../Essential/AnalysisCondition.h"

void SumIBD(TString runs, TString tag = "_nGd", double veto_cut_us = MUON_VETO_US) {
    std::vector<int> list;
    std::ifstream fin(runs.Data());
    std::string tok;
    if (fin) { while (fin >> tok) list.push_back(std::stoi(tok)); }
    else { std::stringstream ss(runs.Data()); while (std::getline(ss, tok, ',')) list.push_back(std::stoi(tok)); }

    double nC = 0, nA = 0, live = 0, dead = 0;
    printf("%6s %8s %6s %6s %8s %8s\n", "run", "live[h]", "IBD", "acci", "net/day", "err/day");
    for (int r : list) {
        TFile* f = TFile::Open(Form("%sStep3/step4_Run%06d%s%s.root", SAMPLE_DIR, r, tag.Data(), VetoTag(veto_cut_us).Data()), "READ");
        if (!f || f->IsZombie()) { printf("%6d  missing\n", r); continue; }
        auto* pl = (TParameter<double>*)f->Get("live_sec");
        auto* pd = (TParameter<double>*)f->Get("veto_dead_sec");
        if (!pl || !pd) { printf("%6d  old format (no live_sec)\n", r); f->Close(); continue; }
        double c = ((TTree*)f->Get("T_IBD"))->GetEntries();
        double a = ((TTree*)f->Get("T_IBD_Acci"))->GetEntries();
        double lv = pl->GetVal() - pd->GetVal();
        printf("%6d %8.2f %6.0f %6.0f %8.2f %8.2f\n", r, lv / 3600, c, a, (c - a) / lv * 86400, std::sqrt(c + a) / lv * 86400);
        nC += c; nA += a; live += pl->GetVal(); dead += pd->GetVal();
        f->Close();
    }
    double lv = live - dead;
    if (lv <= 0) return;
    printf("------------------------------------------------------\n");
    printf("%s  live %.2f d (veto dead %.2f%%)  IBD %.0f  acci %.0f\n", tag.Data(), lv / 86400, 100 * dead / live, nC, nA);
    printf("net %.1f +- %.1f /day\n", (nC - nA) / lv * 86400, std::sqrt(nC + nA) / lv * 86400);
}

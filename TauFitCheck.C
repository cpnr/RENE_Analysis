// TauFitCheck.C
//   The n-Gd capture time comes out ~47 us where ~30 us is expected. Rebuild
//   the accidental-subtracted dT spectrum exactly as DrawIBD does, then refit
//   it several ways to see which assumption is driving tau up.
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include <cstdio>
#include "./essential/AnalysisCondition.h"

static void report(const char* label, TF1* f, int itau, TFitResultPtr r) {
    double chi2 = f->GetChisquare(); int ndf = f->GetNDF();
    printf("  %-40s tau = %6.2f +/- %5.2f   chi2/ndf = %6.1f/%3d = %4.2f   %s\n",
            label, f->GetParameter(itau), f->GetParError(itau),
            chi2, ndf, ndf > 0 ? chi2 / ndf : 0.0,
            (r >= 0 && r->IsValid()) ? "OK" : "*** FIT NOT VALID ***");
}

void TauFitCheck(const char* tag = "Set1") {
    SetChannel(CH_NGD);
    const int dtN = (int)(DT_MAX_US - DT_MIN_US);

    TFile *fIn = TFile::Open(Form("/scratch/junkyo/SampleFiles/Step3/step4_Run%s_nGd.root", tag));
    if (!fIn || fIn->IsZombie()) { printf("cannot open step4 for tag %s\n", tag); return; }
    TTree *tOn   = (TTree*)fIn->Get("T_IBD");
    TTree *tAcci = (TTree*)fIn->Get("T_IBD_Acci");

    TH1D *hOn  = new TH1D("hOn",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hAc  = new TH1D("hAc",  ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    TH1D *hSub = new TH1D("hSub", ";#Deltat [#mus];Entries", dtN, DT_MIN_US, DT_MAX_US);
    hOn->Sumw2(); hAc->Sumw2(); hSub->Sumw2();

    IBD_Pair p;
    tOn->SetBranchAddress("pair", &p);
    for (Long64_t i = 0; i < tOn->GetEntries(); ++i) { tOn->GetEntry(i); hOn->Fill(p._dt_coinc); }
    tAcci->SetBranchAddress("pair", &p);
    for (Long64_t i = 0; i < tAcci->GetEntries(); ++i) {
        tAcci->GetEntry(i);
        hAc->Fill(p._dt_coinc - (DT_ACCI_US - DT_MIN_US));
    }
    double acciScale = (DT_MAX_US - DT_MIN_US) / DT_MAX_US;
    hSub->Add(hOn, hAc, 1.0, -acciScale);

    printf("\n=== tag %s, n-Gd : dT [%.0f, %.0f] us, %d bins ===\n", tag, DT_MIN_US, DT_MAX_US, dtN);
    printf("  on-time %.0f | accidental %.0f (scale %.4f) | net %.1f\n\n",
            hOn->Integral(), hAc->Integral(), acciScale, hSub->Integral());

    // (1) exactly DrawIBD's current fit, including BOTH parameter limits
    TF1 *f1 = new TF1("f1", "[0]*(exp(-x/[1]) - exp(-x/[2]))", DT_MIN_US, DT_MAX_US);
    f1->SetParameters(hSub->GetMaximum() * 1.6, DT_MAX_US * 0.35, 5.0);
    f1->SetParLimits(1, 5.0, DT_MAX_US * 1.5);
    f1->SetParLimits(2, 0.5, 50.0);
    TFitResultPtr r1 = hSub->Fit(f1, "RQ0S");
    report("(1) DrawIBD as-is (no pedestal)", f1, 1, r1);
    printf("       thermalisation = %.2f +/- %.2f us  (limit 0.5-50)\n",
            f1->GetParameter(2), f1->GetParError(2));

    // (2) same + flat pedestal: residual background is the classic reason a
    //     pure-exponential fit drags tau long
    TF1 *f2 = new TF1("f2", "[0]*(exp(-x/[1]) - exp(-x/[2])) + [3]", DT_MIN_US, DT_MAX_US);
    f2->SetParameters(hSub->GetMaximum() * 1.6, 30.0, 5.0, 5.0);
    f2->SetParLimits(1, 5.0, DT_MAX_US * 1.5);
    f2->SetParLimits(2, 0.5, 50.0);
    TFitResultPtr r2 = hSub->Fit(f2, "RQ0S");
    report("(2) + flat pedestal", f2, 1, r2);
    printf("       thermalisation = %.2f +/- %.2f us,  pedestal = %.2f +/- %.2f /bin\n",
            f2->GetParameter(2), f2->GetParError(2), f2->GetParameter(3), f2->GetParError(3));

    // (3) drop the thermalisation rise entirely: single exp + pedestal past 10 us
    TF1 *f3 = new TF1("f3", "[0]*exp(-x/[1]) + [2]", 10.0, DT_MAX_US);
    f3->SetParameters(hSub->GetMaximum(), 30.0, 5.0);
    f3->SetParLimits(1, 5.0, DT_MAX_US * 1.5);
    TFitResultPtr r3 = hSub->Fit(f3, "RQ0S");
    report("(3) single exp + pedestal, t>10us", f3, 1, r3);
    printf("       pedestal = %.2f +/- %.2f /bin\n", f3->GetParameter(2), f3->GetParError(2));

    // (4) same range, NO pedestal -- isolates how much the pedestal alone moves tau
    TF1 *f4 = new TF1("f4", "[0]*exp(-x/[1])", 10.0, DT_MAX_US);
    f4->SetParameters(hSub->GetMaximum(), 30.0);
    f4->SetParLimits(1, 5.0, DT_MAX_US * 1.5);
    TFitResultPtr r4 = hSub->Fit(f4, "RQ0S");
    report("(4) single exp, NO pedestal, t>10us", f4, 1, r4);

    // How big is the flat component really?
    double tail = 0; int nb = 0;
    for (int b = hSub->FindBin(80.0); b <= hSub->FindBin(99.0); ++b) { tail += hSub->GetBinContent(b); nb++; }
    double tailAvg = tail / nb;
    printf("\n  peak bin                       = %.1f\n", hSub->GetMaximum());
    printf("  measured tail 80-99 us         = %.2f /bin\n", tailAvg);
    printf("  expected tail if tau=30us      = %.2f /bin  (peak * exp(-(90-12)/30))\n",
            hSub->GetMaximum() * exp(-(90.0 - 12.0) / 30.0));
    fIn->Close();
}

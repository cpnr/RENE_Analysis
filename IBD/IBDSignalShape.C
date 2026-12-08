#include "TFile.h"
#include "TH1D.h"
#include "TRandom3.h"
#include "TNamed.h"
#include "TParameter.h"
#include <cmath>

// Expected reactor IBD prompt spectrum after selection, unit area, 0.05 MeV bins 1.0-10 MeV (rebin to taste).
// Flux: Vogel-Engel exponential-polynomial fits (fission fractions U235 0.58, U238 0.07, Pu239 0.30, Pu241 0.05);
// cross section ~ E_e p_e (zeroth order); E_vis = E_nu - 0.782 MeV; resolution 6 % / sqrt(E) (assumed).
static double PromptPdf(double ev) {
    double En = ev + 0.782; if (En < 1.806) return 0;
    const double a[4][3] = {{0.870, -0.160, -0.0910}, {0.896, -0.239, -0.0981}, {0.976, -0.162, -0.0790}, {0.793, -0.080, -0.1085}};
    const double fr[4] = {0.58, 0.07, 0.30, 0.05};
    double f = 0; for (int i = 0; i < 4; i++) f += fr[i] * std::exp(a[i][0] + a[i][1] * En + a[i][2] * En * En);
    double Ee = En - 1.293, pe = std::sqrt(std::max(0.0, Ee * Ee - 0.511 * 0.511));
    return f * Ee * pe;
}

void IBDSignalShape(const char* out = "results/misc/ibd_status/ibd_signal_shape.root", double res = 0.06, double tau = 26.0) {
    TH1::AddDirectory(false); TH1::SetDefaultSumw2(true);
    TRandom3 rnd(1);
    TH1D* hAll = new TH1D("hPromptAll", ";Prompt visible energy [MeV];Unit area / 0.2 MeV", 60, 0, 12);
    TH1D* h = new TH1D("hPrompt", ";Prompt visible energy [MeV];Unit area / 0.05 MeV", 180, 1.0, 10);
    double pdfMax = 0; for (double e = 0; e < 10; e += 0.005) pdfMax = std::max(pdfMax, PromptPdf(e)); pdfMax *= 1.05;   // rejection-sampling envelope above the true maximum
    const int N = 2000000; long inWin = 0;
    for (int i = 0; i < N; i++) {
        double ev; do { ev = rnd.Uniform(0, 10); } while (rnd.Uniform(0, pdfMax) > PromptPdf(ev));
        ev = rnd.Gaus(ev, res * std::sqrt(std::max(ev, 1e-3)));
        hAll->Fill(ev); if (ev >= 1.2 && ev < 10) { h->Fill(ev); inWin++; }
    }
    double fPrompt = (double)inWin / N;
    double fDT = std::exp(-2.0 / tau) - std::exp(-100.0 / tau);
    h->Scale(1. / h->Integral()); hAll->Scale(1. / hAll->Integral());
    TFile f(out, "RECREATE");
    h->Write(); hAll->Write();
    TParameter<double>("eff_prompt_1p2_10", fPrompt).Write();
    TParameter<double>("eff_dT_2_100_tau", fDT).Write();
    TParameter<double>("tau_us", tau).Write();
    TParameter<double>("resolution_a_over_sqrtE", res).Write();
    TNamed("model", "Vogel-Engel fluxes (0.58/0.07/0.30/0.05), sigma ~ Ee*pe, Evis = Enu - 0.782, 6%/sqrt(E) smear; dT exp(-t/26 us) from AmBe 4221").Write();
    printf("prompt 1.2-10 MeV fraction %.4f, mean %.2f MeV; dT 2-100 us efficiency (tau %.0f us) %.4f\n", fPrompt, h->GetMean(), tau, fDT);
}

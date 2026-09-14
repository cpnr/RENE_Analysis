#include "/home/ojk/analysis3/essential/AnalysisCondition.h"
#include "/home/ojk/analysis3/essential/Step2Reader.h"
#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TSystem.h"
#include <cstdio>
#include <fstream>
#include <vector>
#include <algorithm>

// MEASURE the muon-correlated fraction of the IBD candidate sample, per prompt
// energy band, instead of trying to cut it away.
//
// Every clean single carries dt_mu = time since the previous tagged muon. For
// an event with NO muon correlation, dt_mu is just a Poisson waiting time:
// exp(-dt/tau_rand) with tau_rand = 1/R_muon ~ 1.27 ms at our 790 Hz. A neutron
// made by that muon instead captures within a few tens of us, so it lands at
// short dt_mu. Two very different scales, so a two-exponential fit separates
// them cleanly:
//
//     N(dt_mu) = A*exp(-dt/tau_corr) + B*exp(-dt/tau_rand)
//
// and the muon-correlated fraction is A*tau_corr / (A*tau_corr + B*tau_rand).
//
// NO muon veto is applied here -- the whole point is to see the short-dt_mu
// region the veto normally removes, and then report how much of the correlated
// component leaks past 150 us into the sample we actually analyse.
//
// Runs are processed ONE AT A TIME: t_us restarts near zero in every run, so
// pooling them and sorting by time would interleave runs and invent
// cross-run coincidences. Only histograms accumulate.

static const int    LUT_N = 20001; static const double LUT_MAX = 8000.0; static double LUT[LUT_N];
static void buildLUT(){ for(int i=0;i<LUT_N;++i) LUT[i]=NpeToMeV(LUT_MAX*i/(LUT_N-1)); }
static inline double fMeV(double npe){ if(npe<=0) return 0; if(npe>=LUT_MAX) return LUT[LUT_N-1];
    double x=npe/LUT_MAX*(LUT_N-1); int j=(int)x; double f=x-j; return LUT[j]*(1-f)+LUT[j+1]*f; }

struct Ev { double t; float pe, dtmu; };

static const int NB=6;
static const double BLO[NB]={1.2,1.2,1.8,2.8,3.5,6.0}, BHI[NB]={12.0,1.8,2.8,3.5,6.0,10.0};
static const char*  BN[NB]={"all 1.2-12","1.2-1.8","1.8-2.8 (n-H peak)","2.8-3.5","3.5-6.0 (IBD region)","6-10 (n-Gd peak)"};
static const int    BC[NB]={kBlack,kGray+2,kAzure+2,kGreen+2,kRed+1,kOrange+7};

// 5 us bins. The first pass used 40 us bins and the two-exponential fit came
// back nonsense (tau_corr pegged at its lower bound, fitted correlated yield
// larger than the whole sample) because the correlated component has
// tau ~ 30 us -- it lived entirely inside the first bin, so there was nothing
// for the fit to resolve. Bins must sit well below tau_corr.
static const double X0=0, X1=6000; static const int NBIN=1200;

void DtMuByPromptBand(double vetoRef=150.0){
    buildLUT(); SetChannel(CH_NGD);
    gStyle->SetOptStat(0); gStyle->SetFrameLineWidth(2);
    gStyle->SetTextFont(132); gStyle->SetLabelFont(132,"xyz"); gStyle->SetTitleFont(132,"xyz"); gStyle->SetLegendFont(132);
    double aS=(DT_MAX_US-DT_MIN_US)/DT_MAX_US;

    TH1D *hOn[NB], *hAc[NB];
    for(int b=0;b<NB;b++){
        hOn[b]=new TH1D(Form("on%d",b),"",NBIN,X0,X1); hOn[b]->SetDirectory(0); hOn[b]->Sumw2();
        hAc[b]=new TH1D(Form("ac%d",b),"",NBIN,X0,X1); hAc[b]->SetDirectory(0); hAc[b]->Sumw2();
    }
    TH1D* hSingles=new TH1D("hSingles","",NBIN,X0,X1); hSingles->SetDirectory(0);

    std::vector<int> runs; { std::ifstream in("/home/ojk/analysis3/results/AllRuns_v2_runlist.txt"); int r; while(in>>r) runs.push_back(r); }
    printf("[INFO] %zu runs\n",runs.size());

    long nMuonTot=0; double liveTot=0;

    for(size_t ir=0; ir<runs.size(); ++ir){
        char run[16]; sprintf(run,"%06d",runs[ir]);
        TChain* tIn=OpenStep2Clean(run,-1.0);
        if(!tIn||tIn->GetEntries()==0){ printf("[WARN] no Step2 for %s\n",run); delete tIn; continue; }

        Int_t evt=0,sub=0; Double_t t_us=0,dt_mu=-1; Float_t q0=0,q1=0;
        tIn->SetBranchAddress("evt_id",&evt); tIn->SetBranchAddress("sub_id",&sub);
        tIn->SetBranchAddress("t_us",&t_us);  tIn->SetBranchAddress("q0",&q0); tIn->SetBranchAddress("q1",&q1);
        if(!tIn->GetBranch("dt_mu")){ printf("[WARN] %s has no dt_mu, skipping\n",run); delete tIn; continue; }
        tIn->SetBranchAddress("dt_mu",&dt_mu);

        Long64_t n=tIn->GetEntries();
        std::vector<Ev> ev; ev.reserve(n/2);
        for(Long64_t i=0;i<n;i++){
            tIn->GetEntry(i);
            if(q0<5.0&&q1<5.0) continue;
            double pe=(double)q0+(double)q1;
            if(pe<=LOWER_LIMIT) continue;
            ev.push_back({t_us,(float)pe,(float)dt_mu});
            if(dt_mu>=0) hSingles->Fill(dt_mu);
        }
        delete tIn;
        if(ev.empty()) continue;
        std::sort(ev.begin(),ev.end(),[](const Ev&a,const Ev&b){return a.t<b.t;});
        double live=(ev.back().t-ev.front().t)/1e6; liveTot+=live;

        Long64_t m=ev.size();
        auto isS1=[&](double pe){ return pe>=S1_MIN_NPE&&pe<=S1_MAX_NPE; };
        auto isS2=[&](double pe){ return pe>=S2_MIN_NPE&&pe<=S2_MAX_NPE; };
        auto scan=[&](double lo,double hi,TH1D** H){
            for(Long64_t i2=0;i2<m;i2++){
                if(!isS2(ev[i2].pe)) continue;
                for(Long64_t i1=i2-1;i1>=0;i1--){
                    double dt=ev[i2].t-ev[i1].t;
                    if(dt>hi) break; if(dt<lo) continue;
                    if(!isS1(ev[i1].pe)) continue;
                    double tLim=ev[i1].t+DT_MAX_US; Long64_t w=i1;
                    while(w+1<m&&ev[w+1].t<=tLim) ++w;
                    bool clean=((double)(w-i1)-((i2<=w)?1.0:0.0))<=0;
                    if(clean&&i1>0  &&ev[i1].t-ev[i1-1].t<ISO_PRE_US)  clean=false;
                    if(clean&&i2+1<m&&ev[i2+1].t-ev[i2].t<ISO_POST_US) clean=false;
                    if(clean&&ev[i1].dtmu>=0){
                        double ep=fMeV(ev[i1].pe);
                        for(int b=0;b<NB;b++) if(ep>=BLO[b]&&ep<BHI[b]) H[b]->Fill(ev[i1].dtmu);
                    }
                    break;
                }
            }
        };
        scan(DT_MIN_US,DT_MAX_US,hOn);
        scan(DT_ACCI_US,DT_ACCI_US+DT_MAX_US,hAc);
        printf("  [%s] %lld singles>1.2MeV, %.0f s, on=%.0f acci=%.0f\n",
               run,m,live,hOn[0]->Integral(),hAc[0]->Integral()); fflush(stdout);
        std::vector<Ev>().swap(ev);
    }

    // Muon rate from the singles' own dt_mu tail -> fixes the uncorrelated scale
    TF1 fr("fr","[0]*exp(-x/[1])",1500,X1);
    fr.SetParameters(hSingles->GetMaximum(),1270); fr.SetParLimits(1,200,20000);
    hSingles->Fit(&fr,"QN0R");
    double tauRand=fr.GetParameter(1);
    printf("\n[INFO] singles dt_mu tail -> tau_rand = %.0f us  (=> muon rate %.0f Hz)\n",tauRand,1e6/tauRand);

    printf("\n=== muon-correlated fraction of n-Gd IBD candidates, %.2f d ===\n",liveTot/86400);
    printf("  %-22s %8s %8s %9s %9s %9s %9s\n","prompt band","net","tau_cor","corr","corr frac","leak>150us","of sample");
    TH1D* net[NB]; double corrFrac[NB], leak[NB], netTot[NB];
    TF1*  fit[NB];
    for(int b=0;b<NB;b++){
        net[b]=(TH1D*)hOn[b]->Clone(Form("net%d",b)); net[b]->SetDirectory(0);
        net[b]->Add(hAc[b],-aS);
        fit[b]=new TF1(Form("f%d",b),"[0]*exp(-x/[1])+[2]*exp(-x/[3])",X0+X1/NBIN,3000.0);
        fit[b]->SetParameters(net[b]->GetBinContent(1)*0.5, 40.0, net[b]->GetBinContent(1)*0.5, tauRand);
        fit[b]->SetParLimits(0,0,1e9); fit[b]->SetParLimits(1,10,500);
        fit[b]->SetParLimits(2,0,1e9); fit[b]->FixParameter(3,tauRand);
        net[b]->Fit(fit[b],"QN0RL");
        double A=fit[b]->GetParameter(0), tc=fit[b]->GetParameter(1), B=fit[b]->GetParameter(2);
        double bw=X1/NBIN;
        double corr=A*tc/bw, rand=B*tauRand/bw;
        netTot[b]=net[b]->Integral();
        corrFrac[b]= (corr+rand)>0 ? corr/(corr+rand) : 0;
        leak[b]= corr*exp(-vetoRef/tc);                   // correlated counts surviving the veto
        double surv= netTot[b]>0 ? leak[b]/netTot[b] : 0;
        // The fitted correlated yield can never exceed the sample it was fit to;
        // if it does, the fit did not converge and the row must not be believed.
        const char* flag = (corr > netTot[b]*1.05) ? "  <-- FIT FAILED" : "";
        printf("  %-22s %8.0f %8.0f %9.0f %8.1f%% %10.0f %8.1f%%%s\n",
               BN[b],netTot[b],tc,corr,100*corrFrac[b],leak[b],100*surv,flag);
    }

    TCanvas* c=new TCanvas("c","",1400,650); c->Divide(2,1);
    c->cd(1); gPad->SetLogy();
    TLegend* lg=new TLegend(0.45,0.60,0.89,0.88); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextFont(132);
    double ym=0; for(int b=1;b<NB;b++) ym=std::max(ym,net[b]->GetMaximum());
    for(int b=1;b<NB;b++){
        net[b]->SetLineColor(BC[b]); net[b]->SetLineWidth(2);
        net[b]->SetTitle("IBD candidates: time since previous muon;#Deltat_{#mu} [#mus];net candidates / 40 #mus");
        net[b]->GetXaxis()->SetTitleFont(132); net[b]->GetYaxis()->SetTitleFont(132);
        net[b]->SetMaximum(ym*3); net[b]->SetMinimum(0.3);
        net[b]->Draw(b==1?"hist e":"hist e same");
        lg->AddEntry(net[b],Form("%s  (%.0f%% #mu-corr)",BN[b],100*corrFrac[b]),"l");
    }
    lg->Draw();
    c->cd(2); gPad->SetLogy();
    net[0]->SetLineColor(kBlack); net[0]->SetLineWidth(2);
    net[0]->SetTitle("all candidates + two-component fit;#Deltat_{#mu} [#mus];net candidates / 40 #mus");
    net[0]->GetXaxis()->SetTitleFont(132); net[0]->GetYaxis()->SetTitleFont(132);
    net[0]->SetMinimum(0.3); net[0]->Draw("hist e");
    fit[0]->SetLineColor(kRed+1); fit[0]->SetLineWidth(2); fit[0]->Draw("same");
    TF1 c1("c1","[0]*exp(-x/[1])",X0,X1); c1.SetParameters(fit[0]->GetParameter(0),fit[0]->GetParameter(1));
    c1.SetLineColor(kAzure+2); c1.SetLineStyle(2); c1.SetLineWidth(2); c1.DrawCopy("same");
    TF1 c2("c2","[0]*exp(-x/[1])",X0,X1); c2.SetParameters(fit[0]->GetParameter(2),tauRand);
    c2.SetLineColor(kGreen+2); c2.SetLineStyle(2); c2.SetLineWidth(2); c2.DrawCopy("same");
    TLatex tx; tx.SetTextFont(132); tx.SetTextSize(0.035); tx.SetNDC();
    tx.DrawLatex(0.45,0.84,Form("#tau_{corr} = %.0f #mus (muon-induced)",fit[0]->GetParameter(1)));
    tx.DrawLatex(0.45,0.79,Form("#tau_{rand} = %.0f #mus (uncorrelated)",tauRand));
    tx.DrawLatex(0.45,0.74,Form("muon-correlated: %.1f%%",100*corrFrac[0]));
    c->SaveAs("/home/ojk/analysis3/results/DtMuBand_nGd.pdf");
    c->SaveAs("/home/ojk/analysis3/results/DtMuBand_nGd.png");
    TFile o("/home/ojk/analysis3/results/DtMuBand_nGd.root","RECREATE");
    for(int b=0;b<NB;b++){ hOn[b]->Write(); hAc[b]->Write(); net[b]->Write(Form("net%d",b)); }
    hSingles->Write("singles_dtmu"); o.Close();
    printf("\nsaved results/DtMuBand_nGd.pdf/.png/.root\n");
}

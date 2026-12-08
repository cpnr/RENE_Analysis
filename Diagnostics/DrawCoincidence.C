#include "../Essential/PathCondition.h"
#include "../analysis/src/Format.cc"

std::map<int, double> map_run_to_coin;

void InitCoinMapping() {
    map_run_to_coin[3842] = 10.0;   map_run_to_coin[3843] = 5.0;
    map_run_to_coin[3844] = 15.0;  map_run_to_coin[3845] = 20.0;
    map_run_to_coin[3848] = 30.0;  map_run_to_coin[3850] = 40.0;
    map_run_to_coin[3851] = 50.0;  map_run_to_coin[3853] = 60.0;
    map_run_to_coin[3854] = 70.0;  map_run_to_coin[3855] = 100.0;
    map_run_to_coin[3856] = 150.0; map_run_to_coin[3857] = 200.0;
    map_run_to_coin[3858] = 250.0; map_run_to_coin[3859] = 300.0;
    map_run_to_coin[3860] = 350.0; map_run_to_coin[3861] = 400.0;
    map_run_to_coin[3864] = 500.0; map_run_to_coin[3865] = 1000.0;
    map_run_to_coin[3866] = 2000.0;map_run_to_coin[3868] = 1500.0;
    map_run_to_coin[3869] = 2500.0;map_run_to_coin[3870] = 3000.0;
    map_run_to_coin[3871] = 10.0;map_run_to_coin[3872] = 100.0;

    map_run_to_coin[4011] = 100;  
    map_run_to_coin[4012] = 100;
    map_run_to_coin[4015] = 100;
    map_run_to_coin[4016] = 100;
    map_run_to_coin[4017] = 100;
    map_run_to_coin[4018] = 100;
    map_run_to_coin[4019] = 100;
    map_run_to_coin[4022] = 100;

    map_run_to_coin[4023] = 5;
    map_run_to_coin[4024] = 10;
    map_run_to_coin[4025] = 15;
    map_run_to_coin[4027] = 20;
    map_run_to_coin[4028] = 25;
    map_run_to_coin[4029] = 30;
    map_run_to_coin[4030] = 35;
    map_run_to_coin[4031] = 40;
    map_run_to_coin[4032] = 50;
    map_run_to_coin[4033] = 60;
    map_run_to_coin[4034] = 70;
    map_run_to_coin[4037] = 80;
    map_run_to_coin[4038] = 90;
    map_run_to_coin[4039] = 100;
    map_run_to_coin[4040] = 110;

    map_run_to_coin[4042] = 200;
    map_run_to_coin[4046] = 300;
    map_run_to_coin[4049] = 400;
    map_run_to_coin[4050] = 500;
    map_run_to_coin[4051] = 600;
    map_run_to_coin[4052] = 700;
    map_run_to_coin[4053] = 800;

    map_run_to_coin[4054] = 900;
    map_run_to_coin[4055] = 1000;
    map_run_to_coin[4057] = 2000;
    map_run_to_coin[4058] = 3000;
    map_run_to_coin[4059] = 100; // TLT 1 + 2
    map_run_to_coin[4061] = 10; // TLT 1 + 2


    map_run_to_coin[4063] = 100;  
    map_run_to_coin[4064] = 100;
    map_run_to_coin[4067] = 100;
    map_run_to_coin[4068] = 5;
    map_run_to_coin[4069] = 10;
    map_run_to_coin[4070] = 15;
    map_run_to_coin[4071] = 20;
    map_run_to_coin[4074] = 25;
    map_run_to_coin[4075] = 30;
    map_run_to_coin[4076] = 35;
    map_run_to_coin[4077] = 40;
    map_run_to_coin[4078] = 45;

    map_run_to_coin[4079] = 50;
    map_run_to_coin[4080] = 60;
    map_run_to_coin[4081] = 70;
    map_run_to_coin[4082] = 80;
    map_run_to_coin[4083] = 90;
    map_run_to_coin[4084] = 100;
    map_run_to_coin[4085] = 200;
    map_run_to_coin[4086] = 300;
    map_run_to_coin[4087] = 400;
    map_run_to_coin[4089] = 500;
    map_run_to_coin[4090] = 600;
    map_run_to_coin[4091] = 700;

    map_run_to_coin[4092] = 800;
    map_run_to_coin[4093] = 900;
    map_run_to_coin[4094] = 1000;
    map_run_to_coin[4095] = 2000;
    map_run_to_coin[4096] = 3000;
    map_run_to_coin[4098] = 100; // TLT 1 + 2
    map_run_to_coin[4099] = 100; // TLT 1 x 2



}

void simplestyle(TGraphErrors *g) {
    if(!g) return;
    g->GetXaxis()->SetLabelSize(0.06);
    g->GetXaxis()->SetTitleSize(0.06);
    g->GetYaxis()->SetLabelSize(0.06);
    g->GetYaxis()->SetTitleSize(0.06);
}

void DrawCoincidence() {
    InitCoinMapping();

    gStyle->SetStatFont(132); gStyle->SetStatFontSize(0.06);
    gStyle->SetTitleFont(22, "T"); gStyle->SetTitleSize(0.06, "T");
    gStyle->SetLabelFont(132, "XYZ"); gStyle->SetTitleFont(132, "XYZ");
    gErrorIgnoreLevel = kError;
    gStyle->SetFrameLineWidth(1);

    std::vector<int> run_list; 
    for(int i = 4023; i <= 4061; i++) run_list.push_back(i);

    std::vector<double> v_sub_time;       
    std::vector<double> v_sub_total_rate; 
    std::vector<double> v_sub_cut_rate;   
    std::vector<double> v_sub_dummy; 
    std::vector<double> v_zero;

    std::vector<double> v_run_number;
    std::vector<double> v_run_livetime;
    std::vector<double> v_run_total_rate;
    std::vector<double> v_run_cut_rate;
    std::vector<double> v_run_dummy; 

    double cumulative_time = 0; 

    for (int run : run_list) {
        if (map_run_to_coin.count(run) == 0) continue;
        std::cout << "Read Run: " << run << std::endl;

        char run_str[100]; sprintf(run_str, "%06d", run);
        TString fileName = Form("./SampleFiles/Results_Step2/Result_Run%s.root", run_str);

        TFile* f = TFile::Open(fileName);
        if (!f || f->IsZombie()) {
            continue;
        }

        TTree* subTree = (TTree*)f->Get("T_Subrun");
        if (!subTree) { f->Close(); continue; }

        Int_t subrun_id;
        Double_t duration;
        Double_t cut_rate; 
        Long64_t n_events; 
        Long64_t n_raw_events; 
        Double_t rate; 
        Double_t sub_dummy_frac; 

        subTree->SetBranchAddress("subrun_id", &subrun_id);
        subTree->SetBranchAddress("duration", &duration);
        subTree->SetBranchAddress("rate", &cut_rate);
        subTree->SetBranchAddress("n_events", &n_events);
        subTree->SetBranchAddress("raw_rate", &rate);
        subTree->SetBranchAddress("n_raw_events", &n_raw_events);
        subTree->SetBranchAddress("dummy_fraction", &sub_dummy_frac);

        double run_total_livetime = 0;
        double run_total_cut_events = 0;

        for (int i = 0; i < subTree->GetEntries(); ++i) {
            subTree->GetEntry(i);
            if (duration <= 0) continue;

            v_sub_time.push_back(map_run_to_coin[run]);
            v_sub_cut_rate.push_back(cut_rate);
            v_sub_total_rate.push_back(rate); 
            v_sub_dummy.push_back(sub_dummy_frac); 
            v_zero.push_back(0);

            run_total_livetime += duration;
            run_total_cut_events += n_events;
            cumulative_time += duration; 
        }

        TTree* mainTree = (TTree*)f->Get("T_MainRun");
        double main_dummy_frac = 0.0;
        if (mainTree) {
            mainTree->SetBranchAddress("dummy_fraction", &main_dummy_frac);
            mainTree->GetEntry(0); 
        }

        TString fileCleanName = Form(SAMPLE_DIR "Step2/step2_Run%s_veto150.root", run_str);
        TFile* fCleanOriginal = TFile::Open(fileCleanName);
        long long run_total_raw_events = 0;

        if (fCleanOriginal && !fCleanOriginal->IsZombie()) {
            TTree* tCleanRaw = (TTree*)fCleanOriginal->Get("T_Event");
            if (tCleanRaw) run_total_raw_events = tCleanRaw->GetEntries(); 
            fCleanOriginal->Close();
        }

        double run_avg_total_rate = (run_total_livetime > 0) ? (double)run_total_raw_events / run_total_livetime : 0;
        double run_avg_cut_rate   = (run_total_livetime > 0) ? (double)run_total_cut_events / run_total_livetime : 0;

        v_run_number.push_back(map_run_to_coin[run]); 
        v_run_livetime.push_back(run_total_livetime);
        v_run_total_rate.push_back(run_avg_total_rate);
        v_run_cut_rate.push_back(run_avg_cut_rate);
        v_run_dummy.push_back(main_dummy_frac); 

        f->Close();
    }

    if (!v_sub_time.empty()) {
        TCanvas* cStability = new TCanvas("cStability", "DAQ Coincidence Diagnostic Master Plot", 1600, 2400);
        cStability->Divide(1, 3);

        cStability->cd(1);
        //gPad->SetGridx(); gPad->SetGridy(); 
        gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.15); gPad->SetTicky(); gPad->SetTickx();
        gPad->SetLogx(); 

        TGraphErrors* grSubRaw = new TGraphErrors(v_sub_time.size(), &v_sub_time[0], &v_sub_total_rate[0], &v_zero[0], &v_zero[0]);
        Egraph_label_format(grSubRaw); simplestyle(grSubRaw);
        grSubRaw->SetTitle("Sub-run Rate;Coincidence Window [ns];Event Rate [Hz]");
        grSubRaw->SetMarkerStyle(kOpenCircle); grSubRaw->SetMarkerSize(1.3); 
        grSubRaw->SetMarkerColor(kRed+1); grSubRaw->SetLineColor(kRed+1); grSubRaw->SetLineWidth(2);
        grSubRaw->GetYaxis()->SetTitleOffset(0.9);
        grSubRaw->Draw("AP");
        grSubRaw->GetXaxis()->SetLimits(3.0, 4000.0); 

        TGraphErrors* grSubCut = new TGraphErrors(v_sub_time.size(), &v_sub_time[0], &v_sub_cut_rate[0], &v_zero[0], &v_zero[0]);
        grSubCut->SetMarkerStyle(kOpenTriangleDown); grSubCut->SetMarkerSize(1.3);
        grSubCut->SetMarkerColor(kBlue+1); grSubCut->SetLineColor(kBlue+1); grSubCut->SetLineWidth(2);
        //grSubCut->Draw("P SAME");

        TLegend* legSub = new TLegend(0.65, 0.2, 0.88, 0.45);
        legSub->SetBorderSize(1); legSub->SetTextFont(132);
        legSub->AddEntry(grSubRaw, "Subrun Rate (Raw)", "p");
        legSub->AddEntry(grSubCut, "Subrun Rate (Cut)", "p");
        //legSub->Draw();


        cStability->cd(2);
        //gPad->SetGridx(); gPad->SetGridy(); 
        gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.15); gPad->SetTicky(); gPad->SetTickx();
        gPad->SetLogx();

        TGraphErrors* grRunTotal = new TGraphErrors(v_run_number.size(), &v_run_number[0], &v_run_total_rate[0], &v_zero[0], &v_zero[0]);
        TGraphErrors* grRunCut   = new TGraphErrors(v_run_number.size(), &v_run_number[0], &v_run_cut_rate[0], &v_zero[0], &v_zero[0]);
        Egraph_label_format(grRunCut); Egraph_label_format(grRunTotal); simplestyle(grRunCut); simplestyle(grRunTotal);

        grRunTotal->SetTitle("Main Run Average Rate;Coincidence Window [ns];Event Rate [Hz]");
        grRunTotal->SetMarkerStyle(kOpenCircle); grRunTotal->SetMarkerSize(1.8);
        grRunTotal->SetMarkerColor(kRed); grRunTotal->SetLineColor(kRed); grRunTotal->SetLineWidth(2);
        grRunTotal->GetYaxis()->SetTitleOffset(0.9);
        grRunTotal->Draw("AP");
        grRunTotal->GetXaxis()->SetLimits(3.0, 4000.0); 

        grRunCut->SetMarkerStyle(kOpenTriangleDown); grRunCut->SetMarkerSize(1.8);
        grRunCut->SetMarkerColor(kBlue+1); grRunCut->SetLineColor(kBlue+1); grRunCut->SetLineWidth(2);
        //grRunCut->Draw("P SAME");

        TLegend* leg = new TLegend(0.65, 0.2, 0.88, 0.45);
        leg->SetBorderSize(1); leg->SetTextFont(132); 
        leg->AddEntry(grRunTotal, "Total Rate (Raw)", "p");
        leg->AddEntry(grRunCut, "Total Rate (Cut)", "p");
        //leg->Draw();


        cStability->cd(3);
        //gPad->SetGridx(); gPad->SetGridy(); 
        gPad->SetLeftMargin(0.12); gPad->SetBottomMargin(0.15); gPad->SetTicky(); gPad->SetTickx();
        gPad->SetLogx(); 

        TGraphErrors* grSubDummy = new TGraphErrors(v_sub_time.size(), &v_sub_time[0], &v_sub_dummy[0], &v_zero[0], &v_zero[0]);
        Egraph_label_format(grSubDummy); simplestyle(grSubDummy);
        grSubDummy->SetTitle("Missing Events;Coincidence Window [ns];Fraction [%]");
        grSubDummy->SetMarkerStyle(kOpenCircle); grSubDummy->SetMarkerSize(1.0);
        grSubDummy->SetMarkerColor(kCyan+3); grSubDummy->SetLineColor(kCyan+3);
        grSubDummy->GetYaxis()->SetTitleOffset(0.9);

        //grSubDummy->GetYaxis()->SetRangeUser(0.0, 40.0); 
        grSubDummy->Draw("AP");
        grSubDummy->GetXaxis()->SetLimits(3.0, 4000.0);

        TGraphErrors* grRunDummy = new TGraphErrors(v_run_number.size(), &v_run_number[0], &v_run_dummy[0], &v_zero[0], &v_zero[0]);
        grRunDummy->SetMarkerStyle(kFullDiamond); grRunDummy->SetMarkerSize(2.3);
        grRunDummy->SetMarkerColor(kOrange+7); grRunDummy->SetLineColor(kOrange+7); grRunDummy->SetLineWidth(3);
        grRunDummy->Draw("P SAME"); 

        TLine* cutLine = new TLine(3.0, 5.0, 4000.0, 5.0);
        cutLine->SetLineColor(kRed); cutLine->SetLineStyle(2); cutLine->SetLineWidth(2);
        //cutLine->Draw("SAME");

        TLegend* legDummy = new TLegend(0.18, 0.35, 0.55, 0.55);
        legDummy->SetBorderSize(1); legDummy->SetTextFont(132);
        legDummy->AddEntry(grSubDummy, "Subrun Fraction", "p");
        legDummy->AddEntry(grRunDummy, "Total Fraction", "p");
        //legDummy->AddEntry(cutLine, "Max Allowable Limit (5%)", "l");
        legDummy->Draw();

        cStability->Print("./Coincidence_Time.pdf");
    }
}

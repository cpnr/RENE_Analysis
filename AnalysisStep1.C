// AnalysisStep1.C
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <cmath>
#include <map>

#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TChain.h>
#include <TTree.h>
#include <TFile.h>

#include "./Essential/HelperFunctions.cc"
#include "./Essential/Format.cc"
#include "./Essential/AnalysisCondition.h"
#include "./Essential/StepProfiler.h"

// Constants
static const double CHARGE_TO_NPE = 1.6 * 0.7;   // pC per NPE  (gain = 0.7)

// ============================================================================
static bool isSadcMuon(const int* Sbit, const unsigned int* Sadc, int& np, float& amax) {
    np = 0; amax = 0;
    for (int panel = 0; panel < 15; panel++) {
        if (Sbit[2 * panel] > 0 && Sbit[2 * panel + 1] > 0) {
            np++;
            float a = (float)Sadc[2 * panel] + (float)Sadc[2 * panel + 1];
            if (a > amax) amax = a;
        }
    }
    return np >= 2 || amax > SADC_MU_ADC;
}

static int vetoPanelMask(const int* Sbit) {
    int mask = 0;
    for (int panel = 0; panel < 15; panel++) {
        if (Sbit[2 * panel] && Sbit[2 * panel + 1]) mask |= (1 << panel);
    }
    return mask;
}

struct PedResult {
    double mean;
    double std_dev;
    double slope;
    double range;
};

static PedResult calcPedestal(const std::vector<unsigned short> &wf, int n_ped) {
    if (n_ped > (int)wf.size()) n_ped = (int)wf.size();
    if (n_ped == 0) return {0, 0, 0, 0};

    double sum = 0, sum_sq = 0;
    double sumX = 0, sumY = 0, sumXY = 0, sumX2 = 0;
    double minV = 1e9, maxV = -1e9;

    for (int k = 0; k < n_ped; k++) {
        double adc = wf[k];
        sum    += adc;
        sum_sq += adc * adc;
        sumX   += k;
        sumY   += adc;
        sumXY  += k * adc;
        sumX2  += k * k;
        if (adc < minV) minV = adc;
        if (adc > maxV) maxV = adc;
    }

    double mean     = sum / n_ped;
    double variance = (sum_sq / n_ped) - (mean * mean);
    double std_dev  = (variance > 0) ? sqrt(variance) : 0;
    double denom    = (n_ped * sumX2 - sumX * sumX);
    double slope    = (denom != 0) ? (n_ped * sumXY - sumX * sumY) / denom : 0;

    return {mean, std_dev, slope, maxV - minV};
}


static void processChannel(int ch, int timeWindow,
        EventID &evt,
        Long64_t entryIdx, int subrunID,
        double dt_us, bool vetoFlag,
        double globalTime,
        double &qtailA, double &qtailB, double &peakOff, double &qtailS, double &qtotS) {
    qtailA = -999; qtailB = -999; peakOff = -999; qtailS = -999; qtotS = -999;
    evt._event_num = (int)entryIdx;
    evt._subrun_id = subrunID;
    evt._dt        = dt_us;
    evt._saturate  = false;
    evt._is_muon   = vetoFlag;
    evt._timestamp = globalTime;

    // default: no signal found
    evt._pedestal  = -999; evt._ped_dev   = 0;
    evt._ped_slope = 0;    evt._ped_range = 0;
    evt._time      = -999; evt._qsum      = -999;
    evt._adc       = -999; evt._max       = -999;

    if (Fbit[ch] == 0 || !FFwaveform[ch]) return;

    auto ped = calcPedestal(*FFwaveform[ch], PEDESTAL_RANGE);
    evt._pedestal  = ped.mean;
    evt._ped_dev   = ped.std_dev;
    evt._ped_slope = ped.slope;
    evt._ped_range = ped.range;

    const std::vector<unsigned short>& wf = *FFwaveform[ch];
    const int N = std::min((int)wf.size(), timeWindow);
    int iMax = 0;
    for (int k = 1; k < N; ++k) if (wf[k] > wf[iMax]) iMax = k;
    if (N <= 0 || wf[iMax] - ped.mean <= Fthr[ch]) return;   // nothing above threshold

    int thrTime = -1;
    for (int i = 0; i < N; ) {
        auto [thrADC, c] = GetBinAbove(FFwaveform[ch], i, N, ped.mean, Fthr[ch]);
        if (c < 0) break;
        int s0 = std::max(0, c - 10), e0 = std::min((int)wf.size(), c + 240);
        if (iMax >= s0 && iMax < e0) { thrTime = c; break; }
        int k = c;
        while (k < N && wf[k] - ped.mean > Fthr[ch]) ++k;   // skip this excursion
        i = k;
    }
    if (thrTime < 0) return;

    int sIdx = std::max(0, thrTime - 10);
    int eIdx = std::min((int)wf.size(), thrTime + 240);

    auto [maxValSig, maxT] = GetMax(FFwaveform[ch], sIdx, eIdx, ped.mean);
    double integral  = GetQsum(FFwaveform[ch], sIdx, eIdx, ped.mean);
    if (integral <= 0) return;
    double charge_pC = DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * integral) / IMPEDANCE;
    double npe       = charge_pC / CHARGE_TO_NPE;

    evt._max  = maxValSig;
    evt._time = thrTime;
    evt._adc  = integral;
    evt._qsum = npe;

    const int    peakIdx = maxT;
    const double peakAmp = maxValSig;
    double cfdIdx = peakIdx;                      
    if (peakAmp > 0) {
        const double half = 0.5 * peakAmp;
        for (int k = peakIdx; k > sIdx; --k) {
            double y1 = FFwaveform[ch]->at(k)     - ped.mean;   
            double y0 = FFwaveform[ch]->at(k - 1) - ped.mean;   
            if (y0 < half && y1 >= half) {
                cfdIdx = (y1 > y0) ? (k - 1) + (half - y0) / (y1 - y0) : (double)k;
                break;
            }
        }
    }
    auto tailNPE = [&](int offset) {
        int tIdx = std::min((int)FFwaveform[ch]->size(), (int)std::lround(cfdIdx) + offset);
        if (tIdx >= eIdx) return 0.0;
        double tInt = GetQsum(FFwaveform[ch], tIdx, eIdx, ped.mean);
        return (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * tInt) / IMPEDANCE) / CHARGE_TO_NPE;
    };
    qtailA = tailNPE(PSD_TAIL_A);
    qtailB = tailNPE(PSD_TAIL_B);
    peakOff = cfdIdx - (double)thrTime;
    auto winNPE = [&](int from, int to) {   // charge in [cfd+from, cfd+to) samples, NPE
        int a = std::max(sIdx, (int)std::lround(cfdIdx) + from), b = std::min(eIdx, (int)std::lround(cfdIdx) + to);
        return b > a ? (DT_NS * ((DYNAMIC_RANGE / RESOLUTION) * GetQsum(FFwaveform[ch], a, b, ped.mean)) / IMPEDANCE) / CHARGE_TO_NPE : 0.0;
    };
    qtailS = winNPE(PSD_TAIL_A, PSD_SHORT_END);        // +40..+120 ns
    qtotS  = winNPE(-PSD_SHORT_PRE, PSD_SHORT_END);    // -12..+120 ns

    if (GetSaturation(FFwaveform[ch])) evt._saturate = true;
}

struct TimeCarry {
    double timeOffset;    // Correction for next TCB trg cycle
    double prevTrigTime;  // Previous (Event) TCB trigger time
    double muonTime;      // Last Muont time.. (globalTime)
    bool   started;       // Firsr Event Time information(?)timeOffset -= tcbtrgTime)
};

static TString partFileName(const char* run_str, int subrunID) {
    return Form(SAMPLE_DIR "Step1/parts/step1_Run%s_sub%05d.root", run_str, subrunID);
}


static bool loadDoneAndCarry(const TString& fname, TimeCarry& carry) {
    if (gSystem->AccessPathName(fname)) return false;
    TFile* f = TFile::Open(fname, "READ");
    if (!f || f->IsZombie()) { if (f) f->Close(); return false; }

    TTree* tEvt   = (TTree*)f->Get("T_Event");
    TTree* tState = (TTree*)f->Get("T_State");
    if (!tEvt || !tState || tState->GetEntries() < 1 || !tEvt->GetBranch("mu_type")) { f->Close(); return false; }

    Double_t timeOffset, prevTrig, muonTime;
    Int_t    started;
    tState->SetBranchAddress("time_offset", &timeOffset);
    tState->SetBranchAddress("prev_trig",   &prevTrig);
    tState->SetBranchAddress("muon_time",   &muonTime);
    tState->SetBranchAddress("started",     &started);
    tState->GetEntry(0);

    carry.timeOffset   = timeOffset;
    carry.prevTrigTime = prevTrig;
    carry.muonTime     = muonTime;
    carry.started      = (started != 0);
    f->Close();
    return true;
}

static void processOneSubrun(const TString& prdPath, int subrunID,
        const char* run_str, TimeCarry& carry) {

    TChain *chain = new TChain("Event");
    chain->Add(prdPath);

    chain->SetBranchStatus("*", 0);
    chain->SetBranchStatus("F_Triggered",  1);
    chain->SetBranchStatus("S_Triggered",  1);
    chain->SetBranchStatus("S_ADC",        1);
    chain->SetBranchStatus("EventType",    1);
    chain->SetBranchStatus("F_Waveform_*", 1);
    chain->SetBranchStatus("TCBTRGTime",   1);
    chain->SetBranchStatus("F_THR",        1);
    chain->SetBranchStatus("F_NDP",        1);
    setbranch(chain);

    Long64_t nEntries = chain->GetEntries();
    if (nEntries == 0) { std::cout << "[WARN] subrun " << subrunID << " has 0 entries.\n"; delete chain; return; }

    chain->GetEntry(0);
    const int timeWindow = Fndp[0];

    TString outName = partFileName(run_str, subrunID);
    TFile  *fOut    = new TFile(outName, "RECREATE");
    TTree  *outTree = new TTree("T_Event", "Step1 Data");

    EventID ch0, ch1;
    TString branchDef = "_event_num/I:_subrun_id/I:_dt/D:_saturate/O:_is_muon/O"
        ":_pedestal/D:_ped_dev/D:_ped_slope/D:_ped_range/D"
        ":_timestamp/D:_time/D:_qsum/D:_adc/D:_max/D";
    outTree->Branch("ch0", &ch0, branchDef);
    outTree->Branch("ch1", &ch1, branchDef);

    Double_t qtA0 = -999, qtB0 = -999, qtA1 = -999, qtB1 = -999;
    Double_t pkOff0 = -999, pkOff1 = -999;
    outTree->Branch("qtA0", &qtA0);
    outTree->Branch("qtB0", &qtB0);
    outTree->Branch("qtA1", &qtA1);
    outTree->Branch("qtB1", &qtB1);
    outTree->Branch("pkOff0", &pkOff0);   // CFD index - threshold index (samples)
    outTree->Branch("pkOff1", &pkOff1);
    Double_t qtS0 = -999, qsS0 = -999, qtS1 = -999, qsS1 = -999;   // short-window PSD: tail +40..+120 ns, total -12..+120 ns
    outTree->Branch("qtS0", &qtS0);
    outTree->Branch("qsS0", &qsS0);
    outTree->Branch("qtS1", &qtS1);
    outTree->Branch("qsS1", &qsS1);

    Int_t vetoMask = 0;
    outTree->Branch("veto_panel_mask", &vetoMask);   // 15-bit, bit=panel index
    Int_t muType = 0, sadcNp = 0; Float_t sadcAmax = 0;
    outTree->Branch("mu_type",   &muType);    // 0 none, 1 SADC muon, 2 saturated FADC
    outTree->Branch("sadc_np",   &sadcNp);
    outTree->Branch("sadc_amax", &sadcAmax);

    double startTime = 0, endTime = 0;
    long   nEvt = 0, nVeto = 0, nTarget = 0, nBoth = 0, nMu = 0;
    bool   firstTimeSet = false;

    for (Long64_t iEntry = 0; iEntry < nEntries; iEntry++) {
        printProgress(Form("Step1 sub%05d", subrunID), iEntry, nEntries);

        initializing();
        chain->GetEntry(iEntry);

        if (!carry.started) { carry.timeOffset -= tcbtrgTime; carry.started = true; }
        if (tcbtrgTime < carry.prevTrigTime) carry.timeOffset += carry.prevTrigTime;
        carry.prevTrigTime = tcbtrgTime;
        double globalTime = tcbtrgTime + carry.timeOffset;

        if (!firstTimeSet) { startTime = globalTime; firstTimeSet = true; }
        endTime = globalTime;
        nEvt++;

        bool isVeto = (eventType == 2 || eventType == 3);
        if (isVeto) nVeto++;
        vetoMask = vetoPanelMask(Sbit);
        bool sadcMu = isVeto && isSadcMuon(Sbit, Sadc, sadcNp, sadcAmax);
        if (!isVeto) { sadcNp = 0; sadcAmax = 0; }

        // -- DAQ status: Target(FADC)/VETO(SADC)/Both trigger rate, verified
        bool isTarget = (Fbit[0] != 0 || Fbit[1] != 0);
        if (isTarget) nTarget++;
        if (isTarget && isVeto) nBoth++;

        processChannel(0, timeWindow, ch0, iEntry, subrunID, -1.0, sadcMu, globalTime, qtA0, qtB0, pkOff0, qtS0, qsS0);
        processChannel(1, timeWindow, ch1, iEntry, subrunID, -1.0, sadcMu, globalTime, qtA1, qtB1, pkOff1, qtS1, qsS1);

        muType = sadcMu ? 1 : ((ch0._saturate || ch1._saturate) ? 2 : 0);
        if (muType) { nMu++; carry.muonTime = globalTime; }
        double dt_us = (carry.muonTime > 0) ? (globalTime - carry.muonTime) / 1000.0 : -1.0;
        ch0._dt = dt_us; ch1._dt = dt_us;

        outTree->Fill();
    }
    printf("\n");

    fOut->cd();
    outTree->Write();

    TTree* tState = new TTree("T_State", "Carry-over state & subrun livetime");
    Int_t    st_subrunID = subrunID, st_started = carry.started ? 1 : 0;
    Double_t st_timeOffset = carry.timeOffset, st_prevTrig = carry.prevTrigTime, st_muonTime = carry.muonTime;
    Double_t st_start = startTime, st_end = endTime;
    Long64_t st_nEvt = nEvt, st_nVeto = nVeto, st_nTarget = nTarget, st_nBoth = nBoth, st_nMu = nMu;
    tState->Branch("subrun_id",   &st_subrunID);
    tState->Branch("time_offset", &st_timeOffset);
    tState->Branch("prev_trig",   &st_prevTrig);
    tState->Branch("muon_time",   &st_muonTime);
    tState->Branch("started",     &st_started);
    tState->Branch("start_time",  &st_start);
    tState->Branch("end_time",    &st_end);
    tState->Branch("n_events",    &st_nEvt);
    tState->Branch("n_veto",      &st_nVeto);
    tState->Branch("n_target",    &st_nTarget);
    tState->Branch("n_both",      &st_nBoth);
    tState->Branch("n_mu",        &st_nMu);
    Double_t st_epoch = -1;
    {
        TString fadc = Form("%s/FADC_%s.root.%05d", RawRunDir(run_str).Data(), run_str, subrunID);
        Long64_t sz; Long_t fid, flags, modtime;
        if (gSystem->GetPathInfo(fadc, &fid, &sz, &flags, &modtime) == 0) st_epoch = (double)modtime;
    }
    tState->Branch("epoch",       &st_epoch);
    tState->Fill();
    tState->Write();

    fOut->Close();
    delete chain;
}

static void finalizeMerge(const char* run_str, const std::vector<int>& subrunIDs,
        bool mergeEvents = false) {
    TString outFileName = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);

    TFile* fOut = new TFile(outFileName, "RECREATE");

    if (mergeEvents) {
        std::cout << "[MERGE] Cloning T_Event from " << subrunIDs.size()
            << " parts (heavy)..." << std::endl;
        TChain evtChain("T_Event");
        for (int sid : subrunIDs) evtChain.Add(partFileName(run_str, sid));
        fOut->cd();
        TTree* mergedEvt = evtChain.CloneTree(-1, "fast");
        mergedEvt->Write();
    } else {
        std::cout << "[MERGE] Light mode: skipping T_Event clone "
            << "(events read from parts downstream)." << std::endl;
    }

    TTree   *tLive = new TTree("T_LiveTime", "Live Time per Subrun");
    Int_t    lt_subrunID;
    Double_t lt_startTime, lt_endTime, lt_duration;
    Long64_t lt_nEvents, lt_nVeto, lt_nTarget, lt_nBoth, lt_nMu;
    tLive->Branch("subrun_id",    &lt_subrunID);
    tLive->Branch("start_time",   &lt_startTime);
    tLive->Branch("end_time",     &lt_endTime);
    tLive->Branch("duration_sec", &lt_duration);
    tLive->Branch("n_events",     &lt_nEvents);
    tLive->Branch("n_veto",       &lt_nVeto);
    tLive->Branch("n_target",     &lt_nTarget);
    tLive->Branch("n_both",       &lt_nBoth);
    tLive->Branch("n_mu",         &lt_nMu);
    Double_t lt_epoch;
    tLive->Branch("epoch",        &lt_epoch);   // raw FADC mtime, -1 if unavailable

    double totalLiveTime = 0.0;
    long   totalEvents   = 0;
    long   totalVeto     = 0;
    long   totalTarget   = 0;
    long   totalBoth     = 0;
    long   totalMu       = 0;
    double liveWithTrig  = 0.0;

    std::cout << "\n=================================================================" << std::endl;
    std::cout << "  SubrunID   Events         Start (s)          End (s)    Live (s)" << std::endl;
    std::cout << "=================================================================" << std::endl;

    for (int sid : subrunIDs) {
        TFile* fp = TFile::Open(partFileName(run_str, sid), "READ");
        if (!fp || fp->IsZombie()) { if (fp) fp->Close(); continue; }
        TTree* ts = (TTree*)fp->Get("T_State");
        if (!ts) { fp->Close(); continue; }

        Int_t    s_sub; Double_t s_start, s_end; Long64_t s_nEvt, s_nVeto;
        Long64_t s_nTarget = -1, s_nBoth = -1, s_nMu = -1;   // absent in parts written before these counters existed
        ts->SetBranchAddress("subrun_id",  &s_sub);
        ts->SetBranchAddress("start_time", &s_start);
        ts->SetBranchAddress("end_time",   &s_end);
        ts->SetBranchAddress("n_events",   &s_nEvt);
        ts->SetBranchAddress("n_veto",     &s_nVeto);
        if (ts->GetBranch("n_target")) ts->SetBranchAddress("n_target", &s_nTarget);
        if (ts->GetBranch("n_both"))   ts->SetBranchAddress("n_both",   &s_nBoth);
        if (ts->GetBranch("n_mu"))     ts->SetBranchAddress("n_mu",     &s_nMu);
        Double_t s_epoch = -1;   // absent in parts written before epoch was stored
        if (ts->GetBranch("epoch")) ts->SetBranchAddress("epoch", &s_epoch);
        ts->GetEntry(0);

        double live = (s_end - s_start) * 1e-9;   // ns → sec
        lt_subrunID  = s_sub;
        lt_startTime = s_start;
        lt_endTime   = s_end;
        lt_duration  = live;
        lt_nEvents   = s_nEvt;
        lt_nVeto     = s_nVeto;
        lt_nTarget   = s_nTarget;
        lt_nBoth     = s_nBoth;
        lt_nMu       = s_nMu;
        lt_epoch     = s_epoch;
        fOut->cd();
        tLive->Fill();

        totalLiveTime += live;
        totalEvents   += s_nEvt;
        totalVeto     += s_nVeto;
        totalTarget   += s_nTarget;
        totalBoth     += s_nBoth;
        totalMu       += s_nMu;
        if (s_nTarget > 0 || s_nBoth > 0) liveWithTrig += live;

        printf("  %7d  %8lld  %18.3f %18.3f  %12.3f\n", s_sub, s_nEvt, s_start, s_end, live);
        if (live <= 0) printf("  [WARNING] Subrun %d has non-positive live time!\n", s_sub);

        fp->Close();
    }

    std::cout << "=================================================================" << std::endl;
    double rawRate    = (totalLiveTime > 0) ? (double)(totalEvents - (long)subrunIDs.size()) / totalLiveTime : 0;
    double vetoRate   = (totalLiveTime > 0) ? (double)totalVeto   / totalLiveTime : 0;
    double targetRate = (liveWithTrig > 0) ? (double)totalTarget / liveWithTrig : 0;
    double bothRate   = (liveWithTrig > 0) ? (double)totalBoth   / liveWithTrig : 0;
    long   targetOnly     = totalTarget - totalBoth;
    double targetOnlyRate = (liveWithTrig > 0) ? (double)targetOnly / liveWithTrig : 0;
    printf("  Total LiveTime : %.2f s (%.2f min)\n", totalLiveTime, totalLiveTime / 60.0);
    printf("  Total Events   : %ld\n", totalEvents);
    printf("  Raw Rate       : %.2f Hz\n", rawRate);
    printf("  Veto Events    : %ld  (%.2f Hz)\n", totalVeto, vetoRate);
    TString trigNote = "";
    if (totalTarget == 0 && totalBoth == 0)
        trigNote = "  [older parts: not recorded]";
    else if (liveWithTrig < totalLiveTime * 0.999)
        trigNote = Form("  [over %.0fs / %.0fs = %.0f%% of run]",
                liveWithTrig, totalLiveTime, 100.0 * liveWithTrig / totalLiveTime);
    printf("  Target (incl)  : %ld  (%.2f Hz)%s\n", totalTarget, targetRate, trigNote.Data());
    printf("  Target only    : %ld  (%.2f Hz)%s   <- FADC hit AND NOT veto\n",
            targetOnly, targetOnlyRate, trigNote.Data());
    printf("  Both Events    : %ld  (%.2f Hz)%s\n", totalBoth, bothRate, trigNote.Data());
    printf("  Muons (tagged) : %ld  (%.2f Hz)   <- SADC muon or saturated FADC\n", totalMu,
            totalLiveTime > 0 ? totalMu / totalLiveTime : 0.0);
    std::cout << "=================================================================" << std::endl;

    fOut->cd();
    tLive->Write();
    fOut->Close();

    std::cout << "[MERGED] " << outFileName << std::endl;
}

// ============================================================================
// Main
// ============================================================================
void AnalysisStep1(int run, int startSubrun = 0, int endSubrun = 60000,
        bool mergeEvents = false) {
    StepProfiler prof; prof.Start();

    char run_str[100]; sprintf(run_str, "%06d", run);
    std::cout << "====== AnalysisStep1 (resumable) : Run " << run << " ======" << std::endl;

    gSystem->mkdir(SAMPLE_DIR "Step1/parts", kTRUE);

    TString dirPath = RawRunDir(run_str) + "/PRD";
    TSystemDirectory sysDir("prddir", dirPath);
    TList *fileList = sysDir.GetListOfFiles();

    std::map<int, TString> prdByID;
    if (fileList) {
        TSystemFile *sf;
        TIter next(fileList);
        while ((sf = (TSystemFile*)next())) {
            TString name = sf->GetName();
            if (sf->IsDirectory()
                    || !name.BeginsWith(Form("PRD_%s.", run_str))
                    || !name.EndsWith(".root")) continue;
            // PRD_<run>.<sid>.root  ->  sid
            TString num = name;
            num.ReplaceAll(Form("PRD_%s.", run_str), "");
            num.ReplaceAll(".root", "");
            if (num.Length() == 0 || !num.IsDigit()) {
                std::cerr << "[WARN] unparsable PRD name, skipped: " << name << std::endl;
                continue;
            }
            prdByID[num.Atoi()] = name;
        }
    }

    if (prdByID.empty()) {
        std::cerr << "[ERROR] No PRD files found in " << dirPath << std::endl;
        return;
    }

    std::vector<int> subrunIDs;
    for (const auto& kv : prdByID) {
        if (kv.first >= startSubrun && kv.first <= endSubrun) subrunIDs.push_back(kv.first);
    }
    if (subrunIDs.empty()) {
        std::cerr << "[ERROR] No files in subrun range ["
            << startSubrun << ", " << endSubrun << "]" << std::endl;
        return;
    }
    std::cout << "[INFO] " << subrunIDs.size() << " subruns to handle." << std::endl;

    TimeCarry carry{ 0.0, 0.0, -9999999.0, false };

    if (startSubrun > 0) {
        for (int sid = startSubrun - 1; sid >= 0; --sid) {
            if (loadDoneAndCarry(partFileName(run_str, sid), carry)) {
                std::cout << "[INFO] Seeded time carry from subrun " << sid
                    << " (offset=" << carry.timeOffset << ")" << std::endl;
                break;
            }
        }
        if (!carry.started)
            std::cerr << "[WARN] No completed part before subrun " << startSubrun
                << "; timestamps in this range will restart from zero."
                << std::endl;
    }

    for (int sid : subrunIDs) {
        TString partName = partFileName(run_str, sid);

        if (loadDoneAndCarry(partName, carry)) {
            std::cout << "[SKIP] subrun " << sid << " already done." << std::endl;
            continue;
        }

        std::cout << "[RUN] subrun " << sid << " ..." << std::endl;
        processOneSubrun(dirPath + "/" + prdByID[sid], sid, run_str, carry);
    }

    std::vector<int> allParts;
    for (const auto& kv : prdByID)
        if (!gSystem->AccessPathName(partFileName(run_str, kv.first))) allParts.push_back(kv.first);

    std::cout << "\n[INFO] Finalizing " << allParts.size() << " subrun parts"
        << " (processed " << subrunIDs.size() << " this run)..." << std::endl;
    finalizeMerge(run_str, allParts, mergeEvents);

    TString outStep1 = Form(SAMPLE_DIR "Step1/step1_Run%s.root", run_str);
    prof.Stop("Step1", "", outStep1.Data());
}

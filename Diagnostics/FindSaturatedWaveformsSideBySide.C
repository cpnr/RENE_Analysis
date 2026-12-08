// Usage:  root -l -b -q 'diagnostics/FindSaturatedWaveformsSideBySide.C(4240)'
//         root -l -b -q 'diagnostics/FindSaturatedWaveformsSideBySide.C(4240, 10)'

#include <iostream>
#include <vector>
#include <algorithm>
#include "TChain.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TStyle.h"
#include "../Essential/AnalysisCondition.h"
#include "../Essential/StepProfiler.h"
#include "../Essential/Step1Reader.h"

void FindSaturatedWaveformsSideBySide(int run, int nEvents = 10, int subrunStride = 1) {
    gStyle->SetOptStat(0);
    char run_str[100]; sprintf(run_str, "%06d", run);

    TChain *t = OpenStep1EventsSampled(run_str, subrunStride);
    if (!t || t->GetEntries() == 0) { std::cout << "[ERROR] Step1 events missing for Run " << run_str << std::endl; return; }

    EventID ch0, ch1;
    t->SetBranchAddress("ch0", &ch0);
    t->SetBranchAddress("ch1", &ch1);
    Long64_t n = t->GetEntries();
    std::cout << "[INFO] Scanning " << n << " Step1 events for saturation, Run " << run_str << std::endl;

    struct SatEvt { int subrun; int evtnum; double e; };
    std::vector<SatEvt> found;
    for (Long64_t i = 0; i < n && (int)found.size() < nEvents; i++) {
        t->GetEntry(i);
        if (ch0._saturate || ch1._saturate) {
            double e = (ch0._qsum + ch1._qsum) / _NPE_MEV;
            found.push_back({ ch0._subrun_id, ch0._event_num, e });
        }
        if ((i & 0xFFFFF) == 0) printProgress("Scan for saturation", i, n);
    }
    delete t;
    std::cout << "\n[INFO] Found " << found.size() << " saturated events (target " << nEvents << ")" << std::endl;
    if (found.empty()) return;

    TString dirPath = Form(RAW_DIR "%s/PRD", run_str);
    TSystemDirectory sysDir("prddir", dirPath);
    TList *fileList = sysDir.GetListOfFiles();
    std::vector<TString> prdFiles;
    if (fileList) {
        TSystemFile *sf; TIter next(fileList);
        while ((sf = (TSystemFile*)next())) {
            TString name = sf->GetName();
            if (!sf->IsDirectory() && name.BeginsWith(Form("PRD_%s.", run_str)) && name.EndsWith(".root"))
                prdFiles.push_back(name);
        }
    }
    std::sort(prdFiles.begin(), prdFiles.end());
    if (prdFiles.empty()) { std::cout << "[ERROR] No PRD files found in " << dirPath << std::endl; return; }

    TString pdfName = Form(RESULT_DIR "SaturatedWaveforms_Run%s.pdf", run_str);
    TCanvas *c = new TCanvas("cWave", "Saturated waveforms", 1200, 700);

    int nDrawn = 0;
    for (size_t k = 0; k < found.size(); k++) {
        int sid = found[k].subrun;
        if (sid < 0 || sid >= (int)prdFiles.size()) { std::cout << "[WARN] subrun " << sid << " out of range, skip\n"; continue; }

        TChain ch("Event");
        ch.Add(dirPath + "/" + prdFiles[sid]);
        std::vector<unsigned short> *wf0 = nullptr, *wf1 = nullptr;
        ch.SetBranchStatus("*", 0);
        ch.SetBranchStatus("F_Waveform_0", 1); ch.SetBranchAddress("F_Waveform_0", &wf0);
        ch.SetBranchStatus("F_Waveform_1", 1); ch.SetBranchAddress("F_Waveform_1", &wf1);
        if (found[k].evtnum >= ch.GetEntries()) { std::cout << "[WARN] evt " << found[k].evtnum << " out of range in subrun " << sid << ", skip\n"; continue; }
        ch.GetEntry(found[k].evtnum);

        c->Clear(); c->Divide(2, 1);
        for (int chn = 0; chn < 2; chn++) {
            c->cd(chn + 1);
            gPad->SetLeftMargin(0.20); gPad->SetRightMargin(0.03);
            gPad->SetBottomMargin(0.15); gPad->SetTopMargin(0.15);
            std::vector<unsigned short> *wf = (chn == 0) ? wf0 : wf1;
            if (!wf || wf->empty()) continue;
            TH1D *h = new TH1D(Form("h_%zu_%d", k, chn),
                    Form("Run %s  subrun %d  evt %d  ch%d  E=%.2f MeV;Sample[2ns/sample];ADC Counts",
                        run_str, sid, found[k].evtnum, chn, found[k].e),
                    (int)wf->size(), 0, (double)wf->size());
            for (size_t s = 0; s < wf->size(); s++) h->SetBinContent((int)s + 1, (*wf)[s]);
            h->SetStats(0);
            h->SetLineColor(kBlack); h->SetLineWidth(1);
            h->GetXaxis()->SetTitleFont(132); h->GetYaxis()->SetTitleFont(132);
            h->GetXaxis()->SetLabelFont(132); h->GetYaxis()->SetLabelFont(132);
            h->GetXaxis()->SetLabelSize(0.05); h->GetYaxis()->SetLabelSize(0.05);
            h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
            h->GetYaxis()->SetRangeUser(100,4096);

            h->Draw("HIST");

            TLine *line1 = new TLine(0,4096,wf->size(), 4096);
            line1->SetLineColor(kRed); line1->Draw("same");

        }
        if (nDrawn == 0) c->Print(pdfName + "(", "pdf");
        else if (nDrawn == (int)found.size() - 1) c->Print(pdfName + ")", "pdf");
        else c->Print(pdfName, "pdf");
        nDrawn++;
    }
    std::cout << "\n[OUTPUT] " << pdfName << "  (" << nDrawn << " events)" << std::endl;
}

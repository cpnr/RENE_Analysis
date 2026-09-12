#ifndef STEP_PROFILER_H
#define STEP_PROFILER_H

#include "TStopwatch.h"
#include "TSystem.h"
#include "TString.h"
#include <cstdio>

static void printProgress(const char* label, Long64_t i, Long64_t n) {
    if (n <= 0) return;
    Long64_t step = n / 10; if (step == 0) step = 1;
    if (i % step != 0 && i != n - 1) return;
    int pct = (int)(100.0 * i / n);
    int filled = pct / 5;
    TString bar = "";
    for (int k = 0; k < 20; k++) bar += (k < filled ? "#" : ".");
    printf("\r  %-22s [%s] %3d%%  (%lld/%lld)", label, bar.Data(), pct, i+1, n);
    fflush(stdout);
    if (i == n-1) printf("\n");
}

struct StepProfiler {
    TStopwatch sw;
    ProcInfo_t  procStart, procEnd;

    void Start() {
        gSystem->GetProcInfo(&procStart);
        sw.Start();
    }

    void Stop(const char* stepName, const char* fileIn = "", const char* fileOut = "") {
        sw.Stop();
        gSystem->GetProcInfo(&procEnd);

        double realT  = sw.RealTime();
        double cpuT   = sw.CpuTime();
        double cpuPct = (realT > 0) ? cpuT / realT * 100.0 : 0;
        double memRSS = procEnd.fMemResident / 1024.0;   // MB
        double memVirt= procEnd.fMemVirtual  / 1024.0;   // MB

        printf("\n");
        printf("==========================================\n");
        printf("  [%s] Resource Usage\n", stepName);
        printf("------------------------------------------\n");
        printf("  Real time   : %6.1f s\n",   realT);
        printf("  CPU  time   : %6.1f s  (%4.0f%%)\n", cpuT, cpuPct);
        printf("  Memory RSS  : %6.1f MB\n",  memRSS);
        printf("  Memory Virt : %6.1f MB\n",  memVirt);

        if (strlen(fileIn) > 0) {
            FileStat_t fs;
            if (gSystem->GetPathInfo(fileIn, fs) == 0)
                printf("  Input  size : %6.1f MB  (%s)\n", fs.fSize / 1024.0 / 1024.0, fileIn);
        }
        if (strlen(fileOut) > 0) {
            FileStat_t fs;
            if (gSystem->GetPathInfo(fileOut, fs) == 0)
                printf("  Output size : %6.1f MB  (%s)\n", fs.fSize / 1024.0 / 1024.0, fileOut);
        }
        printf("==========================================\n\n");
    }
};

#endif

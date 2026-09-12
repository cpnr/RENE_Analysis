#!/bin/bash
# run_pipeline_4244.sh
#   Run 4244 only got ~11% of its Step1 done (1672 / ~15590 subruns); the rest
#   of its ~260 h (2026-07-25 .. 08-05) is the white gap in RateMonitor.
#   Step1 resumes (skips existing part files), so this fills in the remainder,
#   then Step2 + pairing. Re-merge AllRuns_v2 afterwards, separately.
cd /home/ojk/analysis3 || exit 1

r=4244
echo "===== [$(date)] Step1($r) ====="
root -l -b -q "AnalysisStep1.C+($r)"   || { echo "FAIL Step1($r)"; exit 1; }
echo "===== [$(date)] Step2($r) ====="
root -l -b -q "AnalysisStep2.C+($r)"   || { echo "FAIL Step2($r)"; exit 1; }
echo "===== [$(date)] RunBothChannels($r) ====="
root -l -b -q "RunBothChannels.C+($r)" || { echo "FAIL RBC($r)"; exit 1; }
echo "===== [$(date)] 4244 COMPLETE ====="
echo "PIPELINE_4244_DONE"

#!/bin/bash
# run_pipeline_4240_4246.sh
#   4240 : PRD grew from ~9207 to 11437 after the first pass -- Step1/Step2 are
#          resumable, so re-running picks up only the ~2231 new subruns, then
#          RunBothChannels must be redone on the now-complete Step2.
#   4244/4245/4246 : first pass (PRD produced after the earlier attempt).
cd /home/ojk/analysis3 || exit 1

for r in 4240 4244 4245 4246; do
    echo "===== [$(date)] Step1($r) ====="
    root -l -b -q "AnalysisStep1.C+($r)"       || { echo "ABORT Step1($r)"; exit 1; }
    echo "===== [$(date)] Step2($r) ====="
    root -l -b -q "AnalysisStep2.C+($r)"       || { echo "ABORT Step2($r)"; exit 1; }
    echo "===== [$(date)] RunBothChannels($r) ====="
    root -l -b -q "RunBothChannels.C+($r)"     || { echo "ABORT RBC($r)"; exit 1; }
    echo "===== [$(date)] $r COMPLETE ====="
done

echo "PIPELINE_4240_4246_DONE"

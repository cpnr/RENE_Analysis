#!/bin/bash
# reprocess_4237_4239.sh
#  Rebuild Step2 (new dt_mu structure, no baked-in veto) + RunBothChannels
#  for runs 4237, 4238, 4239 (4240 already done), then rebuild the merged
#  4237+4238+4239+4240 Step3/4 hadd and redraw.
cd /home/ojk/analysis3 || exit 1

for r in 4237 4238 4239; do
    echo "===== [$(date)] Step2($r) ====="
    root -l -b -q "AnalysisStep2.C+($r)" || { echo "ABORT: Step2($r) failed"; exit 1; }
    echo "===== [$(date)] RunBothChannels($r) ====="
    root -l -b -q "RunBothChannels.C+($r)" || { echo "ABORT: RunBothChannels($r) failed"; exit 1; }
done

echo "===== [$(date)] merge_4237_4240.sh ====="
bash scripts_archive/merge_4237_4240.sh

echo "===== [$(date)] ALL DONE ====="

#!/bin/bash
# 1) Re-run AmBe 4221 with the fixed multiplicity cut + dT>=2us, so the
#    calibration run is validated under the SAME logic as the physics runs
#    (its S2 windows and tau fits all predate the fix).
# 2) Analysis-flow figures for 4237, 4238 and the merged sample.
# 3) DelayedPeakScan: where the capture peak actually sits, with NO S2
#    energy window applied -- the check for whether the AmBe-derived window
#    is even in the right place for the IBD runs.
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/all_final.log 2>&1
S3=/scratch/junkyo/SampleFiles/Step3

echo "[$(date)] START"

echo ""
echo "=============================================="
echo "[$(date)] RunBothChannels(4221)  [AmBe, fixed cut]"
echo "=============================================="
root -l -b -q "RunBothChannels.C+(4221)"

echo ""
echo "=============================================="
echo "[$(date)] AnalysisFlowFig  (per-run + merged)"
echo "=============================================="
for ch in 0 1; do
  root -l -b -q "AnalysisFlowFig.C+(4237, $ch)"
  root -l -b -q "AnalysisFlowFig.C+(4238, $ch)"
  root -l -b -q "AnalysisFlowFig.C+(\"004237+004238\", $ch)"
done

echo ""
echo "=============================================="
echo "[$(date)] DelayedPeakScan  (no S2 window)"
echo "=============================================="
# AmBe first as the sanity reference: its peak must land inside the window
# that was fitted from it. Then the physics runs.
root -l -b -q 'DelayedPeakScan.C+(4221, 0)'
root -l -b -q 'DelayedPeakScan.C+("004237+004238", 0)'
root -l -b -q 'DelayedPeakScan.C+("004237+004238", 1)'

echo ""
echo "[$(date)] ALL DONE"

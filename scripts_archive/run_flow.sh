#!/bin/bash
# Re-run Step3/4 with dT_min = 2 us (and the fixed multiplicity cut),
# merge 4237+4238, then produce the analysis-flow figure for both channels.
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/flow.log 2>&1
S3=/scratch/junkyo/SampleFiles/Step3

wait_for() { while pgrep -f "$1" > /dev/null; do sleep 10; done; }

echo "[$(date)] waiting for any running refix job..."
wait_for "run_refix.sh"
wait_for "RunBothChannels.C"
echo "[$(date)] clear."

for r in 4237 4238; do
  echo ""
  echo "=============================================="
  echo "[$(date)] RunBothChannels($r)   [dT>=2us, fixed mult. cut]"
  echo "=============================================="
  root -l -b -q "RunBothChannels.C+($r)" || { echo "ABORT: $r failed"; exit 1; }
done

echo ""
echo "=============================================="
echo "[$(date)] hadd merge 4237 + 4238"
echo "=============================================="
for ch in nGd nH; do
  for st in step3 step4; do
    out="$S3/${st}_Run004237+004238_${ch}.root"
    rm -f "$out"
    hadd -f "$out" "$S3/${st}_Run004237_${ch}.root" "$S3/${st}_Run004238_${ch}.root" \
      || { echo "ABORT: hadd $out failed"; exit 1; }
  done
done

echo ""
echo "=============================================="
echo "[$(date)] AnalysisFlowFig  (merged, both channels)"
echo "=============================================="
root -l -b -q 'AnalysisFlowFig.C+("004237+004238", 0)'   # n-Gd
root -l -b -q 'AnalysisFlowFig.C+("004237+004238", 1)'   # n-H

echo ""
echo "=============================================="
echo "[$(date)] DrawBothChannels (merged)"
echo "=============================================="
root -l -b -q 'DrawBothChannels.C("004237+004238")'

echo ""
echo "[$(date)] ALL DONE"

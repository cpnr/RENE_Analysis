#!/bin/bash
# Re-run Step3/4 for the physics runs with the fixed multiplicity cut
# (fixed veto window anchored on S1), then merge and redraw.
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/refix.log 2>&1
S3=/scratch/junkyo/SampleFiles/Step3

echo "[$(date)] START"

for r in 4237 4238; do
  echo ""
  echo "=============================================="
  echo "[$(date)] RunBothChannels($r)  [fixed mult. cut]"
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
echo "[$(date)] Draw merged"
echo "=============================================="
root -l -b -q 'DrawBothChannels.C("004237+004238")'

echo ""
echo "[$(date)] ALL DONE"

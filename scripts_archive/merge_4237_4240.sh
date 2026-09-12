#!/bin/bash
# merge_4237_4240.sh
#  hadd Step3/4 for runs 4237,4238,4239,4240 (all already paired individually)
#  into a single "004237+004238+004239+004240" tagged set, then draw IBD +
#  RateMonitor for the same run list.
cd /home/ojk/analysis3 || exit 1
LOG=/home/ojk/analysis3/merge_4237_4240.log
exec > "$LOG" 2>&1

S3=/scratch/junkyo/SampleFiles/Step3
TAG="004237+004238+004239+004240"

echo "[$(date)] START"

for ch in nGd nH; do
    for st in step3 step4; do
        out="$S3/${st}_Run${TAG}_${ch}.root"
        echo "--- $out"
        rm -f "$out"
        hadd -f "$out" \
            "$S3/${st}_Run004237_${ch}.root" \
            "$S3/${st}_Run004238_${ch}.root" \
            "$S3/${st}_Run004239_${ch}.root" \
            "$S3/${st}_Run004240_${ch}.root" || { echo "ABORT: hadd failed ($out)"; exit 1; }
    done
done

echo ""
echo "=================================================="
echo "[$(date)] Draw merged IBD result"
echo "=================================================="
root -l -b -q "DrawBothChannels.C(\"$TAG\")"

echo ""
echo "=================================================="
echo "[$(date)] Rate/DAQ monitor for run list"
echo "=================================================="
root -l -b -q 'RateMonitor.C+("4237,4238,4239,4240")'

echo ""
echo "[$(date)] ALL DONE"

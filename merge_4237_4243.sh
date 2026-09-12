#!/bin/bash
# merge_4237_4243.sh
#  hadd Step3/4 for runs 4237..4243 (all paired individually with the new
#  dt_mu Step2 structure) into one "004237+...+004243" tagged set, then draw.
cd /home/ojk/analysis3 || exit 1

S3=/scratch/junkyo/SampleFiles/Step3
RUNS="004237 004238 004239 004240 004241 004242 004243"
TAG="004237+004238+004239+004240+004241+004242+004243"

echo "[$(date)] START"

for ch in nGd nH; do
    for st in step3 step4; do
        out="$S3/${st}_Run${TAG}_${ch}.root"
        srcs=""
        for r in $RUNS; do srcs="$srcs $S3/${st}_Run${r}_${ch}.root"; done
        echo "--- $out"
        rm -f "$out"
        hadd -f "$out" $srcs || { echo "ABORT: hadd failed ($out)"; exit 1; }
    done
done

echo ""
echo "=================================================="
echo "[$(date)] Draw merged IBD result"
echo "=================================================="
root -l -b -q "DrawBothChannels.C(\"$TAG\")"

echo ""
echo "[$(date)] MERGE_DRAW_DONE"

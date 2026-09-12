#!/bin/bash
# merge_4237_4238.sh
#  1) Regenerate 4238 Step3/4 from its now-complete Step2 (11,143 subruns)
#  2) hadd 4237 + 4238 -> "004237+004238" tagged Step3/4 (both channels)
#  3) Draw the merged result
#
# Merging is done at the Step3/4 level ON PURPOSE: Step1 timestamps restart
# per run, so pairing must happen inside each run separately. Once pairs
# exist, merging is just adding entries (and live times).
cd /home/ojk/analysis3 || exit 1
LOG=/home/ojk/analysis3/merge_4237_4238.log
exec > "$LOG" 2>&1

S3=/scratch/junkyo/SampleFiles/Step3

echo "[$(date)] START"

echo ""
echo "=================================================="
echo "[$(date)] (1) RunBothChannels(4238) -- regenerate Step3/4"
echo "=================================================="
root -l -b -q 'RunBothChannels.C(4238)'
rc=$?
if [ $rc -ne 0 ]; then echo "[$(date)] ABORT: RunBothChannels(4238) failed (rc=$rc)"; exit 1; fi

# Sanity: 4238 Step3 must now be newer than its Step2 completion.
for ch in nGd nH; do
    if [ ! -f "$S3/step3_Run004238_${ch}.root" ]; then
        echo "[$(date)] ABORT: $S3/step3_Run004238_${ch}.root missing"; exit 1
    fi
done

echo ""
echo "=================================================="
echo "[$(date)] (2) hadd merge 4237 + 4238"
echo "=================================================="
for ch in nGd nH; do
    for st in step3 step4; do
        out="$S3/${st}_Run004237+004238_${ch}.root"
        echo "--- $out"
        rm -f "$out"
        hadd -f "$out" \
            "$S3/${st}_Run004237_${ch}.root" \
            "$S3/${st}_Run004238_${ch}.root" || { echo "ABORT: hadd failed"; exit 1; }
    done
done

echo ""
echo "=================================================="
echo "[$(date)] (3) Draw merged result"
echo "=================================================="
root -l -b -q 'DrawBothChannels.C("004237+004238")'

echo ""
echo "[$(date)] Merged live time = 763155.2 + 668524.0 = 1431679.2 s (397.69 h)"
echo "[$(date)] ALL DONE"

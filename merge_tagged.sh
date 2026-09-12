#!/bin/bash
# merge_tagged.sh <tag> <run1> <run2> ...
#   hadd Step3/4 for an arbitrary run list into one named "tag" instead of
#   concatenating every run number into the filename, then draw.
#   The exact run list always lives next to the output as <tag>_runlist.txt,
#   so "what's in this tag" never depends on decoding the filename.
set -e
cd /home/ojk/analysis3 || exit 1

TAG="$1"; shift
RUNS="$@"
[ -z "$TAG" ] && { echo "usage: merge_tagged.sh <tag> <run...>"; exit 1; }
[ -z "$RUNS" ] && { echo "no runs given"; exit 1; }

S3=/scratch/junkyo/SampleFiles/Step3
mkdir -p results
echo "$RUNS" | tr ' ' '\n' | sort -n > "results/${TAG}_runlist.txt"

echo "[$(date)] START tag=$TAG runs: $RUNS"

for ch in nGd nH; do
    for st in step3 step4; do
        out="$S3/${st}_Run${TAG}_${ch}.root"
        srcs=""
        for r in $RUNS; do
            rr=$(printf "%06d" "$r")
            srcs="$srcs $S3/${st}_Run${rr}_${ch}.root"
        done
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
echo "[$(date)] MERGE_DRAW_DONE tag=$TAG"

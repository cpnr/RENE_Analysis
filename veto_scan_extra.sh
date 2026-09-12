#!/bin/bash
# veto_scan_extra.sh -- add veto = 50 and 1000 us for the IBD-Candidate comparison.
cd /home/ojk/analysis3 || exit 1
RUNS="4237 4238 4239 4240"
S3=/scratch/junkyo/SampleFiles/Step3

for v in 50 1000; do
    for r in $RUNS; do
        echo "===== [$(date)] RunBothChannels($r, veto=$v) ====="
        root -l -b -q "RunBothChannels.C+($r, $v)" || echo "FAIL RBC($r,$v)"
    done
    for ch in nGd nH; do
        for st in step3 step4; do
            srcs=""
            for r in $RUNS; do rr=$(printf "%06d" "$r"); srcs="$srcs $S3/${st}_Run${rr}_${ch}_veto${v}.root"; done
            hadd -f "$S3/${st}_RunVETO${v}_${ch}.root" $srcs || echo "ABORT hadd veto=$v $ch $st"
        done
    done
done
echo "VETO_EXTRA_DONE"

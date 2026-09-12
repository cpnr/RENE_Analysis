#!/bin/bash
# veto_scan_allruns.sh -- muon-veto scan over ALL 47 AllRuns_v2 runs.
#   150 us already exists as the untagged per-run files; here we add
#   50 / 500 / 1000 / 5000 / 10000 us, then merge each veto into
#   step{3,4}_RunVETOALL<v>_{nGd,nH}.root  (150 -> RunVETOALL150).
cd /home/ojk/analysis3 || exit 1

RUNS=$(tr '\n' ' ' < results/AllRuns_v2_runlist.txt)
S3=/scratch/junkyo/SampleFiles/Step3

merge () {   # merge <veto> <suffix-on-per-run-file>
    local v=$1 sfx=$2
    for ch in nGd nH; do
        for st in step3 step4; do
            local srcs=""
            for r in $RUNS; do
                rr=$(printf "%06d" "$r")
                srcs="$srcs $S3/${st}_Run${rr}_${ch}${sfx}.root"
            done
            hadd -f "$S3/${st}_RunVETOALL${v}_${ch}.root" $srcs || echo "ABORT hadd v=$v $ch $st"
        done
    done
    echo "===== [$(date)] veto=$v merged -> RunVETOALL${v} ====="
}

for v in 50 500 1000 5000 10000; do
    for r in $RUNS; do
        echo "===== [$(date)] RunBothChannels($r, veto=$v) ====="
        root -l -b -q "RunBothChannels.C+($r, $v)" || echo "FAIL RBC($r,$v)"
    done
    merge "$v" "_veto${v}"
done

merge 150 ""     # baseline, untagged per-run files

echo "VETO_SCAN_ALLRUNS_DONE"

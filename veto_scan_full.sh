#!/bin/bash
# veto_scan_full.sh
#   Re-pair 4237-4240 at several muon-veto windows to see how much of the
#   residual prompt-8MeV / flat-dT background is muon-induced.
#   150 us baseline = untagged files (already exist). 100/200/300/500 land in
#   *_veto<N> tagged files. Step2 is NOT re-run (dt_mu cut applied at read time).
cd /home/ojk/analysis3 || exit 1

RUNS="4237 4238 4239 4240"
S3=/scratch/junkyo/SampleFiles/Step3

for v in 100 200 300 500; do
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
    echo "===== [$(date)] veto=$v merged -> ${st}_RunVETO${v}_* ====="
done

# baseline 150: merge the untagged per-run files under the same VETO150 tag
for ch in nGd nH; do
    for st in step3 step4; do
        srcs=""
        for r in $RUNS; do rr=$(printf "%06d" "$r"); srcs="$srcs $S3/${st}_Run${rr}_${ch}.root"; done
        hadd -f "$S3/${st}_RunVETO150_${ch}.root" $srcs
    done
done

echo "VETO_SCAN_FULL_DONE"

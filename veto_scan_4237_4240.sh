#!/bin/bash
# veto_scan_4237_4240.sh
#   Re-pair runs 4237-4240 with wider muon-veto windows (300, 500 us) to see
#   how much of the residual prompt-8MeV / flat-dT background is muon-induced.
#   The 150 us baseline already exists (untagged files). Wider windows land in
#   *_veto300 / *_veto500 tagged files (RunBothChannels.C:21), no clobber.
#   Step2 is NOT re-run -- the dt_mu cut is applied at read time.
cd /home/ojk/analysis3 || exit 1

for v in 300 500; do
    for r in 4237 4238 4239 4240; do
        echo "===== [$(date)] RunBothChannels($r, veto=$v) ====="
        root -l -b -q "RunBothChannels.C+($r, $v)" || echo "FAIL RBC($r,$v)"
    done
    S3=/scratch/junkyo/SampleFiles/Step3
    TAG="004237+004238+004239+004240"
    for ch in nGd nH; do
        for st in step3 step4; do
            hadd -f "$S3/${st}_Run${TAG}_${ch}_veto${v}.root" \
                "$S3/${st}_Run004237_${ch}_veto${v}.root" \
                "$S3/${st}_Run004238_${ch}_veto${v}.root" \
                "$S3/${st}_Run004239_${ch}_veto${v}.root" \
                "$S3/${st}_Run004240_${ch}_veto${v}.root"
        done
    done
    echo "===== [$(date)] veto=$v merged ====="
done

echo "VETO_SCAN_DONE"

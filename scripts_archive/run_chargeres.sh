#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/run_chargeres.log 2>&1
RUNS="3912 3914 3916 3917 3918 3919 3927 3928 3929 3930 3931 3932 3933 3935 3937 3938 3939 3941 3942 3943 3946 3947 3950 3953 3977 3979 3980 3981 3982 3983 3984 3985 3963 3964 3966 3967 3968 3969 3970 3971 3972 3973"
> chargeres_all.csv
echo "[$(date)] START"
for r in $RUNS; do
    echo "[$(date)] Run $r"
    root -l -b -q "ChargeResolution.C+($r)" 2>&1 | tee -a chargeres_all_raw.log | grep "^RESULT" >> chargeres_all.csv
done
echo "[$(date)] ALL DONE"
cat chargeres_all.csv

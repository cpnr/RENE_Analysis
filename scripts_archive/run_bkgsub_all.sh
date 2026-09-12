#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/run_bkgsub_all.log 2>&1
RUNS="3912 3914 3916 3917 3918 3919 3927 3928 3929 3930 3931 3932 3933 3935 3937 3938 3939 3941 3942 3943 3946 3947 3950 3953 3977 3979 3980 3981 3982 3983 3984 3985 3967 3963 3968 3964 3966 3969 3970 3971 3972 3973"
echo "[$(date)] START"
for r in $RUNS; do
    echo "=== RUN $r ==="
    root -l -b -q "BkgSubtraction2.C+($r, 4084)" 2>&1 | grep -E "^Channel:|^=== "
done
echo "[$(date)] ALL DONE"

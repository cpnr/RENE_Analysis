#!/bin/bash
cd /home/ojk/analysis3
echo "[$(date)] === AcciControlCompare (log-scale inset) merged IBD 4237-4240 nGd ==="
root -l -b -q 'AcciControlCompare.C("004237+004238+004239+004240", CH_NGD)'
echo "[$(date)] === AcciControlCompare (log-scale inset) merged IBD 4237-4240 nH ==="
root -l -b -q 'AcciControlCompare.C("004237+004238+004239+004240", CH_NH)'
echo "[$(date)] === ALL AcciControl (inset) DONE ==="

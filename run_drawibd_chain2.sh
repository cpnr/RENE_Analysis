#!/bin/bash
cd /home/ojk/analysis3
echo "[$(date)] === DrawIBD v2 (Candidate-only page + Rate summary) ==="
echo "[$(date)] === merged IBD 4237-4240 nGd ==="
root -l -b -q 'DrawIBD.C("004237+004238+004239+004240", "_nGd")'
echo "[$(date)] === merged IBD 4237-4240 nH ==="
root -l -b -q 'DrawIBD.C("004237+004238+004239+004240", "_nH")'
echo "[$(date)] === AmBe run4221 nGd ==="
root -l -b -q 'DrawIBD.C(4221, "_nGd")'
echo "[$(date)] === AmBe run4221 nH ==="
root -l -b -q 'DrawIBD.C(4221, "_nH")'
echo "[$(date)] === AcciControlCompare merged IBD 4237-4240 nGd ==="
root -l -b -q 'AcciControlCompare.C("004237+004238+004239+004240", CH_NGD)'
echo "[$(date)] === AcciControlCompare merged IBD 4237-4240 nH ==="
root -l -b -q 'AcciControlCompare.C("004237+004238+004239+004240", CH_NH)'
echo "[$(date)] === ALL DrawIBD v2 + AcciControl DONE ==="

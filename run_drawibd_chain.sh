#!/bin/bash
cd /home/ojk/analysis3
echo "[$(date)] === DrawIBD merged IBD run (4237-4240) nGd ==="
root -l -b -q 'DrawIBD.C("004237+004238+004239+004240", "_nGd")'
echo "[$(date)] === DrawIBD merged IBD run (4237-4240) nH ==="
root -l -b -q 'DrawIBD.C("004237+004238+004239+004240", "_nH")'
echo "[$(date)] === DrawIBD AmBe run 4221 nGd ==="
root -l -b -q 'DrawIBD.C(4221, "_nGd")'
echo "[$(date)] === DrawIBD AmBe run 4221 nH ==="
root -l -b -q 'DrawIBD.C(4221, "_nH")'
echo "[$(date)] === ALL DrawIBD DONE ==="

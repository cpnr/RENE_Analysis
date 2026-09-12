#!/bin/bash

RUN_NUM=$1

if [ -z "$RUN_NUM" ]; then
    echo "[ERROR] Please provide a run number."
    echo "Usage : ./RunVetoScan.sh <RunNumber>"
    echo "Example: ./RunVetoScan.sh 3842"
    exit 1
fi

# 💡 [VETO 스캔 후보군 설정] 비교해보고 싶은 VETO 타임 리스트 (단위: us)
VETO_LIST=(10 50 150 300 500)

echo "============================================================="
echo "[MASTER BASH START] Automated VETO Cut Scan for Run ${RUN_NUM}"
echo "============================================================="

for VETO in "${VETO_LIST[@]}"
do
    echo ""
    echo "-------------------------------------------------------------"
    echo "[PROCESS] Current Target VETO Window --> ${VETO}.0 us"
    echo "-------------------------------------------------------------"

    echo "[INFO] Running Event Filtering (Step2)..."
    root -l -b -q "AnalysisStep2.C(${RUN_NUM}, 0, 99999, ${VETO}.0)"

    echo "[INFO] Running Spectrum Fitting & PDF Summary Drawing..."
    root -l -b -q "DrawStep2_v6.C(${RUN_NUM}, ${VETO}.0)"

done

echo ""
echo "============================================================="
echo "[MASTER BASH SUCCESS] All VETO scan pipelines finished!"
echo "============================================================="

#!/bin/bash
cd /home/ojk/analysis3 || exit 1
LOG=/home/ojk/analysis3/queue_overnight.log
exec > "$LOG" 2>&1

echo "[$(date)] Queue started."

# ---- wait for already-running jobs (by PID) ----
for pid in 1772386 1800988; do
    if kill -0 "$pid" 2>/dev/null; then
        echo "[$(date)] Waiting for PID $pid to finish..."
        while kill -0 "$pid" 2>/dev/null; do sleep 10; done
        echo "[$(date)] PID $pid done."
    fi
done

run_step() {
    echo ""
    echo "======================================================"
    echo "[$(date)] START: $*"
    echo "======================================================"
    root -l -b -q "$@"
    echo "[$(date)] END: $*"
}

run_step 'IsolationEfficiency.C+(4237, CH_NGD)'
run_step 'MuonRateExact.C+(4238)'
run_step 'AnalysisStep2.C(4238)'
run_step 'IsolationEfficiency.C+(4238, CH_NGD)'
run_step 'IsolationEfficiency.C+(4238, CH_NH)'

echo ""
echo "[$(date)] ALL DONE"

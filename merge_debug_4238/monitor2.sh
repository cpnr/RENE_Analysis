#!/bin/bash
RUN=4238
PNGDIR=/scratch/RAW/004238/PNG
# 현재 "오늘 갱신된" 최고 subrun 찾기 (재처리 최전선)
today=$(date +%Y-%m-%d)
frontier() {
  local hi=-1
  for s in $(seq 0 400); do
    m=$(timeout 5 stat -c %y $PNGDIR/merge_FADC_SADC_run${RUN}_subrun${s}.png 2>/dev/null | cut -d' ' -f1)
    [ "$m" = "$today" ] && hi=$s
  done
  echo $hi
}
base=$(frontier); stall=0
echo "시작 최전선 subrun=$base | $(date)"
for i in $(seq 1 120); do   # 최대 2시간
  sleep 60
  # 프로세스 살아있나
  if ! pgrep -f "merge_FADC_SADC_v3_scratch.sh" >/dev/null 2>&1; then
    echo "PROBLEM|merge 셸 프로세스가 종료됨(중단?)|최전선=$base|$(date)"; exit 3
  fi
  # EIO/ZOMBIE
  for s in $(seq $base $((base+3))); do
    f=/scratch/LOG/log_merge_FADC_SADC_run${RUN}_subrun${s}.txt
    if timeout 5 grep -qiE "Input/output error|ZOMBIE" "$f" 2>/dev/null; then
      echo "PROBLEM|subrun $s 에서 EIO/ZOMBIE 재발|$(date)"; exit 2
    fi
  done
  cur=$(frontier)
  if [ "$cur" -gt "$base" ]; then base=$cur; stall=0; else stall=$((stall+1)); fi
  if [ "$base" -ge 214 ]; then
    echo "OK_PASSED_214|최전선=$base 도달 - 지난 실패지점 통과!|$(date)"; exit 0
  fi
  if [ $stall -ge 12 ]; then
    echo "PROBLEM|12분간 진행 정체|최전선=$base|$(date)"; exit 4
  fi
done
echo "STILL_RUNNING|최전선=$base|2시간 경과 감시 갱신 필요|$(date)"; exit 1

#!/bin/bash
RUN=4238
PNGDIR=/scratch/RAW/004238/PNG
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
echo "감시 시작 | 최전선 subrun=$base | $(date)"
for i in $(seq 1 240); do        # 최대 4시간
  sleep 60
  # 4238 전용 셸(PID 285175) 살아있나 (/proc 확인 - 소유권 무관)
  if [ ! -d /proc/285175 ]; then
    echo "PROBLEM|4238 merge 셸(285175) 종료됨|최전선=$base|$(date)"; exit 3
  fi
  # EIO / ZOMBIE 재발 (최전선 주변 로그)
  for s in $(seq $base $((base+3))); do
    f=/scratch/LOG/log_merge_FADC_SADC_run${RUN}_subrun${s}.txt
    if timeout 5 grep -qiE "Input/output error|ZOMBIE" "$f" 2>/dev/null; then
      echo "PROBLEM|subrun $s 에서 EIO/ZOMBIE 재발|$(date)"; exit 2
    fi
  done
  cur=$(frontier)
  if [ "$cur" -gt "$base" ]; then base=$cur; stall=0; else stall=$((stall+1)); fi
  # 214 통과 확인
  if [ "$base" -ge 215 ]; then
    echo "OK_PASSED_214|최전선=$base — 문제의 214 통과 성공!|$(date)"; exit 0
  fi
  if [ $stall -ge 15 ]; then
    echo "PROBLEM|15분간 진행 정체|최전선=$base|$(date)"; exit 4
  fi
done
echo "STILL_RUNNING|최전선=$base|4시간 경과, 감시 갱신 필요|$(date)"; exit 1

#!/bin/bash
RUN=4238
PNGDIR=/scratch/RAW/004238/PNG
last=213
stall=0
max_iter=60      # 60 x 30s = 30분
for i in $(seq 1 $max_iter); do
  # 최신 PNG subrun 탐색 (readdir 회피, 직접 stat)
  cur=$last
  for s in $(seq $((last+1)) $((last+30))); do
    if timeout 5 stat $PNGDIR/merge_FADC_SADC_run${RUN}_subrun${s}.png >/dev/null 2>&1; then
      cur=$s
    else
      break
    fi
  done

  # EIO / ZOMBIE 에러 감지 (subrun 214 이상 로그 직접 확인)
  err=""
  for s in $(seq 214 $((cur+2))); do
    f=/scratch/LOG/log_merge_FADC_SADC_run${RUN}_subrun${s}.txt
    if timeout 5 grep -qiE "Input/output error|ZOMBIE" "$f" 2>/dev/null; then
      err="subrun $s 로그에서 에러 감지"; break
    fi
  done

  if [ -n "$err" ]; then
    echo "PROBLEM|$err|최신PNG=$cur|$(date)"; exit 2
  fi

  if [ $cur -gt 214 ]; then
    echo "OK_PASSED_214|최신PNG=$cur|$(date)"; exit 0
  fi

  if [ $cur -gt $last ]; then
    last=$cur; stall=0
  else
    stall=$((stall+1))
  fi

  # 10분(20회) 동안 진행 없으면 정체로 판단
  if [ $stall -ge 20 ]; then
    echo "PROBLEM|10분간 진행 정체 (최신PNG=$cur)|$(date)"; exit 3
  fi

  sleep 30
done
echo "TIMEOUT_STILL_RUNNING|최신PNG=$last|$(date)"; exit 1

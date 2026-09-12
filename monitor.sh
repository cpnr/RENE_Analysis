#!/bin/bash
# Resource monitor: samples load, memory and our ROOT jobs every 60 s.
LOG=/home/ojk/analysis3/monitor.log
while true; do
  {
    echo "===== $(date '+%H:%M:%S') ====="
    echo "load: $(cut -d' ' -f1-3 /proc/loadavg)  (12 cores)"
    free -g | awk '/Mem:/{printf "mem : used %s GB / total %s GB (avail %s)\n",$3,$2,$7}'
    ps -o pid,pcpu,pmem,rss,stat,etime,args -u ojk 2>/dev/null | grep "root.exe" | grep -v grep \
      | sed 's/\/usr\/local\/bin\/root.exe -splash //' | cut -c1-120
  } >> "$LOG"
  sleep 60
done

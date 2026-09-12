#!/bin/bash
# scan_storage.sh -- inventory RAW run directories across every storage volume,
# for planning disk cleanup.
#
# For each run it records which data tiers are present, because that is what
# decides whether a run is safe to prune: FADC/SADC raw and MERGED are
# intermediates that Production already consumed, so once PRD exists (and is
# archived elsewhere) the earlier tiers are redundant.
#
# Only directory-level existence checks + file counts are used -- no `du` over
# the tree. /scratch is NFS and holds ~1699 runs x ~13k files; a recursive size
# walk there would take hours and would starve the analysis jobs reading the
# same mount.
#
# Usage:  bash scan_storage.sh > results/storage_inventory.txt

OUT_RUNS=/tmp/storage_scan_runs.txt

echo "==================================================================="
echo " RENE storage inventory -- generated $(date)"
echo "==================================================================="
echo
echo "--- physical volumes ---"
df -h | grep -vE "tmpfs|devtmpfs|/boot"
echo
echo "--- RAID ---"
cat /proc/mdstat 2>/dev/null | grep -vE "^Personalities|^unused|^$"
echo

for BASE in /scratch/RAW /scratch2/RAW /Data_ssd/RAW; do
    [ -d "$BASE" ] || continue
    echo
    echo "==================================================================="
    echo " $BASE"
    echo "==================================================================="

    ls "$BASE" 2>/dev/null | grep -E '^[0-9]{6}$' | sort > "$OUT_RUNS"
    n=$(wc -l < "$OUT_RUNS")
    echo "runs: $n"
    echo

    # Contiguous-block summary: compact view of what is present vs missing.
    echo "--- contiguous run blocks ---"
    awk '
    { r = $1 + 0
      if (NR == 1) { s = r; p = r; next }
      if (r == p + 1) { p = r; next }
      printf "  %06d - %06d  (%d)\n", s, p, p - s + 1
      s = r; p = r
    }
    END { if (NR > 0) printf "  %06d - %06d  (%d)\n", s, p, p - s + 1 }
    ' "$OUT_RUNS"

    echo
    echo "--- per-run data tiers ---"
    printf "%-8s %-9s %-9s %-9s %-9s %s\n" "run" "FADC" "SADC" "MERGED" "PRD" "archived"
    while read -r run; do
        d="$BASE/$run"
        nf=$(ls "$d" 2>/dev/null | grep -c '^FADC_')
        ns=$(ls "$d" 2>/dev/null | grep -c '^SADC_')
        nm=$([ -d "$d/Merged" ] && ls "$d/Merged" 2>/dev/null | wc -l || echo 0)
        np=$([ -d "$d/PRD" ]    && ls "$d/PRD"    2>/dev/null | wc -l || echo 0)
        arch=$(ls -d "$d"/.arch_* 2>/dev/null | sed 's#.*/\.arch_##' | tr '\n' ',' | sed 's/,$//')
        printf "%-8s %-9s %-9s %-9s %-9s %s\n" "$run" "$nf" "$ns" "$nm" "$np" "${arch:--}"
    done < "$OUT_RUNS"
done

echo
echo "==================================================================="
echo " done $(date)"
echo "==================================================================="

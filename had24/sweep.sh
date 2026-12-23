#!/bin/bash
# Resumable exhaustive GECP sweep: McKay's 3 order-20 classes (pipeline check), then all 60 order-24 classes.
# Re-running this script skips finished classes and resumes unfinished ones from their last level checkpoint.
S="$(cd "$(dirname "$0")/.." && pwd)"
BIN=$S/had20/gecp4
STATUS=$S/had24/sweep_status.txt

run_one() {  # $1 = matrix file, $2 = log file, $3 = spill dir
    local mat=$1 log=$2 spill=$3
    if [ -f "$log" ] && grep -q "^TOTAL" "$log"; then echo "$(date '+%F %T') skip  $(basename "$mat") (done)" >> "$STATUS"; return 0; fi
    mkdir -p "$spill"
    local budget=3
    for attempt in 1 2 3; do
        local last; last=$(ls "$spill"/states_k*.idx 2>/dev/null | sed -E 's/.*states_k([0-9]+)\.idx/\1/' | sort -n | tail -1)
        echo "$(date '+%F %T') start $(basename "$mat") attempt=$attempt budget=${budget}GB resume=${last:-none}" >> "$STATUS"
        if [ -n "$last" ]; then
            GECP_SPILL_DIR=$spill GECP_RESUME=$((10#$last)) nice -n 10 "$BIN" "$mat" 6 99 10 $budget >> "$log" 2>> "$log.err"
        else
            GECP_SPILL_DIR=$spill nice -n 10 "$BIN" "$mat" 6 99 10 $budget > "$log" 2> "$log.err"
        fi
        rc=$?
        echo "$(date '+%F %T') end   $(basename "$mat") rc=$rc $(grep '^TOTAL' "$log" | tail -1)" >> "$STATUS"
        if [ $rc -eq 0 ]; then rm -rf "$spill"; return 0; fi
        if [ $rc -eq 7 ]; then budget=1; continue; fi   # RSS limit: retry from checkpoint with a smaller set budget
        return $rc
    done
}

echo "$(date '+%F %T') sweep started" >> "$STATUS"
for i in 01 02 03; do
    run_one "$S/had20/mckay20_$i.txt" "$S/had20/run4_mckay20_$i.log" "$S/had20/spill_mckay20_$i"
done
for f in "$S"/had24/h24_*.txt; do
    b=$(basename "$f" .txt)
    run_one "$f" "$S/had24/run_$b.log" "$S/had24/spill_$b"
done
echo "$(date '+%F %T') sweep finished" >> "$STATUS"

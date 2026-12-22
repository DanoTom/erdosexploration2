#!/bin/bash
# Large cores: expand the top of the tree breadth-first, search the open cells in parallel, exactify each part, merge.
# usage: split_run.sh <cellsearch binary> <graph6> <workdir> <open cells> <processes> <output .jsonl.xz>
# Resumable: finished parts (part_*.jsonl.gz) are kept.
set -u; B=$1; G=$2; W=$3; N=$4; P=$5; OUT=$6; H=$(cd "$(dirname "$0")"; pwd); mkdir -p "$W"
export B G W H SB=${SB:-20} SBPOOL=${SBPOOL:-40} SBPIV=${SBPIV:-100}
[ -s "$W/open.txt" ] || "$B" "$G" 100000000 100000 "$W/top.txt" 25 0.004 1 0 "bfs:$N:$W/open.txt" 2>/dev/null
[ -s "$W/top.jsonl.gz" ] || python3 "$H/exactify.py" "$W/top.txt" "$W/top.jsonl.gz"
one(){ line=$1; id=${line%%:*}; o="$W/part_$id"; [ -s "$o.jsonl.gz" ] && exit 0
  "$B" "$G" 100000000 100000 "$o.txt" 25 0.004 1 0 "sub:$line" 2>/dev/null && python3 "$H/exactify.py" "$o.txt" "$o.tmp.gz" "$W/top.txt" && mv "$o.tmp.gz" "$o.jsonl.gz" && rm "$o.txt"; }
export -f one
tr '\n' '\0' < "$W/open.txt" | xargs -0 -P "$P" -I{} bash -c 'one "$1"' _ {}
n=$(wc -l < "$W/open.txt"); m=$(ls "$W"/part_*.jsonl.gz | wc -l); echo "parts finished: $m of $n"; [ "$n" = "$m" ] || exit 1
(zcat "$W/top.jsonl.gz"; for f in "$W"/part_*.jsonl.gz; do zcat "$f" | tail -n +2; done) | xz -9 -T"$P" > "$OUT"; ls -l "$OUT"

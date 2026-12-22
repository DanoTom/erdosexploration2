#!/bin/bash
# sample2.sh binary model cellsfile outdir secs [jobs] : keeps the raw output of finished cells
B=$1; M=$2; F=$3; O=$4; S=$5; J=${6:-4}; mkdir -p $O
xargs -P$J -I{} bash -c 'n={}; [ -e '$O'/$n.done ] && exit; sub=$(sed -n "${n}p" '$F'); timeout $(('$S'+20)) '$B' '$M' 1000000 '$S' '$O'/$n.out 25 0.004 0 0 "sub:$sub" > '$O'/$n.log 2>'$O'/$n.err; r=$?; tail -1 '$O'/$n.log | sed "s/^/$n /" | cut -c1-260 >> '$O'/sum.txt; if [ $r = 0 ]; then xz -f '$O'/$n.out; touch '$O'/$n.done; else rm -f '$O'/$n.out; fi'

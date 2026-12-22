#!/bin/bash
# runlift.sh binary model cellsfile outdir secs jobs : every cell without .done, files named by path
B=$1; M=$2; F=$3; O=$4; S=$5; J=${6:-4}; mkdir -p $O; export B M F O S SB=16 SBLOOK=6 SBPIV=150
cut -d: -f1 $F | shuf --random-source=<(yes) | xargs -P$J -I{} bash -c 'p={}; [ -e $O/$p.done ] && exit; sub=$(grep "^$p:" $F); timeout $((S+60)) $B $M 1000000 $S $O/$p.out 25 0.004 0 1 "sub:$sub" > $O/$p.log 2>$O/$p.err; r=$?; echo "$p $(tail -1 $O/$p.log | cut -c1-260)" >> $O/sum.txt; if [ $r = 0 ]; then xz -f $O/$p.out; touch $O/$p.done; else mv $O/$p.out $O/$p.part; fi'

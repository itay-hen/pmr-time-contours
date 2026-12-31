#!/bin/bash
# usage: production.sh [workers]; two seeds per point
cd "$(dirname "$0")"
for k in 1 2; do for N in 4 6 8 10; do for t in 0.25 0.5 0.75 1; do for c in 0 1; do
echo "$N $t $c 300000 12 $((k*1000+N*50+c*7)) data/p_N${N}_t${t}_c${c}_$k.json"; done; done; done; done |
xargs -P ${1:-6} -L 1 sh -c 'nice -n 10 ./wphase $0 $1 $2 $3 $4 $5 > $6'
echo ALL_DONE

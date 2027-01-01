#!/bin/sh
# usage: run.sh [workers]. Sums of moduli for ten spins with the contour code (--guide cuts), two seeds per contour.
cd "$(dirname "$0")"; F=../../fig6_real_time
for c in two otoc; do for s in 1 2; do echo "$c $s"; done; done | xargs -P ${1:-4} -L 1 sh -c 'nice -n 19 ../../contour/contour --pauli H10 --pobs A='$F'/A --pobs B='$F'/B --beta 1 --contour '$F'/$0.con --scan t=0.125,0.25,0.375,0.5,0.625,0.75,0.875,1 --guide cuts --sweeps 20000 --therm 2000 --bins 20 --seed $1 > t_$0_N10_$1.txt'

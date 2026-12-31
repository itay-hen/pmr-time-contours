#!/bin/bash
# additional independent seeds at L=32, used to test the statistical errors; run fig2_linear/run.py first (it writes the specs)
cd "$(dirname "$0")/.."
for G in 3.040 3.000 3.090; do n=4; [ $G = 3.040 ] && n=12; for r in $(seq 1 $n); do s=$((77000+${G/./}*100+r))
echo "../upmr/general/upmr --spec specs/L32_G$G.spec --beta 16 --flip-hb --timed --therm 500 --sweeps 5000 --bins 20 --seed $s > extra_L32/u_G${G}_$r.txt"; done; done | xargs -P ${1:-7} -I{} nice -n 19 sh -c '{}'

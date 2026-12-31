#!/bin/bash
# same seed, normal and doubled numerical resolution of the divided differences
for a in "4 1 0" "4 1 1" "8 1 0" "10 0.75 1" "10 1 1"; do for x in 1 2; do (echo "XT=$x $(XT=$x ./wphase $a 1500 15 5)") & done; wait; done

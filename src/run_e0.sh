#!/bin/bash
# independent random-start search of the logarithmic energy (s=0): lowest E_0 per N
cd "$(dirname "$0")/.."
for N in $(seq $1 $2); do
  [ -f data/e0_$N.log ] && continue
  n=20000; [ $N -gt 100 ] && n=6000
  ./sphmin enum $N 0 $n 777 data/e0_$N.bin 1e-10 > data/e0_$N.tmp && mv data/e0_$N.tmp data/e0_$N.log
done

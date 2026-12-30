#!/bin/bash
# Complete the E_1 catalogue by perturbation search (single-point moves, half of parents from the newest eighth),
# rounds of max(20000, 12*M) hops until a round adds <= 1% new minima (at most 30 rounds); then flow every minimum.
cd "$(dirname "$0")/.."
mkdir -p data/hop
for N in $(seq $1 $2); do
  if [ ! -f data/hop/e1_$N.bin ]; then
    M=$(( ($(stat -c %s data/e1_$N.bin) - 4) / (32 + 24*N) )); b=$((12*M)); [ $b -lt 20000 ] && b=20000
    ./sphmin_hop hop $N data/e1_$N.bin $b 30 0.01 42 data/hop/e1_$N.tmp 1 1 1 > data/hop/e1_$N.log && mv data/hop/e1_$N.tmp data/hop/e1_$N.bin
  fi
  [ -f data/hop/flow_$N.txt ] || { ./sphmin flow data/hop/e1_$N.bin 1e-8 1e-6 data/hop/flow_$N.tmp && mv data/hop/flow_$N.tmp data/hop/flow_$N.txt; }
  echo "$(date +%F_%T) N=$N $(tail -1 data/hop/e1_$N.log)"
done

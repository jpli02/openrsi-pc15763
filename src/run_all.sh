#!/bin/bash
# usage: run_all.sh NLO NHI CAP_SMALL CAP_LARGE   (enumerate E_1 minima, then flow each under E_0)
# Adaptive: double the number of random starts until singletons <= 1% of distinct minima or the cap.
cd "$(dirname "$0")/.."
SEED=20261229; NLO=$1; NHI=$2; CAPS=$3; CAPL=$4
for N in $(seq $NLO $NHI); do
  B=data/e1_$N.bin; L=data/e1_$N.log
  if [ ! -f data/e1_$N.done ]; then
    cap=$CAPS; [ $N -gt 100 ] && cap=$CAPL
    tot=0; add=20000; : > $L
    while :; do
      if [ $tot -eq 0 ]; then ./sphmin enum $N 1 $add $SEED $B 1e-10 >> $L
      else ./sphmin enum $N 1 $add $SEED $B.tmp 1e-10 $tot $B >> $L && mv $B.tmp $B; fi
      tot=$((tot+add)); add=$tot
      read d s <<< $(tail -1 $L | sed -E 's/.*distinct=([0-9]+) singletons=([0-9]+).*/\1 \2/')
      [ $((s*100)) -le $d ] && break
      [ $tot -ge $cap ] && break
    done
    echo "N=$N total_starts=$tot distinct=$d singletons=$s" > data/e1_$N.done
  fi
  [ -f data/flow_$N.txt ] || { ./sphmin flow $B 1e-8 1e-6 data/flow_$N.tmp && mv data/flow_$N.tmp data/flow_$N.txt; }
  echo "$(date +%F_%T) $(cat data/e1_$N.done)"
done

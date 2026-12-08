#!/bin/bash
# The harness at each relief, shape and position (6 at a time). Run from this folder.
export PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow:../analysis-exchange-cost
PY=/home/awickert/anaconda3/bin/python
{
for shape in even exponential; do
  for r in 0.05 0.1 0.2; do
    echo "$r $shape 0"
    echo "$r $shape 0.5 new"
    echo "$r $shape 1 new"
  done
done
} | xargs -P 6 -L 1 bash -c 'f=measure_r$0_$1_p$2.out; [ -s "$f" ] && grep -q "level, base level +1.00" "$f" && tail -1 "$f" | grep -q "new" && exit 0; '"$PY"' measure_relief.py "$0" "$@" > "$f" 2>&1' 

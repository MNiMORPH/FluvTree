#!/bin/bash
# Run parts_table.py for both forms and every f, in parallel, with the sources in $1,
# outputs (text and npz) in directory $2.
#   bash run_table.sh <src> <outdir>
SRC=$1; OUT=$2
mkdir -p $OUT
for form in plain scaled; do
  for f in 1 0.5 1e-3 1e-6 1e-9 1e-12 0; do
    PYTHONPATH=$SRC:. /home/awickert/anaconda3/bin/python parts_table.py $form $f $OUT/${form}_f$f.npz \
      > $OUT/parts_table_${form}_f${f}_output.txt 2>&1 &
  done
done
wait

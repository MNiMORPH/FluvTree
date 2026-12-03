#!/bin/bash
# All runs behind compare_output.txt.  Run from this directory: bash run_all.sh > run_all.log 2>&1
r() { conda run -n mascaret python run_mascaret.py "$@" 2>&1 | grep -v "^$"; }
for bed in uniform break jump; do
  for dx in 2 4 10; do r $bed 2000 $dx; done
  r $bed 2000 2 1.3            # start at 1.3 times normal depth
  r $bed 2000 2 1.0 0.4        # Courant number 0.4
  DZ_PLANIM=0.001 r $bed 2000 10   # section tabulated every 1 mm in place of 5 mm
done
for bed in uniform jump break; do for dx in 50 20 10; do r $bed 20000 $dx; done; done

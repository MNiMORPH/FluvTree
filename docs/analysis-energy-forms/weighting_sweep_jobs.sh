#!/bin/bash
# The law face (_face_rule "law") under the standard step by its weighting
# kappa (-1: the two cells above alone; 0: Fromm; 1: the mean of the two cells):
# gravel fill case under Wong and Parker and under Wilcock and Crowe (200 s
# each; read parts and failed solves at the same model year), the tributary
# with three cells stripped (1,000 yr), the sand backwater in 5-yr and 0.25-yr
# steps, the small-step run, and the gap to the base model by cell length.
# Run: bash weighting_sweep_jobs.sh  (10 at a time); with RATIO=bounded OUT=sweep_bounded for the
# bounded ratio (the scripts read RATIO from the environment)
PY=/home/awickert/anaconda3/bin/python; mkdir -p ${OUT:-sweep}
for k in -1 -0.5 0 0.25 0.5 0.75 1; do
  for law in wong_parker wilcock_crowe; do
    echo "LAW=$law PYTHONPATH=../../src timeout 400 $PY fill_gravel.py step law $k 200 > ${OUT:-sweep}/fill_${law}_k$k.txt 2>&1"
  done
  echo "KAPPA=$k PYTHONPATH=../../src:../../tests timeout 400 $PY tributary_cut_probe.py step law plain 3 200 > ${OUT:-sweep}/tributary_k$k.txt 2>&1 || echo 'did not return in 400 s' >> ${OUT:-sweep}/tributary_k$k.txt"
  for cw in breaker:120 bw025:150 bw5:240; do
    c=${cw%:*}; w=${cw#*:}
    echo "KAPPA=$k PYTHONPATH=../../src timeout 420 $PY forms_matrix.py step 1 0.5 law 0.5 $c $w > ${OUT:-sweep}/${c}_k$k.txt 2>&1 || echo 'did not return in 420 s' >> ${OUT:-sweep}/${c}_k$k.txt"
  done
  for f in 0.5 2; do
    echo "PYTHONPATH=../../src:../../tests timeout 400 $PY refine_gap.py step law $k $f > ${OUT:-sweep}/refine${f}_k$k.txt 2>&1 || echo 'kappa $k supply x $f: did not return in 400 s' >> ${OUT:-sweep}/refine${f}_k$k.txt"
  done
done | xargs -P 10 -I{} bash -c "{}"

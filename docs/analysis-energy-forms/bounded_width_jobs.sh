#!/bin/bash
# The law face with the bounded ratio for the widths alone (RATIO=bounded_width;
# hydraulic radius and slopes by plain ratios), kappa 0 and -0.5: the cases of
# weighting_sweep_jobs.sh. Run: bash bounded_width_jobs.sh
export RATIO=bounded_width; PY=/home/awickert/anaconda3/bin/python
for k in -0.5 0; do
  for law in wong_parker wilcock_crowe; do
    echo "LAW=$law PYTHONPATH=../../src timeout 400 $PY fill_gravel.py step law $k 200 > sweep_bw/fill_${law}_k$k.txt 2>&1"
  done
  echo "KAPPA=$k PYTHONPATH=../../src:../../tests timeout 400 $PY tributary_cut_probe.py step law plain 3 200 > sweep_bw/tributary_k$k.txt 2>&1 || echo 'did not return in 400 s' >> sweep_bw/tributary_k$k.txt"
  for cw in breaker:120 bw025:150 bw5:240; do
    c=${cw%:*}; w=${cw#*:}
    echo "KAPPA=$k PYTHONPATH=../../src timeout 420 $PY forms_matrix.py step 1 0.5 law 0.5 $c $w > sweep_bw/${c}_k$k.txt 2>&1 || echo 'did not return in 420 s' >> sweep_bw/${c}_k$k.txt"
  done
  for f in 0.5 2; do
    echo "PYTHONPATH=../../src:../../tests timeout 400 $PY refine_gap.py step law $k $f > sweep_bw/refine${f}_k$k.txt 2>&1 || echo 'kappa $k supply x $f: did not return in 400 s' >> sweep_bw/refine${f}_k$k.txt"
  done
done | xargs -P 16 -I{} bash -c "{}"

#!/bin/bash
# The face with the shape of the transport law (_face_rule "law": width,
# hydraulic radius and slope carried to the face from three cells, the law
# applied there), under the standard step.
# Batch 1: the six cases (match_gravel is Meyer-Peter and Mueller as Wong and
#   Parker, the base model's law) and the tributary with three cells stripped.
# Batch 2, the gravel fill case, 240 s each, 14 runs side by side: the law face
#   by transport law, with the linear three-cell face (negative trial loads
#   refused), the logarithmic one and the default (centered, face sections).
# Run: bash lawface_jobs.sh
PY=/home/awickert/anaconda3/bin/python
{
for cw in match_gravel:240 match_sand2:240 match_sand05:240 breaker:120 bw025:150 bw5:240; do
  c=${cw%:*}; w=${cw#*:}
  for k in -1 0; do
    echo "KAPPA=$k PYTHONPATH=../../src timeout 420 $PY forms_matrix.py step 1 0.5 law 0.5 $c $w > runs/law_${c}_k$k.txt 2>&1 || echo 'law kappa $k | $c: did not return in 420 s' >> runs/law_${c}_k$k.txt"
  done
done
for k in -1 0; do
  echo "KAPPA=$k PYTHONPATH=../../src:../../tests timeout 400 $PY tributary_cut_probe.py step law plain 3 200 > runs/law_tributary_k$k.txt 2>&1 || echo 'did not return in 400 s' >> runs/law_tributary_k$k.txt"
done
} | xargs -P 16 -I{} bash -c "{}"
cat runs/law_*.txt > lawface_output.txt
{
for k in -1 0; do
  for law in wong_parker wilcock_crowe wong_parker_tapered; do
    echo "LAW=$law PYTHONPATH=../../src timeout 420 $PY fill_gravel.py step law $k 240 > fill3_law_${law}_k$k.txt 2>&1"
  done
  for law in wong_parker wilcock_crowe; do
    echo "LAW=$law PYTHONPATH=../../src timeout 420 $PY fill_gravel.py step upwind2 $k 240 > fill3_linear_${law}_k$k.txt 2>&1"
  done
  echo "LOGFACE=1 LAW=wilcock_crowe PYTHONPATH=../../src timeout 420 $PY fill_gravel.py step upwind2 $k 240 > fill3_log_wilcock_crowe_k$k.txt 2>&1"
done
for law in wong_parker wilcock_crowe; do
  echo "LAW=$law PYTHONPATH=../../src timeout 420 $PY fill_gravel.py centered section -1 240 > fill3_default_${law}.txt 2>&1"
done
} | xargs -P 16 -I{} bash -c "{}"

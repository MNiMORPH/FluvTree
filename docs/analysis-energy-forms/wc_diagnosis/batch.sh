#!/bin/bash
# Runs a list of "law kappa variant years" lines (file $1), four at a time; writes $1.done at the end.
cd "$(dirname "$0")"
one(){ LAW=$1 KAPPA=$2 timeout 1500 /home/awickert/anaconda3/bin/python run_years.py "$3" $4 > "years$4_$1_k$2_$(echo $3 | tr ":+" "-_").txt" 2>&1; }
export -f one
rm -f "$1.done"
xargs -P 4 -I{} bash -c 'one {}' < "$1"
touch "$1.done"

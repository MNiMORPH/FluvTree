#!/bin/bash
# Every case of mobile_confluence.py, eight at a time; one output file per case in runs/.
cd "$(dirname "$0")/../.."
xargs -P 8 -L 1 bash -c 'PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-mobile-confluence-held/mobile_confluence.py "$0" "$1" "$2" "$3" > "docs/analysis-mobile-confluence-held/runs/${0/:/x}_${1}_${2}_${3}.txt" 2>&1' < docs/analysis-mobile-confluence-held/combos.txt

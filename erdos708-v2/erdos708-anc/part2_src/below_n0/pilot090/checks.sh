#!/bin/bash
cd "$(dirname "$0")"
python3 validate.py match w60.tsv 100 10 2026 > chk_match.txt 2>&1
python3 validate.py gs gssamp.tsv 1 > chk_gs.txt 2>&1
python3 ref.py -f refsampA.tsv > chk_refA.txt 2>&1
python3 ref.py -f refsampB.tsv > chk_refB.txt 2>&1
echo done > chk_done.txt

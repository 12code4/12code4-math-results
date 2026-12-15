#!/bin/bash
# args: file with lines "n [theta] ((a,0,0),(b,c,0),(d,e,f))"
while read -r line; do
  L=$(echo "$line" | python3 -c "import sys,re; s=sys.stdin.read(); B=eval(s[s.index('(('):]); print(B[0][0],B[1][0],B[1][1],B[2][0],B[2][1],B[2][2])")
  tag=$(echo $L | tr ' ' '_')
  [ -f plans/$tag.txt ] && continue
  echo -n "$tag: "
  timeout 900 python3 ../math-lab/problems/ice-4d/check/progB/plan.py 3 $L --out plans/$tag.txt --iters 8000 --seeds 2 --budget-gb 4 2>&1 | tail -1
done

#!/bin/bash
# undamped power iteration with program B's kernel, then certify (program A FE_UPWARD + program B exact)
for t in "$@"; do
  rm -f vecs/$t.bin
  DAMP=0 python3 piter.py $t 7 2 > logs/$t.piter.log 2>&1
  python3 -c "import runplan2; runplan2.plan_to_graph('plans/$t.txt','plans/$t.g2')"
  python3 cert.py $t > logs/$t.cert.log 2>&1
  echo "$t $(tail -1 logs/$t.piter.log | grep -o 'W<=[0-9.]*') CERT $(grep -o 'up10 [0-9.]*' logs/$t.cert.log) A: $(grep -o 'W <= [0-9.]*' logs/$t.cert.log)" >> run_q3.log
done

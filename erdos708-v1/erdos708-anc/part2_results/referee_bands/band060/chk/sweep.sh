#!/bin/bash
# pass sweeps: every n from n0 to 1000, then every 50th n to 5000
cd "$(dirname "$0")"
row=$1; shift
for a in "$@"; do set -- $a; c=$1; n0=$2
  nice -19 python3 cert.py $row $c $n0 1000
  nice -19 python3 cert.py $row $c 1050 5000 50
done

#!/bin/bash
for b in 2 1; do
  TWIST=$b ./ice_tw 4 6 12 3 /mnt/project-files/ice-z3/tw46/v_b${b}_p12.bin > tw46_b$b.out 2> tw46_b$b.err
  echo "b=$b $(grep -E '^it 2|W_le' tw46_b$b.err tw46_b$b.out | tr '\n' ' ') $(date -u +%H:%M)"
done

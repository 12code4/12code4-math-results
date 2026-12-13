#!/bin/bash
# k=20 cert, then k=22, k=24: threshold + certificate
set -e
python3 make_cert.py 20 45740
python3 thresh2.py 22 0.6982 0.6990
P22=$(ls ../results/h_k22_p*.npy | sed 's/.*_p\(.*\)\.npy/\1/')
A22=$(python3 -c "print(int($P22*65536)-3)")
python3 make_cert.py 22 $A22
python3 thresh2.py 24 0.6987 0.6995
P24=$(ls ../results/h_k24_p*.npy | sed 's/.*_p\(.*\)\.npy/\1/')
A24=$(python3 -c "print(int($P24*65536)-3)")
python3 make_cert.py 24 $A24

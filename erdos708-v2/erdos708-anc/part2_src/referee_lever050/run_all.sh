#!/bin/bash
# Referee of Entry 284: all runs, one process at a time, nice 19, each under 30 min (timeout 1700 s).
cd /path/to/erdos-708/src/hall_dec3/referee_lever050
R=/path/to/erdos-708/results/hall_dec3/referee_lever050
T="timeout 1700 nice -n 19 python3 -B"
$T thr_ref.py m4 400 500 > $R/m4_400_500.txt 2>&1
$T thr_ref.py m4 501 596 > $R/m4_501_596.txt 2>&1
$T thr_ref.py full 415,416,420,425,430,435,440,445,450,455,460,465,470,471,472,473,475,480 > $R/full_a.txt 2>&1
$T thr_ref.py full 484,485,486,487,490,493,494,495,496,497,500,510,520,540,560,580,595,596 > $R/full_b.txt 2>&1
{
$T thr_ref.py ctrl 415 94413 1
$T thr_ref.py ctrl 415 94612 1
$T thr_ref.py ctrl 430 99385 1
$T thr_ref.py ctrl 440 102436 1
$T thr_ref.py ctrl 460 108692 1
$T thr_ref.py ctrl 472 112761 1
$T thr_ref.py ctrl 480 116543 1
$T thr_ref.py ctrl 490 120909 3
$T thr_ref.py ctrl 494 122253 3
$T thr_ref.py ctrl 495 122513 3
$T thr_ref.py ctrl 414 94267 1
$T thr_ref.py ctrl 414 94267 3
$T thr_ref.py ctrl 400 87999 1
$T thr_ref.py ctrl 400 87999 3
} > $R/controls.txt 2>&1
echo DONE >> $R/controls.txt

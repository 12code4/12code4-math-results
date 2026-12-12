# Program E: referee 4 evaluator (2026-12-05)

Written by the fourth referee from the definition, without reading src/, check/, check3/, check4/. `rtw.c`: exact 128-bit row sweep of T_{m,k} w; `run45.py` scales program A's frozen 4×5 vectors (check4/vectors45) exactly and evaluates all blocks; `brute.py`, `small.py`, `dp.py`: validation against brute force on 2×2, 2×3, 3×2, 3×3, 4×2, 2×4 layers. Result: block p = 10 max exactly 181880333365109308129383/1408339267741012, blocks 0..9 identical to check4/out45. Report: notes/referee-4.md.

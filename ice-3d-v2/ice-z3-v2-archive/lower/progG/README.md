# Program G (lead): generic layer transfer matrix sweep

Build: `gcc -O2 -frounding-math -fno-fast-math -o gen_tm gen_tm.c -lm`
(`-frounding-math` keeps GCC from folding arithmetic across the FE_UPWARD / FE_DOWNWARD switches.)
`CERT=1 ./gen_tm ...` prints LOWER_HEX / UPPER_HEX; `final_check.py` turns the hex doubles in `cert/` into the M = 10 bound.
G certified only the M = 10 variant (W >= 2.5206840295); the M = 12 bound comes from programs H and R.

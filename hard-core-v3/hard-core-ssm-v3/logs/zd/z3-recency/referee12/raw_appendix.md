```
== k10.log
K=10 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 2140
transitions (distinct (state,target) pairs, incl. the root's 1) = 8009 ; sum of multiplicities = 8261
non-root states by out-degree 0..5: 0 22 153 482 929 553 ; root degree 6
max stored length = 9 ; build time 0.0 s
a_n (n=1..10): 6 30 150 702 3222 14358 64062 282222 1248774 5502726
equivariance self-test: 12834 (state,step) pairs OK
brute force (full history, strict kills) OK up to n=12: every walk of T^rho and each of its T^rho-children accepted by the unlumped step function and present in the lumped automaton
c_n (n=0..12): 1 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 102704070
extra accepted steps from T^rho nodes that are not T^rho children, by child length: 0 0 0 0 0 48 576 7416 58392 321288 2032128
total time 32.4 s
== k12.log
K=12 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 25866
transitions (distinct (state,target) pairs, incl. the root's 1) = 96772 ; sum of multiplicities = 97761
non-root states by out-degree 0..5: 30 451 2190 6125 10796 6273 ; root degree 6
max stored length = 11 ; build time 0.0 s
a_n (n=1..12): 6 30 150 702 3222 14358 64014 281502 1239246 5416350 23736246 103747806
equivariance self-test: 155190 (state,step) pairs OK
brute force (full history, strict kills) OK up to n=13: every walk of T^rho and each of its T^rho-children accepted by the unlumped step function and present in the lumped automaton
c_n (n=0..13): 1 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 102704070 446657262
extra accepted steps from T^rho nodes that are not T^rho children, by child length: 0 0 0 0 0 0 48 576 5856 81240 655632 3624240
total time 164.1 s
== k14.log
K=14 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 334017
transitions (distinct (state,target) pairs, incl. the root's 1) = 1243182 ; sum of multiplicities = 1247385
non-root states by out-degree 0..5: 685 7274 30963 80797 135697 78600 ; root degree 6
max stored length = 13 ; build time 0.4 s
a_n (n=1..14): 6 30 150 702 3222 14358 64014 281454 1238526 5408382 23632158 102799182 447965214 1948627854
equivariance self-test: 1002048 (state,step) pairs OK
total time 0.7 s
== k16.log
K=16 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 4520222
transitions (distinct (state,target) pairs, incl. the root's 1) = 16741091 ; sum of multiplicities = 16759811
non-root states by out-degree 0..5: 12037 111086 440500 1104262 1806747 1045589 ; root degree 6
max stored length = 15 ; build time 7.6 s
a_n (n=1..16): 6 30 150 702 3222 14358 64014 281454 1238478 5407662 23624190 102712806 446756742 1937332902 8411665398 36476227254
equivariance self-test: 1179192 (state,step) pairs OK
dumped to a16.bin
total time 8.4 s
== k18.log
K=18 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 63450713
transitions (distinct (state,target) pairs, incl. the root's 1) = 234160709 ; sum of multiplicities = 234246979
non-root states by out-degree 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
max stored length = 17 ; build time 141.4 s
a_n (n=1..18): 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623470 102704838 446665998 1936302366 8396340414 36330403398 157345465614 680814449166
equivariance self-test: 1197186 (state,step) pairs OK
dumped to a18.bin
total time 150.2 s
== wc18_15_16.log
n=63450713 (incl. root) K=18  P1..P5 = 217846607611 244140028823 251692560454 253950311747 254202803822
non-root degree counts 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
iter 25: ratio over states with x>1e-280: min 0.999370513917 max 0.999413037305
iter 50: ratio over states with x>1e-280: min 0.999386669085 max 0.999386669301
iter 57: ratio over states with x>1e-280: min 0.999386669261 max 0.999386669269
float vector: max 1, min positive 1.820e-04, exact zeros 211699 ; float rho in [0.999386669261, 0.999386669269] restricted to positive support (lower bound valid, upper bound only if no zeros matter)
fix-up sweep 1: raised 0 entries
EXACT CHECK: states checked 63450712 (all non-root: yes), degree-0 states among them 196244, x<=0 entries 0, violations 0
x range: min 1 max 1152921504606846976 ; max ratio P_deg (Mx)_s / (2^40 x_s) = 0.999386669266 ; theta = 1-2^-20 = 0.999999046326
RESULT: CERTIFICATE VERIFIED (exact integer arithmetic)
== wc18_939.log
n=63450713 (incl. root) K=18  P1..P5 = 218070616337 244401442449 251966523702 254229208569 254483546545
non-root degree counts 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
iter 25: ratio over states with x>1e-280: min 1.000470790585 max 1.000513361401
iter 50: ratio over states with x>1e-280: min 1.000486963592 max 1.000486963808
iter 57: ratio over states with x>1e-280: min 1.000486963768 max 1.000486963776
float vector: max 1, min positive 1.819e-04, exact zeros 211699 ; float rho in [1.000486963768, 1.000486963776] restricted to positive support (lower bound valid, upper bound only if no zeros matter)
lowering sweep 1: lowered 0 entries
EXACT LOWER CHECK: y >= 0 with 63239013 positive entries, violations of P_deg (My)_s >= 2^40 y_s: 0, min ratio on support 1.000486963768
RESULT: FAILS -- exact proof that rho(diag(P/2^40) M') >= 1, no certificate exists for these P on this automaton
== psi_15_16.log
lambda=15/16 q=179/100  a=2.265822784810 p=1.132911392405  starts per d: 4000
d=1: local maxima reached (double value, #starts, support size, point):
    0.198130316822274  x 4000  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=1: max found = 0.198130316822273914184989 ; 2^40*max = 217846587161.03298708 ; P_d = 217846607611 ; margin P_d/2^40 - max = 1.8599137e-8 (relative 9.38732e-8) ; OK
d=2: local maxima reached (double value, #starts, support size, point):
    0.222039591636584  x 3165  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  835  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=2: max found = 0.2220395916365838670923711 ; 2^40*max = 244135112831.05864354 ; P_d = 244140028823 ; margin P_d/2^40 - max = 4.4710686e-6 (relative 2.01364e-5) ; OK
d=3: local maxima reached (double value, #starts, support size, point):
    0.228908431007996  x 2338  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x 1265  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  397  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=3: max found = 0.2289084310079955730646916 ; 2^40*max = 251687481589.25140501 ; P_d = 251692560454 ; margin P_d/2^40 - max = 4.6192006e-6 (relative 2.01793e-5) ; OK
d=4: local maxima reached (double value, #starts, support size, point):
    0.230961792473722  x 1463  k=4  mp value 0.2309617924737222293976911  t=['0.245765098186', '0.245765098186', '0.245765098186', '0.245765098186']
    0.228908431007996  x 1676  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x  678  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  183  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=4: max found = 0.2309617924737222293976911 ; 2^40*max = 253945176396.84503415 ; P_d = 253950311747 ; margin P_d/2^40 - max = 4.6705738e-6 (relative 2.02223e-5) ; OK
d=5: local maxima reached (double value, #starts, support size, point):
    0.231191418072764  x  701  k=5  mp value 0.2311914180727635783822619  t=['0.205859321416', '0.205859321416', '0.205859321416', '0.205859321416', '0.205859321416']
    0.230961792473722  x 1707  k=4  mp value 0.2309617924737222293976911  t=['0.245765098186', '0.245765098186', '0.245765098186', '0.245765098186']
    0.228908431007996  x 1128  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x  379  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x   85  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=5: max found = 0.2311914180727635783822619 ; 2^40*max = 254197652413.02602688 ; P_d = 254202803822 ; margin P_d/2^40 - max = 4.6851792e-6 (relative 2.02654e-5) ; OK
diagonal values xi_q(k) = k^(q-1) sup_t (t G(lam (1-t)^k))^(q/2), 1-D maximisation (cross-check only):
    k=1: xi = 0.198130316822273914184989 at t = 0.581929503245327
    k=2: xi = 0.2220395916365838670923711 at t = 0.400623216248107
    k=3: xi = 0.2289084310079955730646916 at t = 0.30475873909251
    k=4: xi = 0.2309617924737222293976911 at t = 0.245765098186331
    k=5: xi = 0.2311914180727635783822619 at t = 0.205859321415844
== bb_j1.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=1: PROVED sup Psi^(1) <= P_2/2^40 = 244140028823/2^40 ; boxes examined 1544313, deepest level 17, smallest log-slack of an accepted box 5.2254e-10, 117 s
done
== bb_j2.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=2: PROVED sup Psi^(2) <= P_3/2^40 = 251692560454/2^40 ; boxes examined 2326129, deepest level 18, smallest log-slack of an accepted box 1.3277e-11, 149 s
done
== bb_j3.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=3: PROVED sup Psi^(3) <= P_4/2^40 = 253950311747/2^40 ; boxes examined 3435449, deepest level 18, smallest log-slack of an accepted box 3.2142e-13, 236 s
done
== bb_j4.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=4: PROVED sup Psi^(4) <= P_5/2^40 = 254202803822/2^40 ; boxes examined 4548713, deepest level 18, smallest log-slack of an accepted box 6.1744e-11, 313 s
done
== psi_939.log
  d=1: max found = 0.1983340515559653574384392 ; 2^40*max = 218070595869.70857572 ; P_d = 218070616337 ; margin P_d/2^40 - max = 1.8614893e-8 (relative 9.38563e-8) ; OK
  d=2: max found = 0.2222773411617495489945866 ; 2^40*max = 244396521198.47653352 ; P_d = 244401442449 ; margin P_d/2^40 - max = 4.4758513e-6 (relative 2.01363e-5) ; OK
  d=3: max found = 0.2291575941110123508845265 ; 2^40*max = 251961439318.23110157 ; P_d = 251966523702 ; margin P_d/2^40 - max = 4.6242201e-6 (relative 2.01792e-5) ; OK
  d=4: max found = 0.2312154425375447711377967 ; 2^40*max = 254224067591.40404331 ; P_d = 254229208569 ; margin P_d/2^40 - max = 4.6756919e-6 (relative 2.02222e-5) ; OK
  d=5: max found = 0.2314467469319256594728557 ; 2^40*max = 254478389462.58151571 ; P_d = 254483546545 ; margin P_d/2^40 - max = 4.6903391e-6 (relative 2.02653e-5) ; OK
```

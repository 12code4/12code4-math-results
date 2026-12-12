import sys; sys.path.insert(0, sys.argv[1]); import hdp
for A, x in [((77,91,143), 5934), ((10,12,15,20), 50), ((6,9,10,12,15), 54), ((13,77,91,143), 5934), ((13,26,77,91,143), 5934)]:
    print(A, "window", x+1, "..", x+max(A), "h =", hdp.h_window(list(A), x)[0])

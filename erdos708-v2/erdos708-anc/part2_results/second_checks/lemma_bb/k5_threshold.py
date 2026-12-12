"""K5''' threshold at c = 1/2: least n0 with 109*M >= 25*(2n-1)*(n+33) for M = ceil(n^2/2) and every n >= n0
(the condition is increasing in M; checked exactly for n <= 20000, and 4.5n^2-1625n+825 >= 0 past its vertex beyond)."""
last = None
for n in range(1, 20001):
    M = (n * n + 1) // 2
    if 109 * M < 25 * (2 * n - 1) * (n + 33):
        last = n
print("last failure n =", last, "-> K5''' condition holds for every n >=", last + 1, "(n <= 20000 exact; quadratic 9n^2-3250n+1650 >= 0 for n >= 361 since its larger root is", (3250 + (3250**2 - 4*9*1650)**0.5) / 18, ")")

"""Table 4 of the paper from two_loops.csv, three_loops.csv and the limit d_1 of stationary_mesh.py.

1. Slope in 1/n of n A_n + T_2(n), boards of side n_0 to 107. Least squares with the constant term fixed at 0.40550038,
   the numerical value of c_err in the paper on the 1/n correction, a coefficient of n^-2 for each class of n mod 6, and
   a common term in n^-3. The second column adds a common term in n^-4.
2. Limit of T_3(n), boards of side n_0 to 60. By Corollary D.3 there is no term of order 1/n. Least squares with a
   constant and a coefficient of n^-2 that depends on the parity of n, on whether 3 divides n and on whether n = 2 mod 4.
   These functions are an empirical choice. The second column adds a common term in n^-3. Table 4 gives the midpoint of
   the range of these 38 values and half its length, and c_2 = d_1 + limit.
3. For comparison, the same limit when the class terms are allowed in 1/n instead, with a common term in n^-2. The
   corollary excludes them, and this fit is less stable.

These are numerical estimates without error bounds. They are not used in any proof. No value of Q(n) is used."""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C_ERR, D_1 = 0.40550038, -0.761450


def read(name, columns):
    table = {}
    for line in open(HERE/name):
        a = line.split(",")
        if a[0].isdigit():
            table[int(a[0])] = sum(float(a[k]) for k in columns)
    return table


def fit(columns, y):
    """First coefficient of the least-squares fit and its standard error."""
    X = np.array(columns).T
    scale = np.abs(X).max(0)
    c, _, rank, _ = np.linalg.lstsq(X/scale, y, rcond=None)
    assert rank == X.shape[1]
    r = X @ (c/scale) - y
    s2 = r @ r/(len(y) - rank)
    error = np.sqrt(s2*np.diag(np.linalg.inv((X/scale).T @ (X/scale))))/scale
    return c[0]/scale[0], error[0]


def window(table, start):
    k = np.array([n for n in sorted(table) if n >= start])
    return k, k.astype(float), np.array([table[n] for n in k])


two, three = read("two_loops.csv", (2, 3)), read("three_loops.csv", (1,))
print("1. Slope in 1/n of n A_n + T_2(n)")
print("   boards            without n^-4   with n^-4")
slopes = []
for start in (24, 30, 36, 40, 48, 60):
    k, n, y = window(two, start)
    base = [1/n] + [(k % 6 == r)/n**2 for r in range(6)] + [n**-3]
    pair = fit(base, y - C_ERR)[0], fit(base + [n**-4], y - C_ERR)[0]
    slopes += pair
    print("   n >= %d (%d)      %.4f        %.4f" % (start, len(k), *pair))
print("   range: %.4f to %.4f" % (min(slopes), max(slopes)))

print("2. Limit of T_3(n), without terms of order 1/n        3. with terms of order 1/n")
print("   boards            without n^-3        with n^-3")
used, other = [], []
for start in range(12, 31):
    k, n, y = window(three, start)
    classes = [n**0, (-1.0)**k, (k % 3 == 0)*1.0, (k % 4 == 2)*1.0]
    a = fit([n**0] + [c/n**2 for c in classes], y)
    b = fit([n**0] + [c/n**2 for c in classes] + [n**-3], y)
    c = fit([n**0] + [c/n for c in classes] + [n**-2], y)
    used += [a[0], b[0]]
    other.append(c[0])
    print("   n >= %d (%d)   %.4f +- %.4f   %.4f +- %.4f      %.4f +- %.4f" % (start, len(k), *a, *b, *c))
print("   ranges: %.4f to %.4f, and %.4f to %.4f" % (min(used), max(used), min(other), max(other)))
limit, half = (min(used) + max(used))/2, (max(used) - min(used))/2
print("Limit of T_3(n): %.4f +- %.4f   (midpoint and half length of the range of the %d fits without 1/n)"
      % (limit, half, len(used)))
print("c_2 = d_1 + limit: %.4f +- %.4f   (from %.4f to %.4f)" % (D_1 + limit, half, D_1 + min(used), D_1 + max(used)))

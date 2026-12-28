# Numerical estimates of Table 4

These programs produce the numbers of Table 4. They are estimates without error bounds, and no proof uses them. No value of
Q(n) enters the computation. Python 3 with NumPy is enough, and a C compiler for the sums of cost two.

| File | Contents |
|---|---|
| `board.py` | The balanced Poisson masses, the field d_n and the stationary coefficients d_0(n), d_1(n) of Appendix E |
| `stationary_mesh.py`, `stationary_mesh_output.txt` | d_1 = −0.761450: d_1(n) on boards of side 24 to 384 with Richardson extrapolation |
| `stationary_term.py` | log Q_pred(n) from formula (2), and the stationary term A_n |
| `enumerate_cost_one.py` | All the connected diagrams of cost one of Appendix A, with exact weights |
| `cost_one_diagrams.json` | Its output: 2158 diagrams in 474 resolved forms |
| `cost_one.py` | T_2(n) = n B_1(G_n), evaluated from that list |
| `two_loops.csv` | d_0(n), n A_n and T_2(n) for 24 ≤ n ≤ 107 |
| `three_loops.py`, `three_loops/` | T_3(n) = n² B_2(G_n): two C programs with their lists of diagrams, and the program that runs them |
| `three_loops.csv` | T_3(n) for 7 ≤ n ≤ 48 and for the even n from 50 to 60 |
| `fit.py`, `fit_output.txt` | The slope of n A_n + T_2(n) and the limit of T_3(n) |
| `check_output.txt` | Some values recomputed with these programs and compared with the two tables |

```sh
python3 fit.py                            # last rows of Table 4, less than one second
python3 stationary_mesh.py                # d_1, about ten seconds
python3 stationary_term.py 24 60 107      # log Q_pred(n) and n A_n
python3 enumerate_cost_one.py             # the list of diagrams of cost one, about 20 seconds
python3 cost_one.py --check 24 25 36 60   # recomputes some sums and compares them with two_loops.csv

gcc -O3 -march=native -fopenmp three_loops/three_loops.c -o three_loops/three_loops -lm
gcc -O2 -fopenmp three_loops/split_diagrams.c -o three_loops/split_diagrams -lm
python3 three_loops.py 8 11 12 16         # recomputes some sums and compares them with three_loops.csv
```

The time of `cost_one.py` grows like n⁴. The time of `three_loops.py` grows faster, from ten seconds at n = 12 to a few
minutes at n = 24 with two threads. The largest boards were computed with 24 threads.

## The sums of cost two

The two C programs organize the contractions by loops instead of by cost. The file `three_loops.py` explains how their
results are combined. The first one reads `classes.txt`, with 130 classes of diagrams. In that file `vacio` means without a
mark, `un_punto` means with a mark, and the number after L is the number of loops. The second one reads the three files
`split_*.txt`, in which the identities between lines have already been solved. These lists were produced by a separate
program. They have been compared by computer with the rules of Appendix A, but there is no proof that every contraction
appears exactly once.

## The fits

The slope is fitted with the constant term fixed at 0.40550038, the numerical value of c_err given in the paper on the 1/n
correction. With the smallest side from 24 to 60, with and without a term in n⁻⁴, the slope lies between −0.7662 and −0.7601.
The table gives −0.762 ± 0.004.

By Corollary D.3, T_3(n) differs from its limit by o(1/n), so the fit has no terms of order 1/n. The other functions are an
empirical choice. The limit is the constant term of a fit with the functions 1, 1/n², (−1)ⁿ/n², 1/n² if 3 divides n, and 1/n²
if n = 2 mod 4, with and without 1/n³. With the smallest side from 12 to 30 there are 38 fits, and their constant terms lie
between −0.1401 and −0.1345. The table gives the midpoint and half the length of this range, −0.1373 ± 0.0028. Adding d_1
gives c_2 = −0.8987 ± 0.0028, that is, values between −0.9015 and −0.8959, which all round to −0.90. The error describes the
spread of the fits and is not a bound.

For comparison, `fit.py` also allows the same class terms in 1/n. That fit is less stable: for the same sides its constant
term lies between −0.1458 and −0.1268.

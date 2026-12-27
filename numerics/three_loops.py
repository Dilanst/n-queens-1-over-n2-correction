"""The finite sums of cost two, T_3(n) = n^2 B_2(G_n), with the two C programs of the directory three_loops.

The first program adds the two columns of the pairing table (6) before summing. It gives, without a mark, the sums V2
(two loops) and V3 (three loops), and with a mark X1 and X2. These sums contain terms of cost one and miss some terms of
cost two. The second program computes what has to be removed (A, and A1 with a mark) and added (B, B1 with a mark, and
Xc, which completes the marked sum of cost one). With the logarithm of the mean of the mark, as in (8),

    T_3(n) = n^2 (V3 + X2 - A - A1 + B + B1 - (X1 + Xc)^2/2).

The lists in the directory three_loops were produced by a separate program and have been compared with the rules of
Appendix A by computer. That comparison is not a proof. No value of Q(n) is used.

Compile first:   gcc -O3 -march=native -fopenmp three_loops/three_loops.c -o three_loops/three_loops -lm
                 gcc -O2 -fopenmp three_loops/split_diagrams.c -o three_loops/split_diagrams -lm
Usage:           python3 three_loops.py n [n ...]      prints n, T_3(n) and the difference from three_loops.csv"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from board import Board

HERE = Path(__file__).resolve().parent
CODE = HERE/"three_loops"


def orbits(n):
    """One cell of each orbit of the eight symmetries of the square, and the sizes of the orbits."""
    m, seen, first, size = n - 1, set(), [], []
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            orbit = {(i, j), (j, m - i), (m - i, m - j), (m - j, i), (j, i), (m - j, m - i), (i, m - j), (m - i, j)}
            seen |= orbit
            first.append(i*n + j)
            size.append(len(orbit))
    return first, size


def write_board(b, path):
    """Masses, lines of each cell, G^+ = I - d_n, vector of the mark, and orbits, in the format of the C programs."""
    n, K = b.n, b.size
    mark = np.zeros(K)
    mark[:2*n] = 1/(2*n)
    first, size = orbits(n)
    with open(path, "wb") as f:
        f.write(b"MT3\0")
        np.array([1, n*n, 4, K, n, 1], "<i4").tofile(f)
        b.x.ravel().astype("<f8").tofile(f)
        b.lines.reshape(4, -1).T.astype("<i4").tofile(f)
        (np.eye(K) - b.field).astype("<f8").tofile(f)
        mark.astype("<f8").tofile(f)
        np.array([len(first)], "<i4").tofile(f)
        np.array(first, "<i4").tofile(f)
        np.array(size, "<f8").tofile(f)


def three_loop_sum(n):
    with tempfile.TemporaryDirectory() as d:
        board, one, two = Path(d)/"board.bin", Path(d)/"one.json", Path(d)/"two.json"
        write_board(Board(n), board)
        subprocess.run([CODE/"three_loops", board, CODE/"classes.txt", one], check=True, capture_output=True)
        subprocess.run([CODE/"split_diagrams", board, CODE, two], check=True, capture_output=True)
        a, b = json.loads(one.read_text()), json.loads(two.read_text())
    mark = a["X1"] + b["Xc"]
    return n*n*(a["V3"] + a["X2"] - b["A"] - b["A1"] + b["B"] + b["B1"] - mark**2/2)


if __name__ == "__main__":
    known = {}
    for line in open(HERE/"three_loops.csv"):
        a = line.split(",")
        if a[0].isdigit():
            known[int(a[0])] = float(a[1])
    for n in map(int, sys.argv[1:]):
        t = three_loop_sum(n)
        text = "%4d  %.12f" % (n, t)
        if n in known:
            text += "   difference %.0e" % abs(t - known[n])
        print(text, flush=True)

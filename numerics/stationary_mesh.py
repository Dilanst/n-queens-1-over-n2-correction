"""The limit d_1 of the stationary coefficient d_1(n), by Richardson extrapolation in the size of the mesh.

d_1(n) is computed on boards of side 24, 48, 96, 192 and 384 from the two responses of Appendix E (the module board.py
solves the linearized equations). Its error on this sequence is assumed to start with n^-2, so the combination
(4 d_1(2n) - d_1(n))/3 removes the first term. Numerical estimate without error bounds.

Usage: python3 stationary_mesh.py      (about ten seconds; the output is in stationary_mesh_output.txt)"""
from board import Board

if __name__ == "__main__":
    last, step = None, None
    print("   n   d_1(n)            (4 d_1(n) - d_1(n/2))/3")
    for n in (24, 48, 96, 192, 384):
        d = Board(n).stationary(2)[1]
        text = "%4d  %.12f" % (n, d)
        if last is not None:
            step = (4*d - last)/3
            text += "   %.12f" % step
        print(text, flush=True)
        last = d

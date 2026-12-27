"""The predictor and the stationary term A_n on the board of side n, from their definitions.

log Q_pred(n) is formula (3) of the paper, evaluated at the maximizer of the Bethe entropy (the Bethe point). The
one-loop value log Q_1L and A_n = log Q_1L - (3/2) sum_e P_e^2 - log Q_pred(n) are those of Appendix E, with the
Poisson masses P_e of board.py. Newton's method starts at the Poisson point. Floating-point arithmetic without error
bounds. No value of Q(n) is used.

Usage: python3 stationary_term.py n [n ...]      prints n, log Q_pred(n) and n A_n"""
import sys

import numpy as np

from board import Board


def bethe_masses(b, z):
    """The solution pi of pi (1 - pi)^3 = exp(z_R + z_C + z_D + z_A) that lies below 1/4."""
    v = np.exp(b.read(z))
    p = v.copy()
    for _ in range(80):
        step = (p*(1 - p)**3 - v)/((1 - p)**2*(1 - 4*p))
        p = p - step
        if np.abs(step).max() <= 1e-16*np.abs(p).max():
            break
    return p


def bethe_point(b):
    """Masses pi and vacancies h of the maximizer of the Bethe entropy, with unit rows and columns."""
    z = b.z.copy()
    for _ in range(100):
        p, h = bethe_masses(b, z), np.exp(z)*b.oblique
        f = b.margins(p) + h - 1
        step = np.linalg.solve(b.gram(p*(1 - p)/(1 - 4*p), h) + b.E, f)
        z = z - step
        if np.abs(step).max() < 1e-14:
            break
    p = bethe_masses(b, z)
    return p, 1 - b.margins(p)


def log_predictor(b):
    p, h = bethe_point(b)
    h = h[2*b.n:]
    entropy = np.sum(-p*np.log(p) + 3*(1 - p)*np.log1p(-p)) - np.sum(h*np.log(h))
    local = -0.5*np.sum(np.log1p(-4*p) - 4*np.log1p(-p))
    full = np.concatenate([np.zeros(2*b.n), h])
    _, det = np.linalg.slogdet(b.gram(p*(1 - p)/(1 - 4*p), full) + b.E)
    return entropy + local - 0.5*det + 0.5*np.log(4*np.pi*b.n)


def stationary_term(b):
    """log Q_pred(n) and A_n."""
    x, u = b.x, b.u[2*b.n:]
    _, det = np.linalg.slogdet(b.G + b.E)
    one_loop = -np.sum(x*np.log(x)) - 3*b.n - np.sum(u*np.log(u)) - 0.5*det + 0.5*np.log(4*np.pi*b.n)
    predictor = log_predictor(b)
    return predictor, one_loop - 1.5*np.sum(x**2) - predictor


if __name__ == "__main__":
    for n in map(int, sys.argv[1:]):
        predictor, term = stationary_term(Board(n))
        print("%4d  %.12f  %.12f" % (n, predictor, n*term), flush=True)

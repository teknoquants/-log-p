#!/usr/bin/env python3
"""
Numerical companion to
"A Chebyshev Sum over Odd Prime Powers: The Sharp Constant Σ_p log p/pˢ and the Linear Independence of 1/log p" (Roger Cooperman, A.E. Petrunina V.V., XISOSIS, 2026).

GitHub: https://github.com/teknoquants/-log-p
DOI:    https://doi.org/10.5281/zenodo.25682803
alphaXiv: https://www.alphaxiv.org/abs/2612.chebyshev-prime-powers-sharp-constant

Checks (default s = 4):
  0. Theorem A identity: direct Delta_s(x) = psi(x) - G_s(x) versus
     P(s) log x + R_s(x), with R_s from the sawtooth series (table values).
  1. Theorem A(i):  max |R_s(e^u)| on a fine grid stays below A_s = -P'(s).
  2. Theorem A(ii): logarithmic means of R_s and R_s^2 versus 0 and P''(2s)/3.
  3. Theorem B:     empirical distribution of R_s(e^u) versus the law of
                    X_s = sum_p p^{-s} log p * W_p,  W_p i.i.d. uniform on [-1,1]
                    (the Hypothesis LI prediction), via the Kolmogorov distance.

Requires numpy; matplotlib is optional (saves a histogram PNG).
Usage:  python3 validate_vortex_chebyshev.py            (full run, a few minutes)
        python3 validate_vortex_chebyshev.py --quick    (smoke test, seconds)
"""
import argparse
import math
import time

import numpy as np


def primes_upto(n):
    sieve = np.ones(n + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return np.nonzero(sieve)[0]


def saw(t):
    """2-periodic sawtooth g(t) = floor((t+1)/2) - t/2  (= -t/2 on [-1,1))."""
    return np.floor((t + 1.0) / 2.0) - t / 2.0


def prime_zeta_data(s, pmax):
    """P(s), A_s = -P'(s), P''(2s) from primes <= pmax plus an integral tail bound."""
    p = primes_upto(pmax).astype(float)
    lp = np.log(p)
    P = np.sum(p ** -s)
    A = np.sum(lp * p ** -s)
    P2 = np.sum(lp ** 2 * p ** (-2 * s))
    # tails: sum_{p>X} f(p) ~ int_X^inf f(t)/log t dt (prime density); crude but tiny here
    X = float(pmax)
    tail_P = X ** (1 - s) / ((s - 1) * math.log(X))
    tail_A = X ** (1 - s) / (s - 1)
    return P + tail_P, A + tail_A, P2, tail_A


def R_series(u, primes, s):
    """R_s(e^u) = sum_{p in primes} 2 p^{-s} log p * g(u / log p), vectorised in u."""
    out = np.zeros_like(u)
    for p in primes:
        lp = math.log(p)
        out += 2.0 * p ** -s * lp * saw(u / lp)
    return out


def delta_direct(x, s):
    """Delta_s(x) = 2 * sum_{p^m <= x, m odd} p^{-s} log p, by direct enumeration."""
    total = 0.0
    for p in primes_upto(int(x)):
        lp = math.log(p)
        m, pm = 1, p
        while pm <= x:
            total += 2.0 * p ** -s * lp
            m += 2
            pm = p ** m
    return total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s", type=float, default=4.0, help="vortex exponent s > 1")
    ap.add_argument("--U", type=float, default=400.0, help="range of u = log x for checks 1-3")
    ap.add_argument("--N", type=int, default=4_000_000, help="grid points in u")
    ap.add_argument("--pcut", type=int, default=1000, help="primes used in the R series")
    ap.add_argument("--mc", type=int, default=2_000_000, help="Monte Carlo samples for X_s")
    ap.add_argument("--quick", action="store_true", help="tiny smoke-test sizes")
    a = ap.parse_args()
    if a.quick:
        a.U, a.N, a.pcut, a.mc = 50.0, 50_000, 200, 50_000

    s = a.s
    t0 = time.time()
    P, A, P2, _ = prime_zeta_data(s, 2_000_000)
    primes = primes_upto(a.pcut)
    trunc = float(sum(math.log(q) * q ** -s for q in primes_upto(2_000_000) if q > a.pcut))
    print(f"s = {s}:  P(s) = {P:.10f}   A_s = -P'(s) = {A:.10f}   P''(2s)/3 = {P2/3:.6e}")
    print(f"series uses primes <= {a.pcut}; uniform truncation error <= {trunc:.2e}\n")

    # ---- Check 0: exact identity at the table points ----
    print("Check 0 - Theorem A identity  Delta(x) = P(s) log x + R(x)")
    print(f"{'x':>8} {'Delta direct':>14} {'P log x':>10} {'R series':>11} {'mismatch':>10}")
    for x in [10, 100, 1000, 10_000, 100_000]:
        d = delta_direct(x, s)
        r = R_series(np.array([math.log(x)]), primes, s)[0]
        print(f"{x:>8} {d:>14.6f} {P*math.log(x):>10.6f} {r:>+11.6f} {d-(P*math.log(x)+r):>10.1e}")

    # ---- Checks 1-3 on a grid in u ----
    u = np.linspace(0.0, a.U, a.N)
    R = np.empty_like(u)
    chunk = 500_000
    for i in range(0, a.N, chunk):
        R[i:i + chunk] = R_series(u[i:i + chunk], primes, s)

    print("\nCheck 1 - Theorem A(i)  |R| < A_s")
    print(f"  max R = {R.max():+.6f}   min R = {R.min():+.6f}   A_s = {A:.6f}"
          f"   max|R|/A_s = {np.abs(R).max()/A:.4f}  (< 1 expected)")

    print("\nCheck 2 - Theorem A(ii)  logarithmic means")
    for frac in [0.25, 0.5, 1.0]:
        k = int(frac * a.N)
        print(f"  U = {u[k-1]:7.1f}:  mean R = {R[:k].mean():+.2e}   mean R^2 = {np.mean(R[:k]**2):.6e}"
              f"   ratio to P''(2s)/3 = {np.mean(R[:k]**2)/(P2/3):.4f}")

    print("\nCheck 3 - Theorem B  empirical law of R(e^u) vs sum_p a_p W_p")
    rng = np.random.default_rng(2026)
    X = np.zeros(a.mc)
    for p in primes:
        X += (math.log(p) * p ** -s) * rng.uniform(-1.0, 1.0, a.mc)
    grid = np.linspace(-A, A, 2001)
    Fe = np.searchsorted(np.sort(R), grid) / R.size
    Fx = np.searchsorted(np.sort(X), grid) / X.size
    print(f"  Kolmogorov distance = {np.max(np.abs(Fe - Fx)):.4f}"
          f"   (small values support the Hypothesis LI prediction)")
    print(f"  variance: empirical {R.var():.6e}   predicted {P2/3:.6e}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.hist(R, bins=200, density=True, alpha=0.6, label=r"$R_s(e^u)$, $0 \leq u \leq U$")
        ax.hist(X, bins=200, density=True, histtype="step", lw=1.5,
                label=r"$\sum_p p^{-s}\log p\,W_p$")
        ax.axvline(A, ls="--", lw=0.8); ax.axvline(-A, ls="--", lw=0.8)
        ax.set_xlabel("value"); ax.set_ylabel("density"); ax.legend()
        ax.set_title(f"Remainder distribution, s = {s:g}")
        fig.tight_layout(); fig.savefig("remainder_distribution.png", dpi=150)
        print("  histogram saved to remainder_distribution.png")
    except ImportError:
        print("  (matplotlib not installed; histogram skipped)")

    print(f"\nDone in {time.time()-t0:.1f} s.")


if __name__ == "__main__":
    main()

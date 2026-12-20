#!/usr/bin/env python3
"""Reproduce the algebra in Polikarpova's stellar-rank counterexample (#3998).

Python 3.9+. Run python verify.py [--max-n 100].
Optional: --baseline PATH also runs Q. Qian's original #3898 verify.py
(requires NumPy and SciPy). Download it separately from
https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/bb58b88db8f3d684c5f1299e1871351f834665ab/proposals/mixed-state-stellar-rank-additivity/verify.py

These are algebraic checks, not a proof assistant. See Article.tex for
trace-norm convergence, full support and exclusion of squeezed Gaussians.
"""
import argparse
import hashlib
import subprocess
import sys
from fractions import Fraction as Q
from math import comb
from pathlib import Path

# Ascending powers of t. R is computed separately in Bernstein and power bases.
F = (-1, 100, 0, 0)
G = (1, -3, 3, -1)
H = (-2, 9, -6, -1)
K = (1, 1, 0, 0)
I = range(4)
R9 = ((3609, 1209, 609, 2709),
      (1209, 7009, 15209, 27009),
      (609, 15209, 32809, 54909),
      (2709, 27009, 54909, 88209))


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def bernstein(p):
    return tuple(sum(p[j] * Q(comb(i, j), comb(3, j))
                     for j in range(i + 1)) for i in I)


def weights():
    f, g, h, k = map(bernstein, (F, G, H, K))
    a = [f[i] - h[i] for i in I]
    r = [[f[i]*f[j] - 100*(h[i]*k[j] + k[i]*h[j]) for j in I] for i in I]
    require(all(9*r[i][j] == R9[i][j] for i in I for j in I), "9R table")
    require([3*x for x in a] == [3, 94, 191, 297], "3(F-h) table")
    require(min(g) >= 0 and min(k) >= 0 and min(a) >= 1
            and min(map(min, r)) >= Q(609, 9), "global positivity")
    # Each cubic Bernstein basis function integrates to 1/4.
    require(sum(f)/4 == (sum(a)+sum(g))/4 == 49, "one-copy trace")
    require((sum(map(sum, r))+200*sum(g)*sum(k))/16 == 49**2, "two-copy trace")
    print("PASS  F-h >= 1, R >= 609/9, g,k >= 0. Both normalized traces = 1.")


def radial_identity():
    # After angular averaging and multiplication by n!, the difference
    # g B_nn - h C_nn equals d/dt [exp(-t) t^n P_n(t)] with
    # P_n = (n-t)g - t g'. Multiply through by t^(1-n) exp(t).
    # Both sides have degree <= 2 in n, so 3 values prove every coefficient.
    for n in range(3):
        p = [0]*5
        lhs = [0]*6
        for i in I:
            p[i] += (n-i)*G[i]
            p[i+1] -= G[i]
            lhs[i] += n*n*G[i]
            lhs[i+1] -= 2*n*G[i]+H[i]
            lhs[i+2] += G[i]
        rhs = [0]*6
        for i, c in enumerate(p):
            rhs[i] += (n+i)*c
            rhs[i+1] -= c
        require(lhs == rhs, f"radial polynomial at n={n}")
        # At t=1 P_n(1) is affine in n. At t=0 only n=0 needs a test.
        require(sum(p) == 0 and (n > 0 or p[0] == 0), "endpoint terms")
    print("PASS  Radial identity for all n by polynomial interpolation and endpoints.")


def witness():
    # Poisson factorial moments at intensity t are t^j.
    w = sum((-1)**j * comb(100, j) * (Q(100, j+2)-Q(1, j+1))
            for j in range(101)) / 49
    require(w == Q(-2, 49*101*102) < 0, "factorial witness")
    print(f"PASS  Tr(rho W) = {w} < 0.")


def linear(coeff, values):
    return tuple(sum(c*v[d] for c, v in zip(coeff, values)) for d in (0, 1))


def fock(limit):
    # Exact coefficients in x = exp(-1). M_j = integral_0^1 exp(-t)t^j dt.
    # Keep n! and the normalization outside both sides of each comparison.
    moments = [(1, -1)]
    for j in range(1, limit+5):
        a, b = moments[-1]
        moments.append((j*a, j*b-1))
    # Independent phase averages annihilate all off-diagonal entries:
    # amplitudes have harmonics n (coherent) and n-1 (displaced photon).
    # Evaluate the printed Bernstein table directly, scaled by 9.
    basis = [[0]*4 for _ in I]
    for i in I:
        for j in range(4-i):
            basis[i][i+j] = comb(3, i)*comb(3-i, j)*(-1)**j
    rows = []
    for n in range(limit+1):
        c = moments[n:n+4]
        # |<n|D(alpha)|1>|^2 = exp(-t)t^(n-1)(n-t)^2/n!.
        # At n=0 the radial factor reduces to t.
        b = [linear((n*n, -2*n, 1), moments[n+i-1:n+i+2])
             if n else moments[i+1] for i in I]
        target = linear(F, c)
        photon = linear(G, b)
        require(photon == linear(H, c), f"gB=hC at {n}")
        coherent = linear([F[i]-H[i] for i in I], c)
        require(linear((1, 1), (coherent, photon)) == target, f"rho at {n}")
        bc = [linear(v, c) for v in basis]
        rows.append((target, photon, linear(K, c), bc, [linear(v, bc) for v in R9]))
    for n, (fn, bn, kn, _, rn) in enumerate(rows):
        for m, (fm, bm, km, cm, _) in enumerate(rows):
            diff = [0]*3
            for i in (0, 1):
                for j in (0, 1):
                    diff[i+j] += (sum(rn[q][i]*cm[q][j] for q in I)
                                  + 900*(bn[i]*km[j]+kn[i]*bm[j])-9*fn[i]*fm[j])
            require(diff == [0, 0, 0], f"tensor diagonal at ({n},{m})")
    print(f"PASS  Exact Fock diagonals: {len(rows)} one-mode, {len(rows)**2} two-mode.")


def baseline(path):
    source = path.read_bytes()
    digest = "50dc75c3994ce9c48e302b4dc898fb8d44fb66e957ff7eee5cf3200cad7e74eb"
    if hashlib.sha256(source).hexdigest() != digest:
        raise ValueError("Expected the unmodified raw #3898 baseline at bb58b88.")
    print("Running separate proposal controls (#3898)...", flush=True)
    subprocess.run([sys.executable, "-X", "utf8", "-"], input=source, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=100, help="inclusive per-mode index")
    parser.add_argument("--baseline", type=Path, help="original proposal script")
    args = parser.parse_args()
    if args.max_n < 0:
        parser.error("--max-n must be nonnegative")
    weights()
    radial_identity()
    witness()
    fock(args.max_n)
    print("COUNTEREXAMPLE ALGEBRA CHECKS PASSED")
    if args.baseline:
        baseline(args.baseline)

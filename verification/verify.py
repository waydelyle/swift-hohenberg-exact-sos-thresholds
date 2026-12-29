#!/usr/bin/env python3
"""Standalone exact-rational verifier for 1D Swift-Hohenberg threshold certificates.

Uses only the Python standard library (exact integers and fractions.Fraction,
no floating-point decisions). Shares no code with the certificate generators.

Usage:
    python3 verification/verify.py [--cert-dir PATH] [--selftest] [CASE ...]

ODE:
    u'''' = -2 u'' + (r - 1) u + G(u),
    G(u) = b u^3 - u^5 (SH35) or G(u) = nu u^2 - u^3 (SH23).

Checks:
    Part 1 (nonexistence on [r_lo, r_cert]):
        V'(X) - s u^2 = sum_k z_k^T Q_k z_k, Q_k strictly positive definite
        (verified via exact fraction-free Bareiss/Sylvester minors), with exact
        polynomial identity at both endpoints of every affine r-subinterval.
    Part 2 (existence):
        Exact-rational Newton-Kantorovich contraction in weighted Fourier l^1
        proving a smooth nonconstant 2*pi/k periodic steady state at r within
        `radius` of r_bar.
    Part 3 (beating all L^2 energy bounds):
        Exact rational evaluation of (1/2) d/dt <u^2> > 0 on an explicit
        periodic trial profile at r = r_cert.
"""
import copy
import json
import os
import sys
from fractions import Fraction as F
from math import gcd

DEFAULT_CASES = ["SH35_b2", "SH35_b3", "SH23_nu1p6", "SH23_nu1p8", "SH23_nu2"]
DEFAULT_CERT_DIR = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certificates")
)


def nonlin(eq, p):
    return {"35": {3: p, 5: F(-1)}, "23": {2: p, 3: F(-1)}}[eq]


def pd_bareiss(Q):
    """Sylvester criterion: every leading principal minor > 0 via fraction-free elimination."""
    n = len(Q)
    d = 1
    for row in Q:
        for t in row:
            d = d * t.denominator // gcd(d, t.denominator)
    A = [[int(t * d) for t in row] for row in Q]
    prev = 1
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return True


def identity(eq, p, r, V, s, blocks):
    T = {}

    def acc(m, c):
        T[m] = T.get(m, 0) + c

    for (a, b, c, d), v in V:
        if a:
            acc((a - 1, b + 1, c, d), v * a)
        if b:
            acc((a, b - 1, c + 1, d), v * b)
        if c:
            acc((a, b, c - 1, d + 1), v * c)
        if d:
            acc((a, b, c + 1, d - 1), -2 * v * d)
            acc((a + 1, b, c, d - 1), (r - 1) * v * d)
            for e, g in nonlin(eq, p).items():
                acc((a + e, b, c, d - 1), g * v * d)
    acc((2, 0, 0, 0), -s)
    for B, Q in blocks:
        for i, x in enumerate(B):
            for j, y in enumerate(B):
                acc((x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]), -Q[i][j])
    return all(v == 0 for v in T.values())


def part1(C, log=print):
    eq, p = C["equation"], F(C["param"])
    I = C["intervals"]
    prev = None
    if F(I[0]["lo"]) >= -p * p / 4:
        log("  left end does not strictly reach below -p^2/4")
        return None
    for t in I:
        lo, hi, s = F(t["lo"]), F(t["hi"]), F(t["s"])
        if not (lo < hi and s > 0) or (prev is not None and lo > prev):
            log("  interval gap or invalid bounds")
            return None
        prev = hi
        V = [(tuple(m), F(v)) for m, v in t["V"]]
        if any(sum(m) == 0 or min(m) < 0 for m, _ in V):
            return None
        if len(t["gram"]) != 2:
            return None
        for r, G in zip((lo, hi), t["gram"]):
            bl = []
            for g in G:
                n = len(g["basis"])
                if len(g["Q"]) != n or not all(len(g["Q"][i]) == i + 1 for i in range(n)):
                    return None
                Q = [
                    [F(g["Q"][max(i, j)][min(i, j)]) for j in range(n)]
                    for i in range(n)
                ]
                bl.append(([tuple(b) for b in g["basis"]], Q))
            if not identity(eq, p, r, V, s, bl):
                log("  polynomial identity violated at r=%s" % float(r))
                return None
            if not all(pd_bareiss(Q) for _, Q in bl):
                log("  Gram matrix not positive definite")
                return None
    return F(I[0]["lo"]), prev


def mul(a, b):
    """Exact discrete convolution of even two-sided sequences stored on n >= 0."""
    o = {}
    A = {**a, **{-n: v for n, v in a.items()}}
    B = {**b, **{-n: v for n, v in b.items()}}
    for i, x in A.items():
        if x:
            for j, y in B.items():
                if i + j >= 0:
                    o[i + j] = o.get(i + j, 0) + x * y
    return o


def power(c, e):
    o = c
    for _ in range(e - 1):
        o = mul(o, c)
    return o


def nrm(a):
    return sum((abs(v) * (2 if n else 1) for n, v in a.items()), F(0))


def part2(E, log=print):
    eq, p, k, r = E["equation"], F(E["param"]), F(E["k"]), F(E["r"])
    c = {n: F(v) for n, v in enumerate(E["c"])}
    M = E["M"]
    rho = F(E["radius"])
    A = [[F(*float.fromhex(t).as_integer_ratio()) for t in row] for row in E["A"]]
    g = nonlin(eq, p)
    if k <= 0 or c.get(1, F(0)) == 0 or len(A) != M + 1:
        return None
    lin = lambda n: (1 - k * k * n * n) ** 2 - r
    NL = {}
    q = {}
    for e, co in g.items():
        for n, v in power(c, e).items():
            NL[n] = NL.get(n, 0) + co * v
        for n, v in power(c, e - 1).items():
            q[n] = q.get(n, 0) + co * e * v
    d = max(q)
    if M < max(NL) or M < d or k * (M + 1) <= 1 or lin(M + 1) <= 0:
        return None

    Fv = [lin(n) * c.get(n, 0) - NL.get(n, 0) for n in range(M + 1)]
    vx = [1, 1] + [2] * (M + 3 * d)

    def ints(vs):
        L = 1
        for t in vs:
            L = L * F(t).denominator // gcd(L, F(t).denominator)
        return [int(t * L) for t in vs], L

    flat, LA = ints([t for row in A for t in row])
    A_int = [flat[i * (M + 1) : (i + 1) * (M + 1)] for i in range(M + 1)]

    def apply(col):
        z, L = ints(col)
        nz = [(j, t) for j, t in enumerate(z) if t]
        return [F(sum(row[j] * t for j, t in nz), LA * L) for row in A_int]

    Y = sum((vx[i] * abs(t) for i, t in enumerate(apply(Fv))), F(0))
    Z1 = F(0)
    up = lambda x: F(-((-x.numerator * (1 << 80)) // x.denominator), 1 << 80)
    for j in range(M + d + 1):

        def ent(i):
            if j == 1:
                return -c.get(i, F(0))
            v = -q.get(abs(i - j), F(0)) - (q.get(i + j, F(0)) if j else 0)
            return v + (lin(i) if i == j else 0)

        im = apply([ent(i) for i in range(M + 1)])
        t = sum((vx[i] * abs((i == j) - x) for i, x in enumerate(im)), F(0))
        for i in range(M + 1, M + 2 * d + 1):
            t += 2 * abs((i == j) - ent(i) / lin(i))
        Z1 = max(Z1, up(t / vx[j]))

    tail = 1 / lin(M + 1)
    Z1 = max(Z1, nrm(q) * tail)
    nA = max(
        [tail]
        + [
            sum((vx[i] * abs(A[i][j]) for i in range(M + 1)), F(0)) / (2 if j else 1)
            for j in range(M + 1)
        ]
    )
    U = nrm(c) + rho
    Z2 = nA * (2 + sum((abs(co) * e * (e - 1) * U ** (e - 2) for e, co in g.items()), F(0)))
    ok = Y + Z1 * rho + Z2 * rho * rho < rho and Z1 + Z2 * rho < 1
    log("  Y=%.2e Z1=%.2e Z2=%.2e rho=%.2e" % tuple(map(float, (Y, Z1, Z2, rho))))
    return (r, rho, nrm(c)) if ok else None


def part3(T, r):
    p, k = F(T["param"]), F(T["k"])
    c = {n: F(v) for n, v in enumerate(T["c"])}
    e = F(0)
    for n, v in c.items():
        e += (2 if n else 1) * v * v * (r - (1 - k * k * n * n) ** 2)
    for d, co in nonlin(T["equation"], p).items():
        e += co * power(c, d + 1)[0]
    return e


def run_case(name, cert_dir, selftest):
    with open(os.path.join(cert_dir, f"cert_{name}.json")) as f:
        C = json.load(f)
    with open(os.path.join(cert_dir, f"exist_{name}.json")) as f:
        E = json.load(f)
    with open(os.path.join(cert_dir, f"trial_{name}.json")) as f:
        T = json.load(f)
    assert C["equation"] == E["equation"] == T["equation"]
    assert F(C["param"]) == F(E["param"]) == F(T["param"])

    a = part1(C)
    b = part2(E)
    good = bool(a and b and a[1] < b[0] - b[1])
    if good:
        e = part3(T, a[1])
        good = e > 0
        print(
            name,
            "VERIFIED: only zero bounded steady state for r in [%.12f, %.12f]; "
            "periodic state at r=%.16f +- %.1e; width %.3e; "
            "energy growth rate on trial %.3e > 0"
            % (float(a[0]), float(a[1]), float(b[0]), float(b[1]), float(b[0] + b[1] - a[1]), float(e)),
        )
    print(name, "RESULT", "PASS" if good else "FAIL", flush=True)

    neg_ok = True
    if selftest:
        q = lambda *z: None
        bad = copy.deepcopy(C)
        t = bad["intervals"][-1]
        t["V"][0][1] = str(F(t["V"][0][1]) + F(1, 10**9))
        r1 = part1(bad, q) is None
        print(name, "NEG1 V coefficient +1e-9        rejected:", r1)

        bad = copy.deepcopy(C)
        t = bad["intervals"][-1]
        t["hi"] = str(F(t["hi"]) + F(1, 10**9))
        r2 = part1(bad, q) is None
        print(name, "NEG2 r endpoint +1e-9           rejected:", r2)

        bad = copy.deepcopy(C)
        del bad["intervals"][3]
        r3 = part1(bad, q) is None
        print(name, "NEG3 missing subinterval        rejected:", r3)

        z = F(1)
        r4 = not pd_bareiss([[z, z * 2], [z * 2, z]])
        print(name, "NEG4 indefinite Gram matrix     rejected:", r4)

        bad = copy.deepcopy(E)
        bad["c"][2] = str(F(bad["c"][2]) + F(1, 10**12))
        r5 = part2(bad, q) is None
        print(name, "NEG5 Fourier coefficient +1e-12 rejected:", r5, flush=True)
        neg_ok = r1 and r2 and r3 and r4 and r5
    return good and neg_ok


def main():
    args = sys.argv[1:]
    cert_dir = DEFAULT_CERT_DIR
    selftest = False
    names = []
    i = 0
    while i < len(args):
        if args[i] == "--selftest":
            selftest = True
            i += 1
        elif args[i] == "--cert-dir" and i + 1 < len(args):
            cert_dir = args[i + 1]
            i += 2
        else:
            names.append(args[i])
            i += 1
    if not names:
        names = list(DEFAULT_CASES)
    ok = all(run_case(n, cert_dir, selftest) for n in names)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

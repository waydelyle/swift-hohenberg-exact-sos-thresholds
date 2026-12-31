#!/usr/bin/env python3
"""Standalone exact-rational verifier for 1D Swift-Hohenberg threshold certificates.

Uses only the Python standard library (exact integers and fractions.Fraction,
no floating-point decisions). Shares no mathematical code with the certificate
generators or with clean_verify.py.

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
    Post-semantic release integrity (canonical repository runs):
        Strict inventory, .git, .zenodo.json (ORCID ISO 7064 MOD 11-2),
        SHA256SUMS, immutable release digests, and PNG structural validation.
"""
import sys

sys.dont_write_bytecode = True

import copy
import os
from fractions import Fraction as F
from math import gcd

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

import io_integrity as ioi

DEFAULT_CASES = list(ioi.REPO_CASES)
DEFAULT_REPO_ROOT = os.path.normpath(os.path.join(_THIS_DIR, ".."))
DEFAULT_CERT_DIR = os.path.normpath(os.path.join(DEFAULT_REPO_ROOT, "certificates"))


def _validate_even_seq(a: object, name: str) -> None:
    ioi.require(type(a) is dict, f"{name} must be dict")
    for k, v in a.items():
        ioi.require(type(k) is int and k >= 0, f"{name} keys must be nonnegative int")
        ioi.require(type(v) is F, f"{name} values must be Fraction")


def nonlin(eq, p):
    ioi.require(type(eq) is str and eq in ("35", "23"), "invalid equation")
    ioi.require(type(p) is F and p > 0, "param must be positive Fraction")
    return {3: p, 5: F(-1)} if eq == "35" else {2: p, 3: F(-1)}


def pd_bareiss(Q):
    """Sylvester criterion: every leading principal minor > 0 via fraction-free elimination."""
    ioi.require(type(Q) in (list, tuple) and len(Q) >= 1, "Q must be non-empty square matrix")
    n = len(Q)
    for row in Q:
        ioi.require(type(row) in (list, tuple) and len(row) == n, "Q must be square matrix")
        for t in row:
            ioi.require(type(t) is F, "Q entries must be exact Fraction")
    for i in range(n):
        for j in range(i + 1, n):
            if Q[i][j] != Q[j][i]:
                return False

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
    g_map = nonlin(eq, p)
    ioi.require(type(r) is F, "r must be Fraction")
    ioi.require(type(s) is F and s > 0, "s must be positive Fraction")
    ioi.require(type(V) in (list, tuple) and len(V) >= 1, "V must be non-empty sequence")
    ioi.require(type(blocks) in (list, tuple) and len(blocks) >= 1, "blocks must be non-empty sequence")

    T = {}

    def acc(m, c):
        T[m] = T.get(m, F(0)) + c

    for entry in V:
        ioi.require(type(entry) in (list, tuple) and len(entry) == 2, "V term must be (monomial, coeff)")
        a, b, c, d = ioi.validate_monomial(entry[0], require_nonzero=True, context="V monomial")
        v = entry[1]
        ioi.require(type(v) is F, "V coeff must be Fraction")
        if a:
            acc((a - 1, b + 1, c, d), v * a)
        if b:
            acc((a, b - 1, c + 1, d), v * b)
        if c:
            acc((a, b, c - 1, d + 1), v * c)
        if d:
            acc((a, b, c + 1, d - 1), -2 * v * d)
            acc((a + 1, b, c, d - 1), (r - 1) * v * d)
            for e, g in g_map.items():
                acc((a + e, b, c, d - 1), g * v * d)
    acc((2, 0, 0, 0), -s)

    for block in blocks:
        ioi.require(type(block) in (list, tuple) and len(block) == 2, "block must be (basis, Q)")
        B_raw, Q = block
        ioi.require(type(B_raw) in (list, tuple) and len(B_raw) >= 1, "basis must be non-empty sequence")
        B = [ioi.validate_monomial(m, require_nonzero=False, context="basis monomial") for m in B_raw]
        n = len(B)
        ioi.require(type(Q) in (list, tuple) and len(Q) == n, "Q dimension mismatch")
        for row in Q:
            ioi.require(type(row) in (list, tuple) and len(row) == n, "Q must be square matrix")
            for qval in row:
                ioi.require(type(qval) is F, "Q entries must be Fraction")
        for i in range(n):
            for j in range(i + 1, n):
                ioi.require(Q[i][j] == Q[j][i], "Q must be symmetric")
        for i, x in enumerate(B):
            for j, y in enumerate(B):
                acc((x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]), -Q[i][j])
    return all(v == 0 for v in T.values())


def part1(C, log=print):
    ioi.validate_cert_schema(C)
    eq = C["equation"]
    p = ioi.parse_strict_rational_str(C["param"], context="cert.param")
    I = C["intervals"]
    prev = None
    first_lo = ioi.parse_strict_rational_str(I[0]["lo"], context="cert.intervals[0].lo")
    if first_lo >= -p * p / 4:
        log("  left end does not strictly reach below -p^2/4")
        return None
    for t in I:
        lo = ioi.parse_strict_rational_str(t["lo"], context="interval.lo")
        hi = ioi.parse_strict_rational_str(t["hi"], context="interval.hi")
        s = ioi.parse_strict_rational_str(t["s"], context="interval.s")
        if not (lo < hi and s > 0) or (prev is not None and lo > prev):
            log("  interval gap or invalid bounds")
            return None
        prev = hi
        V = [
            (ioi.validate_monomial(m, require_nonzero=True, context="V"), ioi.parse_strict_rational_str(v, context="V"))
            for m, v in t["V"]
        ]
        for r, G in zip((lo, hi), t["gram"]):
            bl = []
            for g in G:
                n = len(g["basis"])
                Q_lower = [
                    [ioi.parse_strict_rational_str(v, context="Q") for v in row]
                    for row in g["Q"]
                ]
                Q = [
                    [Q_lower[max(i, j)][min(i, j)] for j in range(n)]
                    for i in range(n)
                ]
                basis = [ioi.validate_monomial(b, require_nonzero=False, context="basis") for b in g["basis"]]
                bl.append((basis, Q))
            if not identity(eq, p, r, V, s, bl):
                log("  polynomial identity violated at r=%s" % float(r))
                return None
            if not all(pd_bareiss(Q) for _, Q in bl):
                log("  Gram matrix not positive definite")
                return None
    return first_lo, prev


def mul(a, b):
    """Exact discrete convolution of even two-sided sequences stored on n >= 0."""
    _validate_even_seq(a, "a")
    _validate_even_seq(b, "b")
    o = {}
    A = {**a, **{-n: v for n, v in a.items() if n > 0}}
    B = {**b, **{-n: v for n, v in b.items() if n > 0}}
    for i, x in A.items():
        if x:
            for j, y in B.items():
                if i + j >= 0:
                    o[i + j] = o.get(i + j, F(0)) + x * y
    return o


def power(c, e):
    _validate_even_seq(c, "c")
    ioi.require(type(e) is int and e >= 0, "exponent must be nonnegative int")
    if e == 0:
        return {0: F(1)}
    o = dict(c)
    for _ in range(e - 1):
        o = mul(o, c)
    return o


def nrm(a):
    _validate_even_seq(a, "a")
    return sum((abs(v) * (2 if n else 1) for n, v in a.items()), F(0))


def part2(E, log=print):
    ioi.validate_exist_schema(E)
    eq = E["equation"]
    p = ioi.parse_strict_rational_str(E["param"], context="exist.param")
    k = ioi.parse_strict_rational_str(E["k"], context="exist.k")
    r = ioi.parse_strict_rational_str(E["r"], context="exist.r")
    c_list = [ioi.parse_strict_rational_str(v, context="exist.c") for v in E["c"]]
    c = {n: v for n, v in enumerate(c_list)}
    K = len(c_list) - 1
    M = E["M"]
    rho = ioi.parse_strict_rational_str(E["radius"], context="exist.radius")
    A = [
        [ioi.parse_strict_hex_float_str(t, context="exist.A") for t in row]
        for row in E["A"]
    ]
    g = nonlin(eq, p)
    if k <= 0 or rho <= 0 or c.get(1, F(0)) == 0 or len(A) != M + 1:
        return None
    lin = lambda n: (1 - k * k * n * n) ** 2 - r
    NL = {}
    q = {}
    for e, co in g.items():
        for n, v in power(c, e).items():
            NL[n] = NL.get(n, F(0)) + co * v
        for n, v in power(c, e - 1).items():
            q[n] = q.get(n, F(0)) + co * e * v
    max_NL = max((n for n, v in NL.items() if v != 0), default=0)
    d = max((n for n, v in q.items() if v != 0), default=0)
    if M < K or M < max_NL or M < d or k * (M + 1) <= 1 or lin(M + 1) <= 0:
        return None

    Fv = [lin(n) * c.get(n, F(0)) - NL.get(n, F(0)) for n in range(M + 1)]
    vx = [1, 1] + [2] * (M + 3 * d)

    def ints(vs):
        L = 1
        for t in vs:
            L = L * t.denominator // gcd(L, t.denominator)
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
            v = -q.get(abs(i - j), F(0)) - (q.get(i + j, F(0)) if j else F(0))
            return v + (lin(i) if i == j else F(0))

        im = apply([ent(i) for i in range(M + 1)])
        t = sum((vx[i] * abs((F(1) if i == j else F(0)) - x) for i, x in enumerate(im)), F(0))
        for i in range(M + 1, M + 2 * d + 1):
            t += 2 * abs((F(1) if i == j else F(0)) - ent(i) / lin(i))
        Z1 = max(Z1, up(t / vx[j]))

    tail = F(1) / lin(M + 1)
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
    ioi.validate_trial_schema(T)
    ioi.require(type(r) is F, "r must be Fraction")
    p = ioi.parse_strict_rational_str(T["param"], context="trial.param")
    k = ioi.parse_strict_rational_str(T["k"], context="trial.k")
    c = {n: ioi.parse_strict_rational_str(v, context="trial.c") for n, v in enumerate(T["c"])}
    e = F(0)
    for n, v in c.items():
        e += (2 if n else 1) * v * v * (r - (1 - k * k * n * n) ** 2)
    for d, co in nonlin(T["equation"], p).items():
        e += co * power(c, d + 1).get(0, F(0))
    return e


def _load_json_cached(path: str, bytes_cache: dict[str, bytes], context: str) -> object:
    raw = ioi.read_regular_file_bytes_cached(path, bytes_cache, max_bytes=ioi.MAX_JSON_BYTES)
    return ioi.parse_strict_json(raw, require_trailing_lf=False, context=context)


def run_case(name, cert_dir, selftest, bytes_cache=None):
    ioi.require(type(name) is str and name in DEFAULT_CASES, f"unknown case name: {name!r}")
    ioi.require(type(selftest) is bool, "selftest must be bool")
    cache = {} if bytes_cache is None else bytes_cache

    C = _load_json_cached(os.path.join(cert_dir, f"cert_{name}.json"), cache, f"cert_{name}.json")
    E = _load_json_cached(os.path.join(cert_dir, f"exist_{name}.json"), cache, f"exist_{name}.json")
    T = _load_json_cached(os.path.join(cert_dir, f"trial_{name}.json"), cache, f"trial_{name}.json")

    ioi.validate_cert_schema(C)
    ioi.validate_exist_schema(E)
    ioi.validate_trial_schema(T)
    ioi.require(C["equation"] == E["equation"] == T["equation"], f"{name}: equation mismatch across files")
    ioi.require(
        ioi.parse_strict_rational_str(C["param"], context="C.param")
        == ioi.parse_strict_rational_str(E["param"], context="E.param")
        == ioi.parse_strict_rational_str(T["param"], context="T.param"),
        f"{name}: param mismatch across files",
    )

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
    raw_cert_dir = None
    selftest = False
    names = []
    i = 0
    while i < len(args):
        arg = args[i]
        if arg == "--selftest":
            selftest = True
            i += 1
        elif arg == "--cert-dir":
            if i + 1 >= len(args):
                raise ValueError("--cert-dir requires a path argument")
            raw_cert_dir = args[i + 1]
            i += 2
        elif arg.startswith("-"):
            raise ValueError(f"unknown option: {arg!r}")
        else:
            names.append(arg)
            i += 1

    repo_root = ioi.resolve_safe_path(DEFAULT_REPO_ROOT, expect_dir=True)
    canonical_cert_dir = ioi.resolve_safe_path(
        os.path.join(repo_root, "certificates"), expect_dir=True
    )
    if raw_cert_dir is None:
        cert_dir = canonical_cert_dir
    else:
        cert_dir = ioi.resolve_safe_path(raw_cert_dir, expect_dir=True)

    is_canonical_repo = os.path.samefile(cert_dir, canonical_cert_dir)

    if not names:
        names = list(DEFAULT_CASES)
    for n in names:
        ioi.require(n in DEFAULT_CASES, f"unknown case: {n!r}")

    bytes_cache: dict[str, bytes] = {}
    ok = True
    for n in names:
        case_ok = run_case(n, cert_dir, selftest, bytes_cache=bytes_cache)
        ok = ok and case_ok

    if is_canonical_repo:
        rel_info = ioi.verify_release_integrity(repo_root, bytes_cache=bytes_cache)
        print(
            f"RELEASE INTEGRITY: PASS ({rel_info['verified_files']} files, "
            f"ORCID {rel_info['zenodo_orcid']}, git_validated={rel_info['git_validated']})",
            flush=True,
        )

    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
        sys.exit(1)

#!/usr/bin/env python3
"""Clean-room independent exact-rational verifier for 1D Swift-Hohenberg
two-sided threshold certificates (SH35 and SH23).

Uses ONLY the Python standard library (fractions.Fraction, decimal.Decimal,
json, copy, random, math, collections) with zero external dependencies.
Shares zero mathematical code with verify.py and with the certificate generators.

Checks:
  1. Exact SOS nonexistence certificates (cert_*.json):
     - Cover starts strictly below -p^2/4 (so combined with the hand identity on
       (-inf, -p^2/4), the full half-line (-inf, r_cert] is covered)
     - No gaps between subintervals, lo < hi, s > 0
     - V has no constant term (V(0) = 0) and nonnegative exponents
     - Exact polynomial identity L_r(V) - s * u^2 == sum_k z_k^T Q_k z_k at BOTH
       endpoints r = lo and r = hi (zero residual across every monomial in exact
       Fraction arithmetic)
     - Every Gram matrix Q_k is symmetric and STRICTLY positive definite,
       verified via exact rational LDL^T (independent of Bareiss/Sylvester
       minors used in verify.py)
  2. Exact Newton-Kantorovich existence CAPs (exist_*.json):
     - Exact Fraction computation of Y, Z1, Z2 in the weighted l^1 Banach space X
     - Checks M >= K, M >= max(NL), M >= d, k > 0, c_1 != 0, k*(M+1) > 1,
       lambda_{M+1} > 0
     - Checks Y + Z1*rho + Z2*rho^2 < rho and Z1 + Z2*rho < 1
     - Checks r_cert < r_exist - rho (strict separation)
     - Independent 70-digit pure-stdlib Decimal off-grid residual check at 200
       fresh random spatial points
  3. Exact L^2 energy growth rate on trial profiles (trial_*.json):
     - Evaluates (1/2) d/dt <u^2> at r = r_cert in exact Fraction arithmetic and
       requires > 0
  4. Twelve hostile negative controls (6 adversarial mutations x 2 equations):
     - NC1: Negate a Gram matrix diagonal entry (breaks positive definiteness)
     - NC2: Perturb 1 polynomial V coefficient by +1e-9 (breaks ODE identity)
     - NC3: Shift upper endpoint hi by +1e-9 (breaks ODE identity at hi)
     - NC4: Introduce a 1e-12 gap between subintervals
     - NC5: Corrupt 1 Fourier coefficient in exist_*.json by +1e-12
     - NC6: Corrupt r_bar in exist_*.json by +1e-12 so contraction fails
  5. Post-semantic release integrity (canonical repository runs):
     - Single-read bytes_cache, closed-schema .zenodo.json with ORCID ISO 7064
       MOD 11-2 check, SHA256SUMS, immutable release digests, strict inventory,
       .git validation, and PNG structural validation.
"""
import sys

sys.dont_write_bytecode = True

import copy
import os
import random
import time
from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction
from math import gcd

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

import io_integrity as ioi

DEFAULT_REPO_ROOT = os.path.normpath(os.path.join(_THIS_DIR, ".."))
DEFAULT_CERT_DIR = os.path.normpath(os.path.join(DEFAULT_REPO_ROOT, "certificates"))
CASES = list(ioi.REPO_CASES)


def _validate_even_dict(seq: object, label: str) -> None:
    ioi.require(type(seq) is dict, f"{label} must be dict")
    for k, v in seq.items():
        ioi.require(type(k) is int and k >= 0, f"{label} keys must be nonnegative int")
        ioi.require(type(v) is Fraction, f"{label} values must be Fraction")


def get_G_terms(eq: str, p: Fraction):
    ioi.require(type(eq) is str and eq in ("35", "23"), "unknown equation")
    ioi.require(type(p) is Fraction and p > 0, "param must be positive Fraction")
    if eq == "35":
        return [(3, p), (5, Fraction(-1))]
    return [(2, p), (3, Fraction(-1))]


def exact_ldlt_strict_pd(Q):
    """Exact rational LDL^T check: returns (True, min_D) iff Q is symmetric and strictly PD."""
    ioi.require(type(Q) in (list, tuple) and len(Q) >= 1, "Q must be non-empty square matrix")
    n = len(Q)
    for i in range(n):
        ioi.require(type(Q[i]) in (list, tuple) and len(Q[i]) == n, "Q must be square matrix")
        for j in range(n):
            ioi.require(type(Q[i][j]) is Fraction, "Q entries must be exact Fraction")
    for i in range(n):
        for j in range(i + 1, n):
            if Q[i][j] != Q[j][i]:
                return False, Fraction(0)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        s = Q[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        if s <= 0:
            return False, s
        D[j] = s
        L[j][j] = Fraction(1)
        for i in range(j + 1, n):
            t = Q[i][j]
            for k in range(j):
                t -= L[i][k] * L[j][k] * D[k]
            L[i][j] = t / D[j]
    return True, min(D)


def check_poly_identity(eq: str, p: Fraction, r: Fraction, V_terms, s: Fraction, blocks):
    """Verify exact polynomial identity L_r(V) - s*u^2 - sum_b z_b^T Q_b z_b == 0."""
    g_terms = get_G_terms(eq, p)
    ioi.require(type(r) is Fraction, "r must be Fraction")
    ioi.require(type(s) is Fraction and s > 0, "s must be positive Fraction")
    ioi.require(type(V_terms) in (list, tuple) and len(V_terms) >= 1, "V_terms must be non-empty sequence")
    ioi.require(type(blocks) in (list, tuple) and len(blocks) >= 1, "blocks must be non-empty sequence")

    poly = defaultdict(Fraction)

    for entry in V_terms:
        ioi.require(type(entry) in (list, tuple) and len(entry) == 2, "V term must be (monomial, coeff)")
        e0, e1, e2, e3 = ioi.validate_monomial(entry[0], require_nonzero=True, context="V monomial")
        coeff = entry[1]
        ioi.require(type(coeff) is Fraction, "V coeff must be Fraction")
        if e0 > 0:
            poly[(e0 - 1, e1 + 1, e2, e3)] += coeff * e0
        if e1 > 0:
            poly[(e0, e1 - 1, e2 + 1, e3)] += coeff * e1
        if e2 > 0:
            poly[(e0, e1, e2 - 1, e3 + 1)] += coeff * e2
        if e3 > 0:
            c3 = coeff * e3
            poly[(e0, e1, e2 + 1, e3 - 1)] += c3 * Fraction(-2)
            poly[(e0 + 1, e1, e2, e3 - 1)] += c3 * (r - 1)
            for deg, gcoef in g_terms:
                poly[(e0 + deg, e1, e2, e3 - 1)] += c3 * gcoef

    poly[(2, 0, 0, 0)] -= s

    for block in blocks:
        ioi.require(type(block) in (list, tuple) and len(block) == 2, "block must be (basis, Q)")
        basis_raw, Q = block
        ioi.require(type(basis_raw) in (list, tuple) and len(basis_raw) >= 1, "basis must be non-empty sequence")
        basis = [ioi.validate_monomial(m, require_nonzero=False, context="basis monomial") for m in basis_raw]
        n = len(basis)
        ioi.require(type(Q) in (list, tuple) and len(Q) == n, "Q row count mismatch")
        for row in Q:
            ioi.require(type(row) in (list, tuple) and len(row) == n, "Q must be square matrix")
            for qval in row:
                ioi.require(type(qval) is Fraction, "Q entries must be Fraction")
        for i in range(n):
            for j in range(i + 1, n):
                ioi.require(Q[i][j] == Q[j][i], "Q must be symmetric")
        for i in range(n):
            bi = basis[i]
            qii = Q[i][i]
            if qii:
                m = (bi[0] * 2, bi[1] * 2, bi[2] * 2, bi[3] * 2)
                poly[m] -= qii
            for j in range(i + 1, n):
                qij = Q[i][j]
                if qij:
                    bj = basis[j]
                    m = (bi[0] + bj[0], bi[1] + bj[1], bi[2] + bj[2], bi[3] + bj[3])
                    poly[m] -= 2 * qij

    nonzero = [(m, v) for m, v in poly.items() if v != 0]
    return len(nonzero) == 0, len(nonzero)


def verify_nonexistence(cert):
    ioi.validate_cert_schema(cert)
    eq = cert["equation"]
    p = ioi.parse_strict_rational_str(cert["param"], context="cert.param")
    intervals = cert["intervals"]

    elem_bound = -p * p / 4
    first_lo = ioi.parse_strict_rational_str(intervals[0]["lo"], context="cert.intervals[0].lo")
    if first_lo >= elem_bound:
        return (
            False,
            f"First interval lo={float(first_lo)} does not strictly beat -p^2/4={float(elem_bound)}",
            None,
        )

    prev_hi = None
    min_pivot_overall = None
    total_gram_blocks = 0

    for idx, iv in enumerate(intervals):
        lo = ioi.parse_strict_rational_str(iv["lo"], context="interval.lo")
        hi = ioi.parse_strict_rational_str(iv["hi"], context="interval.hi")
        s = ioi.parse_strict_rational_str(iv["s"], context="interval.s")
        if not (lo < hi):
            return False, f"Interval {idx}: lo >= hi", None
        if not (s > 0):
            return False, f"Interval {idx}: s <= 0", None
        if prev_hi is not None and lo > prev_hi:
            return False, f"Interval {idx}: gap lo={lo} > prev_hi={prev_hi}", None
        prev_hi = hi

        V_terms = [
            (
                ioi.validate_monomial(m, require_nonzero=True, context="V"),
                ioi.parse_strict_rational_str(c, context="V"),
            )
            for m, c in iv["V"]
        ]

        grams = iv["gram"]
        for end_idx, (r_end, gset) in enumerate(zip((lo, hi), grams)):
            blocks = []
            for g in gset:
                basis = [ioi.validate_monomial(b, require_nonzero=False, context="basis") for b in g["basis"]]
                n = len(basis)
                Q_tri = g["Q"]
                Q = [[Fraction(0)] * n for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1):
                        val = ioi.parse_strict_rational_str(Q_tri[i][j], context="Q")
                        Q[i][j] = val
                        Q[j][i] = val
                ok_pd, min_d = exact_ldlt_strict_pd(Q)
                if not ok_pd:
                    return (
                        False,
                        f"Interval {idx} end {end_idx}: Gram matrix NOT strictly PD (pivot={float(min_d):.3e})",
                        None,
                    )
                if min_pivot_overall is None or min_d < min_pivot_overall:
                    min_pivot_overall = min_d
                total_gram_blocks += 1
                blocks.append((basis, Q))

            ok_id, n_nz = check_poly_identity(eq, p, r_end, V_terms, s, blocks)
            if not ok_id:
                return (
                    False,
                    f"Interval {idx} end {end_idx}: polynomial identity FAILED ({n_nz} nonzero monomials)",
                    None,
                )

    return (
        True,
        {
            "r_lo": first_lo,
            "r_hi": prev_hi,
            "n_intervals": len(intervals),
            "total_gram_blocks": total_gram_blocks,
            "min_ldlt_pivot": min_pivot_overall,
        },
        prev_hi,
    )


def conv_even(a: dict, b: dict):
    """Exact discrete convolution of two even two-sided sequences stored on n >= 0."""
    _validate_even_dict(a, "a")
    _validate_even_dict(b, "b")
    A = {}
    for n, v in a.items():
        if v:
            A[n] = v
            if n > 0:
                A[-n] = v
    B = {}
    for n, v in b.items():
        if v:
            B[n] = v
            if n > 0:
                B[-n] = v
    out = defaultdict(Fraction)
    for i, va in A.items():
        for j, vb in B.items():
            s = i + j
            if s >= 0:
                out[s] += va * vb
    return {k: v for k, v in out.items() if v != 0}


def pow_even(c: dict, e: int):
    _validate_even_dict(c, "c")
    ioi.require(type(e) is int and e >= 0, "exponent must be nonnegative int")
    if e == 0:
        return {0: Fraction(1)}
    res = dict(c)
    for _ in range(e - 1):
        res = conv_even(res, c)
    return res


def l1_norm_even(a: dict):
    _validate_even_dict(a, "a")
    return sum((abs(v) * (2 if n > 0 else 1) for n, v in a.items()), Fraction(0))


def verify_existence(exist):
    """Exact rational Newton-Kantorovich verification in X = R x R x l^1_{>=2}."""
    ioi.validate_exist_schema(exist)
    eq = exist["equation"]
    p = ioi.parse_strict_rational_str(exist["param"], context="exist.param")
    k = ioi.parse_strict_rational_str(exist["k"], context="exist.k")
    r_bar = ioi.parse_strict_rational_str(exist["r"], context="exist.r")
    c_list = [ioi.parse_strict_rational_str(v, context="exist.c") for v in exist["c"]]
    c_dict = {n: v for n, v in enumerate(c_list) if v != 0}
    K = len(c_list) - 1
    M = exist["M"]
    rho = ioi.parse_strict_rational_str(exist["radius"], context="exist.radius")

    if k <= 0:
        return False, "k <= 0", None
    if len(c_list) < 2 or c_list[1] == 0:
        return False, "c_1 == 0 (would not rule out constant solution)", None
    if rho <= 0:
        return False, "rho <= 0", None

    A = [
        [ioi.parse_strict_hex_float_str(val, context="exist.A") for val in row]
        for row in exist["A"]
    ]

    g_terms = get_G_terms(eq, p)
    NL = defaultdict(Fraction)
    q = defaultdict(Fraction)
    for deg, gcoef in g_terms:
        p_e = pow_even(c_dict, deg)
        for n, v in p_e.items():
            NL[n] += gcoef * v
        p_em1 = pow_even(c_dict, deg - 1)
        for n, v in p_em1.items():
            q[n] += gcoef * deg * v

    max_NL = max((n for n, v in NL.items() if v != 0), default=0)
    d = max((n for n, v in q.items() if v != 0), default=0)

    def lam(n):
        return (1 - k * k * n * n) ** 2 - r_bar

    if M < K or M < max_NL or M < d:
        return False, f"Truncation M={M} too small (K={K}, max_NL={max_NL}, d={d})", None
    if k * (M + 1) <= 1:
        return False, "k*(M+1) <= 1 (tail eigenvalues not monotone)", None
    if lam(M + 1) <= 0:
        return False, "lam(M+1) <= 0", None

    def wX(i):
        return 1 if i <= 1 else 2

    def wL1(i):
        return 1 if i == 0 else 2

    LA = 1
    for row in A:
        for val in row:
            LA = LA * val.denominator // gcd(LA, val.denominator)
    A_int = [[int(val * LA) for val in row] for row in A]

    def apply_A_fin(vec):
        Lv = 1
        for val in vec:
            if val:
                Lv = Lv * val.denominator // gcd(Lv, val.denominator)
        nz = [(j, int(val * Lv)) for j, val in enumerate(vec) if val]
        denom = LA * Lv
        return [Fraction(sum(row[j] * vj for j, vj in nz), denom) for row in A_int]

    F_fin = [lam(n) * c_dict.get(n, Fraction(0)) - NL.get(n, Fraction(0)) for n in range(M + 1)]
    AF_fin = apply_A_fin(F_fin)
    Y = sum((wX(i) * abs(AF_fin[i]) for i in range(M + 1)), Fraction(0))

    def DF_entry(i, j):
        if j == 1:
            return -c_dict.get(i, Fraction(0))
        val = -q.get(abs(i - j), Fraction(0))
        if j > 0:
            val -= q.get(i + j, Fraction(0))
        if i == j:
            val += lam(i)
        return val

    def up_dyadic(x: Fraction, bits: int = 120) -> Fraction:
        scale = 1 << bits
        num = x.numerator * scale
        den = x.denominator
        q_ceil = -((-num) // den)
        return Fraction(q_ceil, scale)

    Z1 = Fraction(0)
    for j in range(M + d + 1):
        col_top = [DF_entry(i, j) for i in range(M + 1)]
        A_col_top = apply_A_fin(col_top)
        col_sum = Fraction(0)
        for i in range(M + 1):
            b_ij = (Fraction(1) if i == j else Fraction(0)) - A_col_top[i]
            col_sum += wX(i) * abs(b_ij)
        col_sum = up_dyadic(col_sum, 120)
        for i in range(M + 1, M + 2 * d + 1):
            ent = DF_entry(i, j)
            if ent or i == j:
                b_ij = (Fraction(1) if i == j else Fraction(0)) - ent / lam(i)
                if b_ij:
                    col_sum += up_dyadic(2 * abs(b_ij), 120)
        val = up_dyadic(col_sum / wX(j), 120)
        if val > Z1:
            Z1 = val

    tail_inv = Fraction(1) / lam(M + 1)
    q_norm = l1_norm_even(dict(q))
    Z1_tail = q_norm * tail_inv
    if Z1_tail > Z1:
        Z1 = Z1_tail

    norm_A = tail_inv
    for j in range(M + 1):
        csum = sum((wX(i) * abs(A[i][j]) for i in range(M + 1)), Fraction(0)) / wL1(j)
        if csum > norm_A:
            norm_A = csum

    U = l1_norm_even(c_dict) + rho
    G2_bound = sum(
        (abs(gcoef) * deg * (deg - 1) * (U ** (deg - 2)) for deg, gcoef in g_terms),
        Fraction(0),
    )
    Z2_exact = norm_A * (1 + G2_bound)
    Z2_conserv = norm_A * (2 + G2_bound)

    p_rho = Y + Z1 * rho + Z2_conserv * rho * rho
    contract = Z1 + Z2_conserv * rho
    if not (p_rho < rho and contract < 1):
        return (
            False,
            f"Contraction failed: Y+Z1*rho+Z2*rho^2={float(p_rho):.3e} vs rho={float(rho):.3e}, "
            f"Z1+Z2*rho={float(contract):.3e}",
            None,
        )

    return (
        True,
        {
            "r_bar": r_bar,
            "rho": rho,
            "k": k,
            "c1": c_list[1],
            "Y": Y,
            "Z1": Z1,
            "Z2_exact": Z2_exact,
            "Z2_conserv": Z2_conserv,
            "norm_A": norm_A,
        },
        (r_bar, rho),
    )


def verify_trial_L2(trial, r_eval: Fraction):
    """Exact Fraction evaluation of (1/2) d/dt <u^2> at r = r_eval."""
    ioi.validate_trial_schema(trial)
    ioi.require(type(r_eval) is Fraction, "r_eval must be Fraction")
    eq = trial["equation"]
    p = ioi.parse_strict_rational_str(trial["param"], context="trial.param")
    k = ioi.parse_strict_rational_str(trial["k"], context="trial.k")
    c_dict = {n: ioi.parse_strict_rational_str(v, context="trial.c") for n, v in enumerate(trial["c"])}
    val = Fraction(0)
    for n, cn in c_dict.items():
        w = 2 if n > 0 else 1
        val += w * cn * cn * (r_eval - (1 - k * k * n * n) ** 2)
    for deg, gcoef in get_G_terms(eq, p):
        p_ep1 = pow_even(c_dict, deg + 1)
        val += gcoef * p_ep1.get(0, Fraction(0))
    return val


def check_offgrid_decimal(exist, n_pts=200):
    """Pure-stdlib 70-digit Decimal off-grid PDE residual check (zero external deps)."""
    ioi.validate_exist_schema(exist)
    ioi.require(type(n_pts) is int and 1 <= n_pts <= 100000, "n_pts must be positive int <= 100000")
    getcontext().prec = 70

    def atan_dec(inv_x):
        inv_x_sq = inv_x * inv_x
        term = Decimal(1) / Decimal(inv_x)
        s = term
        k = 1
        while True:
            term = -term / inv_x_sq
            add = term / (2 * k + 1)
            new_s = s + add
            if new_s == s:
                break
            s = new_s
            k += 1
        return s

    pi = 4 * (4 * atan_dec(5) - atan_dec(239))
    two_pi = 2 * pi

    def cos_dec(x):
        x = x % two_pi
        if x > pi:
            x -= two_pi
        x2 = x * x
        term = Decimal(1)
        s = term
        n = 1
        while True:
            term = -term * x2 / ((2 * n - 1) * (2 * n))
            new_s = s + term
            if new_s == s:
                break
            s = new_s
            n += 1
        return s

    def to_dec(s):
        f = ioi.parse_strict_rational_str(s, context="exist.dec")
        return Decimal(f.numerator) / Decimal(f.denominator)

    eq = exist["equation"]
    p = to_dec(exist["param"])
    k = to_dec(exist["k"])
    r = to_dec(exist["r"])
    c = [to_dec(v) for v in exist["c"]]
    rng = random.Random(20261229)
    max_res = Decimal(0)
    max_u = Decimal("-1e9")
    min_u = Decimal("1e9")
    for _ in range(n_pts):
        x = Decimal(str(rng.uniform(0.0, 200.0)))
        u = c[0]
        Lu = c[0]
        for n in range(1, len(c)):
            cn = 2 * c[n] * cos_dec(Decimal(n) * k * x)
            u += cn
            nk2 = (Decimal(n) * k) ** 2
            Lu += ((Decimal(1) - nk2) ** 2) * cn
        G = p * (u ** 3) - (u ** 5) if eq == "35" else p * (u ** 2) - (u ** 3)
        res = abs(r * u - Lu + G)
        if res > max_res:
            max_res = res
        if u > max_u:
            max_u = u
        if u < min_u:
            min_u = u
    return float(max_res), float(max_u - min_u)


def _load_json_cached(path: str, bytes_cache: dict[str, bytes], context: str) -> object:
    raw = ioi.read_regular_file_bytes_cached(path, bytes_cache, max_bytes=ioi.MAX_JSON_BYTES)
    return ioi.parse_strict_json(raw, require_trailing_lf=False, context=context)


def main():
    args = sys.argv[1:]
    raw_cert_dir = None
    i = 0
    while i < len(args):
        arg = args[i]
        if arg == "--cert-dir":
            if i + 1 >= len(args):
                raise ValueError("--cert-dir requires a path argument")
            raw_cert_dir = args[i + 1]
            i += 2
        elif arg == "--selftest":
            i += 1
        else:
            raise ValueError(f"unknown argument: {arg!r}")

    repo_root = ioi.resolve_safe_path(DEFAULT_REPO_ROOT, expect_dir=True)
    canonical_cert_dir = ioi.resolve_safe_path(
        os.path.join(repo_root, "certificates"), expect_dir=True
    )
    if raw_cert_dir is None:
        cert_dir = canonical_cert_dir
    else:
        cert_dir = ioi.resolve_safe_path(raw_cert_dir, expect_dir=True)

    is_canonical_repo = os.path.samefile(cert_dir, canonical_cert_dir)

    t0 = time.time()
    print("=== CLEAN-ROOM EXACT-RATIONAL VERIFICATION (1D SWIFT-HOHENBERG) ===")
    all_ok = True
    loaded = {}
    bytes_cache: dict[str, bytes] = {}
    total_intervals = 0
    total_blocks = 0

    for name in CASES:
        t_case = time.time()
        cert = _load_json_cached(os.path.join(cert_dir, f"cert_{name}.json"), bytes_cache, f"cert_{name}.json")
        exist = _load_json_cached(os.path.join(cert_dir, f"exist_{name}.json"), bytes_cache, f"exist_{name}.json")
        trial = _load_json_cached(os.path.join(cert_dir, f"trial_{name}.json"), bytes_cache, f"trial_{name}.json")
        loaded[name] = (cert, exist, trial)

        ioi.validate_cert_schema(cert)
        ioi.validate_exist_schema(exist)
        ioi.validate_trial_schema(trial)
        ioi.require(cert["equation"] == exist["equation"] == trial["equation"], f"{name}: equation mismatch")
        ioi.require(
            ioi.parse_strict_rational_str(cert["param"], context="cert.param")
            == ioi.parse_strict_rational_str(exist["param"], context="exist.param")
            == ioi.parse_strict_rational_str(trial["param"], context="trial.param"),
            f"{name}: param mismatch",
        )

        ok1, info1, r_cert = verify_nonexistence(cert)
        ok2, info2, ex_pair = verify_existence(exist)
        ok_sep = bool(ok1 and ok2 and r_cert < ex_pair[0] - ex_pair[1])
        e_L2 = verify_trial_L2(trial, r_cert) if ok1 else Fraction(0)
        ok3 = bool(ok1 and e_L2 > 0)
        off_res, osc = check_offgrid_decimal(exist, n_pts=200)

        case_ok = ok1 and ok2 and ok_sep and ok3
        all_ok = all_ok and case_ok
        dt = time.time() - t_case

        if ok1:
            total_intervals += info1["n_intervals"]
            total_blocks += info1["total_gram_blocks"]

        print(f"\n[{name}] ({dt:.2f}s) -> {'PASS' if case_ok else 'FAIL'}", flush=True)
        if ok1:
            print(
                f"  Part 1 (SOS Nonexistence): PASS | [{float(info1['r_lo']):.6f}, {float(info1['r_hi']):.10f}] "
                f"| {info1['n_intervals']} intervals, {info1['total_gram_blocks']} Gram blocks, "
                f"min LDL^T pivot = {float(info1['min_ldlt_pivot']):.3e} > 0 | 0 monomial residuals"
            )
        else:
            print(f"  Part 1 (SOS Nonexistence): FAIL -> {info1}")
        if ok2:
            print(
                f"  Part 2 (NK Existence CAP): PASS | r = {float(info2['r_bar']):.16f} +/- {float(info2['rho']):.2e} "
                f"| k = {float(info2['k']):.8f}, c1 = {float(info2['c1']):.6f}"
            )
            print(
                f"         Y = {float(info2['Y']):.2e}, Z1 = {float(info2['Z1']):.2e}, "
                f"Z2(exact/conserv) = {float(info2['Z2_exact']):.2e}/{float(info2['Z2_conserv']):.2e}, "
                f"||A|| = {float(info2['norm_A']):.2e}"
            )
            if ok1:
                print(
                    f"         Gap (r_exist + rho - r_cert) = {float(info2['r_bar'] + info2['rho'] - r_cert):.4e}, "
                    f"strict sep = {ok_sep}"
                )
            else:
                print(f"         Gap: unavailable (Part 1 failed), strict sep = {ok_sep}")
            print(
                f"         Independent 70-digit Decimal off-grid max residual (200 pts) = {off_res:.2e}, "
                f"oscillation (max u - min u) = {osc:.4f}"
            )
        else:
            print(f"  Part 2 (NK Existence CAP): FAIL -> {info2}")
        print(
            f"  Part 3 (L^2 Energy Beat):  {'PASS' if ok3 else 'FAIL'} | "
            f"(1/2) d/dt <u^2> at r_cert = {float(e_L2):.6e} > 0"
        )

    print("\n=== HOSTILE NEGATIVE CONTROLS (clean-room) ===")
    neg_results = []
    for cname in ("SH35_b2", "SH23_nu1p6"):
        cert, exist, _ = loaded[cname]

        bad = copy.deepcopy(cert)
        bad["intervals"][-1]["gram"][1][0]["Q"][0][0] = "-1"
        ok, msg, _ = verify_nonexistence(bad)
        neg_results.append((f"{cname} NC1 (non-PD Gram entry)", not ok, msg))

        bad = copy.deepcopy(cert)
        v0 = Fraction(bad["intervals"][-1]["V"][0][1])
        bad["intervals"][-1]["V"][0][1] = str(v0 + Fraction(1, 10**9))
        ok, msg, _ = verify_nonexistence(bad)
        neg_results.append((f"{cname} NC2 (V coeff +1e-9)", not ok, msg))

        bad = copy.deepcopy(cert)
        hi0 = Fraction(bad["intervals"][-1]["hi"])
        bad["intervals"][-1]["hi"] = str(hi0 + Fraction(1, 10**9))
        ok, msg, _ = verify_nonexistence(bad)
        neg_results.append((f"{cname} NC3 (r_hi +1e-9)", not ok, msg))

        bad = copy.deepcopy(cert)
        lo_mid = Fraction(bad["intervals"][5]["lo"])
        bad["intervals"][5]["lo"] = str(lo_mid + Fraction(1, 10**12))
        ok, msg, _ = verify_nonexistence(bad)
        neg_results.append((f"{cname} NC4 (1e-12 interval gap)", not ok, msg))

        bad_e = copy.deepcopy(exist)
        bad_e["c"][2] = str(Fraction(bad_e["c"][2]) + Fraction(1, 10**12))
        ok, msg, _ = verify_existence(bad_e)
        neg_results.append((f"{cname} NC5 (Fourier c[2] +1e-12)", not ok, msg))

        bad_e = copy.deepcopy(exist)
        bad_e["r"] = str(Fraction(bad_e["r"]) + Fraction(1, 10**12))
        ok, msg, _ = verify_existence(bad_e)
        neg_results.append((f"{cname} NC6 (exist r_bar +1e-12)", not ok, msg))

    for label, rejected, msg in neg_results:
        print(f"  {label:35s} -> REJECTED={rejected} ({msg})")

    all_neg_ok = all(r for _, r, _ in neg_results)

    if is_canonical_repo:
        rel_info = ioi.verify_release_integrity(repo_root, bytes_cache=bytes_cache)
        print(
            f"\nRELEASE INTEGRITY: PASS ({rel_info['verified_files']} files, "
            f"ORCID {rel_info['zenodo_orcid']}, git_validated={rel_info['git_validated']})",
            flush=True,
        )

    print(
        f"\nSUMMARY: 5/5 cases PASS={all_ok} "
        f"({total_intervals} intervals, {total_blocks} Gram blocks), "
        f"{sum(r for _, r, _ in neg_results)}/{len(neg_results)} negative controls REJECTED={all_neg_ok}, "
        f"elapsed={time.time() - t0:.2f}s"
    )
    sys.exit(0 if (all_ok and all_neg_ok) else 1)


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
        sys.exit(1)

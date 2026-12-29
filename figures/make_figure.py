#!/usr/bin/env python3
"""Reproduce figures/threshold_certificates.png from the exact JSON certificates.

Requires: numpy, matplotlib (standard scientific Python stack).
Reads exact certificate JSONs from ../certificates/ and writes
threshold_certificates.png into the figures/ directory.
"""
import json
import os
from fractions import Fraction as Fr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.path.normpath(os.path.join(HERE, "..", "certificates"))
OUT_PNG = os.path.join(HERE, "threshold_certificates.png")


def _tools(kind, p, M):
    P = 8 * M
    x = 2 * np.pi * np.arange(P) / P
    n = np.arange(M + 1)
    C = np.cos(np.outer(x, n))
    W = 2 * C.T / P
    W[0] /= 2
    if kind == "35":
        f = (lambda u: p * u**3 - u**5, lambda u: 3 * p * u**2 - 5 * u**4)
    else:
        f = (lambda u: p * u**2 - u**3, lambda u: 2 * p * u - 3 * u**2)
    return n, C, W, f


def _continue_steady(kind, p, a1, k, z, M=16):
    n, C, W, (N, dN) = _tools(kind, p, M)
    L = (1 - k * k * n * n) ** 2
    z = z.copy()
    step = np.zeros_like(z)
    for _ in range(40):
        a = z.copy()
        r = a[1]
        a[1] = a1
        u = C @ a
        F = (L - r) * a - W @ N(u)
        J = np.diag(L - r) - W @ (dN(u)[:, None] * C)
        J[:, 1] = -a
        step = np.linalg.solve(J, F)
        z -= step
        if abs(step).max() < 1e-14:
            break
    return z, abs(step).max()


def main():
    BL, OR, GR = "#2a78d6", "#eb6834", "#1baf7a"
    INK, MUT = "#0b0b0b", "#52514e"
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.edgecolor": "#c3c2b7",
            "xtick.color": MUT,
            "ytick.color": MUT,
            "axes.labelcolor": INK,
            "figure.facecolor": "#fcfcfb",
            "axes.facecolor": "#fcfcfb",
            "axes.unicode_minus": False,
        }
    )

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.9), gridspec_kw=dict(width_ratios=[1, 1, 1.25]))

    panels = (
        (ax[0], "35", 2.0, "SH35_b2", "Cubic-quintic, b = 2", -1.03, -0.80),
        (ax[1], "23", 1.6, "SH23_nu1p6", "Quadratic-cubic, nu = 1.6", -0.66, -0.05),
    )
    for a, kind, p, name, title, lo, hi in panels:
        with open(os.path.join(CERT_DIR, f"exist_{name}.json")) as f:
            E = json.load(f)
        with open(os.path.join(CERT_DIR, f"cert_{name}.json")) as f:
            C = json.load(f)
        k = float(Fr(E["k"]))
        r0 = float(Fr(E["r"]))
        a0 = 2 * float(Fr(E["c"][1]))
        rb = float(Fr(C["intervals"][-1]["hi"]))
        z0 = np.array([float(Fr(c)) * (2 if i else 1) for i, c in enumerate(E["c"][:17])])
        z0[1] = r0

        R, A = [], []
        for sg in (-1, 1):
            z = z0
            q, w = [], []
            for d in np.linspace(0, 0.55 * a0, 60):
                z, err = _continue_steady(kind, p, a0 + sg * d, k, z)
                if err > 1e-9:
                    break
                q.append(z[1])
                w.append(a0 + sg * d)
            R = (q[::-1] + R) if sg < 0 else R + q
            A = (w[::-1] + A) if sg < 0 else A + w

        a.axvspan(lo, rb, color=BL, alpha=0.14, lw=0)
        a.plot(R, A, color=OR, lw=2)
        a.axhline(0, color=INK, lw=2)
        a.plot([r0], [a0], "o", color=OR, ms=8, mec="#fcfcfb", mew=2)
        a.axvline(-p * p / 4, color=MUT, ls=":", lw=1.3)
        a.set_xlim(lo, hi)
        a.set_ylim(-0.05 * a0, 1.75 * a0)
        a.text(
            -p * p / 4 + (hi - lo) * 0.012,
            0.12 * a0,
            "elementary bound\nr = %.2f" % (-p * p / 4),
            color=MUT,
            fontsize=8.5,
        )
        a.annotate(
            "proved periodic state\nr = %.10f" % r0,
            (r0, a0),
            xytext=(r0 + (hi - lo) * (0.03 if kind == "35" else 0.09), a0 * (0.55 if kind == "35" else 0.98)),
            color=INK,
            fontsize=9,
            va="center",
            arrowprops=dict(arrowstyle="-", color=MUT),
        )
        a.text(-p * p / 4 + (hi - lo) * 0.012, 1.62 * a0, "certified: only u = 0", color=INK, fontsize=9.5)
        a.set_xlabel("r")
        a.set_ylabel("first harmonic amplitude")
        a.set_title(title, loc="left", fontsize=11, color=INK)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)

    a = ax[2]
    names = ["SH35_b2", "SH35_b3", "SH23_nu1p6", "SH23_nu1p8", "SH23_nu2"]
    labels = ["SH35, b = 2", "SH35, b = 3", "SH23, nu = 1.6", "SH23, nu = 1.8", "SH23, nu = 2"]
    for i, name in enumerate(names):
        with open(os.path.join(CERT_DIR, f"exist_{name}.json")) as f:
            E = json.load(f)
        with open(os.path.join(CERT_DIR, f"cert_{name}.json")) as f:
            C = json.load(f)
        with open(os.path.join(CERT_DIR, f"trial_{name}.json")) as f:
            T = json.load(f)
        r0 = Fr(E["r"])
        p = Fr(E["param"])
        gaps = [
            float(r0 + p * p / 4),
            float(r0) - T["R"],
            float(r0 - Fr(C["intervals"][-1]["hi"])),
        ]
        a.plot([gaps[2], gaps[0]], [i, i], color="#e1e0d9", lw=2, zorder=1)
        for val, col, mk, lbl in zip(
            gaps,
            (GR, OR, BL),
            "s^o",
            (
                "elementary bound, r = -p^2/4",
                "best pure L2 energy method (numerical)",
                "this work, exact SOS certificate",
            ),
        ):
            a.plot([val], [i], mk, color=col, ms=9, mec="#fcfcfb", mew=1.5, label=lbl if i == 0 else None)
        a.text(gaps[2] * 1.7, i - 0.2, "%.0e" % gaps[2], fontsize=8.5, color=MUT)

    a.set_xscale("log")
    a.set_yticks(range(5))
    a.set_yticklabels(labels, color=INK)
    a.set_xlabel("gap to the proved periodic state (smaller is sharper)")
    a.set_title("Sharpness of nonexistence bounds", loc="left", fontsize=11, color=INK)
    a.legend(loc="lower center", frameon=False, fontsize=8.5, ncol=1)
    a.set_ylim(6.6, -0.6)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)

    fig.suptitle(
        "Swift-Hohenberg equation: two-sided certified threshold for the existence of bounded patterns",
        x=0.01,
        ha="left",
        fontsize=13,
        color=INK,
    )
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=150)


if __name__ == "__main__":
    main()

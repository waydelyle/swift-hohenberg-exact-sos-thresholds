#!/usr/bin/env python3
"""Reproduce figures/threshold_certificates.png from the exact JSON certificates.

Requires: numpy, matplotlib, Pillow (standard scientific Python stack).
Reads exact certificate JSONs from ../certificates/, validates repository
integrity and strict PNG structure, and publishes atomically via dir_fd.

Note on byte-level PNG reproducibility:
The shipped canonical figures/threshold_certificates.png (2550x833, 8-bit
indexed palette, 57,279 bytes, pinned SHA-256
c88393984f47552a871d0ffa5e8c1f860639cbbea63eceb983d23f25540865b6) was saved as
an indexed-palette PNG, whereas matplotlib fig.savefig(..., dpi=150) produces
an environment-dependent 2250x735 RGBA PNG (~163 KB) whose exact zlib/FreeType
bytes vary across matplotlib/Pillow versions. Shipped PNG checks enforce the
strict 150 KB cap and pinned SHA-256; freshly rendered matplotlib outputs are
validated structurally and via Pillow under GENERATED_PNG_MAX_BYTES.

Usage:
    python3 figures/make_figure.py [--check-only] [--selftest]
                                   [--output-dir DIR | -o PATH]
                                   [--cert-dir PATH]
"""
import sys

sys.dont_write_bytecode = True

import hashlib
import io
import math
import os
import secrets
import stat
import struct
import tempfile
import unicodedata
import zlib
from fractions import Fraction as Fr

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT_DEFAULT = os.path.normpath(os.path.join(_HERE, ".."))
_VERIF_DIR = os.path.normpath(os.path.join(_REPO_ROOT_DEFAULT, "verification"))
if _VERIF_DIR not in sys.path:
    sys.path.insert(0, _VERIF_DIR)

import io_integrity as ioi
import verify as _proof_verify

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

CANONICAL_PNG_NAME = "threshold_certificates.png"
CANONICAL_PNG_SHA256 = ioi.IMMUTABLE_RELEASE_SHA256[ioi.CANONICAL_PNG_REL]


def _tools(kind, p, M):
    ioi.require(type(kind) is str and kind in ("35", "23"), "invalid equation kind")
    ioi.require(type(p) is float and math.isfinite(p) and p > 0.0, "p must be positive finite float")
    ioi.require(type(M) is int and 2 <= M <= 512, "M must be int in [2, 512]")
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
    ioi.require(type(a1) is float and math.isfinite(a1), "a1 must be finite float")
    ioi.require(type(k) is float and math.isfinite(k) and k > 0.0, "k must be positive finite float")
    ioi.require(isinstance(z, np.ndarray) and z.shape == (M + 1,), "z must be length M+1 array")
    ioi.require(bool(np.all(np.isfinite(z))), "z entries must be finite")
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
        if float(np.abs(step).max()) < 1e-14:
            break
    return z, float(np.abs(step).max())


def validate_png_pillow(
    data: bytes,
    *,
    expected_width: int,
    expected_height: int,
    num_palette: int,
) -> None:
    """Validate PNG with Pillow verify(), full load(), and indexed palette bounds."""
    ioi.require(type(data) is bytes, "PNG input must be bytes")
    try:
        with Image.open(io.BytesIO(data)) as img:
            ioi.require(img.format == "PNG", "Pillow detected non-PNG format")
            img.verify()
        with Image.open(io.BytesIO(data)) as img2:
            ioi.require(img2.format == "PNG", "Pillow detected non-PNG format on load")
            ioi.require(
                img2.size == (expected_width, expected_height),
                "Pillow image dimensions mismatch IHDR",
            )
            img2.load()
            if img2.mode == "P":
                pal = img2.getpalette()
                ioi.require(
                    pal is not None and len(pal) >= 3 and len(pal) % 3 == 0,
                    "Pillow indexed PNG missing valid palette",
                )
                pal_entries = len(pal) // 3
                ioi.require(pal_entries == num_palette, "Pillow palette length mismatch")
                extrema = img2.getextrema()
                ioi.require(
                    type(extrema) is tuple and len(extrema) == 2,
                    "Pillow unexpected extrema for indexed PNG",
                )
                lo_idx, hi_idx = extrema
                ioi.require(
                    type(lo_idx) is int
                    and type(hi_idx) is int
                    and 0 <= lo_idx
                    and hi_idx < pal_entries,
                    "Pillow indexed pixel out of palette bounds",
                )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"Pillow PNG validation failed: {exc}") from exc


def validate_png_full(data: bytes, *, max_bytes: int = ioi.CANONICAL_PNG_MAX_BYTES) -> dict[str, int]:
    """Run both pure-stdlib structural PNG validation and Pillow verification."""
    info = ioi.validate_png_bytes(data, max_bytes=max_bytes)
    validate_png_pillow(
        data,
        expected_width=info["width"],
        expected_height=info["height"],
        num_palette=info["num_palette"],
    )
    return info


class BoundOutputTarget:
    """Validated and dir_fd-bound output destination created before preflight/rendering."""

    def __init__(
        self,
        *,
        ancestor_fd: int,
        ancestor_path: str,
        ancestor_dev_ino: tuple[int, int],
        tail_dirs: tuple[str, ...],
        final_name: str,
        is_canonical_regen: bool,
        protected_inodes: set[tuple[int, int]],
    ) -> None:
        self.ancestor_fd = ancestor_fd
        self.ancestor_path = ancestor_path
        self.ancestor_dev_ino = ancestor_dev_ino
        self.tail_dirs = tail_dirs
        self.final_name = final_name
        self.is_canonical_regen = is_canonical_regen
        self.protected_inodes = protected_inodes
        self._closed = False

    def display_path(self) -> str:
        parts = [self.ancestor_path, *self.tail_dirs, self.final_name]
        return os.path.join(*parts)

    def close(self) -> None:
        if not self._closed:
            os.close(self.ancestor_fd)
            self._closed = True

    def __enter__(self) -> "BoundOutputTarget":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()

    def publish_bytes(self, png_bytes: bytes) -> str:
        """Publish validated PNG bytes atomically via dir_fd + O_EXCL + os.replace."""
        ioi.require(not self._closed, "output target descriptor already closed")
        ioi.require(type(png_bytes) is bytes and len(png_bytes) > 0, "png_bytes must be non-empty bytes")

        fst = os.fstat(self.ancestor_fd)
        ioi.require(
            stat.S_ISDIR(fst.st_mode) and (fst.st_dev, fst.st_ino) == self.ancestor_dev_ino,
            "bound output ancestor directory identity changed",
        )

        dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
        cur_fd = self.ancestor_fd
        opened_fds: list[int] = []
        tmp_name: str | None = None
        try:
            for comp in self.tail_dirs:
                ioi.require(not ioi.is_git_component(comp), "forbidden .git component in output tail")
                try:
                    os.mkdir(comp, 0o755, dir_fd=cur_fd)
                except FileExistsError:
                    pass
                next_fd = os.open(comp, dir_flags, dir_fd=cur_fd)
                opened_fds.append(next_fd)
                cur_fd = next_fd

            self._check_dest_slot(cur_fd)

            open_flags = (
                os.O_WRONLY
                | os.O_CREAT
                | os.O_EXCL
                | getattr(os, "O_NOFOLLOW", 0)
            )
            tmp_fd = -1
            for _ in range(32):
                cand = f".tmp_fig_{os.getpid()}_{secrets.token_hex(8)}.png"
                try:
                    tmp_fd = os.open(cand, open_flags, 0o644, dir_fd=cur_fd)
                    tmp_name = cand
                    break
                except FileExistsError:
                    continue
            ioi.require(tmp_fd >= 0 and tmp_name is not None, "could not create staging file")

            try:
                view = memoryview(png_bytes)
                written = 0
                while written < len(png_bytes):
                    n = os.write(tmp_fd, view[written:])
                    ioi.require(n > 0, "short write while staging PNG")
                    written += n
                os.fsync(tmp_fd)
            finally:
                os.close(tmp_fd)

            self._check_dest_slot(cur_fd)
            os.replace(tmp_name, self.final_name, src_dir_fd=cur_fd, dst_dir_fd=cur_fd)
            tmp_name = None
            return self.display_path()
        except Exception:
            if tmp_name is not None:
                try:
                    os.unlink(tmp_name, dir_fd=cur_fd)
                except OSError:
                    pass
            raise
        finally:
            for fd in reversed(opened_fds):
                try:
                    os.close(fd)
                except OSError:
                    pass

    def _check_dest_slot(self, target_dir_fd: int) -> None:
        try:
            st = os.lstat(self.final_name, dir_fd=target_dir_fd)
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"cannot lstat destination {self.final_name!r}: {exc}") from exc
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISREG(st.st_mode):
            raise ValueError(f"destination exists and is not a regular non-symlink file: {self.final_name!r}")
        if (st.st_dev, st.st_ino) in self.protected_inodes:
            raise ValueError("destination is hardlinked to a protected repository file")


def _rel_components_if_inside_repo(dir_path: str, repo_root: str) -> list[str] | None:
    """Walk upward via os.path.samefile to test repo containment robustly on any FS."""
    cur = dir_path
    rev_parts: list[str] = []
    while True:
        if os.path.samefile(cur, repo_root):
            rev_parts.reverse()
            return rev_parts
        parent = os.path.dirname(cur)
        if not parent or parent == cur:
            return None
        rev_parts.append(os.path.basename(cur))
        cur = parent


def _open_bound_dir(path: str) -> tuple[int, tuple[int, int]]:
    try:
        lst = os.lstat(path)
    except OSError as exc:
        raise ValueError(f"cannot lstat directory {path!r}: {exc}") from exc
    if stat.S_ISLNK(lst.st_mode) or not stat.S_ISDIR(lst.st_mode):
        raise ValueError(f"expected real non-symlink directory: {path!r}")
    dir_flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, dir_flags)
    except OSError as exc:
        raise ValueError(f"cannot open directory {path!r}: {exc}") from exc
    try:
        fst = os.fstat(fd)
        if not stat.S_ISDIR(fst.st_mode) or fst.st_dev != lst.st_dev or fst.st_ino != lst.st_ino:
            raise ValueError(f"directory identity changed during bind: {path!r}")
        return fd, (fst.st_dev, fst.st_ino)
    except Exception:
        os.close(fd)
        raise


def bind_output_target(
    repo_root: str,
    *,
    raw_output_dir: str | None = None,
    raw_output: str | None = None,
    is_canonical_inputs: bool = True,
) -> BoundOutputTarget:
    """Validate and dir_fd-bind the output target BEFORE preflight and rendering."""
    ioi.require(
        not (raw_output_dir is not None and raw_output is not None),
        "--output-dir and -o/--output are mutually exclusive",
    )
    resolved_root = ioi.resolve_safe_path(repo_root, expect_dir=True)

    if raw_output_dir is None and raw_output is None:
        dir_ancestor = ioi.resolve_safe_path(
            os.path.join(resolved_root, "figures"), expect_dir=True, reject_git_component=True
        )
        dir_tail = ()
        final_name = CANONICAL_PNG_NAME
    elif raw_output_dir is not None:
        anc, tail, _ = ioi.resolve_safe_path_parts(
            raw_output_dir,
            allow_missing_tail=True,
            expect_dir=True,
            reject_git_component=True,
        )
        dir_ancestor = anc
        dir_tail = tail
        final_name = CANONICAL_PNG_NAME
    else:
        raw_out = raw_output
        ioi.require(type(raw_out) is str, "output path must be str")
        anc, tail, trailing_slash = ioi.resolve_safe_path_parts(
            raw_out,
            allow_missing_tail=True,
            expect_dir=None,
            reject_git_component=True,
        )
        if trailing_slash:
            if len(tail) == 0:
                ioi.resolve_safe_path(anc, expect_dir=True, reject_git_component=True)
            dir_ancestor = anc
            dir_tail = tail
            final_name = CANONICAL_PNG_NAME
        else:
            last_comp = tail[-1] if len(tail) > 0 else os.path.basename(anc)
            is_png_name = unicodedata.normalize("NFC", last_comp).lower().endswith(".png")
            if is_png_name:
                if len(tail) == 0:
                    st = os.lstat(anc)
                    ioi.require(
                        not stat.S_ISLNK(st.st_mode) and stat.S_ISREG(st.st_mode),
                        f"existing file destination must be regular non-symlink file: {raw_out!r}",
                    )
                    parent_dir = os.path.dirname(anc) or "/"
                    dir_ancestor = ioi.resolve_safe_path(
                        parent_dir, expect_dir=True, reject_git_component=True
                    )
                    dir_tail = ()
                    final_name = os.path.basename(anc)
                else:
                    ioi.resolve_safe_path(anc, expect_dir=True, reject_git_component=True)
                    dir_ancestor = anc
                    dir_tail = tail[:-1]
                    final_name = tail[-1]
            else:
                if len(tail) == 0:
                    ioi.resolve_safe_path(anc, expect_dir=True, reject_git_component=True)
                dir_ancestor = anc
                dir_tail = tail
                final_name = CANONICAL_PNG_NAME

    ioi.require(
        type(final_name) is str
        and len(final_name) > 0
        and final_name not in (".", "..")
        and "/" not in final_name
        and not ioi.is_git_component(final_name),
        f"invalid output filename: {final_name!r}",
    )
    ioi.require(
        unicodedata.normalize("NFC", final_name).lower().endswith(".png"),
        f"output filename must end with .png: {final_name!r}",
    )
    for comp in dir_tail:
        ioi.require(not ioi.is_git_component(comp), "forbidden .git component in output path")
    for seg in dir_ancestor.split("/"):
        if seg:
            ioi.require(not ioi.is_git_component(seg), "forbidden .git component in output ancestor")

    anc_fd, anc_dev_ino = _open_bound_dir(dir_ancestor)
    try:
        rel_in_repo = _rel_components_if_inside_repo(dir_ancestor, resolved_root)
        is_canonical_regen = False
        if rel_in_repo is not None:
            full_rel = [*rel_in_repo, *dir_tail, final_name]
            norm_rel = tuple(unicodedata.normalize("NFC", c).lower() for c in full_rel)
            ioi.require(
                norm_rel == ("figures", CANONICAL_PNG_NAME),
                f"refusing to write non-canonical path inside repository: {'/'.join(full_rel)!r}",
            )
            ioi.require(
                is_canonical_inputs,
                "canonical in-repo figure regeneration requires canonical repository inputs",
            )
            canonical_figures_dir = ioi.resolve_safe_path(
                os.path.join(resolved_root, "figures"),
                expect_dir=True,
                reject_git_component=True,
            )
            new_fd, new_dev_ino = _open_bound_dir(canonical_figures_dir)
            os.close(anc_fd)
            anc_fd = new_fd
            anc_dev_ino = new_dev_ino
            dir_ancestor = canonical_figures_dir
            dir_tail = ()
            final_name = CANONICAL_PNG_NAME
            is_canonical_regen = True

        protected_inodes = ioi.collect_protected_repo_inodes(
            resolved_root, exclude_canonical_png=is_canonical_regen
        )

        target = BoundOutputTarget(
            ancestor_fd=anc_fd,
            ancestor_path=dir_ancestor,
            ancestor_dev_ino=anc_dev_ino,
            tail_dirs=dir_tail,
            final_name=final_name,
            is_canonical_regen=is_canonical_regen,
            protected_inodes=protected_inodes,
        )
        if len(dir_tail) == 0:
            target._check_dest_slot(anc_fd)
        return target
    except Exception:
        os.close(anc_fd)
        raise


def _load_case_bundle(cert_dir: str, name: str, bytes_cache: dict[str, bytes]):
    cert_raw = ioi.read_regular_file_bytes_cached(
        os.path.join(cert_dir, f"cert_{name}.json"), bytes_cache, max_bytes=ioi.MAX_JSON_BYTES
    )
    exist_raw = ioi.read_regular_file_bytes_cached(
        os.path.join(cert_dir, f"exist_{name}.json"), bytes_cache, max_bytes=ioi.MAX_JSON_BYTES
    )
    trial_raw = ioi.read_regular_file_bytes_cached(
        os.path.join(cert_dir, f"trial_{name}.json"), bytes_cache, max_bytes=ioi.MAX_JSON_BYTES
    )
    C = ioi.parse_strict_json(cert_raw, require_trailing_lf=False, context=f"cert_{name}.json")
    E = ioi.parse_strict_json(exist_raw, require_trailing_lf=False, context=f"exist_{name}.json")
    T = ioi.parse_strict_json(trial_raw, require_trailing_lf=False, context=f"trial_{name}.json")
    ioi.validate_cert_schema(C)
    ioi.validate_exist_schema(E)
    ioi.validate_trial_schema(T)
    ioi.require(C["equation"] == E["equation"] == T["equation"], f"{name}: equation mismatch")
    ioi.require(
        ioi.parse_strict_rational_str(C["param"], context="C.param")
        == ioi.parse_strict_rational_str(E["param"], context="E.param")
        == ioi.parse_strict_rational_str(T["param"], context="T.param"),
        f"{name}: param mismatch",
    )
    errors: list[str] = []
    def _collect_err(*parts: object) -> None:
        errors.append(" ".join(str(p) for p in parts))
    a = _proof_verify.part1(C, _collect_err)
    ioi.require(
        a is not None,
        f"{name}: Part 1 SOS nonexistence proof failed"
        + (f" ({errors[0]})" if errors else ""),
    )
    b = _proof_verify.part2(E, _collect_err)
    ioi.require(
        b is not None,
        f"{name}: Part 2 NK existence proof failed"
        + (f" ({errors[-1]})" if errors else ""),
    )
    ioi.require(a[1] < b[0] - b[1], f"{name}: strict threshold separation failed")
    e_rate = _proof_verify.part3(T, a[1])
    ioi.require(e_rate > 0, f"{name}: Part 3 L2 energy beat failed")
    return C, E, T


def render_figure_bytes(cert_dir: str, *, bytes_cache: dict[str, bytes] | None = None) -> bytes:
    """Render the publication overview figure into validated PNG bytes in memory."""
    cache = {} if bytes_cache is None else bytes_cache
    bundles = {}
    for name in ioi.REPO_CASES:
        bundles[name] = _load_case_bundle(cert_dir, name, cache)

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
    try:
        panels = (
            (ax[0], "35", 2.0, "SH35_b2", "Cubic-quintic, b = 2", -1.03, -0.80),
            (ax[1], "23", 1.6, "SH23_nu1p6", "Quadratic-cubic, nu = 1.6", -0.66, -0.05),
        )
        for a, kind, p, name, title, lo, hi in panels:
            C, E, _ = bundles[name]
            k = float(ioi.parse_strict_rational_str(E["k"], context="E.k"))
            r0 = float(ioi.parse_strict_rational_str(E["r"], context="E.r"))
            a0 = 2.0 * float(ioi.parse_strict_rational_str(E["c"][1], context="E.c[1]"))
            rb = float(ioi.parse_strict_rational_str(C["intervals"][-1]["hi"], context="C.hi"))
            ioi.require(all(math.isfinite(x) for x in (k, r0, a0, rb)), f"{name}: non-finite plot scalar")
            z0 = np.array(
                [
                    float(ioi.parse_strict_rational_str(c, context="E.c")) * (2 if i else 1)
                    for i, c in enumerate(E["c"][:17])
                ],
                dtype=float,
            )
            z0[1] = r0

            R, A = [], []
            for sg in (-1, 1):
                z = z0
                q, w = [], []
                for d in np.linspace(0, 0.55 * a0, 60):
                    z, err = _continue_steady(kind, p, float(a0 + sg * d), k, z)
                    if err > 1e-9:
                        break
                    q.append(float(z[1]))
                    w.append(float(a0 + sg * d))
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
                xytext=(
                    r0 + (hi - lo) * (0.03 if kind == "35" else 0.09),
                    a0 * (0.55 if kind == "35" else 0.98),
                ),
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
        names = list(ioi.REPO_CASES)
        labels = ["SH35, b = 2", "SH35, b = 3", "SH23, nu = 1.6", "SH23, nu = 1.8", "SH23, nu = 2"]
        for i, name in enumerate(names):
            C, E, T = bundles[name]
            r0 = ioi.parse_strict_rational_str(E["r"], context="E.r")
            p = ioi.parse_strict_rational_str(E["param"], context="E.param")
            r_cert = ioi.parse_strict_rational_str(C["intervals"][-1]["hi"], context="C.hi")
            gaps = [
                float(r0 + p * p / 4),
                float(r0) - T["R"],
                float(r0 - r_cert),
            ]
            ioi.require(all(math.isfinite(g) and g > 0.0 for g in gaps), f"{name}: non-positive gap")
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
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=150)
        png_bytes = buf.getvalue()
    finally:
        plt.close(fig)

    validate_png_full(png_bytes, max_bytes=ioi.GENERATED_PNG_MAX_BYTES)
    return png_bytes


def _make_png_chunk(ctype: bytes, cdata: bytes) -> bytes:
    crc = zlib.crc32(ctype + cdata) & 0xFFFFFFFF
    return struct.pack(">I", len(cdata)) + ctype + cdata + struct.pack(">I", crc)


def _build_minimal_png(
    *,
    width: int = 2,
    height: int = 2,
    bit_depth: int = 8,
    color_type: int = 3,
    plte: bytes | None = b"\x00\x00\x00\xff\xff\xff",
    scanlines: bytes | None = None,
    extra_before_idat: list[tuple[bytes, bytes]] | None = None,
    extra_between_idat: list[tuple[bytes, bytes]] | None = None,
    trailing: bytes = b"",
    iend_payload: bytes = b"",
    zlib_trailing: bytes = b"",
) -> bytes:
    ihdr = struct.pack(">IIBBBBB", width, height, bit_depth, color_type, 0, 0, 0)
    if scanlines is None:
        samples = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[color_type]
        row_bytes = (width * samples * bit_depth + 7) // 8
        scanlines = b"".join(b"\x00" + b"\x00" * row_bytes for _ in range(height))
    comp = zlib.compress(scanlines) + zlib_trailing
    parts = [b"\x89PNG\r\n\x1a\n", _make_png_chunk(b"IHDR", ihdr)]
    if plte is not None:
        parts.append(_make_png_chunk(b"PLTE", plte))
    if extra_before_idat:
        for ct, cd in extra_before_idat:
            parts.append(_make_png_chunk(ct, cd))
    if extra_between_idat:
        mid = max(1, len(comp) // 2)
        parts.append(_make_png_chunk(b"IDAT", comp[:mid]))
        for ct, cd in extra_between_idat:
            parts.append(_make_png_chunk(ct, cd))
        parts.append(_make_png_chunk(b"IDAT", comp[mid:]))
    else:
        parts.append(_make_png_chunk(b"IDAT", comp))
    parts.append(_make_png_chunk(b"IEND", iend_payload))
    parts.append(trailing)
    return b"".join(parts)


def run_selftest(repo_root: str) -> None:
    """Run comprehensive self-tests for PNG validation, path safety, and generation."""
    bytes_cache: dict[str, bytes] = {}
    rel_info = ioi.verify_release_integrity(repo_root, bytes_cache=bytes_cache)
    shipped_png = bytes_cache[ioi.resolve_safe_path(os.path.join(repo_root, ioi.CANONICAL_PNG_REL))]
    validate_png_full(shipped_png, max_bytes=ioi.CANONICAL_PNG_MAX_BYTES)
    ioi.require(
        hashlib.sha256(shipped_png).hexdigest() == CANONICAL_PNG_SHA256,
        "shipped canonical PNG SHA-256 mismatch",
    )

    # 1. Valid minimal indexed PNG passes full validation
    valid_png = _build_minimal_png()
    validate_png_full(valid_png, max_bytes=ioi.CANONICAL_PNG_MAX_BYTES)

    # 2. Malformed PNG negative controls
    bad_png_cases = [
        ("bad_magic", b"NOTAPNG!" + valid_png[8:]),
        ("bad_chunk_type", _build_minimal_png(extra_before_idat=[(b"tEX1", b"x")])),
        ("bad_crc", valid_png[:-1] + bytes([valid_png[-1] ^ 0xFF])),
        ("dup_ihdr", _build_minimal_png(extra_before_idat=[(b"IHDR", struct.pack(">IIBBBBB", 2, 2, 8, 3, 0, 0, 0))])),
        ("unknown_critical", _build_minimal_png(extra_before_idat=[(b"AbCd", b"1234")])),
        ("plte_on_gray", _build_minimal_png(color_type=0, plte=b"\x00\x00\x00")),
        ("plte_too_large_indexed", _build_minimal_png(bit_depth=1, color_type=3, plte=b"\x00\x00\x00" * 3)),
        ("noncontiguous_idat", _build_minimal_png(extra_between_idat=[(b"tEXt", b"a\x00b")])),
        ("zlib_unused_data", _build_minimal_png(zlib_trailing=b"EXTRA")),
        ("bad_scanline_len", _build_minimal_png(scanlines=b"\x00\x00\x00")),
        ("bad_filter_byte", _build_minimal_png(scanlines=b"\x09\x00\x00\x00\x00\x00")),
        ("nonempty_iend", _build_minimal_png(iend_payload=b"x")),
        ("trailing_after_iend", _build_minimal_png(trailing=b"\x00")),
        ("palette_oob", _build_minimal_png(scanlines=b"\x00\x05\x00\x00\x00\x00")),
    ]
    for label, payload in bad_png_cases:
        rejected = False
        try:
            validate_png_full(payload, max_bytes=ioi.CANONICAL_PNG_MAX_BYTES)
        except ValueError:
            rejected = True
        ioi.require(rejected, f"selftest PNG negative case {label} was not rejected")

    # Over-limit size rejection
    rejected_size = False
    try:
        validate_png_full(valid_png, max_bytes=len(valid_png) - 1)
    except ValueError:
        rejected_size = True
    ioi.require(rejected_size, "selftest PNG size cap was not enforced")

    # 3. Path safety & atomic publishing tests in isolated temp directory
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_resolved = ioi.resolve_safe_path(tmpdir, expect_dir=True)
        sentinel = os.path.join(tmp_resolved, "sentinel.png")
        with open(sentinel, "wb") as fh:
            fh.write(b"SENTINEL")

        # Symlink target
        sym_out = os.path.join(tmp_resolved, "sym_out.png")
        os.symlink(sentinel, sym_out)

        # Existing dir named .png
        dir_as_png = os.path.join(tmp_resolved, "dir_as.png")
        os.mkdir(dir_as_png)

        # Existing FIFO
        fifo_out = os.path.join(tmp_resolved, "fifo_out.png")
        os.mkfifo(fifo_out)

        # Existing external .git and .GIT directories
        ext_git = os.path.join(tmp_resolved, ".git")
        os.mkdir(ext_git)
        ext_git_sub = os.path.join(ext_git, "sub")
        os.mkdir(ext_git_sub)
        ext_git_upper = os.path.join(tmp_resolved, "holder")
        os.mkdir(ext_git_upper)
        ext_git_cap = os.path.join(ext_git_upper, ".GIT")
        os.mkdir(ext_git_cap)

        # Hardlink to protected repo file (skip if cross-device EXDEV)
        hardlink_path = os.path.join(tmp_resolved, "hl_readme.png")
        hardlink_created = False
        try:
            os.link(os.path.join(repo_root, "README.md"), hardlink_path)
            hardlink_created = True
        except OSError:
            pass

        reject_targets = [
            ("symlink_target", {"raw_output": sym_out}),
            ("dir_at_png", {"raw_output": dir_as_png}),
            ("fifo_target", {"raw_output": fifo_out}),
            ("trailing_slash_file", {"raw_output": sentinel + "/"}),
            ("dot_on_file", {"raw_output": sentinel + "/."}),
            ("ext_dotgit", {"raw_output_dir": ext_git}),
            ("ext_dotgit_sub", {"raw_output_dir": ext_git_sub}),
            ("ext_dotGIT", {"raw_output_dir": ext_git_cap}),
            ("inrepo_noncanonical", {"raw_output": os.path.join(repo_root, "figures", "other.png")}),
        ]
        if hardlink_created:
            reject_targets.append(("hardlink_protected", {"raw_output": hardlink_path}))

        for label, kwargs in reject_targets:
            rejected = False
            try:
                with bind_output_target(repo_root, **kwargs):
                    pass
            except ValueError:
                rejected = True
            ioi.require(rejected, f"selftest path case {label} was not rejected")

        # Verify sentinel untouched
        ioi.require(
            ioi.read_regular_file_bytes(sentinel) == b"SENTINEL",
            "selftest sentinel file was modified",
        )

        # 4. End-to-end render + atomic publish to external temp dir
        out_dir = os.path.join(tmp_resolved, "rendered", "nested")
        cert_dir = ioi.resolve_safe_path(os.path.join(repo_root, "certificates"), expect_dir=True)
        with bind_output_target(repo_root, raw_output_dir=out_dir, is_canonical_inputs=True) as target:
            png_bytes = render_figure_bytes(cert_dir, bytes_cache=bytes_cache)
            published = target.publish_bytes(png_bytes)
        written = ioi.read_regular_file_bytes(published, max_bytes=ioi.GENERATED_PNG_MAX_BYTES)
        ioi.require(written == png_bytes, "selftest written PNG bytes mismatch")
        validate_png_full(written, max_bytes=ioi.GENERATED_PNG_MAX_BYTES)

    print(
        f"SELFTEST PASS: release integrity ({rel_info['verified_files']} files, "
        f"ORCID {rel_info['zenodo_orcid']}), {len(bad_png_cases) + 1} PNG negative controls, "
        f"{len(reject_targets)} path safety controls, and end-to-end render verified.",
        flush=True,
    )


def parse_cli_args(argv: list[str]) -> dict[str, object]:
    """Parse raw CLI strings without premature pathlib normalization."""
    check_only = False
    selftest = False
    raw_output_dir: str | None = None
    raw_output: str | None = None
    raw_cert_dir: str | None = None
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--check-only":
            check_only = True
            i += 1
        elif arg == "--selftest":
            selftest = True
            i += 1
        elif arg == "--output-dir":
            ioi.require(i + 1 < len(argv), "--output-dir requires a path argument")
            ioi.require(raw_output_dir is None, "duplicate --output-dir option")
            raw_output_dir = argv[i + 1]
            i += 2
        elif arg in ("-o", "--output"):
            ioi.require(i + 1 < len(argv), f"{arg} requires a path argument")
            ioi.require(raw_output is None, "duplicate -o/--output option")
            raw_output = argv[i + 1]
            i += 2
        elif arg == "--cert-dir":
            ioi.require(i + 1 < len(argv), "--cert-dir requires a path argument")
            ioi.require(raw_cert_dir is None, "duplicate --cert-dir option")
            raw_cert_dir = argv[i + 1]
            i += 2
        else:
            raise ValueError(f"unknown argument: {arg!r}")

    ioi.require(
        not (raw_output_dir is not None and raw_output is not None),
        "--output-dir and -o/--output cannot both be specified",
    )
    return {
        "check_only": check_only,
        "selftest": selftest,
        "raw_output_dir": raw_output_dir,
        "raw_output": raw_output,
        "raw_cert_dir": raw_cert_dir,
    }


def main(argv: list[str] | None = None) -> None:
    opts = parse_cli_args(sys.argv[1:] if argv is None else argv)
    repo_root = ioi.resolve_safe_path(_REPO_ROOT_DEFAULT, expect_dir=True)
    canonical_cert_dir = ioi.resolve_safe_path(
        os.path.join(repo_root, "certificates"), expect_dir=True
    )

    if opts["raw_cert_dir"] is None:
        cert_dir = canonical_cert_dir
    else:
        cert_dir = ioi.resolve_safe_path(opts["raw_cert_dir"], expect_dir=True)
    is_canonical_inputs = os.path.samefile(cert_dir, canonical_cert_dir)

    if opts["selftest"]:
        ioi.require(is_canonical_inputs, "--selftest requires canonical repository inputs")
        run_selftest(repo_root)
        return

    if opts["check_only"]:
        if opts["raw_output_dir"] is not None or opts["raw_output"] is not None:
            with bind_output_target(
                repo_root,
                raw_output_dir=opts["raw_output_dir"],
                raw_output=opts["raw_output"],
                is_canonical_inputs=is_canonical_inputs,
            ):
                pass
        bytes_cache: dict[str, bytes] = {}
        if is_canonical_inputs:
            rel_info = ioi.verify_release_integrity(repo_root, bytes_cache=bytes_cache)
            for name in ioi.REPO_CASES:
                _load_case_bundle(cert_dir, name, bytes_cache)
            shipped_png = bytes_cache[
                ioi.resolve_safe_path(os.path.join(repo_root, ioi.CANONICAL_PNG_REL))
            ]
            png_info = validate_png_full(shipped_png, max_bytes=ioi.CANONICAL_PNG_MAX_BYTES)
            print(
                f"CHECK-ONLY PASS: {rel_info['verified_files']} files, 5 proofs verified, "
                f"ORCID {rel_info['zenodo_orcid']}, "
                f"PNG {png_info['width']}x{png_info['height']} ({png_info['byte_size']} bytes).",
                flush=True,
            )
        else:
            for name in ioi.REPO_CASES:
                _load_case_bundle(cert_dir, name, bytes_cache)
            print(f"CHECK-ONLY PASS: validated and proved 5 certificate bundles in {cert_dir}.", flush=True)
        return

    # 1. Validate & bind output directory BEFORE preflight and BEFORE rendering
    with bind_output_target(
        repo_root,
        raw_output_dir=opts["raw_output_dir"],
        raw_output=opts["raw_output"],
        is_canonical_inputs=is_canonical_inputs,
    ) as target:
        # 2. Preflight validation (single-read bytes_cache)
        bytes_cache = {}
        if is_canonical_inputs:
            ioi.verify_release_integrity(
                repo_root,
                bytes_cache=bytes_cache,
                allow_missing_canonical_png=target.is_canonical_regen,
            )
            canonical_png_abs = os.path.join(repo_root, ioi.CANONICAL_PNG_REL)
            if canonical_png_abs in bytes_cache:
                validate_png_full(bytes_cache[canonical_png_abs], max_bytes=ioi.CANONICAL_PNG_MAX_BYTES)

        # 3. Render into memory + full PNG structural & Pillow validation
        png_bytes = render_figure_bytes(cert_dir, bytes_cache=bytes_cache)
        rendered_sha = hashlib.sha256(png_bytes).hexdigest()

        # 4. Protect immutable canonical PNG: only publish canonical path on exact pinned bytes
        if target.is_canonical_regen and rendered_sha != CANONICAL_PNG_SHA256:
            raise ValueError(
                f"Rendered PNG SHA-256 ({rendered_sha}) does not match pinned immutable "
                f"canonical PNG ({CANONICAL_PNG_SHA256}); refusing to overwrite "
                f"{ioi.CANONICAL_PNG_REL}. Use --output-dir DIR or -o PATH outside the "
                f"repository to write freshly rendered output."
            )

        # 5. Atomic dir_fd-relative publication
        out_path = target.publish_bytes(png_bytes)
        match_note = (
            "matches pinned SHA-256"
            if rendered_sha == CANONICAL_PNG_SHA256
            else "validated external matplotlib RGBA output"
        )
        print(
            f"Wrote {out_path} ({len(png_bytes)} bytes, sha256={rendered_sha[:16]}..., {match_note}).",
            flush=True,
        )


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
        sys.exit(1)

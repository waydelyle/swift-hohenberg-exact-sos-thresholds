#!/usr/bin/env python3
"""Pure-stdlib I/O, strict JSON, path safety, PNG, and release integrity helpers.

Provides non-blocking raw-byte regular-file I/O, strict UTF-8 LF-only text
decoding, single hooked JSON parsing, raw-component POSIX path validation,
closed-schema metadata and certificate checks, strict .git validation,
pure-stdlib PNG structural verification, and SHA256SUMS/immutable-digest checks.
"""
import sys

sys.dont_write_bytecode = True

import hashlib
import json
import math
import os
import re
import stat
import struct
import unicodedata
import zlib
from fractions import Fraction

REPO_CASES = ("SH35_b2", "SH35_b3", "SH23_nu1p6", "SH23_nu1p8", "SH23_nu2")

CANONICAL_PNG_REL = "figures/threshold_certificates.png"
CANONICAL_PNG_MAX_BYTES = 150 * 1024
GENERATED_PNG_MAX_BYTES = 512 * 1024
MAX_JSON_BYTES = 32 * 1024 * 1024
MAX_TEXT_BYTES = 4 * 1024 * 1024
MAX_JSON_DEPTH = 64
MAX_SCALAR_LEN = 4096

IMMUTABLE_RELEASE_SHA256 = {
    ".gitignore": "3f96914871f8076d91f9fc78dae08ce7a201f8802979c0fa7a877a898ae5dedc",
    "LICENSE": "87139eeaa93ec7b45b301588027b7eac36bbdf2a43389ce15e93724649624c5b",
    "README.md": "d04fecaf75912e7d2bc48c50c77710ff147cff5850e6680341a2bd8601ddfa7e",
    "certificates/cert_SH23_nu1p6.json": "9d3567ad1bcd162b97b3d4d949c6be68ccac2e774b7c12165b6756b08268973f",
    "certificates/cert_SH23_nu1p8.json": "78375db811ce1b0265af616e91ab9e3324eb9854b9122560b118785613e8ab8f",
    "certificates/cert_SH23_nu2.json": "0b602857c6d34b35116859806cf251cfe97bc46dff589fde968d43a62707fc7f",
    "certificates/cert_SH35_b2.json": "385ffc6b0a851a6f8ebdf431a1a05b202476a1ff5b22c731423b28576873b1ce",
    "certificates/cert_SH35_b3.json": "045c8d6b8970b2d2ce1998ceaf10fb6eff1f7f1621634914aa3c04983bb5f8a0",
    "certificates/exist_SH23_nu1p6.json": "48dc27cc17ba0645c9b0d43fce8e7c7d7d9015b8954b9a0c4a64667beb9df747",
    "certificates/exist_SH23_nu1p8.json": "e43a1be3648a2bd56e2170cf55e58f8d1dadf735acedcdb8b17cc8e5cda5bf98",
    "certificates/exist_SH23_nu2.json": "c427fca16aefe6f3498d81ec2e1e531261f1ca8149e284634567f70f2e0021a5",
    "certificates/exist_SH35_b2.json": "e21ef96419a663a8e04fe7522a86f94a35f1d997bb3bfa772e1a4b7a0b799cbb",
    "certificates/exist_SH35_b3.json": "270fc5c07251dd421959a7326d191371eb7019ca0ea0f627d457dd4c145372bb",
    "certificates/trial_SH23_nu1p6.json": "0723c32d4de866c8730fd076941b44d4c980407832c668f60629577b565f29da",
    "certificates/trial_SH23_nu1p8.json": "adb9affe1600b93d7bb58f08e5fa77c03663ae41cd05794e78b9857325d33390",
    "certificates/trial_SH23_nu2.json": "f77e7733e742de353463f705b2b096b356afb90c5933b670a30a340f73f349c0",
    "certificates/trial_SH35_b2.json": "fd56aa85f8905112ce70f80fd1df3923c23f3a38ed5b120fa61743e59c0beae9",
    "certificates/trial_SH35_b3.json": "8ed31def672ecd5975dcb657c664784649fe66a33649b5a5aeab9aaaf4547b34",
    "figures/threshold_certificates.png": "c88393984f47552a871d0ffa5e8c1f860639cbbea63eceb983d23f25540865b6",
    "paper/summary.md": "f4ccf5a48edc3c3eae956c2e84ff5eb9d6aea31a52b574f10fbae3afeddb7e1e",
}

EXPECTED_REPO_FILES = frozenset(IMMUTABLE_RELEASE_SHA256) | frozenset(
    {
        ".zenodo.json",
        "SHA256SUMS",
        "figures/make_figure.py",
        "verification/clean_verify.py",
        "verification/io_integrity.py",
        "verification/verify.py",
    }
)

EXPECTED_REPO_DIRS = frozenset({"certificates", "figures", "paper", "verification"})

LF_TERMINATED_TEXT_FILES = frozenset(
    {
        ".gitignore",
        ".zenodo.json",
        "LICENSE",
        "README.md",
        "SHA256SUMS",
        "figures/make_figure.py",
        "paper/summary.md",
        "verification/clean_verify.py",
        "verification/io_integrity.py",
        "verification/verify.py",
    }
)

EXPECTED_CREATOR_NAME = "Lyle, Wayde"
EXPECTED_CREATOR_ORCID = "0009-0002-3379-4540"

_FORBIDDEN_TEXT_CHARS = frozenset(
    {
        "\x00",
        "\r",
        "\x0b",
        "\x0c",
        "\x1c",
        "\x1d",
        "\x1e",
        "\x85",
        "\u2028",
        "\u2029",
        "\ufeff",
    }
)

_RATIONAL_RE = re.compile(r"\A(?:0|-?[1-9][0-9]*)(?:/[1-9][0-9]*)?\Z", re.ASCII)
_HEX_FLOAT_RE = re.compile(r"\A-?0x[0-9a-f]+\.[0-9a-f]+p[+-][0-9]+\Z", re.ASCII)
_ORCID_RE = re.compile(r"\A[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]\Z", re.ASCII)
_SHA256_LINE_RE = re.compile(r"\A([0-9a-f]{64})  (.+)\Z", re.ASCII)
_GIT_SHA1_RE = re.compile(r"\A[0-9a-f]{40}\Z", re.ASCII)
_GIT_OBJ_FANOUT_RE = re.compile(r"\A[0-9a-f]{2}\Z", re.ASCII)
_GIT_OBJ_REST_RE = re.compile(r"\A[0-9a-f]{38}\Z", re.ASCII)
_GIT_PACK_FILE_RE = re.compile(
    r"\Apack-[0-9a-f]{40}\.(?:pack|idx|rev|bitmap|mtimes)\Z", re.ASCII
)
_GIT_GRAPH_FILE_RE = re.compile(r"\Agraph-[0-9a-f]{40}\.graph\Z", re.ASCII)

_GIT_ALLOWED_TOP_FILES = frozenset(
    {
        "HEAD",
        "config",
        "description",
        "index",
        "packed-refs",
        "COMMIT_EDITMSG",
        "FETCH_HEAD",
        "ORIG_HEAD",
        "MERGE_HEAD",
        "MERGE_MSG",
        "MERGE_MODE",
        "AUTO_MERGE",
        "CHERRY_PICK_HEAD",
        "REVERT_HEAD",
        "BISECT_LOG",
        "shallow",
    }
)
_GIT_ALLOWED_TOP_DIRS = frozenset(
    {
        "hooks",
        "info",
        "logs",
        "objects",
        "refs",
        "branches",
        "rr-cache",
    }
)
_GIT_ALLOWED_OBJECTS_INFO_FILES = frozenset(
    {"packs", "alternates", "http-alternates", "commit-graph"}
)
_GIT_ALLOWED_OBJECTS_INFO_DIRS = frozenset({"commit-graphs"})

_PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
_PNG_CRITICAL_CHUNKS = frozenset({b"IHDR", b"PLTE", b"IDAT", b"IEND"})
_PNG_VALID_DEPTHS = {
    0: frozenset({1, 2, 4, 8, 16}),
    2: frozenset({8, 16}),
    3: frozenset({1, 2, 4, 8}),
    4: frozenset({8, 16}),
    6: frozenset({8, 16}),
}
_PNG_SAMPLES_PER_PIXEL = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}
_ADAM7_PASSES = (
    (0, 0, 8, 8),
    (4, 0, 8, 8),
    (0, 4, 4, 8),
    (2, 0, 4, 4),
    (0, 2, 2, 4),
    (1, 0, 2, 2),
    (0, 1, 1, 2),
)


def require(cond: object, msg: str) -> None:
    """Always-on invariant check raising ValueError even under -O/-OO."""
    if not cond:
        raise ValueError(msg)


def python_subprocess_flags() -> list[str]:
    """Return bytecode/optimization flags matching the active Python interpreter."""
    flags = ["-B"]
    if sys.flags.optimize >= 2:
        flags.append("-OO")
    elif sys.flags.optimize == 1:
        flags.append("-O")
    return flags


def is_git_component(name: str) -> bool:
    """Return True iff path component normalizes case-insensitively to '.git'."""
    require(type(name) is str, "path component must be str")
    return unicodedata.normalize("NFC", name).lower() == ".git"


def validate_strict_text(text: str, *, allow_lf: bool = True, context: str = "text") -> None:
    """Reject control line breaks, BOM, NUL, CR, and unpaired UTF-16 surrogates."""
    require(type(text) is str, f"{context}: expected str")
    for ch in text:
        code = ord(ch)
        if ch in _FORBIDDEN_TEXT_CHARS:
            raise ValueError(f"{context}: forbidden character U+{code:04X}")
        if not allow_lf and ch == "\n":
            raise ValueError(f"{context}: unexpected newline")
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(f"{context}: unpaired UTF-16 surrogate U+{code:04X}")


def decode_strict_utf8_lf(
    raw: bytes,
    *,
    require_trailing_lf: bool = True,
    allow_empty: bool = False,
    context: str = "file",
) -> str:
    """Decode raw bytes as strict UTF-8 rejecting BOM, CR, NUL, and exotic breaks."""
    require(type(raw) is bytes, f"{context}: expected bytes")
    if raw.startswith(b"\xef\xbb\xbf") or raw.startswith(b"\xff\xfe") or raw.startswith(b"\xfe\xff"):
        raise ValueError(f"{context}: byte-order mark is forbidden")
    if b"\x00" in raw:
        raise ValueError(f"{context}: NUL byte is forbidden")
    if b"\r" in raw:
        raise ValueError(f"{context}: CR byte is forbidden")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{context}: invalid UTF-8: {exc}") from exc
    validate_strict_text(text, allow_lf=True, context=context)
    if not allow_empty:
        require(len(text) > 0, f"{context}: empty content is forbidden")
    if require_trailing_lf:
        require(text.endswith("\n"), f"{context}: missing required trailing LF")
    return text


def _reject_json_constant(token: str) -> object:
    raise ValueError(f"forbidden JSON constant: {token!r}")


def _parse_strict_json_float(token: str) -> float:
    require(type(token) is str and len(token) <= MAX_SCALAR_LEN, "JSON float literal too long")
    val = float(token)
    if not math.isfinite(val):
        raise ValueError("JSON float overflow")
    if val == 0.0:
        if math.copysign(1.0, val) < 0.0 or token.startswith("-"):
            raise ValueError("JSON negative zero float is forbidden")
        mantissa = token.split("e")[0].split("E")[0]
        if any(ch in "123456789" for ch in mantissa):
            raise ValueError("JSON float underflow to zero")
    return val


def _parse_strict_json_int(token: str) -> int:
    require(type(token) is str and len(token) <= MAX_SCALAR_LEN, "JSON integer literal too long")
    if token.startswith("-0"):
        raise ValueError("JSON negative zero integer is forbidden")
    return int(token)


def _reject_duplicate_json_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, val in pairs:
        validate_strict_text(key, allow_lf=True, context="json key")
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = val
    return out


def _validate_json_tree(root: object, *, context: str = "json") -> None:
    stack: list[tuple[object, int]] = [(root, 0)]
    while stack:
        node, depth = stack.pop()
        if depth > MAX_JSON_DEPTH:
            raise ValueError(f"{context}: nesting depth exceeds {MAX_JSON_DEPTH}")
        t = type(node)
        if t is dict:
            for k, v in node.items():
                validate_strict_text(k, allow_lf=True, context=f"{context} key")
                stack.append((v, depth + 1))
        elif t is list:
            for item in node:
                stack.append((item, depth + 1))
        elif t is str:
            validate_strict_text(node, allow_lf=True, context=f"{context} string")
        elif t is float:
            if not math.isfinite(node):
                raise ValueError(f"{context}: non-finite float")
            if node == 0.0 and math.copysign(1.0, node) < 0.0:
                raise ValueError(f"{context}: negative zero float")
        elif t in (int, bool, type(None)):
            pass
        else:
            raise ValueError(f"{context}: unsupported JSON node type {t.__name__}")


def parse_strict_json(
    raw_or_text: bytes | str,
    *,
    require_trailing_lf: bool = False,
    context: str = "json",
) -> object:
    """Single hooked strict JSON parser rejecting NaN/Inf/-0/underflow/dups/surrogates."""
    if type(raw_or_text) is bytes:
        text = decode_strict_utf8_lf(
            raw_or_text,
            require_trailing_lf=require_trailing_lf,
            allow_empty=False,
            context=context,
        )
    elif type(raw_or_text) is str:
        validate_strict_text(raw_or_text, allow_lf=True, context=context)
        require(len(raw_or_text) > 0, f"{context}: empty JSON")
        if require_trailing_lf:
            require(raw_or_text.endswith("\n"), f"{context}: missing required trailing LF")
        text = raw_or_text
    else:
        raise ValueError(f"{context}: expected bytes or str")

    try:
        parsed = json.loads(
            text,
            parse_constant=_reject_json_constant,
            parse_float=_parse_strict_json_float,
            parse_int=_parse_strict_json_int,
            object_pairs_hook=_reject_duplicate_json_keys,
        )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"{context}: JSON parse error: {exc}") from exc

    _validate_json_tree(parsed, context=context)
    return parsed


def dump_strict_json(obj: object, *, indent: int | None = 2) -> str:
    """Serialize JSON with allow_nan=False and strict tree validation."""
    _validate_json_tree(obj, context="json_dump")
    return json.dumps(obj, indent=indent, allow_nan=False)


def _check_non_symlink_dir(path: str, label: str) -> os.stat_result:
    try:
        st = os.lstat(path)
    except OSError as exc:
        raise ValueError(f"{label}: cannot lstat {path!r}: {exc}") from exc
    if stat.S_ISLNK(st.st_mode):
        raise ValueError(f"{label}: symlink forbidden at {path!r}")
    if not stat.S_ISDIR(st.st_mode):
        raise ValueError(f"{label}: expected directory at {path!r}")
    return st


def _maybe_resolve_darwin_root_link(comp: str) -> str | None:
    if sys.platform != "darwin" or comp not in ("tmp", "var", "etc"):
        return None
    cand = "/" + comp
    try:
        st = os.lstat(cand)
    except OSError as exc:
        raise ValueError(f"cannot lstat {cand!r}: {exc}") from exc
    if not stat.S_ISLNK(st.st_mode):
        return None
    target = os.readlink(cand)
    if target not in (f"private/{comp}", f"/private/{comp}"):
        raise ValueError(f"unexpected macOS root symlink target for {cand!r}")
    _check_non_symlink_dir("/private", "root")
    resolved = f"/private/{comp}"
    _check_non_symlink_dir(resolved, "root")
    return resolved


def resolve_safe_path_parts(
    raw_path: str,
    *,
    base_dir: str | None = None,
    allow_missing_tail: bool = False,
    expect_dir: bool | None = None,
    reject_git_component: bool = False,
) -> tuple[str, tuple[str, ...], bool]:
    """Walk raw POSIX path components before any lexical collapsing.

    Returns (existing_ancestor, pending_tail, trailing_slash).
    Rejects symlinks (except macOS /tmp, /var, /etc leading OS links) and
    requires a non-symlink directory before every '.', '..', trailing '/',
    or descent step.
    """
    require(type(raw_path) is str, "path must be str")
    require(len(raw_path) > 0, "path must not be empty")
    validate_strict_text(raw_path, allow_lf=False, context="path")

    trailing_slash = raw_path.endswith("/")
    is_abs = raw_path.startswith("/")

    if is_abs:
        cur = "/"
        _check_non_symlink_dir("/", "path")
        raw_parts = raw_path.split("/")[1:]
    else:
        raw_base = os.getcwd() if base_dir is None else base_dir
        require(type(raw_base) is str and raw_base.startswith("/"), "base_dir must be absolute str")
        cur, base_tail, _ = resolve_safe_path_parts(
            raw_base,
            allow_missing_tail=False,
            expect_dir=True,
            reject_git_component=reject_git_component,
        )
        require(len(base_tail) == 0, "base_dir must exist")
        raw_parts = raw_path.split("/")

    pending: list[str] = []
    in_missing_tail = False
    n_parts = len(raw_parts)

    for idx, comp in enumerate(raw_parts):
        if reject_git_component and comp and is_git_component(comp):
            raise ValueError(f"forbidden .git component in path: {raw_path!r}")

        if comp == "":
            # Consecutive slash or trailing slash requires a directory before descending
            if not in_missing_tail:
                _check_non_symlink_dir(cur, "path")
            else:
                if idx != n_parts - 1:
                    raise ValueError(f"empty component in missing path tail: {raw_path!r}")
                if expect_dir is False:
                    raise ValueError(f"trailing slash forbidden for file path: {raw_path!r}")
            continue

        if comp == ".":
            if in_missing_tail:
                raise ValueError(f"dot component in missing tail: {raw_path!r}")
            _check_non_symlink_dir(cur, "path")
            continue

        if comp == "..":
            if in_missing_tail:
                raise ValueError(f"parent traversal in missing tail: {raw_path!r}")
            _check_non_symlink_dir(cur, "path")
            cur = os.path.dirname(cur) or "/"
            _check_non_symlink_dir(cur, "path")
            if reject_git_component:
                for seg in cur.split("/"):
                    if seg and is_git_component(seg):
                        raise ValueError(f"forbidden .git ancestor in path: {raw_path!r}")
            continue

        if not in_missing_tail:
            _check_non_symlink_dir(cur, "path")
            if cur == "/":
                darwin_resolved = _maybe_resolve_darwin_root_link(comp)
                if darwin_resolved is not None:
                    cur = darwin_resolved
                    continue
            cand = "/" + comp if cur == "/" else cur + "/" + comp
            try:
                st = os.lstat(cand)
            except FileNotFoundError:
                if not allow_missing_tail:
                    raise ValueError(f"path does not exist: {raw_path!r}")
                in_missing_tail = True
                pending.append(comp)
                continue
            except OSError as exc:
                raise ValueError(f"cannot lstat {cand!r}: {exc}") from exc

            if stat.S_ISLNK(st.st_mode):
                raise ValueError(f"symlink forbidden in path: {raw_path!r}")
            cur = cand
        else:
            pending.append(comp)

    if reject_git_component:
        for seg in cur.split("/"):
            if seg and is_git_component(seg):
                raise ValueError(f"forbidden .git component in resolved path: {raw_path!r}")

    if trailing_slash:
        if expect_dir is False:
            raise ValueError(f"trailing slash forbidden for file path: {raw_path!r}")
        if not in_missing_tail:
            _check_non_symlink_dir(cur, "path")

    if not in_missing_tail:
        if expect_dir is True:
            _check_non_symlink_dir(cur, "path")
        elif expect_dir is False:
            try:
                st = os.lstat(cur)
            except OSError as exc:
                raise ValueError(f"cannot lstat {cur!r}: {exc}") from exc
            if stat.S_ISLNK(st.st_mode) or not stat.S_ISREG(st.st_mode):
                raise ValueError(f"expected regular non-symlink file: {raw_path!r}")

    return cur, tuple(pending), trailing_slash


def resolve_safe_path(
    raw_path: str,
    *,
    base_dir: str | None = None,
    expect_dir: bool | None = None,
    reject_git_component: bool = False,
) -> str:
    """Resolve an existing POSIX path strictly without symlinks or dot-on-file."""
    resolved, pending, _ = resolve_safe_path_parts(
        raw_path,
        base_dir=base_dir,
        allow_missing_tail=False,
        expect_dir=expect_dir,
        reject_git_component=reject_git_component,
    )
    require(len(pending) == 0, f"path does not exist: {raw_path!r}")
    return resolved


def read_regular_file_bytes(
    path_str: str,
    *,
    max_bytes: int | None = None,
    base_dir: str | None = None,
) -> bytes:
    """Non-blocking regular-file read immune to symlinks, FIFOs, and devices."""
    resolved = resolve_safe_path(path_str, base_dir=base_dir, expect_dir=False)
    try:
        st = os.lstat(resolved)
    except OSError as exc:
        raise ValueError(f"cannot lstat {path_str!r}: {exc}") from exc
    if stat.S_ISLNK(st.st_mode) or not stat.S_ISREG(st.st_mode):
        raise ValueError(f"not a regular file: {path_str!r}")

    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(resolved, flags)
    except OSError as exc:
        raise ValueError(f"cannot open regular file {path_str!r}: {exc}") from exc

    try:
        fst = os.fstat(fd)
        if not stat.S_ISREG(fst.st_mode):
            raise ValueError(f"opened descriptor is not a regular file: {path_str!r}")
        if fst.st_dev != st.st_dev or fst.st_ino != st.st_ino:
            raise ValueError(f"file identity changed during open: {path_str!r}")
        if max_bytes is not None and fst.st_size > max_bytes:
            raise ValueError(f"file exceeds maximum allowed size ({max_bytes} bytes): {path_str!r}")

        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            total += len(chunk)
            if max_bytes is not None and total > max_bytes:
                raise ValueError(
                    f"file read exceeded maximum allowed size ({max_bytes} bytes): {path_str!r}"
                )
            chunks.append(chunk)
        return b"".join(chunks)
    finally:
        os.close(fd)


def read_regular_file_bytes_cached(
    path_str: str,
    bytes_cache: dict[str, bytes],
    *,
    max_bytes: int | None = None,
    base_dir: str | None = None,
) -> bytes:
    """Single-read cached regular-file byte loader keyed by canonical resolved path."""
    require(type(bytes_cache) is dict, "bytes_cache must be dict")
    resolved = resolve_safe_path(path_str, base_dir=base_dir, expect_dir=False)
    cached = bytes_cache.get(resolved)
    if cached is not None:
        if max_bytes is not None and len(cached) > max_bytes:
            raise ValueError(f"cached file exceeds maximum allowed size ({max_bytes} bytes)")
        return cached
    data = read_regular_file_bytes(resolved, max_bytes=max_bytes)
    bytes_cache[resolved] = data
    return data


def parse_strict_rational_str(val: object, *, context: str = "rational") -> Fraction:
    """Parse an exact rational string matching canonical integer or integer/pos-int syntax."""
    require(type(val) is str, f"{context}: expected rational string")
    require(len(val) <= MAX_SCALAR_LEN, f"{context}: rational string exceeds length limit")
    if not _RATIONAL_RE.fullmatch(val):
        raise ValueError(f"{context}: invalid rational string syntax")
    return Fraction(val)


def parse_strict_hex_float_str(val: object, *, context: str = "hex_float") -> Fraction:
    """Parse an exact IEEE-754 hex-float string into an exact Fraction."""
    require(type(val) is str, f"{context}: expected hex-float string")
    require(len(val) <= 256, f"{context}: hex-float string exceeds length limit")
    if not _HEX_FLOAT_RE.fullmatch(val):
        raise ValueError(f"{context}: invalid hex-float string syntax")
    fval = float.fromhex(val)
    if not math.isfinite(fval):
        raise ValueError(f"{context}: non-finite hex float")
    num, den = fval.as_integer_ratio()
    return Fraction(num, den)


def validate_monomial(m: object, *, require_nonzero: bool = False, context: str = "monomial") -> tuple[int, int, int, int]:
    """Validate a 4-tuple/list of nonnegative exact ints (rejecting bools)."""
    require(type(m) in (list, tuple) and len(m) == 4, f"{context}: expected 4-element sequence")
    e0, e1, e2, e3 = m
    for idx, e in enumerate((e0, e1, e2, e3)):
        require(type(e) is int and e >= 0 and e <= 1000, f"{context}[{idx}]: expected bounded nonnegative int")
    if require_nonzero:
        require(e0 + e1 + e2 + e3 > 0, f"{context}: constant term (0,0,0,0) forbidden")
    return (e0, e1, e2, e3)


def validate_cert_schema(cert: object) -> None:
    """Validate closed schema and scalar types of a cert_*.json structure."""
    require(type(cert) is dict, "cert must be a dict")
    require(
        set(cert.keys()) == {"equation", "param", "halfweight", "intervals"},
        "cert: closed schema key mismatch",
    )
    eq = cert["equation"]
    require(type(eq) is str and eq in ("35", "23"), "cert: invalid equation")
    p = parse_strict_rational_str(cert["param"], context="cert.param")
    require(p > 0, "cert.param must be positive")
    hw = cert["halfweight"]
    require(type(hw) is int and hw >= 1 and hw <= 1000, "cert.halfweight must be positive int")
    intervals = cert["intervals"]
    require(type(intervals) is list and len(intervals) >= 1, "cert.intervals must be non-empty list")

    expected_iv_keys = {"lo", "hi", "s", "V", "gram"}
    expected_g_keys = {"basis", "Q"}

    for idx, iv in enumerate(intervals):
        require(type(iv) is dict and set(iv.keys()) == expected_iv_keys, f"cert.intervals[{idx}]: closed schema mismatch")
        parse_strict_rational_str(iv["lo"], context=f"cert.intervals[{idx}].lo")
        parse_strict_rational_str(iv["hi"], context=f"cert.intervals[{idx}].hi")
        parse_strict_rational_str(iv["s"], context=f"cert.intervals[{idx}].s")

        v_terms = iv["V"]
        require(type(v_terms) is list and len(v_terms) >= 1, f"cert.intervals[{idx}].V must be non-empty list")
        seen_v: set[tuple[int, int, int, int]] = set()
        for tidx, entry in enumerate(v_terms):
            require(type(entry) in (list, tuple) and len(entry) == 2, f"cert.intervals[{idx}].V[{tidx}]: expected pair")
            mon = validate_monomial(entry[0], require_nonzero=True, context=f"cert.intervals[{idx}].V[{tidx}][0]")
            require(mon not in seen_v, f"cert.intervals[{idx}].V[{tidx}]: duplicate monomial")
            seen_v.add(mon)
            parse_strict_rational_str(entry[1], context=f"cert.intervals[{idx}].V[{tidx}][1]")

        grams = iv["gram"]
        require(type(grams) is list and len(grams) == 2, f"cert.intervals[{idx}].gram must have length 2")
        for end_idx, gset in enumerate(grams):
            require(type(gset) is list and len(gset) >= 1, f"cert.intervals[{idx}].gram[{end_idx}] must be non-empty list")
            for bidx, g in enumerate(gset):
                require(type(g) is dict and set(g.keys()) == expected_g_keys, f"cert gram block closed schema mismatch")
                basis = g["basis"]
                require(type(basis) is list and len(basis) >= 1, "gram.basis must be non-empty list")
                n = len(basis)
                seen_b: set[tuple[int, int, int, int]] = set()
                for m in basis:
                    mon = validate_monomial(m, require_nonzero=False, context="gram.basis")
                    require(mon not in seen_b, "gram.basis contains duplicate monomial")
                    seen_b.add(mon)
                q_tri = g["Q"]
                require(type(q_tri) is list and len(q_tri) == n, "gram.Q row count mismatch")
                for i, row in enumerate(q_tri):
                    require(type(row) is list and len(row) == i + 1, "gram.Q lower-triangle row length mismatch")
                    for val in row:
                        parse_strict_rational_str(val, context="gram.Q")


def validate_exist_schema(exist: object) -> None:
    """Validate closed schema and scalar types of an exist_*.json structure."""
    require(type(exist) is dict, "exist must be a dict")
    require(
        set(exist.keys()) == {"equation", "param", "k", "r", "c", "M", "radius", "A"},
        "exist: closed schema key mismatch",
    )
    eq = exist["equation"]
    require(type(eq) is str and eq in ("35", "23"), "exist: invalid equation")
    p = parse_strict_rational_str(exist["param"], context="exist.param")
    require(p > 0, "exist.param must be positive")
    parse_strict_rational_str(exist["k"], context="exist.k")
    parse_strict_rational_str(exist["r"], context="exist.r")
    parse_strict_rational_str(exist["radius"], context="exist.radius")

    m_val = exist["M"]
    require(type(m_val) is int and 1 <= m_val <= 10000, "exist.M must be bounded positive int")

    c_list = exist["c"]
    require(type(c_list) is list and len(c_list) >= 2, "exist.c must be list of length >= 2")
    for idx, v in enumerate(c_list):
        parse_strict_rational_str(v, context=f"exist.c[{idx}]")

    a_mat = exist["A"]
    require(type(a_mat) is list and len(a_mat) == m_val + 1, "exist.A row count must equal M + 1")
    for ridx, row in enumerate(a_mat):
        require(type(row) is list and len(row) == m_val + 1, f"exist.A[{ridx}] col count must equal M + 1")
        for val in row:
            parse_strict_hex_float_str(val, context=f"exist.A[{ridx}]")


def validate_trial_schema(trial: object) -> None:
    """Validate closed schema and scalar types of a trial_*.json structure."""
    require(type(trial) is dict, "trial must be a dict")
    require(
        set(trial.keys()) == {"equation", "param", "k", "c", "R"},
        "trial: closed schema key mismatch",
    )
    eq = trial["equation"]
    require(type(eq) is str and eq in ("35", "23"), "trial: invalid equation")
    p = parse_strict_rational_str(trial["param"], context="trial.param")
    require(p > 0, "trial.param must be positive")
    k = parse_strict_rational_str(trial["k"], context="trial.k")
    require(k > 0, "trial.k must be positive")
    c_list = trial["c"]
    require(type(c_list) is list and len(c_list) >= 2, "trial.c must be list of length >= 2")
    for idx, v in enumerate(c_list):
        parse_strict_rational_str(v, context=f"trial.c[{idx}]")
    r_num = trial["R"]
    require(type(r_num) is float and math.isfinite(r_num), "trial.R must be finite float")


def validate_orcid(orcid: object) -> str:
    """Validate ASCII ORCID format and ISO 7064 MOD 11-2 check digit."""
    require(type(orcid) is str, "ORCID must be str")
    if not _ORCID_RE.fullmatch(orcid):
        raise ValueError("ORCID format invalid (expected ASCII NNNN-NNNN-NNNN-NNNC)")
    digits = orcid.replace("-", "")
    total = 0
    for ch in digits[:-1]:
        total = (total + (ord(ch) - ord("0"))) * 2
    remainder = total % 11
    result = (12 - remainder) % 11
    expected = "X" if result == 10 else str(result)
    require(digits[-1] == expected, "ORCID ISO 7064 MOD 11-2 checksum mismatch")
    return orcid


def validate_zenodo_bytes(raw: bytes) -> dict[str, object]:
    """Validate closed-schema .zenodo.json with ORCID ISO 7064 MOD 11-2 check."""
    data = parse_strict_json(raw, require_trailing_lf=True, context=".zenodo.json")
    require(type(data) is dict, ".zenodo.json root must be object")
    expected_keys = {"title", "upload_type", "license", "creators", "description", "keywords"}
    require(set(data.keys()) == expected_keys, ".zenodo.json closed schema key mismatch")

    title = data["title"]
    require(type(title) is str and len(title.strip()) > 0 and title == title.strip(), ".zenodo.json invalid title")
    require(data["upload_type"] == "dataset", ".zenodo.json upload_type must be 'dataset'")
    require(data["license"] == "MIT", ".zenodo.json license must be 'MIT'")

    desc = data["description"]
    require(type(desc) is str and len(desc.strip()) > 0, ".zenodo.json invalid description")

    keywords = data["keywords"]
    require(type(keywords) is list and len(keywords) >= 1, ".zenodo.json keywords must be non-empty list")
    seen_kw: set[str] = set()
    for kw in keywords:
        require(type(kw) is str and len(kw.strip()) > 0 and kw == kw.strip(), ".zenodo.json invalid keyword")
        require(kw not in seen_kw, ".zenodo.json duplicate keyword")
        seen_kw.add(kw)

    creators = data["creators"]
    require(type(creators) is list and len(creators) == 1, ".zenodo.json must have exactly one creator")
    creator = creators[0]
    require(
        type(creator) is dict and set(creator.keys()) == {"name", "affiliation", "orcid"},
        ".zenodo.json creator closed schema mismatch",
    )
    require(creator["name"] == EXPECTED_CREATOR_NAME, ".zenodo.json creator name mismatch")
    aff = creator["affiliation"]
    require(type(aff) is str and len(aff.strip()) > 0, ".zenodo.json invalid affiliation")
    orcid = validate_orcid(creator["orcid"])
    require(orcid == EXPECTED_CREATOR_ORCID, ".zenodo.json creator ORCID mismatch")
    return data


def _paeth_predictor(a: int, b: int, c: int) -> int:
    p = a + b - c
    pa = abs(p - a)
    pb = abs(p - b)
    pc = abs(p - c)
    if pa <= pb and pa <= pc:
        return a
    if pb <= pc:
        return b
    return c


def _unfilter_scanline(
    filt: int,
    raw_row: bytes,
    prev_row: bytearray,
    bpp: int,
) -> bytearray:
    n = len(raw_row)
    cur = bytearray(n)
    if filt == 0:
        cur[:] = raw_row
    elif filt == 1:
        for i in range(n):
            left = cur[i - bpp] if i >= bpp else 0
            cur[i] = (raw_row[i] + left) & 0xFF
    elif filt == 2:
        for i in range(n):
            cur[i] = (raw_row[i] + prev_row[i]) & 0xFF
    elif filt == 3:
        for i in range(n):
            left = cur[i - bpp] if i >= bpp else 0
            up = prev_row[i]
            cur[i] = (raw_row[i] + ((left + up) >> 1)) & 0xFF
    elif filt == 4:
        for i in range(n):
            left = cur[i - bpp] if i >= bpp else 0
            up = prev_row[i]
            up_left = prev_row[i - bpp] if i >= bpp else 0
            cur[i] = (raw_row[i] + _paeth_predictor(left, up, up_left)) & 0xFF
    else:
        raise ValueError(f"invalid PNG scanline filter byte: {filt}")
    return cur


def _check_indexed_palette_bounds(
    raw_scanlines: bytes,
    width: int,
    height: int,
    bit_depth: int,
    interlace: int,
    num_palette: int,
) -> None:
    passes = ((0, 0, 1, 1),) if interlace == 0 else _ADAM7_PASSES
    offset = 0
    mask = (1 << bit_depth) - 1
    pixels_per_byte = 8 // bit_depth

    for x0, y0, dx, dy in passes:
        pw = (width - x0 + dx - 1) // dx
        ph = (height - y0 + dy - 1) // dy
        if pw <= 0 or ph <= 0:
            continue
        row_bytes = (pw * bit_depth + 7) // 8
        prev = bytearray(row_bytes)
        for _ in range(ph):
            filt = raw_scanlines[offset]
            offset += 1
            raw_row = raw_scanlines[offset : offset + row_bytes]
            offset += row_bytes
            cur = _unfilter_scanline(filt, raw_row, prev, 1)
            prev = cur
            if bit_depth == 8:
                if cur and max(cur) >= num_palette:
                    raise ValueError("PNG indexed pixel exceeds PLTE palette entry count")
            else:
                remaining = pw
                for byte_val in cur:
                    count = pixels_per_byte if remaining >= pixels_per_byte else remaining
                    for shift_idx in range(count):
                        shift = 8 - bit_depth * (shift_idx + 1)
                        idx = (byte_val >> shift) & mask
                        if idx >= num_palette:
                            raise ValueError("PNG indexed pixel exceeds PLTE palette entry count")
                    remaining -= count
    require(offset == len(raw_scanlines), "PNG indexed scanline offset mismatch")


def validate_png_bytes(data: bytes, *, max_bytes: int = CANONICAL_PNG_MAX_BYTES) -> dict[str, int]:
    """Pure-stdlib full structural PNG validator (magic, CRC32, IHDR, PLTE, IDAT, zlib, IEND)."""
    require(type(data) is bytes, "PNG input must be bytes")
    require(type(max_bytes) is int and max_bytes >= 67, "invalid max_bytes")
    require(len(data) <= max_bytes, f"PNG exceeds maximum allowed size ({max_bytes} bytes)")
    require(len(data) >= 8 + 12 + 13 + 12, "PNG truncated before minimal chunks")
    require(data[:8] == _PNG_MAGIC, "invalid PNG magic header")

    pos = 8
    total_len = len(data)
    saw_ihdr = False
    saw_plte = False
    saw_idat = False
    idat_ended = False
    saw_iend = False
    width = 0
    height = 0
    bit_depth = 0
    color_type = 0
    interlace = 0
    num_palette = 0
    idat_parts: list[bytes] = []

    while pos < total_len:
        require(not saw_iend, "PNG has trailing bytes after IEND")
        require(pos + 12 <= total_len, "PNG truncated chunk header")
        chunk_len = struct.unpack(">I", data[pos : pos + 4])[0]
        require(chunk_len <= 0x7FFFFFFF, "PNG chunk length exceeds 2^31 - 1")
        chunk_end = pos + 12 + chunk_len
        require(chunk_end <= total_len, "PNG chunk payload truncated")

        ctype = data[pos + 4 : pos + 8]
        for b in ctype:
            if not ((65 <= b <= 90) or (97 <= b <= 122)):
                raise ValueError("PNG chunk type must match [A-Za-z]{4}")

        cdata = data[pos + 8 : pos + 8 + chunk_len]
        stored_crc = struct.unpack(">I", data[pos + 8 + chunk_len : chunk_end])[0]
        calc_crc = zlib.crc32(ctype + cdata) & 0xFFFFFFFF
        require(stored_crc == calc_crc, "PNG chunk CRC32 mismatch")

        if not saw_ihdr:
            require(ctype == b"IHDR", "first PNG chunk must be IHDR")
            require(chunk_len == 13, "PNG IHDR must be exactly 13 bytes")
            width, height, bit_depth, color_type, comp, filt_m, interlace = struct.unpack(
                ">IIBBBBB", cdata
            )
            require(1 <= width <= 16384 and 1 <= height <= 16384, "PNG dimensions out of range")
            require(width * height <= 64_000_000, "PNG pixel count exceeds safety limit")
            require(color_type in _PNG_VALID_DEPTHS, "PNG invalid color type")
            require(bit_depth in _PNG_VALID_DEPTHS[color_type], "PNG invalid bit depth for color type")
            require(comp == 0, "PNG compression method must be 0")
            require(filt_m == 0, "PNG filter method must be 0")
            require(interlace in (0, 1), "PNG interlace method must be 0 or 1")
            saw_ihdr = True
            pos = chunk_end
            continue

        if ctype == b"IHDR":
            raise ValueError("duplicate PNG IHDR chunk")

        is_critical = (ctype[0] & 0x20) == 0
        if is_critical and ctype not in _PNG_CRITICAL_CHUNKS:
            raise ValueError(f"unknown critical PNG chunk: {ctype.decode('ascii')}")

        if ctype == b"PLTE":
            require(not saw_plte, "duplicate PNG PLTE chunk")
            require(not saw_idat, "PNG PLTE must appear before IDAT")
            require(color_type not in (0, 4), "PNG PLTE forbidden for grayscale color types")
            require(chunk_len > 0 and chunk_len % 3 == 0, "PNG PLTE length must be positive multiple of 3")
            num_palette = chunk_len // 3
            require(num_palette <= 256, "PNG PLTE exceeds 256 entries")
            if color_type == 3:
                require(chunk_len <= 3 * (1 << bit_depth), "PNG PLTE exceeds 3 * 2^bit_depth for indexed image")
            saw_plte = True
        elif ctype == b"IDAT":
            require(not idat_ended, "PNG IDAT chunks must be contiguous")
            if color_type == 3:
                require(saw_plte, "PNG indexed image missing PLTE before IDAT")
            saw_idat = True
            idat_parts.append(cdata)
        elif ctype == b"IEND":
            require(chunk_len == 0, "PNG IEND chunk must be empty")
            saw_iend = True
            if saw_idat:
                idat_ended = True
        else:
            if saw_idat:
                idat_ended = True

        pos = chunk_end

    require(saw_ihdr and saw_idat and saw_iend, "PNG missing required IHDR/IDAT/IEND chunks")
    require(pos == total_len, "PNG trailing data after IEND")

    samples = _PNG_SAMPLES_PER_PIXEL[color_type]
    if interlace == 0:
        row_bytes = (width * samples * bit_depth + 7) // 8
        expected_len = height * (1 + row_bytes)
    else:
        expected_len = 0
        for x0, y0, dx, dy in _ADAM7_PASSES:
            pw = (width - x0 + dx - 1) // dx
            ph = (height - y0 + dy - 1) // dy
            if pw > 0 and ph > 0:
                expected_len += ph * (1 + (pw * samples * bit_depth + 7) // 8)

    idat_bytes = b"".join(idat_parts)
    decomp = zlib.decompressobj()
    try:
        raw_scanlines = decomp.decompress(idat_bytes, expected_len + 1)
        raw_scanlines += decomp.flush()
    except zlib.error as exc:
        raise ValueError(f"PNG IDAT zlib decompression failed: {exc}") from exc

    require(decomp.eof, "PNG IDAT zlib stream incomplete (eof=False)")
    require(decomp.unused_data == b"", "PNG IDAT contains trailing bytes after zlib stream")
    require(decomp.unconsumed_tail == b"", "PNG IDAT exceeds expected decompressed scanline length")
    require(len(raw_scanlines) == expected_len, "PNG decompressed scanline length mismatch")

    if interlace == 0:
        stride = 1 + (width * samples * bit_depth + 7) // 8
        for row_idx in range(height):
            filt = raw_scanlines[row_idx * stride]
            if filt not in (0, 1, 2, 3, 4):
                raise ValueError(f"PNG invalid scanline filter byte {filt} at row {row_idx}")
    else:
        offset = 0
        for x0, y0, dx, dy in _ADAM7_PASSES:
            pw = (width - x0 + dx - 1) // dx
            ph = (height - y0 + dy - 1) // dy
            if pw <= 0 or ph <= 0:
                continue
            stride = 1 + (pw * samples * bit_depth + 7) // 8
            for row_idx in range(ph):
                filt = raw_scanlines[offset]
                if filt not in (0, 1, 2, 3, 4):
                    raise ValueError(f"PNG invalid Adam7 scanline filter byte {filt}")
                offset += stride
        require(offset == expected_len, "PNG Adam7 scanline offset mismatch")

    if color_type == 3:
        _check_indexed_palette_bounds(
            raw_scanlines, width, height, bit_depth, interlace, num_palette
        )

    return {
        "width": width,
        "height": height,
        "bit_depth": bit_depth,
        "color_type": color_type,
        "interlace": interlace,
        "num_palette": num_palette,
        "byte_size": total_len,
    }


def _validate_git_ref_name(ref: object, *, require_refs_prefix: bool = True) -> str:
    """Validate a git ref name per git-check-ref-format rules."""
    require(type(ref) is str and len(ref) > 0, "git ref must be non-empty str")
    require(len(ref) <= 1024, "git ref too long")
    for ch in ref:
        code = ord(ch)
        if code <= 0x20 or code >= 0x7F:
            raise ValueError(f"git ref contains control or non-ASCII char: {ref!r}")
        if ch in "~^:?*[\\":
            raise ValueError(f"git ref contains forbidden char {ch!r}: {ref!r}")
    if ref == "@" or "@{" in ref or ".." in ref or "//" in ref:
        raise ValueError(f"git ref contains forbidden sequence: {ref!r}")
    if ref.startswith("/") or ref.endswith("/") or ref.endswith(".") or ref.endswith(".lock"):
        raise ValueError(f"git ref has invalid boundary: {ref!r}")
    if require_refs_prefix:
        require(ref.startswith("refs/"), f"git ref must start with 'refs/': {ref!r}")
    parts = ref.split("/")
    require(len(parts) >= 2 if require_refs_prefix else len(parts) >= 1, f"git ref too shallow: {ref!r}")
    for seg in parts:
        if not seg or seg.startswith(".") or seg.endswith(".") or seg.endswith(".lock"):
            raise ValueError(f"git ref has invalid component {seg!r}: {ref!r}")
    return ref


def _validate_git_ref_file_content(path: str) -> None:
    raw = read_regular_file_bytes(path, max_bytes=4096)
    text = decode_strict_utf8_lf(raw, require_trailing_lf=True, context=path)
    body = text[:-1]
    require("\n" not in body, f"git ref file must be single line: {path!r}")
    if body.startswith("ref: "):
        _validate_git_ref_name(body[5:], require_refs_prefix=True)
    else:
        require(bool(_GIT_SHA1_RE.fullmatch(body)), f"git ref file must hold 40-hex SHA or symbolic ref: {path!r}")


def _raise_walk_error(exc: OSError) -> None:
    raise ValueError(f"unreadable directory during walk: {exc}") from exc


def validate_git_dir(git_dir: str) -> None:
    """Strictly validate top-level .git directory structure and safety invariants."""
    resolved_git = resolve_safe_path(git_dir, expect_dir=True)
    try:
        top_entries = sorted(os.listdir(resolved_git))
    except OSError as exc:
        raise ValueError(f"cannot list .git directory: {exc}") from exc

    seen_top_files: set[str] = set()
    seen_top_dirs: set[str] = set()
    for name in top_entries:
        full = os.path.join(resolved_git, name)
        st = os.lstat(full)
        require(not stat.S_ISLNK(st.st_mode), f"symlink forbidden in .git: {name!r}")
        if stat.S_ISDIR(st.st_mode):
            require(name in _GIT_ALLOWED_TOP_DIRS, f"unexpected top-level .git directory: {name!r}")
            seen_top_dirs.add(name)
        elif stat.S_ISREG(st.st_mode):
            require(name in _GIT_ALLOWED_TOP_FILES, f"unexpected top-level .git file: {name!r}")
            seen_top_files.add(name)
        else:
            raise ValueError(f"non-regular file forbidden in .git: {name!r}")

    require("HEAD" in seen_top_files, ".git/HEAD missing")
    require("config" in seen_top_files, ".git/config missing")
    require("objects" in seen_top_dirs, ".git/objects missing")
    require("refs" in seen_top_dirs, ".git/refs missing")

    _validate_git_ref_file_content(os.path.join(resolved_git, "HEAD"))

    cfg_raw = read_regular_file_bytes(os.path.join(resolved_git, "config"), max_bytes=1024 * 1024)
    cfg_text = decode_strict_utf8_lf(cfg_raw, require_trailing_lf=False, context=".git/config")
    require(
        any(line.strip() == "[core]" for line in cfg_text.split("\n")),
        ".git/config missing [core] section",
    )

    for dirpath, dirnames, filenames in os.walk(
        resolved_git, topdown=True, onerror=_raise_walk_error, followlinks=False
    ):
        rel_dir = os.path.relpath(dirpath, resolved_git)
        rel_posix = "" if rel_dir == "." else rel_dir.replace(os.sep, "/")

        for dname in dirnames:
            dfull = os.path.join(dirpath, dname)
            dst = os.lstat(dfull)
            require(not stat.S_ISLNK(dst.st_mode) and stat.S_ISDIR(dst.st_mode), f"invalid subdir in .git: {dname!r}")

        for fname in filenames:
            ffull = os.path.join(dirpath, fname)
            fst = os.lstat(ffull)
            require(not stat.S_ISLNK(fst.st_mode) and stat.S_ISREG(fst.st_mode), f"non-regular entry in .git: {fname!r}")
            low = fname.lower()
            require(
                not (low.endswith(".py") or low.endswith(".pyc") or low.endswith(".pyo")),
                f"Python file forbidden inside .git: {fname!r}",
            )

        if rel_posix == "objects":
            require(len(filenames) == 0, "unexpected direct file in .git/objects")
            for dname in dirnames:
                if dname not in ("info", "pack") and not _GIT_OBJ_FANOUT_RE.fullmatch(dname):
                    raise ValueError(f"unexpected directory in .git/objects: {dname!r}")
        elif rel_posix == "objects/info":
            for dname in dirnames:
                require(dname in _GIT_ALLOWED_OBJECTS_INFO_DIRS, f"unexpected dir in .git/objects/info: {dname!r}")
            for fname in filenames:
                require(fname in _GIT_ALLOWED_OBJECTS_INFO_FILES, f"unexpected file in .git/objects/info: {fname!r}")
        elif rel_posix == "objects/info/commit-graphs":
            require(len(dirnames) == 0, "unexpected subdir in .git/objects/info/commit-graphs")
            for fname in filenames:
                if fname != "commit-graph-chain" and not _GIT_GRAPH_FILE_RE.fullmatch(fname):
                    raise ValueError(f"unexpected file in .git/objects/info/commit-graphs: {fname!r}")
        elif rel_posix == "objects/pack":
            require(len(dirnames) == 0, "unexpected subdir in .git/objects/pack")
            for fname in filenames:
                if fname != "multi-pack-index" and not _GIT_PACK_FILE_RE.fullmatch(fname):
                    raise ValueError(f"unexpected file in .git/objects/pack: {fname!r}")
        elif rel_posix.startswith("objects/"):
            obj_sub = rel_posix[len("objects/") :]
            if _GIT_OBJ_FANOUT_RE.fullmatch(obj_sub):
                require(len(dirnames) == 0, f"unexpected subdir in .git/{rel_posix}")
                for fname in filenames:
                    require(bool(_GIT_OBJ_REST_RE.fullmatch(fname)), f"unexpected loose object in .git/{rel_posix}: {fname!r}")
            else:
                raise ValueError(f"unexpected .git/objects subtree: {rel_posix!r}")
        elif rel_posix == "refs" or rel_posix.startswith("refs/"):
            for dname in dirnames:
                ref_dir = f"{rel_posix}/{dname}"
                _validate_git_ref_name(ref_dir, require_refs_prefix=True)
            for fname in filenames:
                full_ref = f"{rel_posix}/{fname}"
                _validate_git_ref_name(full_ref, require_refs_prefix=True)
                _validate_git_ref_file_content(os.path.join(dirpath, fname))


def collect_protected_repo_inodes(
    repo_root: str,
    *,
    exclude_canonical_png: bool = False,
) -> set[tuple[int, int]]:
    """Collect (st_dev, st_ino) for every non-canonical file in repo (including .git/)."""
    resolved_root = resolve_safe_path(repo_root, expect_dir=True)
    protected: set[tuple[int, int]] = set()
    for dirpath, dirnames, filenames in os.walk(
        resolved_root, topdown=True, onerror=_raise_walk_error, followlinks=False
    ):
        for fname in filenames:
            ffull = os.path.join(dirpath, fname)
            rel_posix = os.path.relpath(ffull, resolved_root).replace(os.sep, "/")
            if exclude_canonical_png and rel_posix == CANONICAL_PNG_REL:
                continue
            try:
                st = os.lstat(ffull)
            except OSError as exc:
                raise ValueError(f"cannot lstat repo entry {rel_posix!r}: {exc}") from exc
            protected.add((st.st_dev, st.st_ino))
    return protected


def verify_release_integrity(
    repo_root: str,
    *,
    bytes_cache: dict[str, bytes] | None = None,
    allow_missing_canonical_png: bool = False,
) -> dict[str, object]:
    """Verify full repository inventory, .git, .zenodo.json, SHA256SUMS, immutable digests, and PNG."""
    resolved_root = resolve_safe_path(repo_root, expect_dir=True)
    cache: dict[str, bytes] = {} if bytes_cache is None else bytes_cache
    require(type(cache) is dict, "bytes_cache must be dict")

    found_files: set[str] = set()
    found_dirs: set[str] = set()
    saw_git_dir = False

    for dirpath, dirnames, filenames in os.walk(
        resolved_root, topdown=True, onerror=_raise_walk_error, followlinks=False
    ):
        rel_dir = os.path.relpath(dirpath, resolved_root)
        is_top = rel_dir == "."

        if is_top:
            if ".git" in filenames:
                raise ValueError(".git must be a directory, not a file")
            if ".git" in dirnames:
                git_path = os.path.join(resolved_root, ".git")
                gst = os.lstat(git_path)
                require(not stat.S_ISLNK(gst.st_mode) and stat.S_ISDIR(gst.st_mode), ".git must be non-symlink directory")
                saw_git_dir = True
                dirnames.remove(".git")

        for dname in list(dirnames):
            dfull = os.path.join(dirpath, dname)
            dst = os.lstat(dfull)
            require(not stat.S_ISLNK(dst.st_mode) and stat.S_ISDIR(dst.st_mode), f"symlink or non-dir forbidden: {dname!r}")
            drel = os.path.relpath(dfull, resolved_root).replace(os.sep, "/")
            require(drel in EXPECTED_REPO_DIRS, f"surplus repository directory: {drel!r}")
            found_dirs.add(drel)

        for fname in filenames:
            ffull = os.path.join(dirpath, fname)
            fst = os.lstat(ffull)
            require(not stat.S_ISLNK(fst.st_mode) and stat.S_ISREG(fst.st_mode), f"symlink or non-regular file forbidden: {fname!r}")
            frel = os.path.relpath(ffull, resolved_root).replace(os.sep, "/")
            require(frel in EXPECTED_REPO_FILES, f"surplus repository file: {frel!r}")
            found_files.add(frel)

    require(found_dirs == EXPECTED_REPO_DIRS, f"repository directory set mismatch: {sorted(found_dirs)}")
    expected_present = set(EXPECTED_REPO_FILES)
    png_present = CANONICAL_PNG_REL in found_files
    if allow_missing_canonical_png and not png_present:
        expected_present.remove(CANONICAL_PNG_REL)
    require(
        found_files == expected_present,
        f"repository file set mismatch: missing={sorted(expected_present - found_files)}, extra={sorted(found_files - expected_present)}",
    )

    if saw_git_dir:
        validate_git_dir(os.path.join(resolved_root, ".git"))

    # Read and validate SHA256SUMS from cache (single read)
    sums_abs = os.path.join(resolved_root, "SHA256SUMS")
    sums_raw = read_regular_file_bytes_cached(sums_abs, cache, max_bytes=MAX_TEXT_BYTES)
    sums_text = decode_strict_utf8_lf(sums_raw, require_trailing_lf=True, context="SHA256SUMS")
    sums_lines = sums_text[:-1].split("\n")
    require(len(sums_lines) >= 1, "SHA256SUMS is empty")

    listed_paths: list[str] = []
    manifest_hashes: dict[str, str] = {}
    for line_idx, line in enumerate(sums_lines):
        m = _SHA256_LINE_RE.fullmatch(line)
        require(m is not None, f"SHA256SUMS malformed entry at line {line_idx + 1}")
        digest_hex, rel_path = m.group(1), m.group(2)
        require(rel_path not in manifest_hashes, f"SHA256SUMS duplicate path: {rel_path!r}")
        listed_paths.append(rel_path)
        manifest_hashes[rel_path] = digest_hex

    require(listed_paths == sorted(listed_paths), "SHA256SUMS entries are not strictly sorted")
    expected_manifest_set = set(EXPECTED_REPO_FILES) - {"SHA256SUMS"}
    require(set(listed_paths) == expected_manifest_set, "SHA256SUMS file set mismatch")

    for rel_path, expected_hex in manifest_hashes.items():
        if rel_path == CANONICAL_PNG_REL and allow_missing_canonical_png and not png_present:
            continue
        full_path = os.path.join(resolved_root, rel_path)
        limit = CANONICAL_PNG_MAX_BYTES if rel_path == CANONICAL_PNG_REL else MAX_JSON_BYTES
        raw = read_regular_file_bytes_cached(full_path, cache, max_bytes=limit)
        actual_hex = hashlib.sha256(raw).hexdigest()
        require(actual_hex == expected_hex, f"SHA256SUMS digest mismatch for {rel_path!r}")

    for rel_path, pinned_hex in IMMUTABLE_RELEASE_SHA256.items():
        if rel_path == CANONICAL_PNG_REL and allow_missing_canonical_png and not png_present:
            continue
        full_path = os.path.join(resolved_root, rel_path)
        raw = read_regular_file_bytes_cached(full_path, cache, max_bytes=MAX_JSON_BYTES)
        actual_hex = hashlib.sha256(raw).hexdigest()
        require(actual_hex == pinned_hex, f"immutable release digest mismatch for {rel_path!r}")

    # Strict UTF-8 LF-only text validation for all tracked text files
    for rel_path in sorted(LF_TERMINATED_TEXT_FILES):
        full_path = os.path.join(resolved_root, rel_path)
        raw = read_regular_file_bytes_cached(full_path, cache, max_bytes=MAX_TEXT_BYTES)
        decode_strict_utf8_lf(raw, require_trailing_lf=True, context=rel_path)

    # Closed-schema .zenodo.json + ORCID check
    zenodo_raw = read_regular_file_bytes_cached(
        os.path.join(resolved_root, ".zenodo.json"), cache, max_bytes=MAX_TEXT_BYTES
    )
    zenodo_meta = validate_zenodo_bytes(zenodo_raw)

    png_info: dict[str, int] | None = None
    if png_present:
        png_raw = read_regular_file_bytes_cached(
            os.path.join(resolved_root, CANONICAL_PNG_REL),
            cache,
            max_bytes=CANONICAL_PNG_MAX_BYTES,
        )
        png_info = validate_png_bytes(png_raw, max_bytes=CANONICAL_PNG_MAX_BYTES)

    return {
        "repo_root": resolved_root,
        "verified_files": len(found_files),
        "git_validated": saw_git_dir,
        "zenodo_orcid": zenodo_meta["creators"][0]["orcid"],
        "png_info": png_info,
    }

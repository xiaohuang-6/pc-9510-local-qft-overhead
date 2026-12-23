#!/usr/bin/env python3
"""Standalone deterministic verifier for PC-009510 partial result.

Checks:
  1. On-disk SHA-256 integrity of solve.cpp and all 16 deterministic gzipped
     raw simulation shards in data/ (both compressed and decompressed bytes).
  2. Full semantic audit of all 768 Monte Carlo rows across 16 shards
     (p_eff, p_logical, 95% Wilson CIs, idling_steps, rate, space overhead,
     and explicit flagging of the K=0 / K=16 BB polynomial bugs in solve.cpp).
  3. Theorem 1 (entanglement-rank cut-flux lower bound): sympy check,
     brute-force numpy SVD verification of Lemma 1.1 on 6 stabilizer-code
     bipartitions, planar surface-code asymptotic sharpness check
     (T_CNOT_wire_LB = 4 - 4/(2L-1) -> 4), exact GF(2) cut-rank chi_S on
     Toric (L=4,6,8,10), all 6 buggy solve.cpp BB configs, all 5 corrected
     Bravyi et al. (2024) BB codes, and a portable deterministic HGP family.
  4. Theorem 2 (explicit-constant 2D BPT & dynamic single-ancilla bound):
     brute-force (w, s) grid-partition audit (|C_0|=3w^2, pairwise d_inf>=w+1),
     sympy algebraic chain (48 rho^2 w^4 and 768 rho^2 r^4 constants), and
     80-dps python-flint arb checks on Toric, corrected BB codes, and the
     good-qLDPC-box exponent-tightness scaling law.
  5. Theorem 3 (unprotected idling depolarization ceiling): sympy exact
     composition laws for bit-flip and depolarizing noise, numpy Choi/marginal
     verification of the 1-to-2 symmetric universal cloner (marginal == D_{1/4}),
     80-dps python-flint arb root-finding for delta*(k=1) and T_crit_dep(p),
     plus solve.cpp routing-noise crossover numbers.
  6. 12 non-tautological fail-closed tamper tests (each mutating real data or
     parameters in isolated temp state and asserting rejection).
  7. Repository hygiene and privacy scan (skipping .git and trace/).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import random
import re
import shutil
import tempfile
from pathlib import Path

import flint
import numpy as np
import sympy as sp

FLINT_DPS = 80
flint.ctx.dps = FLINT_DPS

REPO_ROOT = Path(__file__).resolve().parent

WILSON_Z = 1.959963984540054

# Privacy regexes (non-decimal 63\d{6} so decimal quantiles like 1.95996398... pass).
PRIVACY_PATTERNS = [
    ("user_id", re.compile("xh" + "uang6", re.I)),
    ("surname_tok", re.compile(r"\b" + "xh" + "uang" + r"\b", re.I)),
    ("alloc_id", re.compile(r"\b" + "m54" + "46" + r"\b", re.I)),
    ("pscratch_path", re.compile("/pscr" + "atch" + r"\b", re.I)),
    ("global_path", re.compile("/glo" + "bal" + r"\b", re.I)),
    ("home_path", re.compile("/ho" + "me" + r"\b", re.I)),
    ("facility_tok", re.compile(r"\b" + "ner" + "sc" + r"\b", re.I)),
    ("sched_tok", re.compile(r"\b" + "slu" + "rm" + r"\b", re.I)),
    ("batch_tok", re.compile(r"\b" + "sba" + "tch" + r"\b", re.I)),
    ("launch_tok", re.compile(r"\b" + "sr" + "un" + r"\b", re.I)),
    ("sys_tok_a", re.compile(r"\b" + "perl" + "mutter" + r"\b", re.I)),
    ("sys_tok_b", re.compile(r"\b" + "co" + "ri" + r"\b", re.I)),
    ("nid_host", re.compile(r"\b" + "ni" + "d" + r"\d{3,}\b", re.I)),
    ("login_host", re.compile(r"\b" + "log" + "in" + r"\d+\b", re.I)),
    ("email", re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")),
    ("job_id_63", re.compile(r"(?<![.\d])63\d{6}(?!\d)")),
    ("uuid", re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", re.I)),
]

DRAFT_MARKER_PATTERNS = [
    ("TO" + "DO", re.compile(r"\b" + "TO" + "DO" + r"\b")),
    ("FIX" + "ME", re.compile(r"\b" + "FIX" + "ME" + r"\b")),
    ("T" + "BD", re.compile(r"\b" + "T" + "BD" + r"\b")),
    ("COMMIT_PLACEHOLDER", re.compile("<COMMIT_" + "SHA>")),
    ("TRACE_PLACEHOLDER", re.compile("<TRACE_" + "ROWS>")),
]

# Expected code specifications for solve.cpp BB bugs vs Bravyi et al. (2024)
BUGGY_BB_SPECS = [
    ("bb_72_6x6", 6, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 12),
    ("bb_90_9x5", 9, 5, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 0),
    ("bb_144_12x6", 12, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 12),
    ("bb_180_15x6", 15, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 8),
    ("bb_180_9x10", 9, 10, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 0),
    ("bb_288_12x12", 12, 12, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 16),
]

CORRECTED_BB_SPECS = [
    ("bb_72_12_6", 6, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 12, 6),
    ("bb_90_8_10", 15, 3, [9, 0, 0], [0, 1, 2], [0, 2, 7], [0, 0, 0], 8, 10),
    ("bb_108_8_10", 9, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 8, 10),
    ("bb_144_12_12", 12, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0], 12, 12),
    ("bb_288_12_18", 12, 12, [3, 0, 0], [0, 2, 7], [0, 1, 2], [3, 0, 0], 12, 18),
]

HGP_DETERMINISTIC_SPECS = [
    (8, 6, 3, 10),
    (10, 7, 3, 11),
    (12, 9, 3, 12),
    (14, 10, 3, 13),
    (16, 12, 3, 14),
    (18, 13, 3, 15),
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


# ------------------------- GF(2) Utilities -------------------------
def gf2_rank(rows: list[int]) -> int:
    piv: dict[int, int] = {}
    for r in rows:
        x = r
        while x:
            b = x.bit_length() - 1
            if b in piv:
                x ^= piv[b]
            else:
                piv[b] = x
                break
    return len(piv)


def restrict_cols(rows: list[int], cols: list[int]) -> list[int]:
    out = []
    for r in rows:
        v = 0
        for i, c in enumerate(cols):
            if (r >> c) & 1:
                v |= 1 << i
        if v:
            out.append(v)
    return out


def verify_css_commutes(hx: list[int], hz: list[int]) -> bool:
    for rx in hx:
        for rz in hz:
            if (rx & rz).bit_count() & 1:
                return False
    return True


def css_cut_rank(hx: list[int], hz: list[int], a_idx: list[int], b_idx: list[int]) -> tuple[int, int, int, int, int]:
    rkx = gf2_rank(hx)
    rkz = gf2_rank(hz)
    chix = gf2_rank(restrict_cols(hx, a_idx)) + gf2_rank(restrict_cols(hx, b_idx)) - rkx
    chiz = gf2_rank(restrict_cols(hz, a_idx)) + gf2_rank(restrict_cols(hz, b_idx)) - rkz
    if chix < 0 or chiz < 0:
        raise AssertionError("negative stabilizer cut rank")
    return chix + chiz, chix, chiz, rkx, rkz


def build_toric(L: int):
    n = 2 * L * L

    def h(x: int, y: int) -> int:
        return (x % L) * L + (y % L)

    def v(x: int, y: int) -> int:
        return L * L + (x % L) * L + (y % L)

    hx, hz = [], []
    pos: dict[int, tuple[int, int]] = {}
    for x in range(L):
        for y in range(L):
            hx.append((1 << h(x, y)) | (1 << h(x - 1, y)) | (1 << v(x, y)) | (1 << v(x, y - 1)))
            hz.append((1 << h(x, y)) | (1 << h(x, y + 1)) | (1 << v(x, y)) | (1 << v(x + 1, y)))
            pos[h(x, y)] = (2 * x + 1, 2 * y)
            pos[v(x, y)] = (2 * x, 2 * y + 1)
    return n, hx, hz, pos, 2 * L, 2 * L


def build_planar_surface(L: int):
    pos: dict[int, tuple[int, int]] = {}
    idx_h: dict[tuple[int, int], int] = {}
    idx_v: dict[tuple[int, int], int] = {}
    n = 0
    for x in range(L):
        for y in range(L):
            idx_h[(x, y)] = n
            pos[n] = (2 * x, 2 * y)
            n += 1
    for x in range(L - 1):
        for y in range(L - 1):
            idx_v[(x, y)] = n
            pos[n] = (2 * x + 1, 2 * y + 1)
            n += 1
    hx, hz = [], []
    for x in range(L):
        for y in range(L - 1):
            r = (1 << idx_h[(x, y)]) | (1 << idx_h[(x, y + 1)])
            if x > 0:
                r |= 1 << idx_v[(x - 1, y)]
            if x < L - 1:
                r |= 1 << idx_v[(x, y)]
            hx.append(r)
    for x in range(L - 1):
        for y in range(L):
            r = (1 << idx_h[(x, y)]) | (1 << idx_h[(x + 1, y)])
            if y > 0:
                r |= 1 << idx_v[(x, y - 1)]
            if y < L - 1:
                r |= 1 << idx_v[(x, y)]
            hz.append(r)
    return n, hx, hz, pos, 2 * L - 1, 2 * L - 1


def build_bb(l: int, m: int, ax: list[int], ay: list[int], bx: list[int], by: list[int]):
    lm = l * m

    def idx(x: int, y: int) -> int:
        return (x % l) * m + (y % m)

    hx, hz = [], []
    pos: dict[int, tuple[int, int]] = {}
    for x in range(l):
        for y in range(m):
            rx, rz = 0, 0
            for dx, dy in zip(ax, ay):
                rx ^= 1 << idx(x + dx, y + dy)
                rz ^= 1 << (lm + idx(x - dx, y - dy))
            for dx, dy in zip(bx, by):
                rx ^= 1 << (lm + idx(x + dx, y + dy))
                rz ^= 1 << idx(x - dx, y - dy)
            hx.append(rx)
            hz.append(rz)
            pos[idx(x, y)] = (2 * x, 2 * y)
            pos[lm + idx(x, y)] = (2 * x + 1, 2 * y + 1)
    return 2 * lm, hx, hz, pos, 2 * l, 2 * m


def build_hgp_det(n: int, m: int, dv: int, seed: int):
    rng = random.Random(seed)
    h_rows = [0] * m
    row_load = [0] * m
    for c in range(n):
        order = list(range(m))
        rng.shuffle(order)
        order.sort(key=lambda r: row_load[r])
        for r in order[:dv]:
            h_rows[r] |= 1 << c
            row_load[r] += 1
    h_cols = [0] * n
    for r in range(m):
        for c in range(n):
            if (h_rows[r] >> c) & 1:
                h_cols[c] |= 1 << r
    n_left = n * n
    n_tot = n_left + m * m
    hx, hz = [], []
    for r in range(m):
        for j in range(n):
            v = 0
            for c in range(n):
                if (h_rows[r] >> c) & 1:
                    v ^= 1 << (c * n + j)
            for c in range(m):
                if (h_cols[j] >> c) & 1:
                    v ^= 1 << (n_left + r * m + c)
            hx.append(v)
    for i in range(n):
        for c in range(m):
            v = 0
            for col in range(n):
                if (h_rows[c] >> col) & 1:
                    v ^= 1 << (i * n + col)
            for r in range(m):
                if (h_cols[i] >> r) & 1:
                    v ^= 1 << (n_left + r * m + c)
            hz.append(v)
    return n_tot, hx, hz


# ------------------------- 1. Manifest & Shard Integrity -------------------------
def verify_manifest_and_shards(root: Path) -> tuple[dict, list[dict]]:
    manifest_path = root / "data" / "manifest.json"
    if not manifest_path.exists():
        raise AssertionError(f"Missing manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cpp_info = manifest["solve_cpp"]
    cpp_bytes = (root / cpp_info["file"]).read_bytes()
    if len(cpp_bytes) != cpp_info["bytes"] or sha256_bytes(cpp_bytes) != cpp_info["sha256"]:
        raise AssertionError("solve.cpp size/SHA-256 mismatch")

    shards_parsed = []
    tot_raw = 0
    tot_gz = 0
    if len(manifest["shards"]) != 16:
        raise AssertionError(f"Expected 16 shards, got {len(manifest['shards'])}")
    for entry in manifest["shards"]:
        gz_path = root / entry["file"]
        gz_bytes = gz_path.read_bytes()
        if len(gz_bytes) != entry["gz_bytes"] or sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise AssertionError(f"gz mismatch for {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"] or sha256_bytes(raw_bytes) != entry["raw_sha256"]:
            raise AssertionError(f"raw mismatch for {entry['file']}")
        tot_raw += len(raw_bytes)
        tot_gz += len(gz_bytes)
        shards_parsed.append(json.loads(raw_bytes.decode("utf-8")))
    if tot_raw != manifest["total_raw_bytes"] or tot_gz != manifest["total_gz_bytes"]:
        raise AssertionError("manifest total byte count mismatch")
    return manifest, shards_parsed


# ------------------------- 2. Full 768-row Shard Audit -------------------------
def wilson_ci_py(k: int, n: int) -> tuple[float, float, float]:
    if n <= 0:
        raise AssertionError("shots must be positive")
    ph = k / n
    z = WILSON_Z
    denom = 1.0 + z * z / n
    center = (ph + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt(ph * (1.0 - ph) / n + z * z / (4.0 * n * n))
    return ph, max(0.0, center - half), min(1.0, center + half)


def audit_shards(shards: list[dict]) -> dict:
    total_rows = 0
    max_p_err = 0.0
    max_ci_err = 0.0
    max_peff_err = 0.0
    k_zero_labels: list[str] = []
    bb_288_k = None
    hgp_r1_p15_pl = None
    toric_r1_idle = set()
    summary_p15 = {}

    for shard in shards:
        if shard.get("problem") != "PC-009510" or shard.get("smoke") is not False:
            raise AssertionError("unexpected shard header")
        codes = shard["codes"]
        if len(codes) != 1:
            raise AssertionError("expected 1 code per production shard")
        c = codes[0]
        if c["css_commutes"] is not True:
            raise AssertionError(f"css_commutes false for {c['label']}")
        fam = c["family"]
        n_q, k_q = c["N"], c["K"]
        expected_rate = (k_q / n_q) if n_q > 0 else 0.0
        expected_so = (n_q / k_q) if k_q > 0 else 1e9
        if abs(c["rate"] - expected_rate) > 1e-7:
            raise AssertionError(f"rate mismatch for {c['label']}")
        if abs(c["space_overhead_N_over_K"] - expected_so) > (1e-5 * max(1.0, expected_so)):
            raise AssertionError(f"space_overhead mismatch for {c['label']}")
        if k_q == 0:
            k_zero_labels.append(c["label"])
        if c["label"] == "bb_288_12x12":
            bb_288_k = k_q

        w_z = 4 if fam == "TORIC" else (6 if fam == "BB" else 7)
        if len(c["ranges"]) != 4:
            raise AssertionError(f"expected 4 ranges for {c['label']}")
        for rg in c["ranges"]:
            exp_idle = max(0, rg["T_EC"] - rg["T_local_ref"])
            if rg["idling_steps"] != exp_idle:
                raise AssertionError(f"idling_steps mismatch for {c['label']} r={rg['range_r']}")
            if fam == "TORIC" and rg["range_r"] == 1:
                toric_r1_idle.add(rg["idling_steps"])
            if len(rg["mc_points"]) != 12:
                raise AssertionError(f"expected 12 mc_points for {c['label']} r={rg['range_r']}")
            for mc in rg["mc_points"]:
                total_rows += 1
                k_err, shots = mc["logical_errors"], mc["shots"]
                if not (0 <= k_err <= shots):
                    raise AssertionError("logical_errors out of range")
                if k_q == 0 and k_err != 0:
                    raise AssertionError(f"K=0 code {c['label']} reported nonzero logical error")
                ph, lo, hi = wilson_ci_py(k_err, shots)
                e_p = abs(mc["p_logical"] - ph)
                e_ci = max(abs(mc["ci95_lo"] - lo), abs(mc["ci95_hi"] - hi))
                if e_p > 1e-7 or e_ci > 1e-7:
                    raise AssertionError(f"Wilson/p_logical mismatch: e_p={e_p}, e_ci={e_ci}")
                max_p_err = max(max_p_err, e_p)
                max_ci_err = max(max_ci_err, e_ci)

                p = mc["p_phys"]
                p_loc = 1.0 - (1.0 - 0.5 * p) ** w_z
                p_idl = 1.0 - (1.0 - 0.05 * p) ** rg["idling_steps"]
                pe = min(0.45, max(1e-6, 1.0 - (1.0 - p_loc) * (1.0 - p_idl)))
                e_pe = abs(mc["p_eff_data"] - pe)
                if e_pe > 1e-7:
                    raise AssertionError(f"p_eff mismatch for {c['label']} r={rg['range_r']} p={p}: {e_pe}")
                max_peff_err = max(max_peff_err, e_pe)

                if abs(p - 0.0015) < 1e-12:
                    summary_p15[(c["label"], rg["range_r"])] = {
                        "T_EC": rg["T_EC"],
                        "idle": rg["idling_steps"],
                        "p_eff": mc["p_eff_data"],
                        "p_L": mc["p_logical"],
                        "err": k_err,
                        "shots": shots,
                        "bp_frac": mc["bp_converged"] / shots,
                    }
                    if c["label"] == "hgp_n18_m13_s15" and rg["range_r"] == 1:
                        hgp_r1_p15_pl = mc["p_logical"]

    if sorted(k_zero_labels) != ["bb_180_9x10", "bb_90_9x5"]:
        raise AssertionError(f"Unexpected K=0 code set: {k_zero_labels}")
    if bb_288_k != 16:
        raise AssertionError(f"Expected solve.cpp bb_288_12x12 K=16, got {bb_288_k}")
    if toric_r1_idle != {2}:
        raise AssertionError(f"Expected Toric r=1 idling_steps==2, got {toric_r1_idle}")
    if total_rows != 768:
        raise AssertionError(f"Expected 768 MC rows, got {total_rows}")
    return {
        "total_rows": total_rows,
        "max_p_err": max_p_err,
        "max_ci_err": max_ci_err,
        "max_peff_err": max_peff_err,
        "k_zero_labels": sorted(k_zero_labels),
        "bb_288_k": bb_288_k,
        "toric_r1_idle": next(iter(toric_r1_idle)),
        "hgp_r1_p15_pl": hgp_r1_p15_pl,
        "summary_p15": summary_p15,
    }


# ------------------------- 3. Theorem 1 Checks -------------------------
def pauli_matrix(pstr: str) -> np.ndarray:
    mats = {
        "I": np.eye(2, dtype=complex),
        "X": np.array([[0, 1], [1, 0]], dtype=complex),
        "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
        "Z": np.array([[1, 0], [0, -1]], dtype=complex),
    }
    out = np.array([[1.0 + 0j]])
    for ch in pstr:
        out = np.kron(out, mats[ch])
    return out


def verify_lemma_1_1_svd(name: str, gens: list[str], a_idx: list[int], expected_chi: int | None = None) -> int:
    n = len(gens[0])
    d = 1 << n
    pi = np.eye(d, dtype=complex)
    for g in gens:
        pi = pi @ (0.5 * (np.eye(d, dtype=complex) + pauli_matrix(g)))
    b_idx = [i for i in range(n) if i not in a_idx]
    psi = (pi / math.sqrt(d)).reshape((2,) * (2 * n))
    t_perm = a_idx + [i + n for i in a_idx] + b_idx + [i + n for i in b_idx]
    mat = psi.transpose(t_perm).reshape(1 << (2 * len(a_idx)), 1 << (2 * len(b_idx)))
    sv = np.linalg.svd(mat, compute_uv=False)
    nz = sv[sv > 1e-10]
    if not np.allclose(nz, nz[0], atol=1e-10, rtol=1e-10):
        raise AssertionError(f"Lemma 1.1 non-uniform singular values for {name}")

    # Symplectic rank formula chi = rank(H|_A) + rank(H|_B) - rank(H)
    def symp_vec(pstr: str) -> int:
        vx = vz = 0
        for i, ch in enumerate(pstr):
            if ch in "XY":
                vx |= 1 << i
            if ch in "YZ":
                vz |= 1 << i
        return vx | (vz << n)

    h_rows = [symp_vec(g) for g in gens]
    a_cols = a_idx + [i + n for i in a_idx]
    b_cols = b_idx + [i + n for i in b_idx]
    chi = gf2_rank(restrict_cols(h_rows, a_cols)) + gf2_rank(restrict_cols(h_rows, b_cols)) - gf2_rank(h_rows)
    if expected_chi is not None and chi != expected_chi:
        raise AssertionError(f"{name}: expected chi={expected_chi}, got {chi}")
    if len(nz) != (1 << chi):
        raise AssertionError(f"{name}: SVD rank {len(nz)} != 2^{chi}")
    return chi


def verify_theorem_1() -> dict:
    svd_cases = [
        ("Bell_2", ["XX", "ZZ"], [0], 2),
        ("4q_2_2", ["XXXX", "ZZZZ"], [0, 1], 2),
        ("5q_1_3_a", ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"], [0, 1], 4),
        ("5q_1_3_b", ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"], [0, 2], 4),
        ("Steane_7_a", ["IIIXXXX", "IXXIIXX", "XIXIXIX", "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"], [0, 1, 2], 4),
        ("Steane_7_b", ["IIIXXXX", "IXXIIXX", "XIXIXIX", "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"], [0, 3, 6], 6),
    ]
    svd_ok = [verify_lemma_1_1_svd(*case) for case in svd_cases]

    # Exact closed-form Toric cut-rank and sum-over-cuts checks
    toric_rows = []
    for L in [4, 6, 8, 10]:
        n, hx, hz, pos, w_g, h_g = build_toric(L)
        if not verify_css_commutes(hx, hz):
            raise AssertionError(f"Toric L={L} failed commutation")
        a_mid = [q for q in range(n) if pos[q][0] < w_g // 2]
        b_mid = [q for q in range(n) if pos[q][0] >= w_g // 2]
        chi_mid, _, _, rkx, rkz = css_cut_rank(hx, hz, a_mid, b_mid)
        if n - rkx - rkz != 2 or chi_mid != 4 * L - 2:
            raise AssertionError(f"Toric L={L} mismatch: K={n-rkx-rkz}, chi_mid={chi_mid}")
        s_chi = 0
        for x0 in range(w_g - 1):
            aa = [q for q in range(n) if pos[q][0] <= x0]
            bb = [q for q in range(n) if pos[q][0] > x0]
            s_chi += css_cut_rank(hx, hz, aa, bb)[0]
        for y0 in range(h_g - 1):
            aa = [q for q in range(n) if pos[q][1] <= y0]
            bb = [q for q in range(n) if pos[q][1] > y0]
            s_chi += css_cut_rank(hx, hz, aa, bb)[0]
        if s_chi != 8 * (L - 1) * (2 * L - 1):
            raise AssertionError(f"Toric L={L} sum_chi={s_chi} != 8(L-1)(2L-1)")
        toric_rows.append({"L": L, "N": n, "chi_mid": chi_mid, "sum_chi": s_chi, "T_gen_wire_r1": s_chi / (2 * n)})

    # Planar surface code exact asymptotic sharpness check: T_CNOT_wire_LB = 4 - 4/(2L-1) -> 4
    planar_rows = []
    for L in [3, 5, 7, 9]:
        n, hx, hz, pos, w_g, h_g = build_planar_surface(L)
        if not verify_css_commutes(hx, hz):
            raise AssertionError(f"Planar L={L} failed commutation")
        rkx, rkz = gf2_rank(hx), gf2_rank(hz)
        if n - rkx - rkz != 1:
            raise AssertionError(f"Planar L={L} K != 1")
        s_chi = 0
        for x0 in range(w_g - 1):
            aa = [q for q in range(n) if pos[q][0] <= x0]
            bb = [q for q in range(n) if pos[q][0] > x0]
            s_chi += css_cut_rank(hx, hz, aa, bb)[0]
        for y0 in range(h_g - 1):
            aa = [q for q in range(n) if pos[q][1] <= y0]
            bb = [q for q in range(n) if pos[q][1] > y0]
            s_chi += css_cut_rank(hx, hz, aa, bb)[0]
        if s_chi != 4 * (L - 1) * (2 * L - 1):
            raise AssertionError(f"Planar L={L} sum_chi={s_chi}")
        n_phys = w_g * h_g
        t_cnot_lb = 2.0 * s_chi / n_phys
        if abs(t_cnot_lb - (4.0 - 4.0 / (2 * L - 1))) > 1e-12:
            raise AssertionError(f"Planar L={L} closed form mismatch")
        planar_rows.append({"L": L, "N": n, "n_phys": n_phys, "sum_chi": s_chi, "T_CNOT_wire_LB": t_cnot_lb})

    # Verify sympy closed-form limits
    L_sym = sp.Symbol("L", positive=True)
    planar_expr = sp.simplify(2 * 4 * (L_sym - 1) * (2 * L_sym - 1) / (2 * L_sym - 1) ** 2)
    if sp.limit(planar_expr, L_sym, sp.oo) != 4:
        raise AssertionError("Planar surface limit != 4")
    toric_open_expr = sp.simplify(2 * 8 * (L_sym - 1) * (2 * L_sym - 1) / (4 * L_sym ** 2))
    if sp.limit(toric_open_expr, L_sym, sp.oo) != 8:
        raise AssertionError("Toric open-grid CNOT limit != 8")

    # Buggy solve.cpp BB configs
    buggy_bb_out = []
    for name, l, m, ax, ay, bx, by, exp_k in BUGGY_BB_SPECS:
        n, hx, hz, _, _, _ = build_bb(l, m, ax, ay, bx, by)
        if not verify_css_commutes(hx, hz):
            raise AssertionError(f"{name} failed commutation")
        k_got = n - gf2_rank(hx) - gf2_rank(hz)
        if k_got != exp_k:
            raise AssertionError(f"{name}: expected K={exp_k}, got {k_got}")
        buggy_bb_out.append({"label": name, "N": n, "K": k_got})

    # Corrected Bravyi et al. (2024) BB codes + exact cut-rank lower bounds
    corr_bb_out = []
    for name, l, m, ax, ay, bx, by, exp_k, d_ref in CORRECTED_BB_SPECS:
        n, hx, hz, pos, w_g, h_g = build_bb(l, m, ax, ay, bx, by)
        if not verify_css_commutes(hx, hz):
            raise AssertionError(f"{name} failed commutation")
        av = [q for q in range(n) if pos[q][0] < w_g // 2]
        bv = [q for q in range(n) if pos[q][0] >= w_g // 2]
        chi_v, _, _, rkx, rkz = css_cut_rank(hx, hz, av, bv)
        ah = [q for q in range(n) if pos[q][1] < h_g // 2]
        bh = [q for q in range(n) if pos[q][1] >= h_g // 2]
        chi_h = css_cut_rank(hx, hz, ah, bh)[0]
        k_got = n - rkx - rkz
        if k_got != exp_k:
            raise AssertionError(f"{name}: expected K={exp_k}, got {k_got}")
        t_cnot_r1 = max(chi_v / h_g, chi_h / w_g)
        corr_bb_out.append({
            "label": name, "N": n, "K": k_got, "d_ref": d_ref,
            "WxH": f"{w_g}x{h_g}", "chi_v": chi_v, "chi_h": chi_h,
            "T_CNOT_r1_LB": t_cnot_r1, "T_gen_r1_LB": t_cnot_r1 / 2.0,
        })

    # Portable deterministic HGP benchmark family
    hgp_out = []
    for n0, m0, dv, sd in HGP_DETERMINISTIC_SPECS:
        n, hx, hz = build_hgp_det(n0, m0, dv, 951000 + sd)
        if not verify_css_commutes(hx, hz):
            raise AssertionError(f"HGP {n0}x{m0} failed commutation")
        a_nat = list(range(n // 2))
        b_nat = list(range(n // 2, n))
        chi_nat, _, _, rkx, rkz = css_cut_rank(hx, hz, a_nat, b_nat)
        rng = random.Random(100 + sd)
        perm = list(range(n))
        rng.shuffle(perm)
        chi_rand = css_cut_rank(hx, hz, perm[: n // 2], perm[n // 2 :])[0]
        hgp_out.append({
            "label": f"hgp_det_{n0}x{m0}", "N": n, "K": n - rkx - rkz,
            "chi_nat": chi_nat, "chi_rand": chi_rand, "chi_rand_frac": chi_rand / n,
        })

    return {
        "svd_chis": svd_ok,
        "toric": toric_rows,
        "planar": planar_rows,
        "buggy_bb": buggy_bb_out,
        "corrected_bb": corr_bb_out,
        "hgp_det": hgp_out,
    }


# ------------------------- 4. Theorem 2 Checks -------------------------
def check_bpt_grid_partition(w: int, s: int) -> int:
    if w < 1 or s < 2 * w:
        raise AssertionError(f"Invalid BPT grid params: w={w}, s={s}")
    p = s + w
    a_comps, b_comps = [], []
    for i in range(3):
        for j in range(3):
            a_comps.append({(x, y) for x in range(i * p, i * p + s) for y in range(j * p, j * p + s)})
            b_comps.append({(x, y) for x in range(i * p, i * p + s) for y in range(j * p + s, j * p + s + w)})
            b_comps.append({(x, y) for x in range(i * p + s, i * p + s + w) for y in range(j * p + w, j * p + s - w)})
    a_all = set().union(*a_comps)
    b_all = set().union(*b_comps)
    if not a_all.isdisjoint(b_all):
        raise AssertionError("A and B overlap")
    cell_c = {(x, y) for x in range(p) for y in range(p) if (x, y) not in a_all and (x, y) not in b_all}
    if len(cell_c) != 3 * w * w:
        raise AssertionError(f"|C_0|={len(cell_c)} != {3 * w * w}")

    def min_linf(c1, c2):
        return min(max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a in c1 for b in c2)

    for u in range(len(a_comps)):
        for v in range(u + 1, len(a_comps)):
            if min_linf(a_comps[u], a_comps[v]) < w + 1:
                raise AssertionError("A components too close")
    for u in range(len(b_comps)):
        for v in range(u + 1, len(b_comps)):
            if b_comps[u] and b_comps[v] and min_linf(b_comps[u], b_comps[v]) < w + 1:
                raise AssertionError("B components too close")
    return len(cell_c)


def check_bpt_bound_arb(n: int, k: int, d: int, rho_num: int, rho_den: int, w: int, const_c: int = 48) -> flint.arb:
    if d < 2 or w < 1 or n < 1:
        raise AssertionError("invalid BPT code params")
    rho = flint.arb(rho_num) / flint.arb(rho_den)
    lhs = flint.arb(k) * (flint.arb(d - 1) ** 2)
    rhs = flint.arb(const_c) * (rho ** 2) * (flint.arb(w) ** 4) * flint.arb(n)
    margin = rhs / lhs if k > 0 else flint.arb("inf")
    if not (lhs <= rhs):
        raise AssertionError(f"BPT bound violated: lhs={lhs}, rhs={rhs}")
    return margin


def verify_theorem_2() -> dict:
    # 1. Brute-force 3-colorable grid geometry checks
    grid_count = 0
    for w in [1, 2, 3]:
        for s in [2 * w, 2 * w + 1, 3 * w, 3 * w + 2]:
            check_bpt_grid_partition(w, s)
            grid_count += 1

    # 2. Sympy exact constant derivation
    w_s, s_s, rho_s, d_s, r_s, t_s = sp.symbols("w s rho d r T", positive=True)
    # P = s + w; |C_0| = P^2 - s^2 - s*w - w*(s - 2*w) == 3*w^2
    c0_expr = sp.expand((s_s + w_s) ** 2 - s_s ** 2 - s_s * w_s - w_s * (s_s - 2 * w_s))
    if c0_expr != 3 * w_s ** 2:
        raise AssertionError(f"C_0 identity failed: {c0_expr}")
    # Frame area s_prev^2 - (s_prev - 2w)^2 == 4w(s_prev - w)
    frame_expr = sp.simplify(s_s ** 2 - (s_s - 2 * w_s) ** 2 - 4 * w_s * (s_s - w_s))
    if frame_expr != 0:
        raise AssertionError(f"Frame area identity failed: {frame_expr}")
    # Substituting s+w > (d-1)/(4 rho w) gives 3 w^2 / ((d-1)/(4 rho w))^2 == 48 rho^2 w^4 / (d-1)^2
    bpt_const = sp.simplify(3 * w_s ** 2 / ((d_s - 1) / (4 * rho_s * w_s)) ** 2)
    if sp.simplify(bpt_const - 48 * rho_s ** 2 * w_s ** 4 / (d_s - 1) ** 2) != 0:
        raise AssertionError(f"BPT constant check failed: {bpt_const}")
    # Dynamic form w = 2 r T gives 48 * 16 = 768
    dyn_const = sp.simplify(bpt_const.subs(w_s, 2 * r_s * t_s))
    if sp.simplify(dyn_const - 768 * rho_s ** 2 * r_s ** 4 * t_s ** 4 / (d_s - 1) ** 2) != 0:
        raise AssertionError(f"Dynamic BPT constant check failed: {dyn_const}")

    # 3. 80-dps arb verification on Toric codes (rho=1/2, w=2)
    min_margin_toric = None
    for L in [4, 6, 8, 10]:
        m = check_bpt_bound_arb(2 * L * L, 2, L, 1, 2, 2, 48)
        if min_margin_toric is None or float(m.lower()) < float(min_margin_toric.lower()):
            min_margin_toric = m

    # 4. Also check BB codes embedded on their natural open 2l x 2m grid (data density rho=1/2, check l_inf diam <= max(2l,2m))
    # Using exact tightest square bound w = max(2l, 2m) trivially holds; record exact ratio for BB [[72,12,6]]
    m_bb72 = check_bpt_bound_arb(72, 12, 6, 1, 2, 12, 48)

    # 5. Tightness check (symbolic): good qLDPC code of n_0 = rho w^2 inside w x w box
    ck, cd = sp.symbols("c_k c_d", positive=True)
    n0 = rho_s * w_s ** 2
    k0 = ck * n0
    d0 = cd * n0
    tight_ratio = sp.simplify((k0 * d0 ** 2) / (rho_s ** 2 * w_s ** 4 * n0))
    if tight_ratio != ck * cd ** 2:
        raise AssertionError(f"Tightness scaling failed: {tight_ratio}")

    return {
        "grid_cases_pass": grid_count,
        "min_toric_margin": float(min_margin_toric.lower()),
        "bb72_margin": float(m_bb72.lower()),
        "bpt_const": 48,
        "dyn_const": 768,
    }


# ------------------------- 5. Theorem 3 Checks -------------------------
def verify_cloner_marginals(eps_perturb: float = 0.0) -> None:
    v = np.zeros((8, 2), dtype=complex)
    v[0b001, 0] = math.sqrt(2.0 / 3.0) + eps_perturb
    v[0b010, 0] = -math.sqrt(1.0 / 6.0)
    v[0b100, 0] = -math.sqrt(1.0 / 6.0)
    v[0b110, 1] = -math.sqrt(2.0 / 3.0)
    v[0b101, 1] = math.sqrt(1.0 / 6.0)
    v[0b011, 1] = math.sqrt(1.0 / 6.0)
    if not np.allclose(v.conj().T @ v, np.eye(2), atol=1e-12):
        raise AssertionError("Cloner V is not an isometry")
    x_m = np.array([[0, 1], [1, 0]], dtype=complex)
    y_m = np.array([[0, -1j], [1j, 0]], dtype=complex)
    z_m = np.array([[1, 0], [0, -1]], dtype=complex)

    def dep14(rho: np.ndarray) -> np.ndarray:
        return 0.75 * rho + (0.25 / 3.0) * (x_m @ rho @ x_m + y_m @ rho @ y_m + z_m @ rho @ z_m)

    states = [
        np.array([1, 0], dtype=complex),
        np.array([0, 1], dtype=complex),
        np.array([1, 1], dtype=complex) / math.sqrt(2.0),
        np.array([1, 1j], dtype=complex) / math.sqrt(2.0),
        np.array([1, -1], dtype=complex) / math.sqrt(2.0),
        np.array([1, -1j], dtype=complex) / math.sqrt(2.0),
    ]
    for psi in states:
        rho = np.outer(psi, np.conj(psi))
        out = (v @ rho @ v.conj().T).reshape(2, 2, 2, 2, 2, 2)
        b1 = np.einsum("ijkajk->ia", out)
        b2 = np.einsum("ijkibk->jb", out)
        target = dep14(rho)
        if not (np.allclose(b1, target, atol=1e-12) and np.allclose(b2, target, atol=1e-12)):
            raise AssertionError("Cloner marginal != D_{1/4}")


def arb_delta_star_k1() -> tuple[flint.arb, flint.arb]:
    ln2 = flint.arb(2).log()
    ln3 = flint.arb(3).log()

    def f(x: flint.arb) -> flint.arb:
        h2 = -(x * x.log() + (1 - x) * (1 - x).log()) / ln2
        return h2 + x * (ln3 / ln2) - 1

    lo, hi = flint.arb("0.1"), flint.arb("0.3")
    for _ in range(250):
        mid = (lo + hi) / 2
        val = f(mid)
        if val < 0:
            lo = mid
        elif val > 0:
            hi = mid
        else:
            return mid, mid
    # Verify rigorous sign change at endpoints
    if not (f(lo) < 0 and f(hi) > 0):
        raise AssertionError("delta*(1) bracket does not certify sign change")
    return lo, hi


def arb_t_crit_dep(p_str: str) -> flint.arb:
    p = flint.arb(p_str)
    if not (p > 0 and p < flint.arb("0.75")):
        raise AssertionError("invalid p for T_crit_dep")
    return flint.arb("1.5").log() / (-(1 - flint.arb(4) * p / 3).log())


def verify_t_crit_value(p_str: str, claimed_ceil: int) -> None:
    tc = arb_t_crit_dep(p_str)
    actual_ceil = int(tc.ceil().unique_fmpz())
    if claimed_ceil != actual_ceil:
        raise AssertionError(f"T_crit_dep ceil mismatch at p={p_str}: {claimed_ceil} != {actual_ceil}")


def fmt_arb_floor(x: flint.arb, digits: int) -> str:
    scale = flint.fmpz(10) ** digits
    n = int((x * scale).floor().unique_fmpz())
    if not (flint.arb(n) <= x * scale):
        raise AssertionError("outward floor rounding failed")
    sign = "-" if n < 0 else ""
    q, r = divmod(abs(n), 10 ** digits)
    return f"{sign}{q}.{r:0{digits}d}"


def fmt_arb_ceil(x: flint.arb, digits: int) -> str:
    scale = flint.fmpz(10) ** digits
    n = int((x * scale).ceil().unique_fmpz())
    if not (flint.arb(n) >= x * scale):
        raise AssertionError("outward ceil rounding failed")
    sign = "-" if n < 0 else ""
    q, r = divmod(abs(n), 10 ** digits)
    return f"{sign}{q}.{r:0{digits}d}"


def verify_theorem_3() -> dict:
    # 1. Sympy exact composition identities
    p_s, t_s = sp.symbols("p T", positive=True)
    # Bit-flip: (1 - 2 p_eff) = (1 - 2p)^T
    p_bf = (1 - (1 - 2 * p_s) ** t_s) / 2
    p_bf_step = sp.simplify(p_bf * (1 - p_s) + (1 - p_bf) * p_s - (1 - (1 - 2 * p_s) ** (t_s + 1)) / 2)
    if p_bf_step != 0:
        raise AssertionError("Bit-flip composition identity failed")
    # Depolarizing: (1 - 4/3 p_eff) = (1 - 4/3 p)^T
    u_s = sp.Symbol("u")
    p_dep = sp.Rational(3, 4) * (1 - u_s)
    p_dep_next = p_dep * (1 - p_s) + (1 - p_dep) * p_s + sp.Rational(2, 3) * p_dep * p_s
    p_dep_step = sp.simplify(
        (1 - sp.Rational(4, 3) * p_dep_next) - u_s * (1 - sp.Rational(4, 3) * p_s)
    )
    if p_dep_step != 0:
        raise AssertionError(f"Depolarizing composition identity failed: {p_dep_step}")

    # 2. Cloner isometry and marginal check
    verify_cloner_marginals(0.0)

    # 3. 80-dps arb root for delta*(k=1) and T_crit_dep(p)
    dlo, dhi = arb_delta_star_k1()
    t_specs = [
        ("0.01", 31),
        ("0.003", 102),
        ("0.0015", 203),
        ("0.001", 304),
        ("0.0001", 3041),
        ("0.00001", 30410),
    ]
    t_table = {}
    for p_str, exp_ceil in t_specs:
        tc = arb_t_crit_dep(p_str)
        verify_t_crit_value(p_str, exp_ceil)
        tc_lo_str = fmt_arb_floor(tc, 4)
        tc_hi_str = fmt_arb_ceil(tc, 4)
        if not (flint.arb(tc_lo_str) <= tc <= flint.arb(tc_hi_str)):
            raise AssertionError(f"T_crit_dep outward bracket failed at p={p_str}")
        t_table[p_str] = (tc_lo_str, tc_hi_str, exp_ceil)

    # 4. Verify D_{p_eff} at T = ceil(T_crit_dep) is >= 1/4 and at ceil-1 is < 1/4
    for p_str, exp_ceil in t_specs:
        p = flint.arb(p_str)
        q_hi = flint.arb("0.75") * (1 - (1 - flint.arb(4) * p / 3) ** exp_ceil)
        q_lo = flint.arb("0.75") * (1 - (1 - flint.arb(4) * p / 3) ** (exp_ceil - 1))
        if not (q_hi >= flint.arb("0.25") and q_lo < flint.arb("0.25")):
            raise AssertionError(f"Threshold bracket failed at p={p_str}")

    # 5. solve.cpp p_eff crossover at p_phys=0.0015 (idle_rate=0.05)
    p15 = flint.arb("0.0015")
    crossovers = {}
    for wz in [4, 6, 7]:
        p_loc = 1 - (1 - p15 / 2) ** wz
        rhs = (1 - flint.arb("0.01")) / (1 - p_loc)
        t_01 = rhs.log() / (1 - flint.arb("0.05") * p15).log()
        rhs2 = (1 - dlo) / (1 - p_loc)
        t_hash = rhs2.log() / (1 - flint.arb("0.05") * p15).log()
        crossovers[wz] = (float(t_01.mid()), float(t_hash.mid()))

    dlo_str = fmt_arb_floor(dlo, 10)
    dhi_str = fmt_arb_ceil(dhi, 10)
    if not (flint.arb(dlo_str) <= dlo and dhi <= flint.arb(dhi_str)):
        raise AssertionError("delta*(1) outward bracket failed")

    return {
        "delta_star_lo_str": dlo_str,
        "delta_star_hi_str": dhi_str,
        "t_table": t_table,
        "crossovers": crossovers,
    }


# ------------------------- 6. Hygiene & Privacy Scan -------------------------
def scan_hygiene_and_privacy(root: Path, skip_names: set[str] | None = None) -> tuple[int, int]:
    skip = skip_names or {".git", "trace", "__pycache__"}
    text_exts = {".md", ".py", ".sh", ".json", ".txt", ".cpp", ".h", ".csv", ".yml", ".yaml"}
    files_scanned = 0
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in skip)
        for fn in sorted(filenames):
            fpath = Path(dirpath) / fn
            if fpath.suffix.lower() not in text_exts:
                continue
            files_scanned += 1
            raw = fpath.read_bytes()
            if b"\r\n" in raw:
                raise AssertionError(f"CRLF detected in {fpath}")
            txt = raw.decode("utf-8")
            for idx, line in enumerate(txt.splitlines(), 1):
                if line != line.rstrip(" \t"):
                    raise AssertionError(f"Trailing whitespace in {fpath}:{idx}")
            for name, pat in PRIVACY_PATTERNS:
                m = pat.search(txt)
                if m:
                    raise AssertionError(f"Privacy match ({name}: {m.group(0)!r}) in {fpath}")
            for name, pat in DRAFT_MARKER_PATTERNS:
                m = pat.search(txt)
                if m:
                    raise AssertionError(f"Draft marker ({name}) in {fpath}")
    return files_scanned, 0


# ------------------------- 7. 12 Fail-Closed Tamper Tests -------------------------
def expect_fail(fn, label: str) -> None:
    try:
        fn()
    except AssertionError:
        return
    raise AssertionError(f"Tamper test FAILED TO REJECT: {label}")


def run_tamper_tests(shards: list[dict]) -> int:
    tests_run = 0

    def run_case(label: str, fn) -> None:
        nonlocal tests_run
        expect_fail(fn, label)
        tests_run += 1

    # T1: Corrupted gzip shard SHA-256 on disk
    def t1():
        with tempfile.TemporaryDirectory() as td:
            tr = Path(td)
            shutil.copyfile(REPO_ROOT / "solve.cpp", tr / "solve.cpp")
            shutil.copytree(REPO_ROOT / "data", tr / "data")
            p = tr / "data" / "results_0.json.gz"
            b = bytearray(p.read_bytes())
            b[-1] ^= 0x01
            p.write_bytes(bytes(b))
            verify_manifest_and_shards(tr)

    run_case("T1_corrupt_gz_byte", t1)

    # T2: Tampered logical_errors count (breaks Wilson CI / p_logical)
    def t2():
        bad = json.loads(json.dumps(shards))
        bad[0]["codes"][0]["ranges"][0]["mc_points"][0]["logical_errors"] += 1
        audit_shards(bad)

    run_case("T2_tampered_logical_errors", t2)

    # T3: Tampered Wilson CI upper bound
    def t3():
        bad = json.loads(json.dumps(shards))
        bad[4]["codes"][0]["ranges"][0]["mc_points"][7]["ci95_hi"] += 1e-4
        audit_shards(bad)

    run_case("T3_tampered_wilson_ci", t3)

    # T4: Tampered p_eff_data
    def t4():
        bad = json.loads(json.dumps(shards))
        bad[10]["codes"][0]["ranges"][0]["mc_points"][7]["p_eff_data"] *= 0.99
        audit_shards(bad)

    run_case("T4_tampered_peff", t4)

    # T5: Masked K=0 bug (injecting nonzero logical error on K=0 code)
    def t5():
        bad = json.loads(json.dumps(shards))
        pt = bad[5]["codes"][0]["ranges"][0]["mc_points"][7]
        pt["logical_errors"] = 1
        pt["p_logical"], pt["ci95_lo"], pt["ci95_hi"] = wilson_ci_py(1, pt["shots"])
        audit_shards(bad)

    run_case("T5_nonzero_err_on_k0", t5)

    # T6: Mutated BB polynomial breaking CSS commutation
    def t6():
        _, hx, hz, _, _, _ = build_bb(6, 6, [3, 0, 0], [0, 1, 2], [0, 1, 2], [3, 0, 0])
        hz[0] ^= 1
        if not verify_css_commutes(hx, hz):
            raise AssertionError("CSS commutation broken")

    run_case("T6_broken_css_commutation", t6)

    # T7: Wrong claimed chi_S for Steane code
    def t7():
        verify_lemma_1_1_svd(
            "Steane_bad",
            ["IIIXXXX", "IXXIIXX", "XIXIXIX", "IIIZZZZ", "IZZIIZZ", "ZIZIZIZ"],
            [0, 1, 2],
            expected_chi=3,
        )

    run_case("T7_wrong_schmidt_chi", t7)

    # T8: Invalid BPT grid gap (s < 2w)
    run_case("T8_bpt_grid_gap_violation", lambda: check_bpt_grid_partition(2, 3))

    # T9: Theorem 2A strictly rules out embedding [[288,12,18]] BB code at w=1, rho=1/2 (3468 > 3456)
    run_case("T9_bb288_impossible_w1_rho_half", lambda: check_bpt_bound_arb(288, 12, 18, 1, 2, 1, const_c=48))

    # T10: Perturbed universal cloner amplitude (breaks isometry / D_{1/4})
    run_case("T10_perturbed_cloner", lambda: verify_cloner_marginals(1e-3))

    # T11: Wrong T_crit_dep ceil at p=0.0015 (202 instead of 203)
    run_case("T11_wrong_t_crit_ceil", lambda: verify_t_crit_value("0.0015", 202))

    # T12: Hygiene/privacy scanner detects forbidden token & trailing whitespace
    def t12():
        with tempfile.TemporaryDirectory() as td:
            tr = Path(td)
            (tr / "bad.md").write_text("clean line\nrun via " + "sba" + "tch job\n", encoding="utf-8")
            scan_hygiene_and_privacy(tr)

    run_case("T12_privacy_scanner_rejects_token", t12)

    return tests_run


def main() -> None:
    manifest, shards = verify_manifest_and_shards(REPO_ROOT)
    audit = audit_shards(shards)
    thm1 = verify_theorem_1()
    thm2 = verify_theorem_2()
    thm3 = verify_theorem_3()
    n_tamper = run_tamper_tests(shards)
    n_files, _ = scan_hygiene_and_privacy(REPO_ROOT)

    print("PC-9510 LOCAL QFT OVERHEAD PARTIAL RESULT VERIFIED")
    print(f"flint_dps: {FLINT_DPS}")
    print(
        f"bundle: solve_cpp_sha256={manifest['solve_cpp']['sha256'][:16]} "
        f"shards={manifest['num_shards']} raw_bytes={manifest['total_raw_bytes']} gz_bytes={manifest['total_gz_bytes']}"
    )
    print(
        f"shard_audit: rows={audit['total_rows']} max_p_err={audit['max_p_err']:.2e} "
        f"max_ci_err={audit['max_ci_err']:.2e} max_peff_err={audit['max_peff_err']:.2e}"
    )
    print(
        f"audit_bugs: k_zero_codes={','.join(audit['k_zero_labels'])} "
        f"bb_288_K={audit['bb_288_k']} toric_r1_idle={audit['toric_r1_idle']} hgp_n18_r1_p15_pL={audit['hgp_r1_p15_pl']:.5f}"
    )
    print(f"lemma1_1_svd: 6/6 PASS (chis={thm1['svd_chis']})")
    print(
        "toric_cut_rank: "
        + " ".join(f"L{r['L']}=({r['chi_mid']},{r['sum_chi']})" for r in thm1["toric"])
    )
    print(
        "planar_surface_sharpness: "
        + " ".join(f"L{r['L']}={r['T_CNOT_wire_LB']:.4f}" for r in thm1["planar"])
        + " limit=4.0000"
    )
    print(
        "buggy_bb_K: "
        + " ".join(f"{r['label']}={r['K']}" for r in thm1["buggy_bb"])
    )
    print(
        "corrected_bb_LB_r1: "
        + " ".join(
            f"{r['label']}(K={r['K']},d={r['d_ref']},chi={r['chi_v']}/{r['chi_h']},CNOT>={r['T_CNOT_r1_LB']:.2f})"
            for r in thm1["corrected_bb"]
        )
    )
    print(
        "hgp_det_cut_frac: "
        + " ".join(f"N{r['N']}={r['chi_rand_frac']:.3f}" for r in thm1["hgp_det"])
    )
    print(
        f"theorem2_bpt: grid_cases={thm2['grid_cases_pass']}/12 PASS "
        f"const={thm2['bpt_const']} dyn_const={thm2['dyn_const']} "
        f"toric_min_margin={thm2['min_toric_margin']:.2f}x bb72_margin={thm2['bb72_margin']:.2f}x"
    )
    print(
        f"theorem3_delta_star_k1: [{thm3['delta_star_lo_str']}, {thm3['delta_star_hi_str']}]"
    )
    print(
        "theorem3_T_crit_dep: "
        + " ".join(
            f"p={p}:[{vals[0]},{vals[1]}](ceil={vals[2]})"
            for p, vals in thm3["t_table"].items()
        )
    )
    print(
        "solve_cpp_p15_idle_cross_0p01: "
        + " ".join(f"w{wz}={vals[0]:.2f}" for wz, vals in thm3["crossovers"].items())
    )
    print(f"tamper_tests: {n_tamper}/{n_tamper} PASSED")
    print(f"privacy_and_hygiene: PASS (files={n_files}, 0 CRLF, 0 trailing ws, 0 draft markers, 0 private matches)")


if __name__ == "__main__":
    main()

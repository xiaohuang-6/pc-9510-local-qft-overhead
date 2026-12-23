# PC-009510: Space and Time Overhead of Geometrically Local Quantum Fault Tolerance

This repository presents a **partial result** toward [`PC-009510`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009510) (*Space and time overhead of geometrically local quantum fault tolerance*). The open problem itself remains **open**.

## Contents

- [`proof.md`](proof.md) — Self-contained proofs of **Theorems 1–3**, full audit of the 16 bundled `solve.cpp` simulation shards (documenting 6 concrete bugs/limitations), exact $\mathbb{F}_2$ cut-rank lower bounds on corrected Bravyi et al. (2024) bivariate bicycle codes and a deterministic HGP benchmark family, comparative regime map, and verified references.
- [`solve.cpp`](solve.cpp) — Verbatim C++17+OpenMP source from the original 16-shard numerical sweep (bundled for full audit transparency; note the polynomial/routing/proxy-noise bugs documented in `proof.md` §5).
- [`data/`](data/) — Lossless deterministic `gzip -9 -n` (`mtime=0`) archive of all 16 raw simulation shards (`results_0.json.gz`–`results_15.json.gz`, `194,384` B raw → `30,220` B compressed) plus [`data/manifest.json`](data/manifest.json) with SHA-256 digests.
- [`candidate.json`](candidate.json) — Structured machine-readable summary of claims, theorems, exact intervals, audit findings, and verified literature.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Standalone deterministic verifier (`numpy`, `sympy`, 80-dps `python-flint` `arb`, zero network calls, zero C++ build required): verifies all SHA-256s, audits all 768 MC rows, verifies Theorems 1–3 (incl. exact SVD, planar surface-code sharpness, BPT grid partitions, universal cloner marginals, and `arb` root intervals), runs 12 fail-closed tamper tests, and enforces hygiene/privacy checks.
- [`check_output.txt`](check_output.txt) — Exact byte-identical stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
- [`log.md`](log.md) — Concise work log.

## Headline Results

1. **Theorem 1 (Entanglement-Rank Cut-Flux Bound):** Exact formula $\chi_{\mathcal{S}}(D_A, D_B) = \mathrm{rank}_{\mathbb{F}_2}(H|_{D_A}) + \mathrm{rank}_{\mathbb{F}_2}(H|_{D_B}) - \mathrm{rank}_{\mathbb{F}_2}(H)$ equals $\log_2 \mathrm{SR}$ of the post-measurement state (verified via exact SVD on 6 stabilizer bipartitions), giving sharp 2D-local depth lower bounds under arbitrary adaptive classical control — converging monotonically to exact `4.0000` CNOT layers on the planar surface code (`4 - 4/(2L-1)`).
2. **Theorem 2 (Explicit-Constant Dynamic BPT & BT Bounds):** Self-contained proof of $k(d-1)^2 \le 48 \rho^2 w^4 n$ (tight in both $\rho$ and $w$, and ruling out embedding `[[288,12,18]]` at $(w,\rho)=(1,1/2)$ since `3468 > 3456`), dynamic single-ancilla form $(n/k) T_{\mathrm{EC}}^4 \ge (d-1)^2/(768\rho^2 r^4)$, and 5-line Bravyi–Terhal proof.
3. **Theorem 3 (Idling Depolarization Ceiling):** Self-contained universal-cloner + weak-monotonicity + quantum-Fano proof that $T \ge T_{\mathrm{crit}}^{\mathrm{dep}}(p) = \ln(3/2)/(-\ln(1-4p/3))$ forces $Q(\mathcal{D}_{p_{\mathrm{eff}}}) = 0$ and $\delta \ge \delta^*(1) \in [0.1892896249, 0.1892896250]$ ($k=1$), capping unprotected single-level 2D-local expander qLDPC blocks at $O(\alpha \rho r^2 / (h^2 p^2))$ qubits and forcing $S_{\mathrm{box}} = \Omega(h^2 p^2 \log(1/\delta)/(R \rho r^2 \ln(3/p)))$ if widened with ancillas.
4. **Honest Shard Audit:** Audited all 768 rows (`max_peff_err = 4.94e-09`, `max_ci_err = 5.00e-09`), exposing `K = 0` bugs on `bb_90_9x5` and `bb_180_9x10`, `K = 16` (vs `12`) on `bb_288_12x12`, missing BB torus wrap, greedy Toric coloring (`idle = 2`), and the phenomenological noise proxy — and recomputed exact $\mathbb{F}_2$ cut-ranks on corrected Bravyi et al. (2024) BB codes (`[[72,12,6]]`, `[[90,8,10]]`, `[[108,8,10]]`, `[[144,12,12]]`, `[[288,12,18]]`) and a deterministic HGP family.

## Reproduction

Requires Python 3 with `numpy`, `sympy`, and `python-flint`. Run:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh | diff -u check_output.txt -
```

Expected: exit code `0`, empty diff, runtime ~`2 s`.

## License

Text and data: CC BY 4.0. Code (`verify.py`, `verify.sh`, `solve.cpp`): Apache-2.0.

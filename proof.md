# PC-009510: Space and Time Overhead of Geometrically Local Quantum Fault Tolerance — Rigorous Lower Bounds and Audited Benchmarks

**Claim:** Partial result toward [`PC-009510`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009510) (*Space and time overhead of geometrically local quantum fault tolerance*). `PC-009510` itself remains **open**.

---

## 1. Problem Statement and Literature Context

Han and Liu (`arXiv:2609.28461`) prove that, below a constant threshold of locally stochastic circuit-level noise and with noiseless polynomial-size classical control whose running time is counted in physical depth, any adaptive Clifford+CCZ circuit of width $W$ and depth $D$ with classical output can be simulated to total-variation error $\varepsilon$ using $O(W)$ physical qubits (for sufficiently wide circuits, $W \ge C_F F(n)$ with $n = \Theta(\log(WD/\varepsilon))$ and $\log F(n) = O(\log n \log\log n)$) and physical depth $O(D \log(WD/\varepsilon))$ using unrestricted long-range gates. `PC-009510` asks:

> Restricting the ideal circuit to nearest-neighbour Clifford+CCZ layers on a $W$-site line or square grid and restricting the noisy fault-tolerant simulation to bounded-range gates on a 2D lattice of bounded qubit density (same noise and classical-control model), can one achieve constant space overhead $S = O(1)$ together with time overhead $O(\log(WD/\varepsilon))$ (or any $\mathrm{polylog}(WD/\varepsilon)$)? If not, what is the optimal tradeoff with matching upper and lower bounds?

Established landmarks (all cited from verified primary sources listed in Section 7):

- **Static 2D stabilizer codes:** Bravyi and Terhal (2009, `arXiv:0810.1983`) prove $d = O(L)$ on an $L \times L$ patch; Bravyi, Poulin, and Terhal (2010, `arXiv:0909.5200`) prove $kd^2 = O(n)$ for 2D local commuting projector codes.
- **Connectivity & syndrome-extraction depth:** Delfosse, Beverland, and Tremblay (2021, `arXiv:2109.14599`) prove $\Omega(n/\sqrt{N})$ 2D-local stabilizer measurement depth for local-expander codes and give matching $O(n^2)$-ancilla constant-depth and $O(n)$-ancilla $O(\sqrt{n})$-depth HGP constructions. Baspin and Krishna (2022, `arXiv:2106.00765`, `arXiv:2109.10982`) tie code parameters and required nonlocality to graph separators.
- **Constant-depth 2D noisy error correction:** Baspin, Fawzi, and Shayeghi (2023, `arXiv:2302.04317`) prove that 2D-local architectures whose error-correction cycles have constant depth require space overhead $\Omega(\sqrt{\log(1/\delta)})$ at logical error $\delta$ under constant depolarizing noise $p > 0$.
- **Nonlocal & quasi-local constant/low-overhead protocols:** Gottesman (2013, `arXiv:1310.2984`); Yamasaki and Koashi (2024, `arXiv:2207.08826`, concatenated quantum Hamming codes with constant space and quasi-polylog time); Tamiya (2024, `arXiv:2411.03683`, constant space and polylog time with qLDPC + concatenated Steane codes); Bravyi et al. (2024, `arXiv:2308.07915`, bivariate bicycle codes with degree-6 toroidal/bilayer connectivity); Pattison, Krishna, and Preskill (2025, `arXiv:2303.04798`, hierarchical codes concatenating constant-rate qLDPC with surface codes on a 2D bilayer, $K = \Omega(N/\log^2 N)$).
- **Dynamic 1D/2D nearest-neighbour constant-rate circuits:** Gidney and Bergamaschi (2025, `arXiv:2502.16132`) bypass the static BPT bound using dynamic stabilizer circuits (modified tower of Hamming codes on a 1D line), achieving constant coding rate ($>5\%$) with quasi-polylogarithmic time overhead for sufficiently wide circuits.

### What this partial result contributes

1. **Three self-contained, verified theorems** bearing directly on `PC-009510` (verified symbolically with `sympy`, numerically with `numpy` SVD/Choi checks, and with 80-digit outward-rounded `python-flint` `arb` intervals via `verify.py`):
   - **Theorem 1:** Exact entanglement-rank cut-flux lower bound on 2D-local non-destructive stabilizer measurement depth under arbitrary adaptive, noiseless, nonlocal classical control — with an **exact closed-form formula** $\chi_{\mathcal{S}}(D_A, D_B) = \mathrm{rank}_{\mathbb{F}_2}(H|_{D_A}) + \mathrm{rank}_{\mathbb{F}_2}(H|_{D_B}) - \mathrm{rank}_{\mathbb{F}_2}(H)$, exact tightness ($T_{\mathrm{CNOT}}^{\mathrm{LB}} = 4 - 4/(2L-1) \to 4$) on the planar surface code, and balanced-cut scaling covering arbitrary aspect ratios and quadratic ancilla blowup.
   - **Theorem 2:** Explicit-constant 2D Bravyi–Poulin–Terhal inequality $k(d-1)^2 \le 48 \rho^2 w^4 n$ (proved self-contained from the Local Cleaning and Expansion Lemmas, with simultaneous tightness of the $\rho^2 w^4$ scaling and a finite-size obstruction ruling out embedding Bravyi et al.'s $[[288,12,18]]$ code at $(w,\rho)=(1,1/2)$), its single-ancilla depth-$T_{\mathrm{EC}}$ dynamic corollary $(n/k) T_{\mathrm{EC}}^4 \ge (d-1)^2 / (768 \rho^2 r^4)$, and a 5-line proof of Bravyi–Terhal ($d < \rho w \min(\Lambda_W, \Lambda_H) + 1$).
   - **Theorem 3:** Exact unprotected idling depolarization ceiling $T_{\mathrm{crit}}^{\mathrm{dep}}(p) = \ln(3/2)/(-\ln(1 - 4p/3))$ proved via the universal 1-to-2 symmetric cloner, weak monotonicity, and the quantum Fano inequality — giving $\delta \ge \delta^*(1) \in [0.1892896249, 0.1892896250]$ for $k=1$ (and $\delta > \frac{1}{2}(1-1/k)$ for $k \ge 2$) whenever $T_{\mathrm{EC}} \ge T_{\mathrm{crit}}^{\mathrm{dep}}(p)$. Combined with Theorem 1, this caps any single-level constant-rate 2D-local expander qLDPC block at constant size $O(\alpha \rho r^2 / (h^2 p^2))$ and forces $S_{\mathrm{box}} = \Omega(h^2 p^2 \log(1/\delta)/(R \rho r^2 \ln(3/p)))$ if widened with ancillas.
2. **Complete, transparent audit** of the 16 production simulation shards (`data/results_0.json.gz`–`data/results_15.json.gz`, `194,384` B raw / `30,220` B compressed, 768 MC rows) and `solve.cpp`, catching **six concrete bugs/limitations** (including two `K = 0` BB codes and a `K = 16` misparameterized `[[288,12,18]]` code) and supplementing them with exact $\mathbb{F}_2$ cut-rank calculations on the **corrected** Bravyi et al. (2024) BB codes and a portable deterministic HGP benchmark family.

We do **not** present the `solve.cpp` phenomenological simulation as solving `PC-009510`.

---

## 2. Theorem 1 — Exact Entanglement-Rank Cut-Flux Lower Bound

### Definitions

Let $\mathcal{S} \subset \mathcal{P}_n$ be an abelian Pauli stabilizer group on $n$ data qubits $D$ containing no $-I$, with $r(\mathcal{S}) = \dim_{\mathbb{F}_2} \mathcal{S}$ independent generators (ignoring phases) and symplectic parity-check matrix $H = [H_X \mid H_Z] \in \mathbb{F}_2^{m \times 2n}$ (so $r(\mathcal{S}) = \mathrm{rank}_{\mathbb{F}_2}(H)$). For any bipartition $D = D_A \sqcup D_B$, let $\mathcal{S}_U = \{P \in \mathcal{S} : \mathrm{supp}(P) \subseteq U\}$ and define the **stabilizer entanglement rank** across $(D_A, D_B)$:
$$\chi_{\mathcal{S}}(D_A, D_B) := r(\mathcal{S}) - r(\mathcal{S}_{D_A}) - r(\mathcal{S}_{D_B}) = \dim_{\mathbb{F}_2}\!\big(\mathcal{S} / (\mathcal{S}_{D_A}\mathcal{S}_{D_B})\big).$$

### Lemma 1.1 (Exact Closed Form and Post-Measurement Schmidt Rank)

1. *(Closed form)* $\chi_{\mathcal{S}}(D_A, D_B) = \mathrm{rank}_{\mathbb{F}_2}(H|_{D_A}) + \mathrm{rank}_{\mathbb{F}_2}(H|_{D_B}) - \mathrm{rank}_{\mathbb{F}_2}(H)$, where $H|_U$ restricts $H$ to the $2|U|$ symplectic columns of $U$. For CSS codes ($H_X, H_Z$), $\chi_{\mathcal{S}} = \chi_X + \chi_Z$ with $\chi_X = \mathrm{rank}(H_X|_{D_A}) + \mathrm{rank}(H_X|_{D_B}) - \mathrm{rank}(H_X)$ and similarly for $H_Z$.
2. *(Schmidt rank)* For any valid syndrome $s \in \mathrm{Hom}(\mathcal{S}, \{\pm 1\})$, let $\Pi_s = |\mathcal{S}|^{-1} \sum_{P \in \mathcal{S}} s(P) P$ act on $D$ of $|\Phi^+\rangle_{D_A R_A} \otimes |\Phi^+\rangle_{D_B R_B}$, producing the normalized pure state $|\Psi_s\rangle = 2^{r(\mathcal{S})/2} (\Pi_s \otimes I_{R_A R_B}) |\Phi^+\rangle_{D_A R_A} |\Phi^+\rangle_{D_B R_B}$. Then all nonzero singular values of $|\Psi_s\rangle$ across $(D_A R_A) : (D_B R_B)$ are equal, and its exact Schmidt rank is
$$\mathrm{SR}_{D_A R_A : D_B R_B}(|\Psi_s\rangle) = 2^{\chi_{\mathcal{S}}(D_A, D_B)}.$$

**Proof.**
*(1)* The linear restriction map $\pi_B : \mathrm{rowsp}(H) \to \mathbb{F}_2^{2|D_B|}$ has kernel $\{P \in \mathcal{S} : \mathrm{supp}(P) \subseteq D_A\} = \mathcal{S}_{D_A}$ and image $\mathrm{rowsp}(H|_{D_B})$. By rank-nullity, $r(\mathcal{S}) - r(\mathcal{S}_{D_A}) = \mathrm{rank}(H|_{D_B})$, and symmetrically $r(\mathcal{S}) - r(\mathcal{S}_{D_B}) = \mathrm{rank}(H|_{D_A})$. Adding the two equations and subtracting $r(\mathcal{S})$ yields the formula. The CSS split follows from block diagonality of $H$.

*(2)* Choose a transversal $T$ of coset representatives for $\mathcal{S} / (\mathcal{S}_{D_A}\mathcal{S}_{D_B})$ (so $|T| = 2^{\chi_{\mathcal{S}}(D_A, D_B)}$; note $\mathcal{S}_{D_A} \cap \mathcal{S}_{D_B} = \{I\}$). Since $s$ is a character on $\mathcal{S}$, for each $g = g_A \otimes g_B \in T$:
$$\sum_{a \in \mathcal{S}_{D_A},\, b \in \mathcal{S}_{D_B}} s(gab)\,(g_A a \otimes I_{R_A})|\Phi^+\rangle_A \otimes (g_B b \otimes I_{R_B})|\Phi^+\rangle_B = s(g)\,|u_g\rangle_{D_A R_A} \otimes |v_g\rangle_{D_B R_B},$$
where $|u_g\rangle = \sum_{a \in \mathcal{S}_{D_A}} s(a)(g_A a \otimes I_{R_A})|\Phi^+\rangle_A$ and $|v_g\rangle = \sum_{b \in \mathcal{S}_{D_B}} s(b)(g_B b \otimes I_{R_B})|\Phi^+\rangle_B$. For $g, g' \in T$, if $g_A a \propto g'_A a'$ (equal up to phase) for some $a, a' \in \mathcal{S}_{D_A}$, then $g g' a a' \propto I_{D_A} \otimes P_{D_B}$ lies in $\mathcal{S}_{D_B}$, forcing $g$ and $g'$ into the same coset of $\mathcal{S}_{D_A}\mathcal{S}_{D_B}$, so $g = g'$. Because Pauli-Bell states $\{(P \otimes I)|\Phi^+\rangle\}$ are orthonormal over projective Paulis $P$, the sets $\{|u_g\rangle\}_{g \in T}$ are pairwise orthogonal and each has the same norm $\sqrt{|\mathcal{S}_{D_A}|}$; symmetrically $\{|v_g\rangle\}_{g \in T}$ are pairwise orthogonal with equal norm $\sqrt{|\mathcal{S}_{D_B}|}$. Thus $\{|u_g\rangle, |v_g\rangle\}_{g \in T}$ gives the exact Schmidt decomposition with $|T| = 2^{\chi_{\mathcal{S}}(D_A, D_B)}$ equal singular values. $\square$

*Independent verification (`verify.py`):* Brute-force `numpy` SVD confirms exact equality $\mathrm{SR} = 2^{\chi_{\mathcal{S}}}$ and uniform singular values across all 6 tested bipartitions: Bell pair (`chi=2`), `[[4,2,2]]` (`chi=2`), `[[5,1,3]]` contiguous and non-contiguous (`chi=4, 4`), and Steane `[[7,1,3]]` (`[0,1,2]`: `chi=4` with `r_B=2 > 0`; `[0,3,6]`: `chi=6`).

### Theorem 1.2 (2D-Local Stabilizer Measurement Gate-Count and Depth Lower Bounds)

Suppose physical qubits (data $D$ and ancillas $Q$) are embedded in a 2D integer grid $\Lambda_W \times \Lambda_H$ with at most $\rho$ qubits per site and two-qubit gates restricted to pairs at $\ell_1$-distance $\le r$. Consider any single-cycle circuit implementing the non-destructive projective stabilizer measurement instrument $\rho \mapsto \sum_s \Pi_s \rho \Pi_s \otimes |s\rangle\langle s|$ (up to a known single-qubit Pauli frame correction conditioned on outcomes), starting from ancillas unentangled across a bipartition $A \sqcup B$ ($A = D_A \sqcup Q_A, B = D_B \sqcup Q_B$), allowing arbitrary single-qubit gates, resets, projective measurements, and **noiseless, instantaneous, nonlocal adaptive classical control**. Let $g_{\mathrm{cross}}(A, B)$ be the number of two-qubit gates crossing $A|B$ along any nonzero-probability measurement branch, and let $T_{\mathrm{EC}}$ be the circuit depth.

1. *(Crossing-gate bound)* For arbitrary 2-qubit unitaries (operator Schmidt rank $\le 4$ in the Pauli basis $\{I, X, Y, Z\}$), $2 g_{\mathrm{cross}}^{\mathrm{gen}}(A, B) \ge \chi_{\mathcal{S}}(D_A, D_B)$. For CNOT/CZ/controlled-Pauli gates (operator Schmidt rank $= 2$), $g_{\mathrm{cross}}^{\mathrm{CNOT}}(A, B) \ge \chi_{\mathcal{S}}(D_A, D_B)$.
2. *(Single-cut depth bound)* Across any vertical cut $x = x_0 + \tfrac{1}{2}$ (resp. horizontal cut $y = y_0 + \tfrac{1}{2}$), at most $\rho r \Lambda_H$ (resp. $\rho r \Lambda_W$) disjoint range-$r$ gates cross per layer, hence
$$T_{\mathrm{EC}}^{\mathrm{gen}} \ge \frac{\chi_{\mathcal{S}}(D_A, D_B)}{2 \rho r \Lambda_H}, \qquad T_{\mathrm{EC}}^{\mathrm{CNOT}} \ge \frac{\chi_{\mathcal{S}}(D_A, D_B)}{\rho r \Lambda_H}.$$
3. *(Sum-over-all-cuts / wire-length bound)* For any layout of $N_{\mathrm{phys}} = |D \cup Q|$ qubits in $\Lambda_W \times \Lambda_H$, summing over all $\Lambda_W - 1$ vertical cuts $A_{x_0} = \{u : x_u \le x_0\}$ (with $B_{x_0} = (D \cup Q) \setminus A_{x_0}$) and all $\Lambda_H - 1$ horizontal cuts $A'_{y_0} = \{u : y_u \le y_0\}$ (with $B'_{y_0} = (D \cup Q) \setminus A'_{y_0}$) yields
$$T_{\mathrm{EC}}^{\mathrm{gen}} \ge \frac{\sum_{x_0} \chi_{\mathcal{S}}(D \cap A_{x_0}, D \cap B_{x_0}) + \sum_{y_0} \chi_{\mathcal{S}}(D \cap A'_{y_0}, D \cap B'_{y_0})}{r \, N_{\mathrm{phys}}}, \qquad T_{\mathrm{EC}}^{\mathrm{CNOT}} \ge \frac{2\left(\sum_{x_0} \chi_{\mathcal{S}}(D \cap A_{x_0}, D \cap B_{x_0}) + \sum_{y_0} \chi_{\mathcal{S}}(D \cap A'_{y_0}, D \cap B'_{y_0})\right)}{r \, N_{\mathrm{phys}}}.$$

**Proof.**
Feed $|\Phi^+\rangle_{D_A R_A} |\Phi^+\rangle_{D_B R_B}$ into $D$ and the unentangled initial ancilla state $|\alpha\rangle_{Q_A} |\beta\rangle_{Q_B}$ into $Q$; the initial Schmidt rank across $(A R_A) : (B R_B)$ is $1$ ($\log_2 \mathrm{SR} = 0$). Along any nonzero-probability measurement branch $m$ with syndrome $s$, local unitaries, local fresh ancillas, and local projective measurements (conditioned on $m$, with arbitrary adaptive classical feedforward) never increase Schmidt rank. A crossing two-qubit unitary $U_{uv}$ admits a decomposition $U_{uv} = \sum_{\alpha=1}^{\kappa} A_\alpha \otimes B_\alpha$ with $\kappa \le 4$ (arbitrary) or $\kappa = 2$ (CNOT/CZ/controlled-Pauli), multiplying $\mathrm{SR}$ by at most $\kappa$. At the end of the circuit, the reduced state on $DR$ is the pure state $|\Psi_s\rangle$ (up to a local Pauli frame), so the joint pure state on $DRQ$ factors as $|\Psi_s\rangle_{DR} \otimes |\phi_m\rangle_{Q_A Q_B}$, giving $\mathrm{SR} \ge \mathrm{SR}(|\Psi_s\rangle) = 2^{\chi_{\mathcal{S}}(D_A, D_B)}$ by Lemma 1.1. Taking $\log_2$ gives (1).

For (2), any gate with $x_u \le x_0 < x_v$ and $(x_v - x_u) + |y_v - y_u| \le r$ has $x_u \in \{x_0 - r + 1, \dots, x_0\}$, covering at most $r \Lambda_H$ lattice sites and $\rho r \Lambda_H$ qubits on the left; since each qubit enters at most one gate per parallel layer, at most $\rho r \Lambda_H$ crossing gates execute per layer. Dividing (1) by $\rho r \Lambda_H$ gives (2).

For (3), in any parallel layer of disjoint two-qubit gates $\{(u_j, v_j)\}$ on $N_{\mathrm{phys}}$ qubits, there are at most $N_{\mathrm{phys}}/2$ gates, and each gate crosses $|x_{u_j} - x_{v_j}|$ vertical cuts and $|y_{u_j} - y_{v_j}|$ horizontal cuts, with $|x_{u_j} - x_{v_j}| + |y_{u_j} - y_{v_j}| \le r$. Thus the sum $\sum_{x_0} g_{\mathrm{cross}}(x_0) + \sum_{y_0} g_{\mathrm{cross}}(y_0)$ increases by at most $\frac{r}{2} N_{\mathrm{phys}}$ per layer. Combining with (1) gives (3). $\square$

*Exact asymptotic sharpness on the planar surface code:* For the unrotated $L \times L$ planar surface code ($n = L^2 + (L-1)^2$, $k = 1$, embedded on $(2L-1) \times (2L-1)$ with $N_{\mathrm{phys}} = (2L-1)^2$, $r = 1$), exact GF(2) computation in `verify.py` gives $\sum \chi_{\mathcal{S}} = 4(L-1)(2L-1)$, yielding
$$T_{\mathrm{EC}}^{\mathrm{CNOT}} \ge \frac{8(L-1)(2L-1)}{(2L-1)^2} = 4 - \frac{4}{2L-1} \xrightarrow{L \to \infty} 4,$$
which matches the optimal 4-CNOT-layer planar surface-code stabilizer measurement schedule with **asymptotic constant factor `1.0000`**. On the periodic toric code placed on an *open* $2L \times 2L$ grid ($r=1$, where wrap-around checks span $2L-1$ sites), $\chi_{\mathrm{mid}} = 4L - 2$ and $\sum \chi_{\mathcal{S}} = 8(L-1)(2L-1)$, giving $T_{\mathrm{EC}}^{\mathrm{CNOT}} \to 8$ (exact `sympy` limits verified).

### Corollary 1.3 (Single-Block Expander Bottleneck)

Suppose a CSS/stabilizer code on $n$ data qubits ($k = Rn$ logical qubits) satisfies $\chi_{\mathcal{S}}(D_A, D_B) \ge h n$ for every $\frac{1}{4}$-balanced bipartition ($\frac{n}{4} \le |D_A| \le \frac{3n}{4}$), and is placed in a 2D rectangle $\Lambda_W \times \Lambda_H$ of site capacity $N_{\mathrm{box}} = \rho \Lambda_W \Lambda_H$ (so $\min(\Lambda_W, \Lambda_H) \le \sqrt{N_{\mathrm{box}}/\rho}$). Then **either**:
- $\rho \min(\Lambda_W, \Lambda_H) \ge n/4$, forcing quadratic capacity $N_{\mathrm{box}} \ge n^2 / (16\rho)$ (matching the $O(n^2)$-ancilla constant-depth construction of Delfosse–Beverland–Tremblay 2021), **or**
- sweeping a cut perpendicular to the longer side changes $|D_A|$ by at most $\rho \min(\Lambda_W, \Lambda_H) < n/4$ per step, yielding a $\frac{1}{4}$-balanced cut and forcing
$$T_{\mathrm{EC}}^{\mathrm{gen}} \ge \frac{h n}{2 r \sqrt{\rho N_{\mathrm{box}}}}, \qquad T_{\mathrm{EC}}^{\mathrm{CNOT}} \ge \frac{h n}{r \sqrt{\rho N_{\mathrm{box}}}}.$$

Equivalently, with space overhead $S_{\mathrm{box}} := N_{\mathrm{box}} / k$ and rate $R = k/n$, $T_{\mathrm{EC}}^{\mathrm{gen}} \sqrt{S_{\mathrm{box}}} \ge \frac{h}{2r}\sqrt{\frac{n}{\rho R}}$ — confirming why a monolithic expander qLDPC block of size $n = \Theta(W)$ cannot achieve $\mathrm{polylog}(W)$ time overhead at constant space overhead in 2D.

*Scope remark:* Theorem 1.2 applies to a single-cycle non-destructive stabilizer measurement starting from unentangled ancillas across $A|B$. Destructive measurements (e.g., Bell measurement via 1 CNOT followed by $X, Z$ readout) collapse the data state and therefore have smaller output Schmidt rank; pre-shared Bell pairs created in an earlier cycle shift the entanglement cost onto that earlier cycle.

---

## 3. Theorem 2 — Explicit-Constant 2D BPT, BT, and Single-Ancilla Dynamic Bounds

Let $\mathcal{C} = [[n, k, d]]$ ($d \ge 2$) be any (not necessarily CSS, possibly degenerate) stabilizer code embedded on $Q \subset \mathbb{Z}^2$ with site density parameter $\rho$ — either an integer $\rho \ge 1$ (at most $\rho$ qubits per lattice site) or a bipartite checkerboard sublattice with $\rho = 1/2$ (all occupied sites sharing the same parity of $x+y$, as for data qubits of the 2D toric code, so any $m$-site axis-aligned rectangle holds at most $\lceil m/2 \rceil$ qubits). Assume every stabilizer generator $g_j$ has $\ell_\infty$-diameter $\le w$ ($w \ge 1$), so any two qubits sharing a generator satisfy $\|u - v\|_\infty \le w$. Let $\partial_+ M$ denote qubits in $Q \setminus M$ sharing at least one generator with $M$. A region $M \subseteq Q$ is *correctable* if every $P \in \mathcal{N}(\mathcal{S})$ with $\mathrm{supp}(P) \subseteq M$ lies in $\langle iI \rangle \mathcal{S}$. (In particular, every $M$ with $|M| \le d - 1$ is correctable.)

### Lemma 2.1 (Local Cleaning Lemma)

If $M \subseteq Q$ is correctable and $L \in \mathcal{N}(\mathcal{S})$, then there exists a stabilizer $S = \prod_{\mathrm{supp}(g_j) \cap M \ne \emptyset} g_j^{x_j} \in \mathcal{S}$ (hence $\mathrm{supp}(S) \subseteq M \cup \partial_+ M$) such that $(LS)|_M \propto I_M$.

**Proof.** Let $R \subseteq \mathbb{F}_2^{2|M|}$ be the subspace spanned by symplectic restrictions $\{g_j|_M : \mathrm{supp}(g_j) \cap M \ne \emptyset\}$. Any $v \in R^{\perp_\omega}$ (under the non-degenerate symplectic form $\omega$ on $\mathbb{F}_2^{2|M|}$) represents a Pauli operator $V$ supported on $M$ commuting with every $g_j$ (trivially those disjoint from $M$). Since $M$ is correctable, $V \in \langle iI \rangle \mathcal{S}$, so $L$ commutes with $V$, giving $\omega(L|_M, v) = 0$. Hence $L|_M \in (R^{\perp_\omega})^{\perp_\omega} = R$, so some product $S$ of generators touching $M$ cancels $L|_M$ up to phase. $\square$

### Lemma 2.2 (Disjoint Union, Expansion, and Square Correctability)

1. *(Disjoint Union)* If $M_1, \dots, M_t$ are correctable and pairwise at $\ell_\infty$-distance $\ge w + 1$, then $M = \bigsqcup_j M_j$ is correctable (any $L \in \mathcal{N}(\mathcal{S})$ on $M$ factors as $\bigotimes_j L_j$ where each $L_j$ individually commutes with every generator, so $L_j \in \langle iI \rangle \mathcal{S}$).
2. *(Expansion, BPT 2010)* If $A, B \subseteq Q$ are disjoint, both correctable, and $\partial_+ A \subseteq B$, then $A \cup B$ is correctable. *Proof:* For $L \in \mathcal{N}(\mathcal{S})$ supported on $A \cup B$, apply Lemma 2.1 to clean $L$ off $A$ using $S$ supported in $A \cup \partial_+ A \subseteq A \cup B$. Then $LS \in \mathcal{N}(\mathcal{S})$ is supported on $B$, so $LS \in \langle iI \rangle \mathcal{S}$ and hence $L \in \langle iI \rangle \mathcal{S}$. $\square$
3. *(Correctability of $s \times s$ squares)* For any integer $s \ge 1$ with $4\rho w s \le d - 1$ — or, when $s \ge 2w$, with $4\rho w(s - w) \le d - 1$ — every subset of an $s \times s$ square in $\mathbb{Z}^2$ is correctable. *Proof:* For integer $\rho \ge 1$, every region of $m$ sites holds at most $\rho m$ qubits; on the $\rho = 1/2$ checkerboard, an odd-side square of side $s_K \le 2w - 1$ still holds at most $\lceil (2w-1)^2/2 \rceil = 2w^2 - 2w + 1 \le 2w^2 = 4\rho w^2$ qubits (and $(2w)^2/2 = 4\rho w^2$ for $s_K = 2w$), while every width-$w$ annular square frame $B_k$ of outer side $s_{k-1} > 2w$ splits into four $(s_{k-1}-w) \times w$ strips whose alternating parity imbalances cancel ($+1-1+1-1=0$ when $s_{k-1}-w$ and $w$ are both odd, and $0$ otherwise), so $B_k$ holds **exactly** $2w(s_{k-1}-w) = 4\rho w(s_{k-1}-w)$ sites of each parity. Thus, in both cases, if $s \le 2w$ the square holds $\le d - 1$ qubits directly (for $s = 2w$: $\le 4\rho w^2 = 4\rho w(s-w) \le d-1$; for $s < 2w$: $\le 2\rho w s < 4\rho w s \le d-1$, noting on the checkerboard $\lceil s^2/2 \rceil \le \lceil 2ws/2 \rceil = ws < 2ws = 4\rho ws$). For $s > 2w$, peel outer frames $B_k$ of width $w$ from squares of side $s_{k-1} \in (2w, s]$ down to an inner core $A_K$ of side $s_K \in [1, 2w]$. Each frame holds $\le 4\rho w(s_{k-1}-w) \le 4\rho w(s-w) \le d - 1$ qubits, and $|A_K| \le 4\rho w^2 \le 4\rho w(s-w) \le d - 1$, while $\partial_+ A_k \subseteq B_k$. Inducting outward via (2) proves the $s \times s$ square is correctable. $\square$

### Theorem 2A (Explicit-Constant 2D Bravyi–Poulin–Terhal Bound)

For every $[[n, k, d]]$ stabilizer code ($d \ge 2$) on $Q \subset \mathbb{Z}^2$ with site density $\le \rho$ and stabilizer $\ell_\infty$-diameter $\le w$ ($w \ge 1$):
$$k(d - 1)^2 \le 48 \rho^2 w^4 n.$$
Moreover, when $d - 1 \ge 4\rho w^2$, setting $s = \lfloor (d-1)/(4\rho w) \rfloor + w \ge 2w$ gives the sharper finite-size bound
$$k \le \frac{3 w^2}{(s + w)^2}\, n.$$

**Proof.** If $d - 1 < 4\rho w^2$, then $48 \rho^2 w^4 / (d-1)^2 > 3 > 1 \ge k/n$ holds trivially. Otherwise $s := \lfloor (d-1)/(4\rho w) \rfloor + w \ge 2w$ satisfies $4\rho w(s - w) \le d - 1$. Set period $P = s + w$ and tile $\mathbb{Z}^2$ by $A_0 = \bigsqcup_{i,j} [iP, iP+s-1] \times [jP, jP+s-1]$ and $B_0 = \bigsqcup_{i,j} (H_{i,j} \sqcup V_{i,j})$, where:
- $H_{i,j} = [iP, iP+s-1] \times [jP+s, jP+s+w-1]$ (area $sw$),
- $V_{i,j} = [iP+s, iP+s+w-1] \times [jP+w, jP+s-w-1]$ (area $w(s-2w)$).

Every pair of distinct components within $A_0$ is at $\ell_\infty$-distance $\ge w + 1$, and every pair of distinct components within $B_0$ ($H$–$H$, $V$–$V$, and $H$–$V$) is at $\ell_\infty$-distance $\ge w + 1$ (brute-force verified in `verify.py` for 12 `(w, s)` pairs). Each $A$-square is correctable by Lemma 2.2(3). For each $H$-bar of $sw$ sites (and each smaller $V$-bar of $w(s-2w) < sw$ sites), note $\rho sw = \rho w(s-w) + \rho w^2 \le (d-1)/2$: for integer $\rho \ge 1$ the qubit count is $\le (d-1)/2 < d - 1$, and on the $\rho = 1/2$ checkerboard (where $d-1 \ge 4\rho w^2 = 2w^2 \ge 2$) the qubit count is at most $\lceil sw/2 \rceil \le (d-1)/2 + 1/2 \le \frac{3}{4}(d-1) < d - 1$. Hence both $A = Q \cap A_0$ and $B = Q \cap B_0$ are correctable by Lemma 2.2(1). Let $C = Q \setminus (A \cup B)$, and pick logical Pauli generators $L_1, \dots, L_{2k} \in \mathcal{N}(\mathcal{S})$ forming an $\mathbb{F}_2$-basis of $\mathcal{N}(\mathcal{S})/(\langle iI \rangle \mathcal{S}) \cong \mathbb{F}_2^{2k}$. Because $A$ is correctable, Lemma 2.1 cleans *all* $2k$ generators off $A$ to coset representatives $L'_1, \dots, L'_{2k} \in \mathcal{N}(\mathcal{S})$ supported entirely in $B \cup C$. Consider the $\mathbb{F}_2$-linear map $\phi : \mathbb{F}_2^{2k} \to \mathbb{F}_2^{2|C|}$ sending $a \in \mathbb{F}_2^{2k}$ to the symplectic vector of $\big(\prod_{j=1}^{2k} (L'_j)^{a_j}\big)\big|_C$. If $a \in \ker(\phi)$, then $L' := \prod_{j=1}^{2k} (L'_j)^{a_j} \in \mathcal{N}(\mathcal{S})$ satisfies $L'|_C \propto I_C$, so $\mathrm{supp}(L') \subseteq (B \cup C) \setminus C = B$; correctability of $B$ forces $L' \in \langle iI \rangle \mathcal{S}$, and linear independence of $L'_1, \dots, L'_{2k}$ modulo $\langle iI \rangle \mathcal{S}$ forces $a = 0$. Thus $\phi$ is injective, giving $2k \le 2|C|$, i.e., $k \le |C|$ (valid for CSS and non-CSS stabilizer codes alike).

Per $P \times P$ cell, $|C_0| = (s+w)^2 - s^2 - sw - w(s-2w) = 3w^2$ (verified in `sympy`). Averaging $|Q \cap (C_0 + (t_x, t_y))|$ over all $P^2$ translations $(t_x, t_y) \in \mathbb{Z}_P^2$ gives an exact expectation $\frac{3w^2}{P^2} n$ with zero boundary terms, so some shift achieves $k \le \frac{3w^2}{(s+w)^2} n$. Finally, $s + w = \lfloor (d-1)/(4\rho w) \rfloor + 2w > \frac{d-1}{4\rho w} + 2w - 1 \ge \frac{d-1}{4\rho w}$ yields $k \le \frac{48\rho^2 w^4}{(d-1)^2} n$. $\square$

*Simultaneous tightness of $\rho$ and $w$:* Place a single asymptotically good qLDPC code of $n_0 = \rho w^2$ qubits, $k_0 = c_k n_0$, $d_0 = c_d n_0$ (Panteleev–Kalachev 2022 class) inside a $w \times w$ square at density $\rho$: every stabilizer has $\ell_\infty$-diameter $\le w$, and $k_0 d_0^2 / (\rho^2 w^4 n_0) = c_k c_d^2 = \Theta(1)$, matching Theorem 2A in **every** parameter $(n, k, d, \rho, w)$ (`sympy`-verified).

*Finite-size obstruction on BB `[[288,12,18]]`:* At $(w, \rho) = (1, 1/2)$, $k(d-1)^2 = 12 \cdot 17^2 = 3468 > 48 \cdot (1/4) \cdot 1^4 \cdot 288 = 3456$, proving directly that Bravyi et al.'s `[[288,12,18]]` code cannot be embedded on a 2D checkerboard with $w = 1$ (Tamper Test `T9` in `verify.py`). On the 2D toric code ($L=4,6,8,10$, $\rho=1/2, w=2$), the minimum ratio $\text{RHS}/\text{LHS}$ is `237.04x` (at $L=10$).

### Theorem 2B (Dynamic Single-Ancilla Depth-$T_{\mathrm{EC}}$ Form)

If each stabilizer generator is read out by a single measurement ancilla in a depth-$T_{\mathrm{EC}}$ circuit of $\ell_1$-range-$r$ gates (without pre-shared long-range entanglement or multi-ancilla classical parity splitting), every generator lies in its ancilla's backward light cone of $\ell_1$-radius $\le r T_{\mathrm{EC}}$, hence $\ell_\infty$-diameter $w \le 2 r T_{\mathrm{EC}}$. Substituting into Theorem 2A (`sympy`: $48 \cdot 2^4 = 768$) gives
$$\frac{n}{k}\, T_{\mathrm{EC}}^4 \ge \frac{(d - 1)^2}{768 \rho^2 r^4}.$$

*Scope caveat (how FT protocols bypass Theorem 2B):* Multi-ancilla parity splitting (Shor-style / flag / lattice-surgery measurements, where a stabilizer's parity is the XOR of multiple local ancilla outcomes) and non-static dynamic stabilizer *circuits* (e.g., Gidney–Bergamaschi 2025, `arXiv:2502.16132`) break the condition $w \le 2 r T_{\mathrm{EC}}$. Notice also that even when Theorem 2B holds, $S = O(1)$ with $d = \Theta(\log(1/\delta))$ permits $T_{\mathrm{EC}} = \Omega(\sqrt{\log(1/\delta)})$, which is still sub-logarithmic — the idling-noise barrier in Theorem 3 explains why growing $T_{\mathrm{EC}}$ without inner error suppression fails under constant circuit-level noise $p > 0$.

### Theorem 2C (Bravyi–Terhal 2009 Distance Bound, 5-Line Proof)

On an open rectangular grid $\Lambda_W \times \Lambda_H$ with density parameter $\rho$ (integer $\rho \ge 1$ or $\rho = 1/2$ checkerboard) and stabilizer $\ell_\infty$-diameter $\le w$, if $k \ge 1$ then $d < \rho w \min(\Lambda_W, \Lambda_H) + 1$. *Proof:* Slice perpendicular to the shorter side into alternating odd and even strips of thickness $w$ (so $C = \emptyset$). If $\rho w \min(\Lambda_W, \Lambda_H) \le d - 1$, then since $d - 1 \in \mathbb{Z}$ we have $\lceil \rho w \min(\Lambda_W, \Lambda_H) \rceil \le d - 1$ (covering the odd-area $\rho = 1/2$ checkerboard case as well), so every strip holds $\le d - 1$ qubits and strips of the same parity are separated by $\ell_\infty$-distance $\ge w + 1$; thus both $A_{\mathrm{odd}}$ and $A_{\mathrm{even}}$ are correctable by Lemma 2.2(1), giving $k \le |C| = 0$. $\square$

---

## 4. Theorem 3 — Exact Unprotected Idling Depolarization Ceiling

### Lemma 3.1 (Exact $T$-Step Noise Composition)

Applying independent bit-flip noise $\mathcal{E}_p(\rho) = (1-p)\rho + p X\rho X$ for $T$ idle steps gives $\mathcal{E}_{p_{\mathrm{eff}}^{\mathrm{bf}}(T)}$ with $p_{\mathrm{eff}}^{\mathrm{bf}}(T) = \frac{1}{2}(1 - (1 - 2p)^T)$. Applying single-qubit depolarizing noise $\mathcal{D}_p(\rho) = (1-p)\rho + \frac{p}{3}(X\rho X + Y\rho Y + Z\rho Z)$ for $T$ idle steps gives $\mathcal{D}_{p_{\mathrm{eff}}^{\mathrm{dep}}(T)}$ with
$$p_{\mathrm{eff}}^{\mathrm{dep}}(T) = \frac{3}{4}\!\left(1 - \left(1 - \frac{4}{3}p\right)^T\right).$$
*(Both induction steps verified symbolically in `sympy`.)*

### Theorem 3A (Self-Contained Zero-Capacity and Logical-Error Floor for $q \ge 1/4$)

For any $q \in [1/4, 3/4]$, any $n \ge 1$, any $k \ge 1$ logical qubits, and any encoding/decoding pair $(\mathcal{E}, \mathcal{R})$ (with arbitrary nonlocal, noiseless classical computation) transmitting $k$ qubits through $\mathcal{D}_q^{\otimes n}$ with entanglement infidelity $\delta := 1 - F_e$:
$$h_2(\delta) + \delta \log_2(4^k - 1) \ge k.$$
In particular, $\delta \ge \delta^*(1) \in [0.1892896249, 0.1892896250]$ for $k = 1$, and $\delta > \frac{1}{2}(1 - 1/k)$ for all $k \ge 2$. Equivalently, under per-step idling depolarizing noise $p \in (0, 3/4)$, avoiding this zero-capacity floor requires
$$T < T_{\mathrm{crit}}^{\mathrm{dep}}(p) := \frac{\ln(3/2)}{-\ln(1 - 4p/3)}.$$

**Proof.** Define the 1-to-2 symmetric universal cloning isometry $V : \mathbb{C}^2 \to \mathbb{C}^2_{B_1} \otimes \mathbb{C}^2_{B_2} \otimes \mathbb{C}^2_E$ by
$$V|0\rangle = \sqrt{\tfrac{2}{3}}|001\rangle - \sqrt{\tfrac{1}{6}}(|010\rangle + |100\rangle), \qquad V|1\rangle = -\sqrt{\tfrac{2}{3}}|110\rangle + \sqrt{\tfrac{1}{6}}(|101\rangle + |011\rangle).$$
Then $V^\dagger V = I$ and both marginals equal $\mathcal{D}_{1/4}(\rho)$ on the operator-spanning basis $\{|0\rangle\langle 0|, |1\rangle\langle 1|, |+\rangle\langle +|, |+i\rangle\langle +i|\}$ (`verify.py`), hence for all $\rho$. For $q \in [1/4, 3/4]$, $\mathcal{D}_q$ is a convex mixture of $\mathcal{D}_{1/4}$ and the completely depolarizing channel $\mathcal{D}_{3/4}(\rho) = I/2$, which trivially admits a symmetric extension (discard input and prepare $(I/2)_{B_1} \otimes (I/2)_{B_2}$). Tensoring yields a symmetric 1-to-2 extension $|\Psi\rangle_{R B_1^n B_2^n E'}$ of $(\mathrm{id}_R \otimes \mathcal{D}_q^{\otimes n} \circ \mathcal{E})(|\Phi_k\rangle\langle\Phi_k|)$ with $S(R) = k$, $S(B_1^n) = S(B_2^n)$, and $S(RB_1^n) = S(RB_2^n)$. By purity, $S(RB_1^n) = S(B_2^n E')$ and $S(RB_2^n) = S(B_1^n E')$, so
$$2\, I_c(R \rangle B_1^n) = [S(B_1^n) - S(B_1^n E')] + [S(B_2^n) - S(B_2^n E')] = -\big(S(E'|B_1^n) + S(E'|B_2^n)\big) \le 0$$
by weak monotonicity (equivalent to strong subadditivity). Applying an isotropic twirl $\int dU\,(U_R \otimes U^*_{\hat{A}_1})$ to $\omega_{R\hat{A}_1} = (\mathrm{id}_R \otimes \mathcal{R} \circ \mathcal{D}_q^{\otimes n} \circ \mathcal{E})(|\Phi_k\rangle\langle\Phi_k|)$ yields an isotropic state of identical entanglement fidelity $F_e = 1 - \delta$ with $S(R) = k$ and $S(R\hat{A}_1) = h_2(\delta) + \delta\log_2(4^k - 1)$; concavity of coherent information (equivalently data processing under the twirl with classical flag $U$ and conditioning) together with data processing through $\mathcal{R}$ gives the quantum Fano inequality:
$$k - h_2(\delta) - \delta \log_2(4^k - 1) \le I_c(R \rangle \hat{A}_1) \le I_c(R \rangle B_1^n) \le 0.$$
For $k = 1$, 80-dps `python-flint` `arb` bisection certifies the unique root $\delta^*(1) \in [0.1892896249, 0.1892896250]$ (note $1/4 = 0.25 > \delta^*(1)$ for $\mathcal{D}_{1/4}$ itself). For $k \ge 2$, $h_2(\delta) \le 1$ and $\log_2(4^k - 1) < 2k$ give $\delta > \frac{1}{2}(1 - 1/k)$. Solving $\frac{3}{4}(1-(1-\frac{4}{3}p)^T) \ge \frac{1}{4}$ gives $T \ge T_{\mathrm{crit}}^{\mathrm{dep}}(p)$. $\square$

Verified 80-dps `arb` outward-rounded brackets (`floor` / `ceil` at 4 decimal places) of $T_{\mathrm{crit}}^{\mathrm{dep}}(p)$:

| $p$ | $T_{\mathrm{crit}}^{\mathrm{dep}}(p)$ (outward 80-dps bracket) | $\lceil T_{\mathrm{crit}}^{\mathrm{dep}}(p) \rceil$ |
|---:|---:|---:|
| `0.01` | `[30.2066, 30.2067]` | `31` |
| `0.003` | `[101.1634, 101.1635]` | `102` |
| `0.0015` | `[202.5297, 202.5298]` | `203` |
| `0.001` | `[303.8960, 303.8961]` | `304` |
| `0.0001` | `[3040.7855, 3040.7856]` | `3041` |
| `0.00001` | `[30409.6803, 30409.6804]` | `30410` |

### Theorem 3B (Block-Size Cap for Unprotected Single-Level 2D-Local Expander qLDPC Blocks)

Combining Corollary 1.3 and Theorem 3A: if a single-level (no inner error correction during syndrome routing) 2D-local stabilizer code block of rate $R = k/n$ and balanced cut expansion $\chi_{\mathcal{S}} \ge h n$ operates under per-step idling depolarizing noise $p \in (0, 3/4)$ with $T_{\mathrm{EC}}^{\mathrm{gen}} < T_{\mathrm{crit}}^{\mathrm{dep}}(p)$, then its bounding-box capacity $N_{\mathrm{box}}$ must satisfy
$$\frac{n}{\sqrt{N_{\mathrm{box}}}} < \frac{2 r \sqrt{\rho}}{h}\, T_{\mathrm{crit}}^{\mathrm{dep}}(p).$$
Consequently:
1. At fixed space overhead $N_{\mathrm{box}} = \alpha n$ ($\alpha = O(1)$), block length is strictly capped at a **constant** $n < \alpha\big(2 r \sqrt{\rho}\, T_{\mathrm{crit}}^{\mathrm{dep}}(p) / h\big)^2 = O(\alpha \rho r^2 / (h^2 p^2))$. For any CPTP decoder $\mathcal{R}$ (including randomized decoders and degenerate codes), let $P \in \mathcal{N}(\mathcal{S}) \setminus \langle iI \rangle \mathcal{S}$ have weight $d \le n$, choose a logical state $|\psi\rangle$ orthogonal to $P|\psi\rangle$, and set $\tau = P|\psi\rangle\langle\psi|P$: the decoder receives the same physical state $\tau$ under error $I$ on $P|\psi\rangle$ (prob $\ge (1-p)^n$) and under error $P$ on $|\psi\rangle$ (prob $\ge (1-p)^{n-d}(p/3)^d$), so its success fidelities $F_I = \langle P\psi|\mathcal{R}(\tau)|P\psi\rangle$ and $F_P = \langle \psi|\mathcal{R}(\tau)|\psi\rangle$ obey Bessel's inequality $F_I + F_P \le \mathrm{Tr}(\mathcal{R}(\tau)) = 1$. Hence for $p \le 3/4$, $\max\big(\Pr(\text{fail}\mid|\psi\rangle), \Pr(\text{fail}\mid P|\psi\rangle)\big) \ge \frac{1}{2}(1-p)^{n-d}(p/3)^d \ge \frac{1}{2}(p/3)^n$, forbidding $\delta \to 0$ at fixed $p > 0$.
2. Widening the 2D patch with ancillas to reach $\delta \ge \frac{1}{2}(p/3)^n$ (so $n \ge \ln(1/(2\delta))/\ln(3/p)$) while staying below $T_{\mathrm{crit}}^{\mathrm{dep}}(p)$ forces $N_{\mathrm{box}} = \Omega\big(\frac{h^2 p^2}{\rho r^2} n^2\big)$, i.e. space overhead $S_{\mathrm{box}} = N_{\mathrm{box}}/k = \Omega\!\left(\frac{h^2 p^2}{R \rho r^2 \ln(3/p)} \log(1/\delta)\right)$ (where the $1/\ln(3/p)$ factor is a positive constant for fixed $p > 0$).

*Honest scope caveat:* Theorem 3B applies specifically to **unprotected** single-level expander qLDPC syndrome routing where data qubits idle naked for $T_{\mathrm{EC}}$ steps. It explains why viable 2D-local approaches either abandon expansion (surface code), add **inner error suppression** during routing (Pattison–Krishna–Preskill 2025, `arXiv:2303.04798`), or use multi-scale dynamic stabilizer circuits (Gidney–Bergamaschi 2025, `arXiv:2502.16132`).

---

## 5. Audit of Bundled `solve.cpp` Shards and Corrected Exact GF(2) Benchmarks

All 16 raw production shards from the original C++17+OpenMP sweep are bundled losslessly in `data/results_0.json.gz`–`data/results_15.json.gz` (`194,384` B raw → `30,220` B deterministic `gzip -9 -n`, `mtime=0`; exact SHA-256s in `data/manifest.json`), together with the verbatim source `solve.cpp` (`41,454` B, SHA-256 prefix `0419f85cd9fb6a78`). Across all `768` Monte Carlo rows (`16` codes × `4` ranges × `12` $p_{\mathrm{phys}}$ values), `verify.py` confirms internal arithmetic consistency: `max_p_err = 5.00e-09`, `max_ci_err = 5.00e-09`, `max_peff_err = 4.94e-09` (8-digit JSON print precision).

### Six concrete bugs and limitations found in `solve.cpp`

1. **Wrong BB polynomials yielding `K = 0` trivial codes and wrong `K`:** `solve.cpp` lines 978–983 apply `A = x^3 + y + y^2`, `B = y^3 + x + x^2` identically to all six $(\ell, m)$ pairs. Exact GF(2) rank confirms: `bb_90_9x5` (`results_5.json`) has **`K = 0`** (`S = 1e9`, `0` logical errors across every shot!), `bb_180_9x10` (`results_8.json`) has **`K = 0`** (`S = 1e9`), `bb_180_15x6` has `K = 8` (not a standard Bravyi et al. Table 3 code), `bb_288_12x12` has **`K = 16`** (not `[[288,12,18]]`, which requires `A = x^3 + y^2 + y^7`), and `bb_144_12x6` hardcodes `est_dist = 10` instead of `12`.
2. **Missing periodic torus wrap for BB:** `compute_routing_metrics` (lines 575–578) applies toroidal Manhattan distance only when `family == "TORIC"`, penalizing BB codes with open-boundary wrap-around wires.
3. **Heuristic SWAP routing & greedy edge coloring on Toric:** On `TORIC`, `max_deg = 4` sets `T_local_ref = 6`, yet greedy edge coloring takes `cnot_layers = 6` (instead of 4), charging `idling_steps = 2` even to the native 2D toric code (`r = 1..4`). SWAP depth uses the heuristic multiplier `(max_link_load + 1) / 2` rather than a conflict-free routing schedule.
4. **`est_dist` for HGP is not code distance:** Lines 263–265 record the minimum weight over an arbitrary RREF basis `Lz` (e.g., `hgp_n8_m6_s10` reports `est_dist = 2`).
5. **Single-round phenomenological noise proxy:** `solve.cpp` collapses gate + idling errors into an i.i.d. flip probability `p_eff = 1 - (1 - 0.5*p)^{w_Z}(1 - 0.05*p)^{idling_steps}` (`w_Z = 4, 6, 7` for `TORIC`, `BB`, `HGP`) and independent `p_meas = p_phys`, decoded by single-round `[H_Z | I]` BP+OSD-0 — omitting multi-round syndrome correlation, hook errors, and logical gates/magic-state distillation. (At `p_phys = 1.5e-3`, `p_eff` crosses `0.01` at `idling_steps = 93.99, 73.98, 63.98` for `w_Z = 4, 6, 7`.)
6. **Extreme routing saturation in HGP shards:** For `hgp_n18_m13_s15` at `r = 1, p_phys = 1.5e-3`, `T_EC = 2411` (`idle = 2399`), giving `p_eff = 0.16905`, `p_L = 1.00000` (`16384/16384`), and `0.000` BP convergence — directly illustrating Theorem 3's qualitative mechanism (though using `solve.cpp`'s `idle_rate = 0.05` bit-flip proxy rather than unit-rate depolarizing noise).

### Summary of bundled shard audit at `p_phys = 1.5e-3` (`r = 1` and `r = 4`)

| Shard | Code | $N$ | $K$ | $T_{\mathrm{EC}}$ ($r=1/4$) | `idle` ($r=1/4$) | $p_L$ ($r=1$) | $p_L$ ($r=4$) | Flag |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `results_0` | `toric_L4` | 32 | 2 | 8 / 8 | 2 / 2 | 0.00079 | 0.00085 | `idle=2` (greedy coloring) |
| `results_1` | `toric_L6` | 72 | 2 | 8 / 8 | 2 / 2 | 0.00096 | 0.00107 | `idle=2` |
| `results_2` | `toric_L8` | 128 | 2 | 8 / 8 | 2 / 2 | 0.00136 | 0.00156 | `idle=2` |
| `results_3` | `toric_L10` | 200 | 2 | 8 / 8 | 2 / 2 | 0.00177 | 0.00188 | `idle=2` |
| `results_4` | `bb_72_6x6` | 72 | 12 | 370 / 72 | 362 / 64 | 0.04773 | 0.00166 | valid `[[72,12,6]]` |
| `results_5` | `bb_90_9x5` | 90 | **0** | 404 / 66 | 396 / 58 | 0.00000 | 0.00000 | **BUG: `K=0` trivial code** |
| `results_6` | `bb_144_12x6` | 144 | 12 | 866 / 182 | 858 / 174 | 0.20247 | 0.00523 | valid `[[144,12,12]]` (`est_d=10`) |
| `results_7` | `bb_180_15x6` | 180 | 8 | 1075 / 208 | 1067 / 200 | 0.38155 | 0.00845 | non-Table-3 BB |
| `results_8` | `bb_180_9x10` | 180 | **0** | 902 / 177 | 894 / 169 | 0.00000 | 0.00000 | **BUG: `K=0` trivial code** |
| `results_9` | `bb_288_12x12` | 288 | **16** | 1218 / 243 | 1210 / 235 | 0.60593 | 0.01462 | **BUG: wrong poly (`K=16 != 12`)** |
| `results_10` | `hgp_n8_m6_s10` | 100 | 20 | 401 / 27 | 391 / 17 | 0.63118 | 0.14342 | `est_dist=2` (basis min wt) |
| `results_11` | `hgp_n10_m7_s11` | 149 | 9 | 634 / 111 | 622 / 99 | 0.40512 | 0.03972 | proxy noise |
| `results_12` | `hgp_n12_m9_s12` | 225 | 9 | 660 / 212 | 650 / 202 | 0.29855 | 0.04227 | proxy noise |
| `results_13` | `hgp_n14_m10_s13` | 296 | 16 | 1153 / 268 | 1141 / 256 | 0.85849 | 0.10410 | proxy noise |
| `results_14` | `hgp_n16_m12_s14` | 400 | 16 | 1465 / 236 | 1455 / 226 | 0.98383 | 0.08270 | proxy noise |
| `results_15` | `hgp_n18_m13_s15` | 493 | 25 | 2411 / 511 | 2399 / 499 | **1.00000** | 0.23407 | saturated (`p_eff=0.16905`) |

### Exact GF(2) cut-rank $\chi_{\mathcal{S}}$ and Theorem 1 lower bounds on corrected codes

**Corrected Bravyi et al. (2024) Bivariate Bicycle codes** (exact `N, K`, CSS commutation verified in `verify.py`; distances $d$ cited from Bravyi et al., *Nature* **627**, 778–782 (2024), `arXiv:2308.07915`):

| Code | $(\ell, m)$ | $A(x,y),\, B(x,y)$ | $[[N, K, d]]$ | Natural Grid | $\chi_v / \chi_h$ | $T_{\mathrm{EC}}^{\mathrm{CNOT}}(r=1) \ge$ | $T_{\mathrm{EC}}^{\mathrm{gen}}(r=1) \ge$ |
|---|---|---|---|---:|---:|---:|---:|
| `bb_72_12_6` | $(6,6)$ | $x^3+y+y^2,\; y^3+x+x^2$ | `[[72, 12, 6]]` | `12x12` | `60 / 60` | `5.00` | `2.50` |
| `bb_90_8_10` | $(15,3)$ | $x^9+y+y^2,\; 1+x^2+x^7$ | `[[90, 8, 10]]` | `30x6` | `82 / 80` | `13.67` | `6.83` |
| `bb_108_8_10` | $(9,6)$ | $x^3+y+y^2,\; y^3+x+x^2$ | `[[108, 8, 10]]` | `18x12` | `54 / 100` | `5.56` | `2.78` |
| `bb_144_12_12` | $(12,6)$ | $x^3+y+y^2,\; y^3+x+x^2$ | `[[144, 12, 12]]` | `24x12` | `60 / 124` | `5.17` | `2.58` |
| `bb_288_12_18` | $(12,12)$ | $x^3+y^2+y^7,\; y^3+x+x^2$ | `[[288, 12, 18]]` | `24x24` | `132 / 276` | `11.50` | `5.75` |

*Portable deterministic HGP family* (constructed via Python `random.Random(951000+s)` to avoid libstdc++ `std::shuffle` non-portability; distinct instances from `solve.cpp`'s C++ RNG): across $N \in \{100, 149, 225, 296, 400, 493\}$, the random balanced-cut entanglement-rank fraction $\chi_{\mathrm{rand}} / N$ rises overall from **`0.750`** (`N=100`, with **`0.745`** at `N=149`) through **`0.871`** (`N=225`), **`0.878`** (`N=296`), **`0.917`** (`N=400`), to **`0.925`** (`N=493`) — contrasting sharply with the 2D toric code's area-law decline (`4L-2` / `2L^2`: `0.438 → 0.306 → 0.234 → 0.190`).

*(Note: Theorem 1 lower bounds on BB codes above are information-theoretic lower bounds for a single planar `r=1` grid without wrap-around; the gap to `solve.cpp`'s heuristic `T_EC = 370..1218` reflects both missing toroidal wrapping and greedy routing contention.)*

---

## 6. Comparative Regime Map and Honest Open Gap

| Scheme / Result | Connectivity | Space overhead $S$ | Time overhead $T$ | Relation to `PC-009510` |
|---|---|---|---|---|
| Han & Liu (`arXiv:2609.28461`) | Nonlocal | $O(1)$ | $O(\log(WD/\varepsilon))$ | Posed `PC-009510` |
| Tamiya (`arXiv:2411.03683`) | Nonlocal | $O(1)$ | $\mathrm{polylog}(WD/\varepsilon)$ | Nonlocal baseline |
| Surface code (2D) | 2D local | $O(\log^2(WD/\varepsilon))$ | $O(\log(WD/\varepsilon))$ | Standard 2D baseline |
| Hierarchical codes (`arXiv:2303.04798`) | 2D bilayer local | $O(\log^2 N)$ per block ($K=\Omega(N/\log^2 N)$) | low-depth EC (memory) | Concatenated qLDPC+surface |
| Gidney & Bergamaschi (`arXiv:2502.16132`) | 1D line NN | $O(1)$ ($>5\%$ rate) | quasi-$\mathrm{polylog}(WD/\varepsilon)$ | Best local $S=O(1)$ upper bound |
| Baspin–Fawzi–Shayeghi (`arXiv:2302.04317`) | 2D local, $T_{\mathrm{EC}}=O(1)$ | $\Omega(\sqrt{\log(1/\delta)})$ | $O(1)$ per EC cycle | Best constant-depth 2D lower bound |
| **Theorem 1** (this work) | 2D local, range $r$ | $S_{\mathrm{box}}$ | $T_{\mathrm{EC}} \sqrt{S_{\mathrm{box}}} \ge \frac{h}{2r}\sqrt{\frac{n}{\rho R}}$ | Exact cut-rank depth bound (sharp on planar surface code) |
| **Theorem 2A/2B** (this work) | 2D local, single-ancilla | $S$ | $S \cdot T_{\mathrm{EC}}^4 \ge \frac{(d-1)^2}{768 \rho^2 r^4}$ | Explicit-constant dynamic BPT (tight in $\rho, w$) |
| **Theorem 3A/3B** (this work) | 2D local, unprotected expander | $S_{\mathrm{box}} = \Omega\!\left(\frac{h^2 p^2}{R\rho r^2\ln(3/p)}\log(1/\delta)\right)$ | $T_{\mathrm{EC}} < T_{\mathrm{crit}}^{\mathrm{dep}}(p)$ | Exact idling zero-capacity cap |

**Why `PC-009510` remains open:** Neither our Theorems 1–3 nor existing literature settle whether a **dynamic, multi-scale, inner-error-suppressed** 2D-local fault-tolerant simulation (including classical control time and universal Clifford+CCZ gates) can achieve $S = O(1)$ with $T = O(\log(WD/\varepsilon))$ or $T = \mathrm{polylog}(WD/\varepsilon)$ — nor do existing lower bounds rule out $S = O(1), T = O(\log(WD/\varepsilon))$ when $T_{\mathrm{EC}}$ is allowed to grow with inner error suppression and multi-ancilla parity splitting. Closing that gap requires new circuit-level space-time-noise lower bounds beyond constant-depth EC (`arXiv:2302.04317`) and beyond single-level unprotected idling (Theorem 3), or an improved 2D-local dynamic protocol beating quasi-polylogarithmic time (`arXiv:2502.16132`).

---

## 7. Sources Used

1. Z. Han and Z.-W. Liu, *Purely-logarithmic-time- and constant-space-overhead fault-tolerant quantum computation*, [`arXiv:2609.28461`](https://arxiv.org/abs/2609.28461) (2026).
2. C. Gidney and T. Bergamaschi, *A Constant Rate Quantum Computer on a Line*, [`arXiv:2502.16132`](https://arxiv.org/abs/2502.16132) (2025).
3. N. Baspin, O. Fawzi, and A. Shayeghi, *A lower bound on the overhead of quantum error correction in low dimensions*, [`arXiv:2302.04317`](https://arxiv.org/abs/2302.04317) (2023).
4. S. Bravyi, D. Poulin, and B. Terhal, *Tradeoffs for reliable quantum information storage in 2D systems*, *Phys. Rev. Lett.* **104**, 050503 (2010), [`doi:10.1103/PhysRevLett.104.050503`](https://doi.org/10.1103/PhysRevLett.104.050503), [`arXiv:0909.5200`](https://arxiv.org/abs/0909.5200).
5. S. Bravyi and B. Terhal, *A no-go theorem for a two-dimensional self-correcting quantum memory based on stabilizer codes*, [`arXiv:0810.1983`](https://arxiv.org/abs/0810.1983) (2009).
6. N. Delfosse, M. E. Beverland, and M. A. Tremblay, *Bounds on stabilizer measurement circuits and obstructions to local implementations of quantum LDPC codes*, [`arXiv:2109.14599`](https://arxiv.org/abs/2109.14599) (2021).
7. N. Baspin and A. Krishna, *Connectivity constrains quantum codes*, *Quantum* **6**, 711 (2022), [`doi:10.22331/q-2022-05-13-711`](https://doi.org/10.22331/q-2022-05-13-711), [`arXiv:2106.00765`](https://arxiv.org/abs/2106.00765).
8. N. Baspin and A. Krishna, *Quantifying nonlocality: how outperforming local quantum codes is expensive*, *Phys. Rev. Lett.* **129**, 050505 (2022), [`doi:10.1103/PhysRevLett.129.050505`](https://doi.org/10.1103/PhysRevLett.129.050505), [`arXiv:2109.10982`](https://arxiv.org/abs/2109.10982).
9. S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, *High-threshold and low-overhead fault-tolerant quantum memory*, *Nature* **627**, 778–782 (2024), [`doi:10.1038/s41586-024-07107-7`](https://doi.org/10.1038/s41586-024-07107-7), [`arXiv:2308.07915`](https://arxiv.org/abs/2308.07915).
10. C. A. Pattison, A. Krishna, and J. Preskill, *Hierarchical memories: Simulating quantum LDPC codes with local gates*, *Quantum* **9**, 1728 (2025), [`doi:10.22331/q-2025-05-05-1728`](https://doi.org/10.22331/q-2025-05-05-1728), [`arXiv:2303.04798`](https://arxiv.org/abs/2303.04798).
11. D. Gottesman, *Fault-Tolerant Quantum Computation with Constant Overhead*, *Quantum Inf. Comput.* **14**, 1338–1372 (2014), [`arXiv:1310.2984`](https://arxiv.org/abs/1310.2984).
12. H. Yamasaki and M. Koashi, *Time-Efficient Constant-Space-Overhead Fault-Tolerant Quantum Computation*, *Nature Physics* **20**, 247–253 (2024), [`doi:10.1038/s41567-023-02325-8`](https://doi.org/10.1038/s41567-023-02325-8), [`arXiv:2207.08826`](https://arxiv.org/abs/2207.08826).
13. S. Tamiya, *Polylog-time- and constant-space-overhead fault-tolerant quantum computation with quantum low-density parity-check codes*, [`arXiv:2411.03683`](https://arxiv.org/abs/2411.03683) (2024).
14. J.-P. Tillich and G. Zémor, *Quantum LDPC codes with positive rate and minimum distance proportional to $n^{1/2}$*, *IEEE Trans. Inf. Theory* **60**(2), 1193–1202 (2014), [`doi:10.1109/TIT.2013.2292061`](https://doi.org/10.1109/TIT.2013.2292061), [`arXiv:0903.0566`](https://arxiv.org/abs/0903.0566).

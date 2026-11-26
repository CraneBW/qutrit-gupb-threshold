# Problem Brief: Exact White-Noise Threshold, Witness Tightness, and Biseparable Decomposition of the Minimal 14-Vector Three-Qutrit GUPB

## 1. Core Target & Literature Baseline (Verified up to 2026-11-27)

- **Primary Reference**: Fei Shi, Ge Bai, Xiande Zhang, Qi Zhao, and Lvzhou Li, *"A Minimum-Cardinality Genuinely Unextendible Product Basis in Three Qutrits"*, `arXiv:2608.12785v1` (published 2026-08-13; full LaTeX source stored read-only at `references/2608.12785_src/main.tex`).
- **Novelty Check (Sep–Nov 2026)**:
  - Checked arXiv (`quant-ph`, `math-ph`) and Hexagon Math through 2026-11-27. Recent nearby preprints (`arXiv:2611.30097v1` by Singh–Arvind on PPT structure of CESs; `arXiv:2610.19905v1` by Singh–Banik on low-rank PPT states violating Peres conjecture) do not compute white-noise thresholds, optimal non-decomposable GME witnesses, or biseparable decompositions for the 14-vector three-qutrit GUPB.

### Exact Construction from Shi et al. (`arXiv:2608.12785v1`, Table I & End Matter)

The 14 unnormalized real integer product vectors $|a_i\rangle \otimes |b_i\rangle \otimes |c_i\rangle \in (\mathbb{C}^3)^{\otimes 3}$ ($i = 1, \dots, 14$) are:

| $i$ | $a_i$ | $b_i$ | $c_i$ |
|---:|---|---|---|
| 1 | $(0,-1,2)$ | $(0,0,1)$ | $(1,0,0)$ |
| 2 | $(1,0,0)$ | $(1,-1,-2)$ | $(2,1,-1)$ |
| 3 | $(0,2,-1)$ | $(1,0,0)$ | $(2,1,-1)$ |
| 4 | $(0,1,0)$ | $(0,-1,2)$ | $(0,1,0)$ |
| 5 | $(1,2,1)$ | $(1,0,-1)$ | $(1,0,2)$ |
| 6 | $(1,0,0)$ | $(1,-1,1)$ | $(1,3,0)$ |
| 7 | $(1,-1,1)$ | $(1,0,0)$ | $(3,-1,5)$ |
| 8 | $(1,0,-1)$ | $(1,0,-1)$ | $(0,1,1)$ |
| 9 | $(0,0,1)$ | $(0,1,0)$ | $(1,1,0)$ |
| 10 | $(1,0,-1)$ | $(1,1,0)$ | $(-1,1,-1)$ |
| 11 | $(1,-1,-2)$ | $(1,-1,1)$ | $(0,0,1)$ |
| 12 | $(1,-1,1)$ | $(0,2,-1)$ | $(0,0,1)$ |
| 13 | $(1,1,0)$ | $(1,2,1)$ | $(0,1,1)$ |
| 14 | $(0,1,0)$ | $(0,1,0)$ | $(1,0,0)$ |

Let $|\psi_i\rangle = \frac{|a_i\rangle}{\|a_i\|} \otimes \frac{|b_i\rangle}{\|b_i\|} \otimes \frac{|c_i\rangle}{\|c_i\|}$, let $P := \sum_{i=1}^{14} |\psi_i\rangle\langle\psi_i| \in M_{27}(\mathbb{Q})$ be the exact rational real-symmetric orthogonal projector onto $\operatorname{span}\{\psi_i\}$, and let
$$\rho := \frac{I_{27} - P}{13}$$
be the normalized projector onto the 13-dimensional genuinely entangled subspace $\mathcal{G}_3^\perp$. Note that:
1. $P$ and $\rho$ have **exact rational entries** in the computational basis (denominators divide $\operatorname{lcm}_i(\|a_i\|^2\|b_i\|^2\|c_i\|^2)$).
2. Because every local vector is real, $\rho^{T_A} = \rho^{T_B} = \rho^{T_C} = \rho \ge 0$: **$\rho$ is PPT across every bipartition**. Consequently, standard PPT-mixture SDPs (Jungnitsch–Moroder–Gühne) have **zero detection power** on $\rho_t$: every witness detecting genuine multipartite entanglement (GME) of $\rho_t$ MUST be **non-decomposable** across all three bipartitions!
3. Although $G_A \cong G_B$ via $\pi = (1\,4\,9)(2\,3\,12\,11)(5\,13\,10\,8)(6\,7)(14)$ ($b_{\pi(i)} = a_i$), $c_{\pi(i)} \neq c_i$ in general, so the three cuts $A|BC$, $B|AC$, and $C|AB$ must all be analyzed independently.

Consider the white-noise isotropic family:
$$\rho_t := (1 - t)\rho + t \frac{I_{27}}{27} = (1 - t)\frac{I_{27} - P}{13} + t\frac{I_{27}}{27}, \qquad t \in [0, 1].$$

---

## 2. Key Structural Reduction (Exact Real Collapse to $S^2$)

For **any** real symmetric operator $W \in M_{27}(\mathbb{R})$ (in particular $W = P$, or any optimized real symmetric GME witness $W$) and any bipartition $X \in \{A|BC, B|AC, C|AB\}$, define the $9 \times 9$ reduced operator for $|u\rangle \in \mathbb{C}^3$ ($\|u\| = 1$):
$$W_X(u) := \operatorname{Tr}_X\!\bigl[(|u\rangle\langle u| \otimes I_9) W\bigr].$$
Writing $|u\rangle = x + i y$ with $x, y \in \mathbb{R}^3$, $\|x\|^2 + \|y\|^2 = 1$, real symmetry of $W$ implies
$$W_X(u) = \|x\|^2 W_X(\hat{x}) + \|y\|^2 W_X(\hat{y})$$
(the imaginary cross-terms cancel identically in the real symmetric contraction!). By concavity of $\lambda_{\min}$ on Hermitian matrices:
$$\min_{\substack{u \in \mathbb{C}^3, v \in \mathbb{C}^9 \\ \|u\|=\|v\|=1}} \langle u \otimes v | W | u \otimes v \rangle = \min_{x \in S^2 \subset \mathbb{R}^3} \lambda_{\min}\!\bigl(W_X(x)\bigr).$$
Thus **certifying global biproduct positivity $\langle u\otimes v|W|u\otimes v\rangle \ge 0$ over all complex biproduct states in $\mathbb{C}^3 \otimes \mathbb{C}^9$ collapses strictly to three real $9 \times 9$ eigenvalue problems on $S^2 \subset \mathbb{R}^3$** (equivalently on $\mathbb{R}P^2$, or polynomial sum-of-squares / exact rational branch-and-bound + LDLT/Cholesky / Schur / Gershgorin certification)!

---

## 3. Research Objectives & Publication Upgrade Bar

To elevate this from a narrow single-number note into a **high-impact quantum information paper**, aim for ALL FOUR pillars below (do NOT settle for floating-point heuristics!):

1. **Exact Canonical GUPB Witness $W_{\mathrm{can}} = P - \varepsilon I_{27}$**:
   - Compute $\varepsilon_X := \min_{x\in S^2} \lambda_{\min}(P_X(x))$ for each cut $X \in \{A|BC, B|AC, C|AB\}$ and $\varepsilon := \min_X \varepsilon_X$, yielding the canonical GME noise threshold $t_{\mathrm{can}} = \frac{27\varepsilon}{14}$.
   - Certify **strict rigorous rational lower and upper bounds** $0 < L_X \le \varepsilon_X \le U_X$ (with ultra-tight gap, e.g., $U_X - L_X \le 10^{-6}$ or better, or exact algebraic minimal polynomials if the global minimizers are algebraic!).
   - Analyze **tightness / non-optimality** of $W_{\mathrm{can}}$: check the span of all minimizing biproduct states on each cut (and whether $W_{\mathrm{can}}$ is optimal or can be strictly dominated).
2. **Optimized Non-Decomposable GME Witnesses (Beating $t_{\mathrm{can}}$!)**:
   - Because PPT-mixture SDPs give $0$, construct strictly stronger **real symmetric non-decomposable GME witnesses** $W^* \in M_{27}(\mathbb{Q})$ (for instance optimizing weights $W = \sum_i w_i |\psi_i\rangle\langle\psi_i| + \Delta - \mu I$ or general $27 \times 27$ real symmetric $W$ via cutting-plane / SOS / SDP, then rationalizing and **rigorously certifying** $\min_{x\in S^2}\lambda_{\min}(W^*_X(x)) \ge 0$ across all 3 cuts in exact rational arithmetic!).
   - Establish a dramatically sharper certified lower bound $t_{\mathrm{LB}} \le t_{\mathrm{GME}}^*$ (and compare single-cut thresholds $t_{A|BC}^*, t_{B|AC}^*, t_{C|AB}^*$ vs genuine multipartite threshold $t_{\mathrm{GME}}^*$).
3. **Explicit Certified Biseparable Decomposition (Upper Bound $t_{\mathrm{UB}} \ge t_{\mathrm{GME}}^*$)**:
   - Construct an **explicit, exact rational biseparable decomposition**
     $$\rho_{t_{\mathrm{UB}}} = \sigma_{A|BC} + \sigma_{B|AC} + \sigma_{C|AB}$$
     where each $\sigma_X$ is an **exact finite nonnegative rational combination of explicit biproduct pure states** $|u_k\rangle\langle u_k|_X \otimes |v_k\rangle\langle v_k|_{YZ}$ (zero floating-point residual — exact matrix equality in $\mathbb{Q}$!).
   - Push to **pinch the exact GME threshold bracket $[t_{\mathrm{LB}}, t_{\mathrm{UB}}]$ as tight as possible**! (If $t_{\mathrm{LB}}$ and $t_{\mathrm{UB}}$ can be brought very close—or even matched exactly—that determines the true white-noise GME threshold of a PPT-across-all-cuts bound entangled state with rigorous two-sided certificates!)
   - Also analyze the exact **single-cut separability thresholds** (do the three cuts differ? Does $t_{\mathrm{GME}}^* < \min_X t_X^*$ strictly, proving genuinely mixed biseparability beats every single cut?) and the **exact dimension-padding scaling laws** for $\widetilde{\mathcal{G}}$ in $\mathbb{C}^{d_A}\otimes\mathbb{C}^{d_B}\otimes\mathbb{C}^{d_C}$ ($D = d_A d_B d_C \ge 27$).
4. **Pure Lean 4.36.0 Formalization & Dual-Path Exact Certificates**:
   - Dual-path exact verification of the GUPB orthogonality, rank-14 projector, PPT invariance, real-reduction algebra, certified witness positivity certificates (SOS / Gram PSD / interval-certificate algebra), and the exact rational biseparable decomposition matrix identity!
   - Standalone Lean 4.36.0 development under `lean/` (`PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH" lake build` and `lake env lean Audit.lean`) with zero `sorry`, zero warnings, zero `Classical.choice`, and `#print axioms` audit.

---

## 4. Local Environment

- Python: `/home/ran/问题/qutrit-gupb-threshold/.venv/bin/python` (`pytest`, `sympy`, `mpmath`, `numpy`, `scipy`, `cvxpy` installed).
- Lean 4.36.0: `/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin/{lean,lake}` (prepend directly to `PATH` to bypass parent `.elan` lockfiles).
- C++ / GMP (`g++`, `-lgmpxx -lgmp -fopenmp`) is also available if high-speed exact branch-and-bound / rational interval certification on $S^2$ is needed.
- Read-only reference: `references/2608.12785_src/main.tex` (do NOT modify `references/`).

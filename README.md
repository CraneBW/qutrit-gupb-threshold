# White-Noise Entanglement Thresholds, Non-Decomposable Witnesses, and Explicit Biseparable Decompositions for the Minimal Three-Qutrit GUPB

Rigorous two-sided rational certificates, dual-path Python/GMP C++ replay verifiers, and a standalone Lean 4.36.0 formalization determining the white-noise genuine multipartite entanglement (GME) and single-bipartition separability thresholds for the minimal 14-vector three-qutrit genuinely unextendible product basis (GUPB) constructed by Shi, Bai, Zhang, Zhao, and Li ([arXiv:2608.12785v1](https://arxiv.org/abs/2608.12785)).

---

## Main Results

Let $P = \sum_{i=1}^{14} |\psi_i\rangle\langle\psi_i| \in M_{27}(\mathbb{Q})$ be the exact rational orthogonal projector onto the 14-vector three-qutrit GUPB of Shi et al., let $\rho = (I_{27} - P)/13$ be the bound-entangled complement state, and consider the white-noise isotropic line
$$\rho_t = (1-t)\rho + t\frac{I_{27}}{27}, \qquad t \in [0, 1].$$
Because every GUPB product state is real, $\rho^{T_A} = \rho^{T_B} = \rho^{T_C} = \rho \succeq 0$: standard PPT-mixture SDPs have **zero** detection power ($t_{\mathrm{PPT\text{-}mix}} = 0$), and every witness detecting entanglement on this segment is **non-decomposable** on every cut.

### 1. Strict Threshold Hierarchy & Ultra-Tight Certified Two-Sided Brackets

$$0 = t_{\mathrm{PPT\text{-}mix}} < t_{\mathrm{can}} < t^*_{\mathrm{GME}} < t^*_B < t^*_A < t^*_C$$

| Threshold | Certified Lower Bound | Certified Upper Bound | Bracket Width | Pure Rays at Upper Bound |
|---|---:|---:|---:|---:|
| Canonical ($W_{\mathrm{can}} = P - \varepsilon_B I$) | $0.002380209589\ldots$ | $0.002380209589\ldots$ | $< 2 \times 10^{-52}$ | — |
| **GME ($t^*_{\mathrm{GME}}$)** | **$0.042804673218$** | **$0.042805101800$** | **$< 4.29 \times 10^{-7}$** | **498** (165 $A$, 179 $B$, 154 $C$) |
| Cut $B|AC$ ($t^*_B$) | $0.087425334636$ | $0.087425338020$ | $< 3.39 \times 10^{-9}$ | 486 |
| Cut $A|BC$ ($t^*_A$) | $0.087911100525$ | $0.087911102655$ | $< 2.13 \times 10^{-9}$ | 461 |
| Cut $C|AB$ ($t^*_C$) | $0.116600256722$ | $0.116600257493$ | $< 7.71 \times 10^{-10}$ | 446 |

*Outward-rounded 12-digit decimals; exact rational fractions are sealed in [`certificates/thresholds.json`](certificates/thresholds.json).*

- **17.98× Improvement over the Canonical Projector Witness**: The certified GME lower bound from our 4-copy complex Doherty–Parrilo–Spedalieri (DPS) exact integer Gram-matrix witness exceeds $17.98\, t_{\mathrm{can}}$, and matches our explicit exact rational 498-ray biseparable decomposition to within $4.29 \times 10^{-7}$.
- **Explicit Witness of Genuinely Mixed Biseparability ($t = 1/20 = 5\%$)**: At $5\%$ white noise, $\rho_{1/20}$ admits an explicit exact rational decomposition into $498 + 27 = 525$ biproduct pure states (hence is **strictly biseparable**), while simultaneously remaining **PPT bound entangled across every individual bipartition** $A|BC$, $B|AC$, and $C|AB$.
- **Exact Canonical Minima to 52 Decimal Places**: For $D_0 = 10^{52}$, exact projective triangle/square polarization covers prove $h_X / D_0 \le \varepsilon_X \le (h_X + 1)/D_0$ for all three cuts:
  - $h_A = 12758465500009822457520353920279085764198664211585$
  - $h_B = 12341827502213668214500426845665037270344743325999$
  - $h_C = 25662934420849032001938670237850732727803323860534$

### 2. Sharp Real-Reduction Characterization (and Counterexample for General Real Symmetric Witnesses)

For a real symmetric $W = (B_{ij})_{0\le i,j<3}$ on $\mathbb{C}^3 \otimes \mathbb{C}^9$ and $u = x + iy$,
$$M_X(x+iy) = M_X(x) + M_X(y) + i\sum_{i<j}(x_i y_j - y_i x_j)(B_{ij} - B_{ji}).$$
The imaginary cross-term vanishes identically **if and only if $W^{T_X} = W$**. While this holds for $P$ across all three cuts, it **fails** for arbitrary real symmetric witnesses: the explicit integer real symmetric matrix $W = J_3 \otimes J_9$ (with skew-symmetric $J_m e_0 = e_1, J_m e_1 = -e_0$) vanishes on every real first factor yet achieves expectation $-1$ on the complex biproduct state $|z\rangle \otimes |z\rangle$ ($|z\rangle = (|0\rangle + i|1\rangle)/\sqrt{2}$, formalized in Lean 4 as `Qutrit.skewCounterexample`). Accordingly, all optimized witnesses ($W^*_{\mathrm{GME}}, W^*_A, W^*_B, W^*_C$) are certified **directly over all complex biproduct states** via exact integer DPS symmetric-extension Gram-matrix identities, with zero reliance on real reduction.

### 3. Contact-Set Uniqueness, Non-Optimality of $W_{\mathrm{can}}$, and Algebraic Height Exclusion

- Using $2 \times 10^{-32}$ isolating boxes and two independent interval Schur-complement Hessian certifications (`src/contact.py` and `src/schur_bounds.py`), we prove that each cut's canonical minimum $\varepsilon_X$ is attained at a **unique complex projective biproduct ray** with strictly positive curvature.
- Consequently, the global contact set of $W_{\mathrm{can}} = P - \varepsilon_B I_{27}$ has **complex linear span of dimension 1** (located solely on $B|AC$), and $W_{\mathrm{can}}$ is **strictly non-optimal** (admitting subtraction of a nonzero rank-one fully product projector $\delta R$ while remaining block-positive on all cuts).
- Exact unimodular lattice Gram–Schmidt bounds (`certificates/algebraic.json`) exclude integer minimal polynomials of degree $\le 5$ up to heights $> 3.7 \times 10^7$ for $\varepsilon_X$ and $> 2.3 \times 10^4$ for local coordinate ratios.

### 4. Exact Dimension-Padding Scaling Laws

For the shell-padded GUPB $\widetilde{\mathcal{G}}$ in $\mathbb{C}^{d_A}\otimes\mathbb{C}^{d_B}\otimes\mathbb{C}^{d_C}$ ($d_A, d_B, d_C \ge 3$, $D = d_A d_B d_C$), all $\varepsilon_X$ are invariant under padding and both canonical and exact separability/GME thresholds transform via
$$t_{\mathrm{can}}^{(D)} = \frac{D\varepsilon_B}{D - 13}, \qquad t_K^{*(D)} = \frac{D\,t_K^{*(27)}}{27(1 - t_K^{*(27)}) + D\,t_K^{*(27)}} \qquad (K \in \{\mathrm{GME}, A, B, C\}).$$

---

## Repository Layout

| Path | Description |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | Standalone LaTeX manuscript and compiled PDF |
| `docs/PROOF_NOTES.md` | Complete technical proofs, algorithms, and certificate index |
| `docs/PROBLEM_BRIEF.md` | Initial literature audit (cutoff 2026-11-27) and problem brief |
| `src/` | Exact Python replay verifiers (`canonical.py`, `contact.py`, `schur_bounds.py`, `algebraic.py`, `extension.py`, `third_extension.py`, `decomposition.py`, `pure_certificate.py`, `portions.py`, `complex_charts.py`), independent C++/GMP replay (`audit.cpp`), and search scripts |
| `tests/` | 36-test suite (`test_model.py`, `test_certificates.py`, `test_independent.py`, `test_lean.py`) replaying every certificate, compiling/running `audit.cpp`, and auditing Lean 4 |
| `certificates/` | Exact rational JSON & gzipped ray transcripts sealed by `SHA256SUMS` |
| `lean/` | Standalone Lean 4.36.0 library (`Qutrit/*.lean`, `Audit.lean`) auditing all 30 exported theorems |

---

## Reproducing All Checks

```bash
# 1. Verify SHA-256 manifest of all certificates
(cd certificates && sha256sum -c SHA256SUMS)

# 2. Run full Python + GMP C++ + Lean cross-consistency suite (36 tests)
.venv/bin/python -m pytest -v

# 3. Independently build Lean 4.36.0 and inspect axioms of all 30 exported theorems
cd lean
lake build
lake env lean Audit.lean
```

**Verification scope**:
- **Lean 4.36.0**: Zero `sorry`, zero warnings, zero `Classical.choice`, zero `ofReduceBool`. Formally proves all 30 exported theorems: Table I orthogonality, projector idempotence/trace/PPT invariance, abstract & qutrit real-reduction theorems and the `J_3 ⊗ J_9` skew counterexample, padding rational identities, Schur reconstruction, exact crossings of all 4 strongest witnesses, and exact entrywise matrix equality for both the all-real and tight 498-ray complex biseparable decompositions.
- **Exact Python & Independent GMP C++**: Independently reconstructs $2520 P$ from the End Matter arrays and replays all 52-digit canonical projective covers (triangles in Python, squares in C++), contact isolation + dual curvature bounds, lattice height exclusions, exact integer complex DPS Gram-matrix identities (2-, 3-, and 4-copy), and all 4 explicit rational pure-ray decompositions.
- **Analytic Bridges (`paper/main.tex`)**: Rayleigh principle, compactness, Schur-complement strict convexity and witness subtraction, symmetric-power DPS positivity identity, real closed field algebraicity, convex separation, and local-filter padding equivalence.

---

## License

Released under the [MIT License](LICENSE).

# White-noise thresholds for the fourteen-vector three-qutrit GUPB

Let $t^*_{\mathrm{GME}}$ be the first white-noise fraction at which the state is biseparable. Let $t_X^*$ be the corresponding first fraction at which it is separable on cut $X$. The certificates give

$$
 t_{\rm can}<t^*_{\rm GME}<t_B^*<t_A^*<t_C^*.
$$

At the certified GME upper endpoint, 165 product projectors on A|BC, 179 on B|AC and 154 on C|AB sum exactly to the density matrix. The state at this endpoint is entangled on each individual cut. The contact set of the canonical witness consists of one projective ray. The data also disprove the proposed real reduction for arbitrary real symmetric witnesses.

<!-- bounds-start -->

| Threshold | Lower endpoint | Upper endpoint | Pure states at the certified upper endpoint |
|---|---:|---:|---:|
| GME | 0.042804673218 | 0.042805101800 | 498 |
| A | 0.087911100525 | 0.087911102655 | 461 |
| B | 0.087425334636 | 0.087425338020 | 486 |
| C | 0.116600256722 | 0.116600257493 | 446 |

<!-- bounds-end -->

The certified GME lower endpoint exceeds $17.98\,t_{\rm can}$. The GME bracket has width less than $4.29\cdot10^{-7}$, and all three single-cut widths are less than $3.39\cdot10^{-9}$.

The rational example $t=1/20$ lies above the GME upper bound and below every single-cut lower bound. For $u$ equal to the certified upper endpoint, a decomposition there is $\frac{19}{20(1-u)}\rho_u+\frac{1/20-u}{1-u}I/27$, with the 27 computational projectors giving the last component.

The table measures $t$ as a fraction of the normalized maximally mixed state. Decimal endpoints are rounded outwards. The unreduced optimization over the biseparable set has a positive certified gap between its primal and dual solutions. The exact rational endpoints, certificate filenames and ray counts are in [thresholds.json](../certificates/thresholds.json).

## 1. The operator and the noise parameter

Use the computational index $9a+3b+c$ with indices starting at zero. For each of the fourteen unnormalized integer vectors $g_i=a_i\otimes b_i\otimes c_i$, put $n_i=g_i^Tg_i$. Set
$$
 N=2520P=\sum_i(2520/n_i)g_i g_i^T,\qquad Q=I-P,\qquad \rho=Q/13 .
$$
The integer 2520 is the least common multiple of the $n_i$. Distinct columns have zero inner product. Thus $P=P^T=P^2$, $\operatorname{tr}P=14$, and $Q$ is the rank-13 orthogonal projector. Each summand of $P$ is a tensor product of three real symmetric matrices. Consequently $P^{T_X}=P$, $\rho^{T_X}=\rho$, and the whole noise segment is positive under every single-party partial transpose. The paper supplies the genuine unextendibility property. The strictly positive lower bounds in §3 also independently imply that property for these particular columns. [Shi et al., Table I and End Matter](../references/2608.12785_src/main.tex)

The unnormalized parameter $s$ gives
$$
 H_s=Q+sI,\qquad \rho_t=H_s/(13+27s),\qquad
 t=27s/(13+27s),\qquad s=13t/[27(1-t)] .
$$
The last parameterization covers $t<1$. The endpoint $I/27$ is fully separable. Each separable set in question is compact and convex, so its intersection with the segment is a closed terminal interval.

A PPT mixture decomposition exists at every $t$, including $t=0$. Its detection threshold in the problem's convention is zero. If $W=S+T_X(T)$ with $S,T\succeq0$, then
$\operatorname{tr}W\rho_t=\operatorname{tr}S\rho_t+\operatorname{tr}T\rho_t^{T_X}\ge0$.
Every witness with negative expectation here excludes such a representation on **each** of the three cuts.

## 2. The precise real-reduction theorem

**Proposition.** In a fixed $3\otimes 9$ ordering write $W=(B_{ij})_{0\le i,j<3}$, with $W$ real symmetric. For $u=x+iy$, define $M(u)=(\langle u|\otimes I)W(|u\rangle\otimes I)$. Then
$$
 M(x+iy)=M(x)+M(y)+i\sum_{i<j}(x_i y_j-y_i x_j)(B_{ij}-B_{ji}).
$$
The imaginary term vanishes for every $x,y$ exactly when $W^{T_X}=W$. Under this hypothesis the complex biproduct minimum is
$$
 \min_{[x]\in\mathbb{RP}^2}\frac{\lambda_{\min}(M(x))}{x^Tx}.
$$

Indeed, expanding $\bar u_i u_j$ gives the identity. Setting $x=e_i,y=e_j$ proves necessity for the matrix identity. Block transposition interchanges $B_{ij}$ and $B_{ji}$. For a unit $u$, the reduced matrix is a convex combination of the normalized real contractions, omitting each zero component. The Rayleigh principle gives the lower bound for every complex second factor. A real eigenvector of a real minimizing contraction attains equality. The same reasoning applies independently to each cut of $P$.

**Counterexample to the universal statement.** Let $J_m e_0=e_1, J_m e_1=-e_0$ and let $J_m$ vanish on the remaining basis vectors. The integer matrix $W=J_3\otimes J_9$ is real symmetric. Its contraction at every real first factor is zero. In both factors $z=(e_0+i e_1)/\sqrt2$ is an eigenvector of $J_m$ with eigenvalue $-i$. Its tensor square across the two factors has expectation $-1$, the spectral lower bound of $W$. Section 5 certifies the optimized witnesses on complex inputs directly.

For a *single-cut separable* density matrix fixed by complex conjugation and $T_X$, a real-product decomposition also exists. Average a separable decomposition under conjugation and $T_X$. On a product projector this independently averages each factor with its conjugate. Each averaged factor is a sum of two real rank-one matrices. This argument applies separately on each specified cut.

For a general real symmetric $W$ one can instead use three charts of $\mathbb{CP}^2$. Make a largest coordinate real and equal to one. The other two coordinates give four real variables in $[-1,1]^4$. Realify the Hermitian contraction $R+iS$ as the real symmetric matrix with block rows $(R,-S)$ and $(S,R)$. It has order 18. Polarization on the sixteen vertices of each four-dimensional cube gives a rational positivity test. If the complex product margin is strictly positive, uniform continuity makes every polar coefficient positive on sufficiently small cubes. A prescribed finite depth can terminate inconclusively. This directly supplies a complete semidecision procedure for strict positivity. [General complex chart checker](../src/complex_charts.py)

## 3. Exact canonical eigenvalue brackets

**Theorem.** With $D_0=10^{52}$, the following integers $h_X$ satisfy
$0<h_X/D_0\le\varepsilon_X\le(h_X+1)/D_0$.

| Cut | $h_X$ | Positive triangle leaves | Deepest subdivision |
|---|---:|---:|---:|
| A | 12758465500009822457520353920279085764198664211585 | 1356 | 87 |
| B | 12341827502213668214500426845665037270344743325999 | 1317 | 88 |
| C | 25662934420849032001938670237850732727803323860534 | 1566 | 88 |

For the upper bound the certificate contains nonzero integer vectors $u,v$ on each cut. The checker evaluates $(u\otimes v)^TN(u\otimes v)/(2520\|u\|^2\|v\|^2)$, including the cut permutation. For the lower bound write $L=p/q$ and let $B(x,y)$ be the polarization of the contraction of $qN-2520pI$. Its values are symmetric $9\times9$ matrices. A real projective direction has a representative with one coordinate $+1$ and the other two in $[-1,1]$. Split each of the three squares into two triangles. For a triangle with vertex representatives $c_j$ and $x=\sum_j\lambda_jc_j$,
$$
 B(x,x)=\sum_{i,j}\lambda_i\lambda_j B(c_i,c_j),\qquad
 \lambda_i\ge0,\quad \sum_i\lambda_i=1 .
$$
Positive definiteness of all six unordered polar matrices certifies the whole triangle. Otherwise bisect its three edges and recurse on all four children. A level-wide power of two clears every vertex denominator. The tree is deterministic and replayed from its roots. Leaf counts are consistency checks, with the positivity of each leaf established anew. Bareiss elimination without permutations gives the leading principal minors. Positivity of those minors is Sylvester's criterion. The independent GMP verifier instead covers the unsplit square by its four vertices and checks ten polar matrices per accepted square. It reconstructs $N$ from the End Matter columns. [Canonical integer rays and rational brackets](../certificates/canonical.json)

It follows that $\varepsilon=\varepsilon_B$. The exact expectation of the canonical witness on the segment is $14t/27-\varepsilon$, giving $t_{\rm can}=27\varepsilon_B/14\simeq0.002380209589712636$.

## 4. The contact set, algebraic complexity and witness optimality

**Theorem.** For each cut its own canonical minimum is attained on a unique complex biproduct ray. The complex linear span of the zero biproduct states of $P-\varepsilon_B I$ has dimension one. This witness admits subtraction of a nonzero positive semidefinite matrix while retaining positivity on all biseparable states.

Here are the isolation and curvature arguments. In the coordinates of §3 choose the chart and box recorded for each cut. Each side has width $2\cdot10^{-32}$. Repeating the global cover at a rational level *above* the supplied trial Rayleigh value proves strict positivity everywhere outside the box. A leaf may terminate without a positivity check only if **all** its vertices lie inside that box on the specified chart. The ordered counts of positivity leaves, boxed leaves and maximum depth are $(1639,8,108),(1565,4,108),(1869,6,108)$.

In the box form the affine-chart matrix
$$
 F=N_X(x)-2520 r\|x\|^2 I_9,\qquad r\in[L_X,U_X].
$$
Permute the coordinate designated in the certificate to the last position. Eliminate the other eight coordinates. The verifier encloses the pivot values and the degree-two Taylor coefficients with respect to both free coordinates. Coefficients are interval enclosures of the value, two first derivatives, and $(f_{ss}/2,f_{st},f_{tt}/2)$ at **every** point of the box. Product and inverse use the truncated polynomial product and the equation $gg^{-1}=1$. Each elementary interval operation rounds outwards to denominator $2^{140}$. The pivots stay strictly positive. For the scalar Schur complement $f$, lower bounds for $(f_{ss},\det\nabla^2 f)$ exceed respectively $(5752,66674260),(12818,137140928),(6490,56060559)$. [Contact boxes and exact curvature certificates](../certificates/contacts.json)

A second curvature calculation builds $F$ and its derivatives directly from the fourteen local triples. For the retained minor $A$, take its rational midpoint $A_0$. A verified row-sum bound $\theta=\|I-A_0^{-1}A\|_\infty<1$ gives $\|A^{-1}-A_0^{-1}\|_\infty\le\|A_0^{-1}\|_\infty\theta/(1-\theta)$. The midpoint is positive definite and inertia is constant on the interval box. Set $v_{\rm last}=1$ and $v_I=-A^{-1}F_{I,\rm last}$. Differentiating $Fv$ on its first eight coordinates gives
$$
 f_{ij}=v^T F_{ij} v-2(F_i v)_I^T A^{-1}(F_jv)_I .
$$
Independent evaluation of this formula verifies the same strict curvature inequalities. [Midpoint inverse checker](../src/schur_bounds.py)

At $r=\varepsilon_X$, $F\succeq0$ globally, and a zero in this box is equivalent to $f=0$. Compactness gives existence. Strict convexity and nonnegativity exclude two distinct zeros, since their midpoint would have negative value. The positive $8\times8$ principal minor gives a one-dimensional eigenspace. In the complex reduction both nonzero real components of a minimizing first factor must themselves minimize on the same cut. Uniqueness makes them proportional. The second factor then lies in the complexification of the one-dimensional real eigenspace. The disjoint cut brackets leave only B in the global contact set.

The subtraction assertion needs more than a dimension count. At the minimizing chart point $z_*$, $f=0$ and $\nabla f=0$. By the strict Hessian inequalities and continuity, $f(z)\ge c\|z-z_*\|^2$ locally for some $c>0$. The block Gaussian congruence and its inverse are bounded locally, and the first eight pivots are bounded away from zero. Hence the smallest eigenvalue of the normalized contraction of $P-\varepsilon I$ also has a quadratic lower bound there. Choose a real unit vector $h\perp x_*$ on B and a real fully product unit ray on the remaining parties. Let $R$ be the resulting fully product rank-one projector. Its contraction norm is $O(\|z-z_*\|^2)$ there. On the compact remainder of the B chart cover there is a positive gap, and the other two cuts have positive uniform gaps by §3. A common sufficiently small $\delta>0$ therefore makes $P-\varepsilon I-\delta R$ block-positive across all cuts. Both projectors in this argument are fixed by each local partial transpose, so the comparison on real directions also covers complex products. Subtraction preserves the negative expectation on $\rho$. The witnesses in §5 separate states at white-noise levels strictly above the canonical crossing.

**Algebraic description.** In each isolating chart the stationary system is $\det F=\partial_s\det F=\partial_t\det F=0$ at the optimum. Here $s,t$ denote the two chart coordinates. The positive principal minor allows replacement by $f=f_s=f_t=0$. At a zero, the derivative of the Schur complement with respect to $r$ is strictly negative, by differentiating the quadratic form on the null vector with last coordinate one. Together with the positive coordinate Hessian, the system has nonsingular Jacobian at that point. Alternatively, the unique minimizing chart coordinates and eigenvalue are definable over the real closed field of real algebraic numbers by polynomial equalities and inequalities. Thus they are real algebraic. The second-factor ratios follow by rational back substitution.

There is an exact bounded-degree and bounded-height exclusion. If $p$ is a nonzero integer polynomial of degree at most five with a root in an enclosure $[l,h]\subset[-1,1]$, let $r=(l+h)/2$, $m_i=\operatorname{round}(K r^i)$, $H=\max_i|p_i|$. Then
$$
 |\sum_i p_i m_i|\le H\left(\sum_i |m_i-Kr^i|+15K(h-l)/2\right).
$$
The vector $(p_0,\ldots,p_5,\sum_i p_i m_i)$ belongs to the lattice with rows $(e_i,m_i)$. A unimodular basis change is supplied. The squared length of every nonzero lattice vector is at least the smallest squared Gram–Schmidt length of the changed basis, by considering its last nonzero basis coefficient. Exact rational comparison gives the following excluded heights, inclusive. The two ratios are listed in computational order after omitting the unit chart coordinate.

| Cut | Eigenvalue | First local ratio | Second local ratio |
|---|---:|---:|---:|
| A | 44,698,522 | 25,287 | 32,667 |
| B | 37,755,907 | 24,459 | 27,752 |
| C | 43,035,548 | 32,027 | 23,041 |

Minimal polynomials and degrees without a height bound remain open. [Unimodular matrices and height certificates](../certificates/algebraic.json)

## 5. Global complex witness certificates

Use the real integer witness matrix $W$ obtained by unpacking its upper triangle in row-major order. Its overall scale cancels in the threshold calculation. If $a=\operatorname{tr}(WQ)/13<0$ and $b=\operatorname{tr}W/27>0$, it detects on $0\le t<-a/(b-a)$. Block positivity and the PPT argument of §1 give the certified lower endpoint and non-decomposability.

We use symmetric extensions to find a witness and Gram matrices. The following polynomial identity proves validity of a delivered witness without invoking convergence of a hierarchy or relying on SDP solver tolerances. It follows the symmetric-extension approach of Doherty, Parrilo and Spedalieri. [Primary paper](https://arxiv.org/abs/quant-ph/0308032)

On a chosen cut let $m$ be the number of copies of the qutrit. Use the feature vector
$z_{\alpha a}=u_{i_1}\cdots u_{i_m}v_a$, indexed by **nondecreasing** words $\alpha=(i_1,\ldots,i_m)$ and the index $a<9$. The map $E$ repeats the unordered entry at each ordered word. Thus
$$
 L(W)=E^T(I_{3^{m-1}}\otimes W_X)E,\qquad
 z^\dagger L(W)z=\|u\|^{2m-2}\langle u\otimes v,W_X(u\otimes v)\rangle .
$$
Here $W_X$ in this formula denotes the full matrix reordered with party $X$ first. Take the feature covariance $zz^\dagger$, repeat to ordered indices, transpose the selected local slots and restrict to the representatives sorted separately on the transposed and remaining copies. Call the resulting coordinate map $C_j$. On this covariance its image is $z_jz_j^\dagger$, with complex conjugation exactly on the transposed variables. The optional transpose on the nine-dimensional slot conjugates $v$. All coordinate maps use integers and no square-root multiplicities.

The files contain positive definite integer Gram matrices $G_j$ for the transposed features. The remaining Gram is reconstructed as
$$
 G_0=L(W)-\sum_j C_j^*(G_j).
$$
Consequently the complex product expectation times $\|u\|^{2m-2}$ equals $z^\dagger G_0 z+\sum_j z_j^\dagger G_j z_j\ge0$. This argument covers all phases on both factors. The two-copy test uses the transpose on $v$ and on one qutrit. The three-copy test also uses the simultaneous transpose on one qutrit and $v$. The four-copy search adds a transpose on two qutrits. The verified certificate index identifies the strongest accepted result for each cut set.

Candidate generation solves a PPT symmetric-extension SDP on the *unnormalized* covariance, minimizing $s$ with target $H_s$. The equality multiplier supplies $W$. The verifier reads only integer matrices, tests their positivity and recomputes both traces. Python either constructs a dyadic Gram factor with a strictly diagonally dominant exact residual or uses fraction-free elimination. The GMP path reconstructs the adjoint maps independently and uses leading principal minors. The four-copy refinement starts from the exact primal and dual points, then reweights the fourteen projector coefficients and the identity with its transposed Grams fixed. Each accepted change passes the complete integer verification again. Strict Gram feasibility of these rational certificates leaves an open interval between an individual witness crossing and exact optimality.

## 6. Explicit biseparable and single-cut decompositions

The five fields of every expanded record are the cut, first vector, second vector, rational coefficient of the unnormalized projector, and probability of the unit-trace projector. The cut labels $0,1,2$ mean A, B, C. A real vector is a list of its coordinates. A complex vector stores all real parts followed by all imaginary parts. Every component is an integer. For a record $(X,u,v,c,p)$ put
$$
 \sigma_X=\sum_{\text{records on } X}c\,|u\otimes v\rangle\langle u\otimes v|,
 \qquad p=c\|u\|^2\|v\|^2 .
$$
Undo the cut permutation on each contribution. Every $c,p$ is positive and the $p$'s sum to one. At the GME upper endpoint the three traces are approximately $0.4313440,0.4103616,0.1582944$, respectively. The exact rationals are determined by summing the fifth field on each cut. The file lists both members of every conjugate pair individually. The test suite independently sums the real and imaginary parts of the 498 published projectors on each cut. An alternative certificate uses exclusively real integer vectors at a slightly higher upper endpoint. [Three exact cut matrices and traces](../certificates/sigma_012.json), [498 explicit rays](../certificates/pure_rays_012.json.gz), [compact certificate](../certificates/pure_012.json), [all-real decomposition](../certificates/decomposition_012.json)

To construct these identities, first optimize over fixed directions on the single party with positive matrix variables for the pair of parties. Price new directions by minimizing the reduced dual expectation, including complex directions for the mixed-cut cone. A continuous least-squares fit of individual atoms can then reduce the number of terms and the white-noise fraction. Rounding the factors gives integer amplitudes. The following repair gives an **exact** equality independently of how the trial atoms were found.

Work at an integer scale clearing the target denominators. Let $R$ be the symmetric integer residual. In the three-cut case assign to cut $X$
$$
 R_X=3(R+R^{T_X})-(R+R^{T_A}+R^{T_B}+R^{T_C}).
$$
Because $R^T=R$, two different partial transposes compose on $R$ to the remaining one. Thus $R_X^{T_X}=R_X$ and $\sum_X R_X=6R$. On a single cut use $6R$, which is already fixed by the relevant transpose. The factor six is included in the common scale.

On the resulting cut all blocks $R_{ij}$ are symmetric and $R_{ij}=R_{ji}$. Assign $R_{ij}$ for $i<j$ to $|e_i+e_j\rangle\langle e_i+e_j|$. Assign $R_{ii}-\sum_{j\ne i}R_{ij}$ to $e_i$, and a zero matrix to each $e_i-e_j$. This is an entrywise expansion of the residual. Add $hI_9$ to each of the nine coefficient matrices on this cut. An integer $h$ exceeding each row's off-diagonal absolute sum minus its diagonal makes them all strictly diagonally dominant with positive diagonal. The nine unnormalized first-party projectors sum to $5I_3$. The addition therefore costs exactly $5hI_{27}$ and gives the reported slightly larger rational $s$.

For an integer positive definite block $K$, let $A=K$, $d=1$. At each step put $p=A_{00}$, emit the first column $v$ padded with leading zeros, with coefficient $1/(dp)$, then replace $A$ by $(p A_{1:,1:}-A_{1:,0}A_{0,1:})/d$ and $d$ by $p$. The pivots are positive. Schur elimination gives $K=\sum vv^T/(dp)$ by induction. Scaling the complete sum to $H_s/(13+27s)$ yields the recorded coefficients. The Gaussian-rational paired atoms contribute $aa^T+bb^T$, where $a+ib=u\otimes v$. The checker establishes all 729 integer matrix entries, the declared normalization and every expanded ray. Each single-cut certificate uses only its designated bipartition.

An optimal line witness and a threshold decomposition exist over the **real algebraic numbers**. Conjugate averaging restricts the target space to trace-one real symmetric matrices, of affine dimension 377. Carathéodory therefore allows at most 378 conjugate-pair atoms for the abstract membership test. These atoms, their normalized factors and their weights satisfy polynomial equalities and inequalities over the rationals. The endpoint is real algebraic by real closed field elimination. The maximally mixed state is an interior point of the fully separable set. For example, local projectors on $e_i,e_i\pm e_j,e_i\pm i e_j$ span the Hermitian matrices and their sum is a positive scalar identity. Taking tensor products gives a spanning positive frame through the identity. A supporting functional at the boundary can therefore be normalized by its strictly positive trace. Since the line enters the interior, this functional is negative at $t=0$. Separation of the cone generated by biseparable states gives the exact variational equation
$$
 s_*=\max\{-\operatorname{tr}(WQ): \operatorname{tr}W=1,
 \langle u\otimes v,W(u\otimes v)\rangle\ge0\ \text{on every cut}\}.
$$
Trace normalization gives a compact dual slice because $I$ is interior. The supporting and block-positivity conditions are again definable over the real algebraic numbers, and conjugation averaging gives a real matrix. This existence statement does not identify its entries or the minimal polynomial of the true threshold.

There is also a completeness argument for arbitrary-precision rational brackets. At an exterior point, strict separation persists after a sufficiently small positive identity shift and rational approximation of the witness. The complex chart test in §2 will eventually certify its positive product margin. For any rational interior point $t>t^*$ choose a rational $r$ strictly between the endpoint and $t$. Round a finite conjugate-pair decomposition at $r$ to rational atoms. The residual and the extra white noise required by §6 tend to zero with the rounding error, by the explicit linear repair and the row-sum bound. A sufficiently accurate approximation gives a certified rational decomposition at a parameter below $t$, which extends to $t$ by rational mixing with $I/27$. Dovetailing rational primal and dual searches therefore gives brackets of any prescribed positive width. The table records the widths actually verified in this investigation.

## 7. Dimension padding

Assume each local dimension is at least three. Write $D=d_A d_B d_C$ and $\Pi=\Pi_A\otimes\Pi_B\otimes\Pi_C$ for the projection onto the old $27$-dimensional core. In the paper's shell construction the padded projector is $\widetilde P=P\oplus I_{D-27}$ and the entangled state is the embedded $Q/13$. On any cut a normalized product projects under $\Pi$ to a possibly zero, unnormalized product. If its squared norm is $p$, its padded projector expectation is at least $p\varepsilon_X+1-p\ge\varepsilon_X$. An embedded minimizer attains equality. Thus all $\varepsilon_X$ are invariant under padding and the canonical threshold becomes
$$
 t_{\rm can}^{(D)}=\frac{D\varepsilon}{D-13}.
$$

For the true threshold, the weight of the core in the padded noisy state is $c=1-t+27t/D>0$. Its normalized compression has base white-noise parameter $q=27t/[D(1-t)+27t]$. Local filtering preserves separability on the same cut, and thus also preserves biseparability. Conversely a base decomposition of that compression, multiplied by $c$, extends to the full state by adding each shell computational projector with weight $t/D$. This proves equivalence in both directions. For any of $K=\mathrm{GME},A,B,C$,
$$
 t_K^{*(D)}=\frac{D\,t_K^{*(27)}}{27(1-t_K^{*(27)})+D\,t_K^{*(27)}} .
$$
The map increases strictly in the base threshold and transfers the certified bounds and strict inequalities.

## 8. Scope of each verification path

| Path | Result checked |
|---|---|
| Lean kernel, structural | The Table I orthogonality and norms, the projector coefficients, square and trace, and individual PPT identities. The abstract commutative-ring contraction, the explicit symmetric qutrit block, the skew counterexample, the normalized padding fractions over a field, and the Schur square identity. |
| Lean kernel, witness | The two signed trace numerators and the exact interpolated crossing for each of the four strongest stored witness matrices. |
| Lean kernel, primal | The full all-real decomposition matrix identity. For the sharper complex upper endpoint, the cached real and imaginary amplitudes match the factors, the reserve blocks are strictly diagonally dominant, and all rows of the scaled density matrix agree. |
| Python exact arithmetic | All canonical covers, the contacts with two curvature derivations, the lattice exclusions, full complex Gram identities and positivity, all primal blocks, all rational pure-state transcripts and exact threshold ordering. |
| Independent C++/GMP | A second canonical projective cover, every registered witness and the four compact pure-plus-frame primal identities, reconstructed from the paper's End Matter arrays. |
| Analytic bridges | Rayleigh minimization and compactness, Schur-complement strict convexity and witness subtraction, the symmetric-power polynomial identity, real closed field and convex separation arguments, and the local-filter padding equivalence. |

The Lean library uses core Lean/Std. Kernel reduction is used for finite checks. The axiom audit enumerates the exported theorems. The continuous spectral and convex statements in the preceding sections use the analytic arguments above. Numerical discovery never establishes a lower or upper bound by itself.

The certificate directory includes SHA-256 digests for all JSON and compressed ray files. From the repository root, replay the exact arithmetic and the Lean audit with

```sh
(cd certificates && sha256sum -c SHA256SUMS)
.venv/bin/python -m pytest -v
cd lean
export PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"
lake build
lake env lean Audit.lean
```

The Python modules for search are separate from replay. The finite-direction upper search is in `src/primal_search.py`, continuous atom fitting in `src/polish_primal.py`, and the complex dual searches in `src/extension.py` and `src/third_extension.py`. `src/refine.py` refines a seed ray then requires exact global certification. The tests need none of the numerical searches.

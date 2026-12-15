# Referee report and replacement computation for HHT no. 6

14 December 2026 • Planar equal masses • Zero angular momentum • Python 3.12.16 • python-flint 0.9.0 • FLINT 3.6.0

## A. A validated time tail at the actual step length

**Decision.** Use a polynomial defect estimate in the absolute Taylor coefficient norm. Validate the unknown time coefficients by induction. Take the time radius $R=|h|$ and use Cauchy in the **initial conditions** for derivatives. There is no extrapolation from the last two terms. The original four stages do not constitute a certificate. The replacement run passes the four numerical tests. The separate integer checker also passes existence and period. Neither the original checkpoints nor their printed radii enter this run.

### A1. Exact local theorem

Let $f$ be the six-dimensional reduced field in the supplied `reduced.py`. Write the state as $x=(a,b,c,l,m,n)$ in $(q_1,q_2,q_3,p_1,p_2,p_3)$ order. Put $s=b^2+c^2$, $u=(a-b)^2+c^2$, $J=bn-cm$, $W=ni-2Ji^2$. Write $f$ as the polynomial expression

$$
F(x,i,r,v)=(2l+m,\;2m+l+cW,\;2n-Ji-bW,\;-JiW-i^2-(a-b)v,\;nW-br+(a-b)v,\;-mW-c(r+v))
$$

at $i=1/a$, $r=s^{-3/2}$, $v=u^{-3/2}$. Choose the positive real branches on real data, continued in the right half-plane. Assume a real or complex initial box where $\Re a_0,\Re s_0,\Re u_0>0$. Let $M\ge3$, $1\le N\le M$, $0<|h|\le R$ and $z=t/R$. For each exact initial point form the formal Taylor polynomial $P$ of $x(Rz)$ through degree $M-1$, and $I,U,V$ of $i,r,v$ through degree $M-2$. These finite prefixes follow by formal differentiation without assuming a radius of convergence. All norms below can be replaced by proved uniform upper bounds. Use $\|p\|=\sum_k|p_k|$, $\|p\|_{\ge j}=\sum_{k\ge j}|p_k|$. In the following formulas $a,b,c$ denote entries of $P$, $s,u$ their **full polynomial** squared distances. Set

$$
d_i=\|aI\|_{\ge M-1},\quad
d_s=\|s^3U^2\|_{\ge M-1},\quad
d_u=\|u^3V^2\|_{\ge M-1},\quad
H_j=\|F_j(P,I,U,V)\|_{\ge M-1}.
$$

The three products in the first three norms have constant term 1 and vanish in degrees $1,\ldots,M-2$ after subtracting 1. Drop those low terms by identity on each exact prefix. Subtracting independent interval evaluations at low degree would destroy the estimate.

For a trial vector $E\ge0$ let $Q(A,e)=2Ae+e^2$, $d=a-b$ and

$$
\delta_s=Q(\|b\|,E_b)+Q(\|c\|,E_c),\qquad
\delta_u=Q(\|d\|,E_a+E_b)+Q(\|c\|,E_c).
$$

Require $\Re a_0>\|a\|_{\ge1}+E_a$ and $\Re w_0>\|w\|_{\ge1}+\delta_w$ for $w=s,u$. Define

$$
e_i=d_i+E_a\|I\|,\qquad
e_w=d_w+\|Z\|^2\delta_w(3\|w\|^2+3\|w\|\delta_w+\delta_w^2),
\quad (w,Z)=(s,U),(u,V).
$$

Require all three $e<1$. For a nominal expression and its change use pairs $(A,B)$ bounding the nominal norm and the error norm. Add both entries for either sign, scale by absolute constants, and multiply by

$$
(A,B)(C,D)=(AC,AD+BC+BD).
$$

Use the pairs $(\|P_j\|,E_j)$ for the states, $(\|I\|,\|I\|e_i/(1-e_i))$ for the reciprocal and
$(\|Z\|,\|Z\|e_w/[\sqrt{1-e_w}(1+\sqrt{1-e_w})])$ for each inverse power. Let $L_j(E)$ be the second component of the pair evaluation of the displayed polynomial $F_j$ in exactly that factorization. If, componentwise,

$$
\boxed{\quad (R/M)(H_j+L_j(E))\le E_j\quad}
$$

then the initial-value problem has its unique analytic solution for $|t|<R$, continuous and absolutely convergent up to $|t|=R$, free of the three chart singularities there. Its time remainder from index $N$ on $|t|\le |h|$ obeys

$$
\boxed{\quad T_j=\sum_{k=N}^{M-1}|a_{jk}|\,|h|^k+
       E_j(|h|/R)^M,\quad a_{jk}=[t^k]x_j(t).\quad}
$$

**Proof.** Work first modulo $z^{k+1}$, with the submultiplicative truncated coefficient norm. The true formal solution through $k=M-1$ has zero tail beyond $P$. If its tail through $k$ is bounded by $E$, the perturbed reciprocal product differs from 1 by at most $e_i$. The perturbed squared-distance products differ from 1 by at most $e_w$ by expanding the cube. Multiply $I$ by the geometric inverse of the perturbed product, and $Z$ by the inverse square root of its perturbed product. The constant coefficients select the initial branch. The binomial absolute sum after removing 1 is $(1-e)^{-1/2}-1$, giving precisely the pair above. Hence the field coefficients of degrees $M-1$ through $k$ have summed norm at most $H_j+L_j$. Integration in $z$ multiplies each by at most $R/M$. This proves the bound through $k+1$. Increasing $k$ proves absolute convergence, and the positive margins preserve the branches. The convergent series solves the equation in the open disc and extends to the boundary by absolute convergence. The real solution is unique by local smoothness. This is a coefficient induction, so a contraction constant less than one for the full field is unnecessary. Uniform bounds also hold on smaller closed time discs, and at the boundary holomorphy in initial data follows by continuation of the regular flow along the segment (or a locally uniform limit as the time radius increases to $R$).

**Implementation.** `kam/tm_cauchy.py` uses real or complex scalar recurrences to enclose the exact prefixes. It never substitutes the truncated spatial ring for the full field on a box. It computes $b=(R/M)(H+L(0))$, starts with $E_j=2b_j+\max b/1024$, and tests at most 24 enlargements with factor $5/4$ plus the same padding. Zero defect terminates at zero. These are search choices. Only the inequalities decide validity. Nonfinite bounds, branch failures, an insufficient time radius, failed inequalities or an exhausted search reject the trial. Failure does not imply a collision or divergence. A bound above tolerance also rejects the step.

### A2. Space, time and the exact interface

* `tail_bound(series,h,N,M,nu,rho_disc,extra=None)` returns six **nonnegative upper endpoints** or `None`. Use `arb(0,R[i])` when adding a symmetric error. The output encloses the error of the exact retained polynomial represented by the balls. Evaluate its coefficients and Horner sum in Arb and keep their rounding enclosures. Do not replace that evaluation by a midpoint without accounting for its radius.
* The precondition is an unmodified `Series` from a scalar base or a six-variable identity seed $p+y$. An input scalar ball can already enclose the full starting set. In that case set `nu=0`. For a scalar polynomial built only at $p$ with nonzero deviations, even the constant term misses $y$ at time zero. The default includes that cost. `extra={"time_only":True}` instead returns the tail against the **exact** retained time coefficients at each $p+y$. Using that option against a constant-in-space approximation would be invalid.
* For degree $d=2$ or 3 the default also encloses spatial truncation of the retained polynomial. Let $w=\max\nu_i$, choose $s_*>w$, $\eta=w/s_*$. For $k=1,\ldots,N-1$, compute $A_{jk}\ge\sup_{\|y\|_\infty\le s_*}|a_{jk}(p+y)|$ on a complex polydisc using Acb rectangles with the same branch checks. Along the ray $\zeta\mapsto p+\zeta y/\eta$, Cauchy bounds the entire homogeneous term of degree $m$ at $y$ by $A_{jk}\eta^m$. Add $\sum_{k=1}^{N-1} A_{jk}|h|^k\eta^{d+1}/(1-\eta)$, plus $\nu_j$ for $d=0$. No missing multinomial factor. This controls a **local** value error. It does not cover high-degree terms of a further nonlinear substitution.
* For derivative propagation use `coefficient_tail`. If $T_j$ holds on every complex initial polydisc of radius $s_*$ about every real base in the step box, then $|[y^\beta]\mathrm{tail}_j|\le T_j/s_*^{|\beta|}$. These are ordinary Taylor coefficients, so derivatives require multiplication by $\beta!$. The new run computes coefficients at all real bases, uses this bound through degree 3, and composes jets with zero constant term at the true orbit. It needs no global degree-four majorant. An undifferentiated real state error divided by a small real radius is not a derivative enclosure.
* Radii supplied as binary floats mean the exact binary numbers. A rounded-down estimate from the original `pbound` cannot be repaired by converting it to Arb. Pass validated endpoints and decimal strings. In particular compare to `arb("1e-32").lower()`. The local selector returns the best proved feasible trial after halving and refinement. It does not claim the minimum possible global step count.

```python
from flint import arb, ctx
from kam.tm_cauchy import choose_clean_step, coefficient_tail, add_coefficient_tails
from test_bounds import pointseries, start

ctx.prec = 200
p, _ = start("6")
S = pointseries(p, 3, 26, 30)
h, polynomial, R = choose_clean_step(S, "0.05", "1e-32", 26, 30, ["1e-20"]*6)
assert max(R) <= arb("1e-32").lower()
T, s = coefficient_tail(S, h, 26, 30, "0.0002")
fixed_time_jet = add_coefficient_tails(polynomial, T, s)
```

This example certifies a local step at the specified bases. For a global run use `replay.py`. The old `CleanStep` and error transport have incompatible semantics.

### A3. Which bound closes

Write $x=R/h$. A raw Cauchy bound is $B x^{-26}/(1-1/x)$. With $B=10^4$ it gives $7.79768443\times10^5$ at $x=1.01$ and $5.55570423$ at $x=1.4$. To reach $10^{-32}$ has threshold $x\approx24.2838643151$ (take $24.28386432$ or larger), or $R\approx0.72852$ at $h=0.03$. Even $B=1$ needs $x\approx17.05213$. The missing logarithm is $\log(1/\epsilon)$. A Lipschitz estimate for dependence on initial data is not itself an enclosure of the solution magnitude or proof of an analytic disc. Also $10^{-30}$ for the first omitted contribution is already 100 times the target for an absolute sum. If dominant, reduce $h$ by about $100^{-1/26}=0.838$ or retain more terms.

| Method | Assessment at this operating point |
|---|---|
| Plain complex Picard contraction | A sufficient $RL<1$ with $L=100$–$1000$ allows $R<0.01$–$0.001$. Weighted norms can improve it. A minimum distance alone does not bound the chart or complex singularities. |
| Newton-preconditioned integral operator | Viable in principle, especially after separating low powers. In this implementation formal triangularity gives the $R/M$ gain with no approximate operator inverse. |
| Raw Cauchy in time | Too expensive or inconclusive for the stated $B$. At the initial point the defect test accepted $R=12h$ and failed at $14h$ for $h=0.03$. This does not locate a singularity. |
| Taylor models | Viable with a validated defect and rounding. The separate checker uses real polynomial models and Gronwall. Propagating unvalidated remainders or guessing a decay ratio is insufficient. |
| Real interval Taylor–Lagrange / set enclosure | Sound with a validated tube and the order-$N$ normalized derivative there. The simple tested version overestimates badly. This comparison is **not** a benchmark of CAPD's optimized solvers. |
| Selected method | Validate the residual only from the first missing field coefficient on. Use $R=h$, so $\delta=0$ is sufficient. |

Measured with `compare_tails.py` at $N=26,M=30$, 200 bits and an additional real initial radius $10^{-20}$. Entries are rounded diagnostics for the pure time error. The one-tube and four-slice estimates use the full original $h^N$ for Taylor–Lagrange.

| Base | $h$ | Real one-tube | Four slices | Validated defect |
|---|---:|---:|---:|---:|
| Row 6 start | 0.03 | 5.40e−25 | 3.36e−28 | 3.90e−40 |
| Row 6 close sample | 0.0090913681 | 6.88e−25 | 1.84e−28 | 9.21e−33 |
| Moth I close sample | 0.00091147545 | 2.05e−26 | 1.24e−29 | 9.10e−33 |

The close samples are exact dyadic test inputs from a midpoint survey. The sampled minima were 0.360525 and 0.079478. At the row 6 probe with $h=0.03$ the time bound is $3.02\times10^{-19}$, and at the Moth I probe that step fails the tube test. The first omitted magnitudes there at 0.03 were about $2.72\times10^{-19}$ and $2.55\times10^7$. The full row 6 proof checks separation over the fixed steps independently of this survey. The fixed chain has a lower bound above 0.3525. Moth I was a local stress test only. In particular, calling 0.079 the measured row 6 minimum would be misleading.

At the opening step with $h=0.03$ the combined time and space bounds are below $3.901\times10^{-40}$ for degrees 2 and 3. The original ring builder took 0.53 s and 2.82 s in one timing, with 0.012 s and 0.018 s for one additional validation, roughly 1.023× and 1.007× locally. Retries, event validation, coefficient tails and global transport are additional costs. The scalar midpoint survey needed 1,384 trials accepted along row 6 at the value tolerance. It was not a proof of that orbit.

The proof uses $N=30,M=34$ for derivatives, $s_*=0.0002$, time tolerance $10^{-34}$ on the enlarged polydisc, and $N=40,M=44$ for the cheap scalar centre. The 2,320 fixed steps span approximately 0.00560 to 0.03845, plus one short landing. This separate order for the centre is much cheaper than increasing every jet order. The accelerated solver uses real time series and dense matrix products per homogeneous layer. All 498 local nonconstant coefficients agreed by interval overlap with the supplied ring recurrence in `compare.py`. Increase time order or shorten a step before increasing bits when truncation dominates. Increasing bits alone has little effect on a poor enclosure of a whole box. No CAPD installation, headers, NumPy, SciPy, mpmath or compiler are needed.

## B. Audit of the four stages

### B1. Referee table

The tests below judge the supplied code as written. The rightmost column describes the replacement. Nguyen's working precisions, shooting counts, and coefficient radii are useful comparisons. The criterion sets strict inclusions, separation and a nonzero determinant, with no universal numerical accuracy threshold.

| Requirement | What must be enclosed | Supplied pipeline | Verdict and fix |
|---|---|---|---|
| Model and section | Correct Hamiltonian, energy chart and branch, real analytic symplectic local map | `map.py` chooses $p_3>0$. The brief says decreasing. `reduced.py` gives $\dot q_3=2p_3(1-b/a+b^2/a^2)$ on the section | Keep the increasing branch and disclose reflection. Count 42 individual crossings or 21 same-orientation returns. The full-period map here is one local branch near time $T$. |
| G1 time tail | All omitted terms, uniformly in step and initial condition | Last two terms and a decay test, with a coefficient maximum that is not a polynomial norm | Fail. Use A1 and A2, including the derivative tails. |
| G2 degree | Value error from omitted spatial terms, or exact jets at all relevant bases | Unproved $\Lambda$ and no rigorous accounting for all dropped terms after composition | Fail for a box. Exact zero-constant formal composition through degree 3 itself is valid. Use separate state transport and local derivatives at every possible base. |
| G3 existence | $F(z_c)$ including its error, $DF(X)$ on the very same box, strict componentwise inclusion and nonsingularity | Uses $C\approx DP^{-1}$, computes $I-C DP$, and omits the state errors from `CF`. The printed scalar error uses only component 0. Largest matrix entry replaces a row norm. Scans $10^{-8}$ after propagating with $10^{-22}$. Accepts equality. | Invalid even with a genuine $\Lambda$. Use $DF=DP-I$, the full interval image, and strict tests. |
| G4 transport | Every incoming error and variation of every step, including at event times | `strip` deletes **every** coefficient radius. `advance` returns local errors only. `_total_error` uses midpoint relative inflation and a full-step matrix even at a partial landing. | Fail. A signed product is a good idea. Keep additive residuals and changing bases, as in B2. |
| G5 rounding | All deciding inequalities outwards, including norms and serialization | Float midpoint plus radius, sampled float times, ratios and float JSON | Fail. Float guesses or a point preconditioner are permissible if the exact chosen value is rechecked. Save rational endpoints. |
| G6 domain | Strict lower bounds for the entire tube | Eight samples. Even their inputs are **upper** bounds on absolute values. Subtracting two such upper bounds gives no separation test. | Fail. A1 and full-step real interval evaluations verify the denominators. |
| G7 crossings | No missed or double events, existence and uniqueness of a root across every input, true return-time derivatives | Point Newton has no proof of a root. `land` computes a linear time increment only, then keeps $S_0+S_1\Delta t$. Even the constant may miss the section. | Fail. Use whole step exclusion or strict monotonicity and endpoint signs. Land once by interval Newton and use exact homogeneous implicit equations through degree 3. |
| Stage 2 | Two distinct reciprocal pairs on the circle at the actual fixed point | The trace formula is sound. Its inputs are stripped coefficients, and comparisons use floats. | Conditional idea only. Use a certified $DP(X)$ and a proof of symplecticity. No separate modulus cut is required. |
| Stage 3 | Every $0<\|k\|_1\le4$, all integers | Uses an unvalidated angle interval and one rounded integer | Angle testing is valid in principle. Test all potentially nearest integers and all 40 multiplier products. |
| G8 normal form | Complete degree-3 jet at the true fixed point, basis, nonzero divisors, reality, independent entries and determinant | mpmath, dropped radii, incorrect cubic conjugacy, missing monomials silently interpreted as zero | Fail. Use `kam/normalform_arb.py` and B3. |
| G9 record and verifier | Exact input, normalization, period, box, $K$, defect, software, replay, separate existence test | `T` in `prove_kam2.py` is the **read-in** catalogue period. `info["t"]` is floating point. Tiny exported radii do not enclose rounding of the exported midpoints. | Fail. The archive gives linked rational JSON, a rerunnable certifier and a no-import integer verifier for existence and period. The layout is an adaptation of the draft. |

Additional points affecting replication

* `count_crossings` counts strict sign changes against a numerically integrated terminal time, excluding endpoint zeros. Never use it for the index proof. The alternative `map._land` also lets a failed final check fall through. The bundled original tests refer to missing `kam.section` and `check_reduced`. The 100-digit file and the old degree-3 checkpoints were absent. The catalogue rows in `rows.json` were recovered from HHT.
* A real uniform error on a tiny box does not control Taylor coefficients. Differentiating the old value remainder, feeding it only into the constant coefficient or treating rounding radii of stripped jets as derivative errors all fail. A six-variable time jet and a four-variable return jet have different domains.
* The assumed energy equation and exact truncated algebra are sound when their scalar denominators are separated. The direct square root already solves the energy equation to retained order. Repeating Newton is unnecessary. The Moth II comparison $1.6978004$ versus $1.697811$ is not agreement with a $\pm3\times10^{-7}$ enclosure.
* A fixed point of the rotation-reduced map alone could lift to a relative periodic orbit. The reversor check below matters. A local fixed point claim also does not identify a primitive period unless earlier returns are excluded.

### B2. Why the new shooting and jet transport work

Let $\mathcal P$ denote the full return branch, $F=\mathcal P-\mathrm{id}$. On an analytic chart and a convex box $X$ containing $z_c$, suppose $f_c\ni F(z_c)$, $\mathcal A\supset DF(X)$, and take any point matrix $C$. If

$$
K=z_c-C f_c+(I-C\mathcal A)(X-z_c)\subset\mathrm{int}\,X,
\qquad \|I-C\mathcal A\|_\infty<1 ,
$$

then the map $z\mapsto z-CF(z)$ maps $X$ into itself and is contractive. The norm bound implies $CDF$ is invertible, hence $C$ is invertible. There is a unique zero in $X$, it lies in $K$, and its derivative is nonsingular. This is the precise sufficient test used here. The old $C=DP^{-1}$ would give $I-C(DP-I)=C$ at that point. On the rounded matrix in the digest its row norm is about **18.69**, despite the tiny reported defect for a different matrix. No radius scan repairs that.

**Fixed steps.** From the exact printed decimals define $H=3(v_x^2+v_y^2)-5/2$ with an Arb enclosure. The initial section centre is a dyadic point near $(2,1,v_x,-2v_x)$. On the entire section box use the positive analytic square root of the energy equation. For each fixed step $j$, the file contains a point $p_j$, box radius and exact time increment. The local computation encloses the point image, and separately the ordinary Taylor coefficients $A_j,B_j,C_j$ (degrees 1, 2 and 3) at every actual base in the step box. The degree-$d$ variational equations have the form
$Y_d'=Df(Y_0)Y_d+g_d(Y_0,\ldots,Y_{d-1})$.
The solver finds the forcing by setting the current layer to zero and the linear matrix by seeding the identity. Its power recurrence is the homogeneous Euler identity $x\,\mathcal E(x^k)=k x^k\mathcal E x$ with $\mathcal E=\sum y_i\partial_{y_i}$. The time recurrences compute finite prefixes. A2 inflates every entry. No inference from small rounding errors is used.

**Transport lemma.** For the actual offset $x_j-p_j$, the mean-value theorem gives a recurrence $z'=Az+g$ where $A$ belongs to the enclosed derivative box and $g$ encloses $\varphi_{h_j}(p_j)-p_{j+1}$. Track offsets for the whole input box and the centre separately. Check both offsets fit **before** using each step. For each jet layer the same linear recurrence holds with $A$ the derivative at the true base. The degree-2 forcing is $B_j(H_1)$, and the degree-3 forcing is $DB_j(H_1)H_2+C_j(H_1)$. They use enclosures of the already computed lower layers. No use is made of the mean-value matrix being the same as the jet derivative.

Represent every column as $z=m+Ue$ with point $m,U$. Choose $W=\mathrm{mid}(AU)$, $p=\mathrm{mid}(Am+g)$, and certify $W^{-1}$ in Arb. Then

$$
z'=p+W\left[e+W^{-1}(AU-W)e+W^{-1}(Am+g-p)\right].
$$

This is an identity, including all rounding residuals when its right side is evaluated outwards. Direct interval evaluation of $AU-W$ is used only on the small coordinate errors. The nominal frame is never treated as the exact flow derivative. Singularity or loss of inclusion fails the run. This replaces the role of Nguyen's §5.1 telescoping, with linear cost in the number of steps for fixed dimensions. The approach closed single shooting here. Multiple shooting is a fallback for large intermediate norms.

**Landing.** Fixed steps run to just before the predicted period. Every offset has been proved to fit. Enclose $q_3$ on the entire step. If zero is possible, use $\dot q_3=f_3$ on the full tube and require a definite sign plus certified endpoint signs. Count the initial zero only as departure. A strictly monotone final interval has opposite signs at its ends. Interval Newton intersections contain each true root. Add the resulting interval to the sum of actual steps. No derivatives of intermediate hitting times are needed.

At the unknown final hitting time first take the **fixed-time** jet, with that time an interval parameter. Re-expand the autonomous flow there in a new time $\Delta$ through degree 3, with the landed state box as constant, $q_3=0$ exactly. If the through-degree-$(d-1)$ correction is $\Delta_{<d}$, the degree-$d$ correction is
$$
\Delta_d=-[q_3(\Delta_{<d})]_d/f_3(x_{\rm hit}).
$$
Only the constant velocity multiplies the new homogeneous layer. This gives the full implicit correction, including $\partial_t^2,\partial_t^3$ and all mixed terms. All powers of $\Delta$ beyond degree 3 vanish in this jet quotient. The final third component must contain zero in every retained coefficient. The result encloses $\mathcal P$'s jet at each true base in $X$.

**Physical lift and indexing.** Label the right, middle and left bodies $A,B,C$. The $p_3>0$ chart corresponds to reflecting the printed vertical coordinate. In the centre-of-mass frame exchange the outer labels, invert positions, and exchange velocities without negating them. This is a time reversor. It leaves the angle of $r_A-r_C$ unchanged. On the reduced variables it acts as
$(a,b,c,l,m,n)\mapsto(a,a-b,-c,-l-m,m,n)$.
It preserves the sign branch on the section and conjugates the return to its inverse. The image of $K$ is checked inside $X$, so uniqueness fixes the solution under this reversal. The crossing halfway through an even count is also fixed, because the positive and negative half counts agree on the periodic reduced trajectory. The unreduced reversor leaves the angle unchanged, so **both** lifted states are fixed as well. Two applications of time reversal close the unreduced orbit without a residual rotation.

`check_events.py` isolates the intermediate crossings, verifies the middle-body sequence starting at the initial zero and excludes a previous return of the labelled state. Row 6 gives $(213)^{14}$. The fixed energy chooses the scale, so the exact outer distance $a$ need only be close to 2. `catalogue.py` applies length factor $s=2/a$, velocity factor $1/\sqrt{s}$, time factor $s^{3/2}$ and torsion factor $1/\sqrt{s}$. By the fixed reversal the initial momenta give the printed-orientation velocities $l/\sqrt{s},n/(2\sqrt{s})$. For row 6 the maximum distances from the printed velocities are below $1.19\times10^{-44},1.69\times10^{-44}$ and that from the printed period is below $4.17\times10^{-33}$. This proves proximity. It does not assert that a finite decimal is an exact solution.


### B3. Enclosed normal form

**Spectral theorem used.** On the energy section the symplectic form restricts to $dq_1\wedge dp_1+dq_2\wedge dp_2$ since $dq_3=0$. Invariance of the Hamiltonian flow and vanishing of $dH$ on tangent vectors remove the terms from the variable return time. Thus the exact return derivative $L$ is real symplectic. Its characteristic polynomial is reciprocal, with $a=\mathrm{tr}\,L$, $b=(a^2-\mathrm{tr}(L^2))/2$. Dividing by $\lambda^2$ gives $s^2-as+b-2=0$ for $s=\lambda+\lambda^{-1}$. Positive discriminant and two disjoint roots strictly inside $(-2,2)$ imply two simple unit-circle pairs. An approximate symplectic residual containing zero cannot replace the structural proof.

`acb_mat.eig(right=True,algorithm="rump")` encloses the simple eigenpairs. Require a one-to-one overlap with the two trace roots lifted to $s/2+i\sqrt{4-s^2}/2$ and their conjugates. Order positive imaginary modes by **decreasing** real part. Divide each vector by $\sqrt{|\Im\omega(v,\bar v)|}$ after its sign has been separated. This gives $\omega(v_j,\bar v_j)=i\sigma_j$. The inverse of the resulting column basis is enclosed directly. The trace-ordered frequencies instead use increasing $s$. Both tests cover all 40 signed vectors of orders 1 through 4. Since $0<\alpha_j<1/2$, checking $n=-2,\ldots,2$ suffices for the nearest integer. Negative multiplier powers use conjugates. Test all 40 quadratic divisors even for zero coefficients.

**Cubic conjugacy.** In the complex basis write $G=\Lambda u+G_2+G_3+\cdots$, $\mu=\mathrm{diag}(\Lambda)$ and $\Psi=u+Q_2$. The identity $G\circ\Psi=\Psi\circ(\Lambda+H_3)$ through degree 3 gives

$$
(Q_2)_{i,m}=\frac{(G_2)_{i,m}}{\mu^m-\mu_i},
\qquad H_3=G_3+DG_2(u)Q_2(u).
$$

In the old `torsion` the derivative is evaluated at $\Lambda u$, not $u$. The product $DQ_2(\Lambda u)w_3$ is degree 4 and vanishes in the quotient, while the added $DQ_2(\Lambda u)Q_2(\Lambda u)$ is a spurious cubic. The error persists at infinite precision. A cubic completion of the coordinate change affects $H_3$ by the cubic homological operator, whose resonant entries vanish. In particular the quadratic polynomial need not itself be a globally canonical transformation. At the level of jets the unique quadratic solution agrees with a canonical completion: the degree-one defect in the pulled-back symplectic form is invariant under the diagonal linear map, and no degree-one two-form can be invariant in the absence of order-1 and order-3 resonances. Thus the quadratic correction is infinitesimally symplectic and can be completed by its Hamiltonian flow. The same resonant coefficients result.

For $p=e_j+e_k+e_{k+2}$ take $c_{jk}=[u^p](H_3)_j$, $d_{jk}=c_{jk}/(2\pi i\lambda_j)$ and $D_{jk}=\sigma_j\Re d_{jk}$. The $i$ and $2\pi$ follow by expanding the exponential in cycles per return. This uses Nguyen's satellite convention and the figure-eight regression. The expressions for $d$ in different notes are not all written in that convention. The exact normal form of a symplectic map has real frequency shifts, with signed symmetry. The code checks the imaginary intervals contain zero and the independently computed off-diagonal intervals overlap. It never substitutes one for the other. The determinant uses the two distinct enclosures.

**Sensitivity.** For the real cubic input $F_{\ell,m}$ its exact coefficient in $c_{jk}$ is
$$
A_{jk,\ell m}=(B^{-1})_{j\ell}[u^p](Bu)^m .
$$
Compute with the entire lower-order balls and cubic midpoints. Add independent real and imaginary radii $\sum|\Re A|r_{\ell m}$ and $\sum|\Im A|r_{\ell m}$. For $d$ rotate the weights by $\bar\lambda_j/(2\pi i)$ **before** taking absolute values. This is the analytic version of the unit-coefficient sensitivity in Nguyen's Moth II §6, specialized to the final full-return jet. The code returns the old main keys plus spectral and sensitivity diagnostics. Missing monomials fail unless the caller explicitly guarantees sparse zeros.

```python
from flint import ctx
from kam.normalform_arb import read_jet, torsion

ctx.prec = 200
answer = torsion(read_jet("jet6.json"))
print(answer["sigma"], answer["D"])
print(answer["detD"].lower(), answer["detD"].upper())
print(answer["uniform_cubic_radius"])
```

Do not use `jet_from_state` on an old `J` checkpoint. `read_jet` requires the 136 nonconstant real coefficient intervals of a translated four-output return jet. `torsion` cannot know whether a caller has actually enclosed the right orbit. The certificate pipeline supplies that premise.

### B4. Quantitative result and required accuracy

All bounds below are widened for display. The JSON endpoints are rational strings. The actual symmetric Arb box has radius at most $1.000000001\times 10^{-35}$ around the dyadic centre.

| Row 6 quantity | Replacement result |
|---|---|
| Steps and section | 2,320 fixed steps and a final event, 42 syzygies, 21 same-direction returns |
| Period at the specified energy | $[35.0430870216673892231023115975993789,\ 35.0430870216673892231023115975993874]$ |
| Largest verified input offset / allowed | $<2.306\times10^{-32}$ / approximately $10^{-30}$ |
| Largest time tail on enlarged complex initial boxes, fixed steps | $<7.20\times10^{-35}$ |
| $\|CF(z_c)\|_\infty$, $\|I-C( D\mathcal P(X)-I)\|_\infty$ | $<1.167\times10^{-44}$, $<1.274\times10^{-21}$ |
| $\|K-z_c\|_\infty/10^{-35}$ | $<1.167\times10^{-9}$ |
| Trace roots, increasing order | $-0.27757720052872943916\pm5\times10^{-21}$ and $1.08706253316245528999\pm2\times10^{-21}$ |
| Frequencies in trace order | $0.272160427320195450097$, $0.158543465092658278983$, each within $6\times10^{-22}$ |
| Angle separation / multiplier separation | $>0.02497525294675$ at worst index $(-3,-1)$ in trace order, $>0.1567631799850$ with $(-1,-3)$ in mode order |
| Quadratic divisor minimum | $>0.2813452672853$ |
| Final linear, quadratic, cubic radii | $<2.84\times10^{-22},1.421\times10^{-14},4.429\times10^{-7}$ |
| Krein signs, decreasing-real-part order | $(+1,-1)$ |
| $D_{11}$ | $[-1707.811355,-1707.811349]$ |
| $D_{12}$ | $[-3246.031111,-3246.031102]$ |
| $D_{21}$ | $[-3246.031111,-3246.031102]$ (different exact endpoints) |
| $D_{22}$ | $[-1100.629213,-1100.629209]$ |
| $D_{12}-D_{21}$ | Contains 0, absolute bound $7.71\times10^{-6}$ |
| $\det D$ | **$[-8657050.913,-8657050.851]$** |

The same displayed determinant interval covers the minute change to exact catalogue scale. The independent checker recomputes its own existence image. It need only fit the same $X$, and is wider than the primary image.

**How accurate is enough?** With the actual row 6 linear and quadratic boxes held fixed, the real sensitivity sums for a uniform input radius are bounded above entrywise by
$$
S=\begin{pmatrix}469.972&712.644\\454.388&172.134\end{pmatrix}.
$$
If $D^0$ denotes the enclosed calculation at cubic midpoints, a sufficient test is
$0\notin\det(D^0+[-rS,rS])$ with independent entry intervals. The dyadic search in `uniform_radius` accepts a common radius of **1.64** in these units. A direct trial with the unrounded sensitivities gives determinant upper endpoint below $-25,428$ there. This generous number is specific to this jet and convention. It is neither necessary nor portable to a half-period jet. Actual per-coefficient sensitivities and radii give the much sharper reported answer. A separate, coarser run with $10^{-22}$ step boxes yielded cubic radius up to 33.65 yet still excluded zero using individual radii. This illustrates why a maximum alone is a crude predictor. A degree-2 jet cannot determine twist. The old stripped degree-3 radii are not evidence of attainable accuracy. Nguyen's $5\times10^{-6}$ is a benchmark, not a rule.

**Regression.** Row 1 gives $s_1=-0.59519333503742589737\ldots$, $s_2=1.99719996418407677703\ldots$, signs $(+1,-1)$, $D_{11}\simeq-37.524349272048$, $D_{12},D_{21}\simeq3.502161216538$, $D_{22}\simeq0.080959328780$, and determinant in $[-15.303079316597,-15.303079316582]$. The period-$2\pi$ rescaling multiplies $D$ by $(T/2\pi)^{1/3}$ and the determinant by its square. The result $-15.3723797745\pm3\times10^{-11}$ and every entry are inside the Kapela–Simó printed intervals. `checks.py` tests negative controls too. The data neither validate Moth I globally nor reproduce Nguyen's row 88 computation.

### B5. Separate verification and its limits

`independent.py` imports no producer code and trusts no cached jets, derivatives, step error estimates, basis or Krawczyk preconditioner. It takes the same rational reference points, dyadic times, section box, exact energy specification, nominal catalogue numbers and claimed period. It validates metadata and reconstructs the field and its first variation separately. There is one shared dependency, python-flint. It proposes time polynomials by Picard approximation using Arb. The proof treats them as arbitrary dyadic guesses. Integer polynomial multiplication uses `fmpz_poly`. Interval operations, including inverses and square roots, are coded separately with integers at grid $2^{-235}$.

On $z\in[0,1]$ keep a polynomial plus a uniform error. Products charge the omitted coefficient sum and at least one grid unit per product coefficient for integer scaling. For positive $w$ and proposed positive $U$, if $e=\|w^3 U^2-1\|<1/2$ then the error in $w^{-3/2}$ is at most $2e\|U\|$. Use the analogous reciprocal estimate. These checks are independent of the way the guesses were obtained.

For an approximate state path $P$, trial tube $10^{-21}$ and scaled Jacobian norm bound $L=\sup\|hDf\|_\infty$ over it, take $G=2^{\lceil2L\rceil}\ge e^L$. If
$$
G\left(\|P(0)-p\|_\infty+w+\|P'-h f(P)\|_\infty\right)<10^{-21},
$$
then Gronwall up to a hypothetical first exit proves containment for all initial offsets at most $w$ (about $10^{-29}$). With $w=0$ the same calculation gives the centre residual. For an approximate fundamental matrix $Y$, the error is bounded by
$G(\|Y(0)-I\|_\infty+\|Y'-hDf(\mathrm{tube})Y\|_\infty)$.
The verifier accumulates affine maps in balanced blocks before applying them to input offsets. It recomputes the crossing count, interval Newton landing, derivative projection $(I-f e_3^T/f_3)$, Krawczyk test, symmetry inclusion, distance to the printed section point and period on its own $K$. It requires the resulting period interval to be inside the submitted one.

On row 6 this test obtains $\|I-CDF(X)\|_\infty<0.000885$ and $\|K-z_c\|_\infty<8.86\times10^{-39}$. Its own period width is below $3.55\times10^{-36}$. Both implementations ran on the same host and were written for this audit. This is independent source and error arithmetic for existence, not independent authorship, library diversity, peer review or a second C3 proof. The draft requests a separate verifier for **existence**. It does not specify a KAM certificate. This package distributes the information across hash-linked files. No repository submission or official acceptance is implied.


### B6. Claim suitable for a manuscript

**Criterion used, in the form of Nguyen's satellite Theorem 5 and Kapela–Simó §5.2.** Let a real-analytic symplectic local map on a four-dimensional symplectic manifold have a fixed point with simple multipliers $\lambda_j,\bar\lambda_j$ on the unit circle, $j=1,2$. Suppose $\lambda_1^{k_1}\lambda_2^{k_2}\ne1$ for every integer pair of norm $1\le |k_1|+|k_2|\le4$, and the torsion matrix of its cubic Birkhoff normal form has nonzero determinant. Then every neighbourhood of that fixed point contains invariant two-dimensional tori whose union has positive measure. This uses the cited criterion as an external theorem. No claim is made to reprove the KAM theorem.

**Suggested result.** “For the equal-mass planar Newtonian system at zero angular momentum we obtain a computer-assisted certificate for the periodic solution near HHT initial condition 6. In a fixed energy chart we verify local existence and uniqueness, two simple elliptic pairs, nonresonance through order four, and a Birkhoff torsion determinant in $[-8657050.913,-8657050.851]$. The full-return map therefore has invariant two-tori of positive total measure in every neighbourhood of its fixed point. In the reduced flow on this energy level the orbit is accumulated by invariant three-tori. The invariant two-tori do not separate the four-dimensional section. This conclusion does not establish Lyapunov stability, confinement of all nearby trajectories or stability under perturbations of mass or angular momentum.”

**Priority.** Cite Nguyen's row 88 as a prior satellite computation. Row 6 is another catalogue example in the figure-eight region. The new computational evidence here concerns this particular orbit, with an Arb/Acb certifying pipeline and a separate integer check of existence. A restricted literature search is inadequate to claim a world first, a unique second proof or the first use of Arb. Report the result as a reproducible computer-assisted computation pending outside review. Row 7 shares the scale-invariant period, so distinguish catalogue indices from distinct orbits.

### B7. Cost, reproducibility and sources

* The measured replay of row 6 with seven workers on this Linux x86-64 environment took 192 s for local jets, 11.2 s for the chain and Krawczyk test, under 1 s for the supplementary event check and normal form, and about 40 s for the independent check. Total about 4.1 min using the supplied plan. Fresh planning took about 74 s under concurrent load. This is not a predicted time for a different host. A sequential order-of-magnitude estimate from the same work is tens of minutes. The original six-variable Python ring at 2.82 s per step would cost about 99 minutes at 2,100 steps for building the jets alone. The alternate implementation is the one actually timed end to end.
* The supplied `ring.py`, `series.py` and `algebra.py` are included. The original `center.py`, `tm.py`, `prove_kam2.py` and `normalform.py` are intentionally outside the proof path. The original acceptance table and reported period radius should be withdrawn. An implementation can still have defects despite successful tests. Independent review should particularly inspect branch selection, the full homogeneous-layer recurrence, event lifting, and the KAM criterion.
* D. Nguyen, supplied satellite note, November 2026, §§3–6, especially (8)–(11) and Theorems 1–5. D. Nguyen, supplied Moth II note, §§2–9, especially (2)–(4). The attached PDFs are the sources for the stated row 88 and row 4 benchmarks.
* T. Kapela and C. Simó, [Nonlinearity 30 (2017), 965–986](https://doi.org/10.1088/1361-6544/aa4ff3), [author manuscript](https://ww2.ii.uj.edu.pl/~kapela/papers/kamstab.pdf), §§4–5.
* I. Hristov, R. Hristova and K. Tanikawa, [arXiv:2510.22802](https://arxiv.org/abs/2510.22802), [catalogue](https://db2.fmi.uni-sofia.bg/3bodystab971/), [100-digit values](https://db2.fmi.uni-sofia.bg/3bodystab971/ics_971_100.txt), [sequence file](https://db2.fmi.uni-sofia.bg/3bodystab971/syzygies971.txt) and [figure-eight list](https://db2.fmi.uni-sofia.bg/3bodystab971/Eight_num.txt). Only rows 1, 2 and 6 of the numeric file are packaged.
* Foundation-0, [certified-orbits NOTE.md](https://github.com/Foundation-0/certified-orbits/blob/main/NOTE.md), retrieved blob `ad977c90d2c5e3ec6ab6f98dadd8f06c21dd34a7`, §§4, 6 and 7. This is a draft, not a referee standard for twist.
* [python-flint 0.9.0 Acb matrix interface](https://python-flint.readthedocs.io/en/latest/acb_mat.html) and [FLINT eigenvalue enclosures](https://flintlib.org/doc/acb_mat/eigenvalues.html).


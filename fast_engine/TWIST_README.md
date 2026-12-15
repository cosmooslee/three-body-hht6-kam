# HHT rows 1 and 6 · independent twist verification

Run in the extracted HHT6 directory with Python 3.10 or later and python-flint 0.9.0. The script uses only the standard library, python-flint and the four supplied input files. The optional test driver imports the verifier.

```sh
python -m pip install -r requirements.txt
python verify_twist.py
python test_verify_twist.py
```

With an existing Python environment already containing python-flint, only the middle line is needed. You can copy just `verify_twist.py` into an existing HHT6 folder. The default run reads files beside the script. Use `--dir PATH` to select a different directory or a positional 1 or 6 for one row. The script writes `twist_independent1.json` and `twist_independent6.json`, replacing prior results for the selected rows. An unsuccessful check gives a nonzero process exit code. A failed row has status FAIL even if the other row passes. The text log is for readability. Use the rational JSON intervals for further calculations. Timing and version metadata can vary on rerun. The hashes in SHA256SUMS describe the shipped files before rerunning.

## What is certified

Given a translated fixed-point jet of a real symplectic map inside the supplied coefficient boxes, the calculation encloses the twist of that map. It checks necessary consistency identities. An interval residual containing zero does not prove the identity or establish that some map satisfies all the boxes simultaneously. The check cannot validate the return-map integration, jet provenance, location of the fixed point or KAM hypotheses. Row 1 uses the period from its jet file solely for the scaling check. Each torsion file is opened after the independent calculation and used only for comparison.

## Conventions and derivation

Use coordinates $(q_1,q_2,p_1,p_2)$ and $J=(0,I;-I,0)$ in block notation. For symplectic $L$, the reciprocal characteristic polynomial reduces to $p(s)=s^2-as+b-2$ with $s=\lambda+\lambda^{-1}$. Strict sign changes in disjoint subintervals of $(-2,2)$ isolate the roots for every admissible coefficient choice. Isolation uses a fixed $2^{-64}$ target cell and a one-cell guard on each side, and checks the endpoint signs again. The signs, eigenvector residuals and normalization are enclosed. The real projectors are

$$P_j=(L-JL^TJ-s_k I)/(s_j-s_k),\qquad k\ne j.$$

For a nondegenerate projected column $u$, put $w=(Lu-cu)/d$ with $c=s_j/2$ and $d=\sqrt{1-c^2}$. Then $u-iw$ is an upper-half-plane eigenvector. The orientation follows from the sign of $\operatorname{Im}\omega(v,\bar v)$ after normalization. With $\sigma$ this sign, use $u,\sigma w$ divided by $\sqrt{|u^T Jw|}$ as a real canonical pair. This gives a frame $Z$ and signed rotation $R$. The trace roots, positive frequencies and integer vectors use increasing trace order. Twist rows and columns use decreasing trace order. The sign belongs in the rotation. The quadratic-divisor list uses the two upper multipliers followed by their conjugates. The integer-vector list includes each of the 40 signed vectors and all five integer distances.

Factor $R$ out of the transformed map. Write $R^{-1}Z^{-1}F(Zx)=x+X(x)+B_3(x)$ through cubic order, with $X$ quadratic. The logarithm has components $X$ and $Y=B_3-(DX)X/2$. Under $X_H=-J\nabla H$, Euler homogeneity gives $H_3=x^TJX/3$ and $H_4=x^TJY/4$. Full tensor symmetry of the gradients is checked for consistency. The scalar cubic generator satisfies

$$S(Rx)-S(x)=H_3(x).$$

The real linear system $Ms=h$ has 20 unknowns. Given a dyadic approximate inverse $C$, the proof uses $q=\|I-CM\|_\infty<1$ and the residual bound $\|s-s_0\|_\infty\le\|C(h-Ms_0)\|_\infty/(1-q)$. A further residual iteration encloses the coefficients individually. No floating-point decisions or complex eigenvalue routine enter the proof.

Writing $W=-J\nabla S$, conjugation by the time-one map of $W$ removes the quadratic term. The degree-four Hamiltonian becomes

$$K_4=H_4+\tfrac12\nabla H_3\cdot W.$$

Since the nontrivial harmonics through order four are nonresonant, only the two-angle average contributes to twist. With $I_j=(q_j^2+p_j^2)/2$, the Hessian of $\langle K_4\rangle$ divided by $2\pi$ gives D_hessian. Its mixed entry is necessarily symmetric. A second readout uses the cubic vector field

$$K=Y+\tfrac12((DX)W-(DW)X).$$

On each active plane average $(q_i K_{p_i}-p_i K_{q_i})/(4\pi I_i)$ at actions $(1,0),(0,1),(1,1)$. Subtraction gives each off-diagonal derivative separately. Eight equally spaced angles per active circle exactly integrate the degree-four trigonometric polynomials. The corresponding radial projection tests reality. These two readouts share the spectral reduction and scalar generator. The angular result, recorded as D and detD, allows a genuine symmetry check. The Hamiltonian result is recorded as D_hessian and det_hessian. Each readout must independently exclude zero in its determinant and overlap all delivered values. No reference intersections are used.

For row 1 each entry is multiplied by $(T/(2\pi))^{1/3}$ and each determinant by its square. The program requires both full scaled enclosures to lie strictly inside the printed Kapela–Simó bounds stored in LIMITS. The two calculations start from the same input radii.

## Tests

The optional test driver manufactures a rational map by conjugating a known two-action twist with a nonlinear momentum shear. It checks both signs of rotation and all four entries against the analytic answer. A second map has zero twist despite nonzero nonlinear coefficients. The file tests run a separate process in a temporary directory containing just the verifier and four input files. They change comparison data, corrupt a cubic coefficient while updating the matching hash, and delete a monomial. All three corrupted runs must exit with code 1. The original files are untouched.

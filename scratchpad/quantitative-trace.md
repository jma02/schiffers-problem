# One soft wave identifies every planar obstacle with kR < 0.92

**Theorem (computer-assisted).** Let \(D\subset\mathbb R^2\) be a bounded
sound-soft obstacle with \(C^2\) boundary and connected exterior. Suppose
\(\overline D\subset B_R\) and \(kR<23/25=0.92\). For every prescribed
incident direction, its single complex far-field pattern determines \(D\)
among **all** sound-soft obstacles in this class. The rival has no size,
position, component-count or shape restriction.

This improves the [exact threshold 0.08](soft-small-2d.md) and the
[exploratory threshold 0.37](quantitative-m2.md). It does not settle the
general one-wave problem. No novelty claim is made.

The improvement comes from minimizing the interior Helmholtz energy at
fixed outer trace, then completing a square in the forcing term. This
retains information discarded by the earlier global coercivity and triangle
bounds. There are no Robin roots to compute.

**Reproduction:**

```sh
python3 -I scratchpad/quantitative_m2_cert.py
.venv/bin/python -I scratchpad/quantitative_m2_cert_check.py
```

The first command is the proof certificate: exact rational intervals,
standard library only, under one second. The second uses the repository's
NumPy/SciPy environment for independent diagnostics and negative controls.
Its floating-point calculations are not part of the proof.

## 1. Minimize the interior energy at fixed trace

Take a concentric enclosing circle of radius \(R_1\), with
\(0<x=kR_1\le1\). Write \(H_n=H_n^{(1)}\), and let \(U_n\) be the Fourier
coefficients of the total field on that circle. If the incidence angle is
\(\alpha\), its incident coefficients are \(a_nJ_n(x)\), where
\(a_n=i^ne^{-in\alpha}\) and \(|a_n|=1\).

Extend the total field by zero through \(D\), giving
\(U\in H^1(B_{R_1})\). Its regular Helmholtz extension from the outer
trace is
\[
 v(r,\theta)=\sum_{n\in\mathbb Z}
 U_n\frac{J_n(kr)}{J_n(x)}e^{in\theta}.
\]
The denominators do not vanish: the alternating Bessel series gives
\[
 J_n(x)\ge\frac{(x/2)^n}{n!}
 \left(1-\frac{x^2}{4(n+1)}\right)>0\qquad(n\ge0,\ 0<x\le1).
\]
In particular \(x<j_{0,1}\), so the Dirichlet Helmholtz energy on the disk
is positive. For \(w=U-v\in H^1_0(B_{R_1})\), the energy cross term
vanishes by the weak equation for \(v\). Consequently
\[
 \int_{B_{R_1}}(|\nabla U|^2-k^2|U|^2)
 \ge 2\pi\sum_{n\in\mathbb Z}
 x\frac{J_n'(x)}{J_n(x)}|U_n|^2. \tag{1}
\]
This remains valid for a disconnected obstacle. Only its zero Dirichlet
trace and its containment in the disk enter (1).

## 2. The trace lies in an explicit Hilbert-space ball

The outgoing Dirichlet-to-Neumann multiplier is
\(\Lambda_n=kH_n'(x)/H_n(x)\). On the outer circle,
\(\partial_rU=\Lambda U+g\), with the Wronskian giving
\[
 f_n:=R_1g_n=-\frac{2ia_n}{\pi H_n(x)}.
\]
Put
\[
 h_n=-x\Re\frac{H_n'(x)}{H_n(x)},\qquad
 t_n=\frac2{\pi|H_n(x)|^2},\qquad
 b_n=h_n+\lambda t_n+x\frac{J_n'(x)}{J_n(x)},\quad\lambda\ge0.
\]
Green's identity, followed by \(\Re-\lambda\Im\) and (1), yields
\[
 \sum_n2\pi b_n|U_n|^2
 \le\Re\sum_n2\pi\overline{U_n}(1+i\lambda)f_n. \tag{2}
\]
The Wronskian also simplifies the weights:
\[
 b_n=\frac2{\pi|H_n(x)|^2}
       \left(\lambda-\frac{Y_n(x)}{J_n(x)}\right),\qquad
 q_n:=\frac{J_n(x)}{\lambda J_n(x)-Y_n(x)}
     =\frac2{\pi|H_n(x)|^2b_n}. \tag{3}
\]
Assume \(b_n>0\) for every mode. For our parameter choice, §4 verifies
this for the finite initial segment and proves it for the entire tail.
Completing the square in (2), with
\[
 z_n=\frac{(1+i\lambda)f_n}{2b_n}
     =\frac{a_n(\lambda-i)}{\pi H_n(x)b_n},
\]
gives
\[
 \sum_n2\pi b_n|U_n-z_n|^2
 \le (1+\lambda^2)\sum_n q_n. \tag{4}
\]
There is also an exact cancellation in the center:
\[
 \Re\frac{z_n}{a_n}=\frac{J_n(x)}2,\qquad
 |z_n-a_nJ_n(x)|=|z_n|. \tag{5}
\]
Indeed \(z_n/a_n=J_n/2-iJ_n(\lambda Y_n+J_n)/(2(\lambda J_n-Y_n))\).

All sums are well-defined. The trace is in \(H^{1/2}\), while
\(b_n=O(1+|n|)\); the center has finite weighted norm by the tail bounds
below. Thus (4) is an ordinary completion of squares in a weighted
\(\ell^2\) space, or follows from finite sums and a limit.

## 3. A uniform bound outside a larger circle

For \(P>x\), set \(M_n=|H_n(P)|\) and
\[
 T_j=\sum_{n\in\mathbb Z}q_nM_n^j
     =q_0M_0^j+2\sum_{n\ge1}q_nM_n^j,\qquad j=0,1,2.
\]
The scattered field is
\[
 u^s(r,\theta)=\sum_n
 \frac{U_n-a_nJ_n(x)}{H_n(x)}H_n(kr)e^{in\theta}.
\]
Split the numerator at \(z_n\). Apply Cauchy--Schwarz with (4) to the
first part and (5) to the second. Nicholson's integral implies
\(|H_n(kr)|\le M_n\) for \(kr\ge P\). Therefore
\[
 \boxed{\displaystyle
 \sup_{kr\ge P}|u^s(r,\theta)|
 \le\mathcal B(x,\lambda,P):=
 \frac{\sqrt{1+\lambda^2}}2
 \left(\sqrt{T_0T_2}+T_1\right).} \tag{6}
\]
The bound depends only on the enclosing radius, frequency and chosen
parameters. It is uniform over reference obstacles and incident directions.

The special-function inputs here are the
[Wronskian](https://dlmf.nist.gov/10.5.E2),
[recurrences](https://dlmf.nist.gov/10.6.E1), and
[Nicholson integral](https://dlmf.nist.gov/10.9.E30).
The latter shows that \(|H_n(s)|\) decreases with \(s>0\) and increases
with integer order \(n\ge0\), since \(K_0\) is positive and decreasing.

## 4. An exact certificate at x = 23/25

Choose
\[
 x=\frac{23}{25},\qquad\lambda=\frac32,\qquad P=\frac{19}5,
 \qquad N=8.
\]
The certificate uses the existing rational Bessel enclosures in
`disk_exterior.hankel_box`. Their ascending series have explicit geometric
remainders; see [DLMF 10.8](https://dlmf.nist.gov/10.8).
Every arithmetic operation rounds outward onto a rational grid.
The imported enclosures of \(\pi\) and Euler's constant are verified
again using Machin's formula and the
[Euler--Maclaurin digamma remainder](https://dlmf.nist.gov/5.11.ii).
Printed decimal upper bounds are rounded upward using integer arithmetic.

**Positivity and tails.** For \(n\ge1\), the recurrence and order
monotonicity give
\[
 h_n=n-x\Re\frac{H_{n-1}(x)}{H_n(x)}\ge n-x.
\]
The alternating bounds on \(J_n,J_{n+1}\) give
\[
 x\frac{J_n'(x)}{J_n(x)}
 \ge n-\frac{2x^2}{4(n+1)-x^2}>0
 \qquad(0<x\le1,\ n\ge1).
\]
Hence \(b_n\ge n-x>0\) at our \(x<1\). The \(n=0\) weight is checked
by an exact positive lower bound for \(\lambda J_0(x)-Y_0(x)\).

For \(n\ge N\), define
\[
 a=\frac1{2N/x-1},\qquad
 r=\frac{2N/P+1}{2N/x-1},\qquad d=N+1-x.
\]
Both \(a,r<1\). The recurrence gives
\[
 \frac1{|H_{n+1}(x)|}\le\frac{a}{|H_n(x)|},\qquad
 \frac{|H_{n+1}(P)|}{|H_{n+1}(x)|}
 \le r\frac{|H_n(P)|}{|H_n(x)|}.
\]
The underlying bounds decrease as \(n\) increases. If
\(A\le|H_N(x)|^2\) and \(M\ge|H_N(P)|\), then the **entire** omitted
tail of each sum satisfies
\[
 \sum_{|n|>N}q_n|H_n(P)|^j
 \le\frac{4M^j}{\pi A d}\frac{r_j}{1-r_j},\qquad
 r_j=a^{2-j}r^j,\quad j=0,1,2. \tag{7}
\]
The finite \(T_2\) terms use squared-magnitude intervals directly,
without first rounding a square root. The certificate obtains the
following outward-rounded bounds:

| Quantity | Rational upper bound | Included tail, orders > 8 |
| --- | ---: | ---: |
| \(T_0\) | 1.341778 | \(<9\cdot10^{-16}\) |
| \(T_1\) | 0.553960 | \(<8\cdot10^{-14}\) |
| \(T_2\) | 0.228809 | \(<7\cdot10^{-12}\) |

Keeping the full rational precision, the computed bound is approximately
\(0.998777634488\); the exact assertion is
\[
                 \mathcal B<\frac{999}{1000}<1. \tag{8}
\]
Thus \(u\ne0\) on \(kr\ge19/5\), since the incident wave has modulus one.

**Spectral radius without a table of zeros.** The program also proves
\(P<j_{1,1}\). For \(y=t^2/4\), an alternating-series lower bound is
\[
 \frac{J_1(t)}{t/2}\ge F(y):=
 \sum_{m=0}^{7}\frac{(-1)^my^m}{m!(m+1)!}.
\]
All eight Bernstein coefficients of \(F\) on \([0,361/100]\) are
strictly positive, checked in exact arithmetic. Hence \(J_1(t)>0\)
for every \(0<t\le19/5\), proving the required first-zero inequality.

## 5. Why the bound identifies the obstacle

Choose \(R_1=(23/25)/k\) and \(\rho=(19/5)/k\). The hypothesis puts
\(\overline D\) strictly inside \(B_{R_1}\). If a soft rival \(D'\) has
the same far field and reaches radius at least \(\rho\), take a point
\(p\in\overline{D'}\) of maximal radius. The outward radial ray from
\(p\) lies in the common unbounded exterior. Rellich's lemma and
continuity at the rival's Dirichlet boundary force \(u(p)=0\), contradicting
(8). Thus both obstacles lie strictly inside \(B_\rho\).

If they differ, the [discrepancy construction](angular-obstruction.md)
provides a bounded nonempty open component \(\Omega\subset B_\rho\)
carrying the total field of one of the obstacles, with zero trace.
One may interchange the two obstacles here. Its real and imaginary parts
belong to \(H^1_0(\Omega)\), including at irregular seams, by truncation
at small nonzero values. They are independent: a real linear relation
would continue throughout that obstacle's connected exterior, contradicting
the oscillating plane wave plus a decaying scattered field at infinity.

They are therefore two independent Dirichlet eigenfunctions at \(k^2\).
Min--max and zero extension imply
\[
 \left(\frac{j_{1,1}}\rho\right)^2
 =\lambda_2(B_\rho)\le\lambda_2(\Omega)\le k^2.
\]
This contradicts \(k\rho=19/5<j_{1,1}\). Hence \(D'=D\).

## 6. Checks and remaining scope

The energy argument, completed square, infinite tails and rational-series
helpers were independently reviewed during this continuation. A separate
rational evaluation reproduced (8). The SciPy diagnostic also checks:

- The finite Bessel enclosures against independently evaluated functions.
- The trace weights computed from derivatives against (3).
- Exact centered-disk solutions, including the empty-obstacle limit that
  saturates (4), and their scattered fields at several exterior radii.
- Rejection of \(x=0.925\) with the same parameters (bound exceeds one),
  \(\lambda=0\) at \(x=0.92\) (nonpositive zeroth weight), and
  \(P=3.9\) (beyond the first \(J_1\) zero).

The constant 0.92 is sufficient, not optimal. This result is specific to
sound-soft rivals and requires the stated size bound on the reference.
It does not resolve the large-radius uniform-bound question in experiment 50.

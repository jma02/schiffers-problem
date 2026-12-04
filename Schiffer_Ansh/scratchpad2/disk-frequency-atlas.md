# A common disk neighborhood for every \(0<kR\le K<j_{1,2}\)

Let \(j_{1,2}\) denote the second positive zero of \(J_1\), between \(7.01558\) and \(7.01559\). **For each \(K<j_{1,2}\) there is \(\delta(K)>0\) such that every filled \(C^2\) Jordan obstacle within Hausdorff distance \(\delta(K)R\) of a filled disk of radius \(R\) has unrestricted sound-soft one-wave uniqueness at every \(0<kR\le K\), for every prescribed incident direction.** The neighborhood allows arbitrarily long folded walls and obstacles with arbitrarily small material area. A rival can be disconnected and need satisfy no disk-closeness condition. For example \(K=7.01558\) works, including that endpoint. No uniform neighborhood up to the exact Bessel zero is asserted by this certificate.

## Experiment 1. Count the disk eigenvalues at the relevant endpoints

Scale \(R=1\). Let \(N(b)\) count disk Dirichlet eigenvalues strictly below \(b^2\), with multiplicity. At each endpoint used in the table no integer-order \(J_n(b)\) vanishes. Write \(N_n(b)=\#\{j:j_{n,j}<b\}\). Consecutive orders strictly interlace, so \(N_n-N_{n+1}\) is zero or one. Since \(J_n>0\) near zero and its positive zeros are simple, this difference is one exactly when \(J_n(b)\) and \(J_{n+1}(b)\) have opposite signs. For \(n>b\) the angular energy on the unit disk gives \(N_n=0\). Thus finitely many signs, evaluated by Arb, give the exact count \(N=N_0+2\sum_{n\ge1}N_n\). This method avoids any floating-point ordering of Bessel zeros. [Bessel zero interlacing](https://dlmf.nist.gov/10.21.i)

| \(b\) | \(N(b)\) | Angular orders with negative \(J_n(b)\) |
|---:|---:|---|
| 3 | 1 | 0 |
| 5.13 | 3 | 0, 1 |
| 5.51 | 5 | 0, 1, 2 |
| 6.35 | 6 | 1, 2 |
| 7.01558 | 8 | 1, 2, 3 |
| 7.01559 | 10 | 2, 3 |
| 7.02 | 10 | 2, 3 |

At the two endpoints surrounding the eigenvalue jump the order-one counts are one and two. The total jump is two and the angular-order-one multiplicity is two. Hence the ninth and tenth disk eigenvalues are exactly \(j_{1,2}^2\). The strictly buried rival condition from \(2m\) alternating measured signs requires \(\lambda_{m+2}(D)<k^2\), or equivalently at least \(m+2\) eigenvalues strictly below \(k^2\). The second necessary condition is \(|D|>(m+1)\pi j_{0,1}^2/k^2\). [Conormal sign theorem](winding-test.md)

**What worked.** Resolving the angular multiplicities preserves the full gap before \(j_{1,2}\). A circumscribed square alone puts its ninth eigenvalue at \(17\pi^2/4\), below the upper portion of this interval.

## Experiment 2. Certify alternating pressure signs on whole frequency intervals

For the unit disk the normal derivative is a nonzero constant times
\[
 S(k,\theta)=\sum_{n\ge0}c_n(k)\cos n\theta,\qquad
 c_n(k)=e_n i^n/H_n^{(1)}(k),\quad e_0=1,\quad e_n=2\ (n>0).
\]
Take \(\theta=0\) along the incident direction. If a fixed scalar projection alternates at \(m+1\) ordered points of \([0,\pi]\), reflection of the interior \(m-1\) samples supplies \(2m\) cyclic alternating signs. Rotation treats every incidence. Phases and sample points may differ between frequency boxes.

| Certified closed frequency interval | Half-circle changes \(m\) | Full cyclic signs | Verified boxes |
|---|---:|---:|---:|
| \([3,5.13]\) | 2 | 4 | 12 |
| \([5.13,5.51]\) | 4 | 8 | 6 |
| \([5.51,6.35]\) | 5 | 10 | 26 |
| \([6.35,7.02]\) | 7 | 14 | 28 |

The [verifier](disk_frequency_atlas_check.py) requires python-flint and NumPy. Run it without arguments for all proofs. Its optional scan uses a \(0.02\) frequency grid and provides diagnostic values only. To pick witnesses it searches finite grids of 180 projections and 361 angles using floating point. Reproducibility of the proof uses only the subsequent 128-bit ball evaluations of the selected rational multiples of \(\pi\); every sign is checked separately on the entire closed box.

For a box \([a,b]\) with midpoint \(x\) and radius \(h\), let \(H_n=H_n^{(1)}\) and take \(n<36\). With \(L_n=1+n/a\) for \(n\ge1\) and \(L_0=|H_1(a)|/|H_0(b)|\), the recurrence and Nicholson's integral give \(|H'_n/H_n|\le L_n\) throughout. Bessel's equation implies
\[
 |c_n''|\le\frac{e_n}{|H_n(b)|}
       \left(2L_n^2+\frac{L_n}{a}+1+\frac{n^2}{a^2}\right).
\]
For any full-series sample, evaluate its truncated projected value and its first derivative at \(x\). Subtract \(h\) times the absolute projected slope and \(h^2/2\) times the sum of the displayed bounds from the absolute center value. Finally subtract the uniform absolute tail. For \(N=36\) the right endpoint satisfies \(Y_N(b)<Y_{N-1}(b)<0\). The recurrence gives \(|Y_{N+j}(b)|\ge |Y_N(b)|(2N/b-1)^j\). The Hankel modulus decreases in its argument by Nicholson's integral, so the sum of this inverse geometric majorant, with the factor 2, bounds all frequencies in the box. Positive remainders certify the signs; unresolved boxes are bisected. [Hankel recurrences](https://dlmf.nist.gov/10.6) · [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

For \(k\le3\) the independence of the two real native quadratures in a buried shell and the simplicity of its ground state require \(\lambda_3(D)<k^2\) even without sign information. This contradicts the strict third-eigenvalue margin of the reference disk in this range. Together the two tables give the needed strict reference margin throughout any compact positive band below \(j_{1,2}\). The disk's exterior nonzero set is connected at every positive frequency and direction. The [folded-wall stability theorem](hausdorff-one-wave-near-disk.md) transfers exterior containment and the ordered pressure signs to a common filled-set neighborhood by a finite cover of frequency and incidence. Its spectral step also applies without a sign witness on the small-\(k\) range by the preceding two-quadrature test. To cover the endpoint \(k\downarrow0\) uniformly, first take the Hausdorff neighborhood small enough that every host lies in the disk of radius 2. Monotonicity of logarithmic capacity gives \(k\,\mathrm{cap}_{\log}(D)\le1/128\) whenever \(k\le1/256\), which implies unrestricted uniqueness there. Compactness now applies to the remainder. [Capacity criterion](../scratchpad/soft-planar-capacity-projection.md) · [Exterior connectedness for the disk](folded-wall-audit.md)

**What worked.** Center derivatives retain cancellation in the projected pressure and seldom require narrow boxes. The barriers, signs and comparison eigenvalue are uniform over incident directions after rotation. **What failed.** The first-order scan does not settle endpoint comparisons or prove that a projection with more changes is impossible. The next experiment addresses the latter issue at one frequency.

## Experiment 3. A rigorous failure of every scalar-projection count at \(k=7.02\)

At this rational frequency \(S\) is nowhere zero and its phase decreases strictly along \(0<\theta<\pi\), with total drop between \(6\pi\) and \(7\pi\). The verified drop divided by \(\pi\) is \(6.7827705719\) with error below \(3.5\cdot10^{-11}\).

To verify monotonicity write \(S_\theta=-\sin\theta\,B\), with
\[
 B=\sum_{n\ge1}n c_n\sum_{j=0}^{n-1}\cos((n-1-2j)\theta),\qquad
 W=\Im(\overline S B).
\]
The program multiplies the truncated cosine polynomials, collecting exact-frequency contributions by the product-to-sum identity. Put \(t=(2N/k-1)^{-1}\), \(T=2/[|Y_N(k)|(1-t)]\). The omitted \(B\) tail is bounded by \(T_B=(2/|Y_N(k)|)\sum_{j\ge0}(N+j)^2t^j\). Thus the error in \(W\) is at most \(T_B\sum|c_n|+T\sum|b_n|+TT_B\), where the last two sums use finite cosine coefficients of \(S\) and \(B\). On each angular interval the midpoint and its first three derivatives enclose \(W\), using \(\sum n^4|w_n|\) as a uniform bound on the fourth derivative of its finite cosine sum. Eleven closed angular boxes suffice for \(W>0\), including both polar endpoints. This gives \(S\ne0\) and \(\partial_\theta\arg S=-\sin\theta\,W/|S|^2<0\) on the open half-circle.

To verify the accumulated angle without crossing a branch cut, subdivide until \(h\sum n|c_n|+T<|S_{\rm trunc}(\theta_{\rm mid})|/2\) on each interval of half-width \(h\). The entire arc of values stays inside that disk, hence subtends strictly less than \(\pi\). Sum the principal arguments of endpoint ratios, enclosing the tail at both endpoints. This took 1,254 closed boxes.

It follows that a projective line intersects the lifted half-circle phase at most seven times. Interior intersections produce two simple zeros on the full circle. An intersection at either polar endpoint produces one zero of order two since \(W\) stays positive there. Therefore **every** real scalar projection supplies at most fourteen conormal rays in the multiplicity-counting test. This requires only eight nodal domains. At \(k=7.02\) the disk has ten eigenvalues strictly below \(k^2\), and \(8j_{0,1}^2<8(2.405)^2<k^2\), as \(J_0(2.405)<0\). Both necessary inequalities for a buried rival can hold. The obstruction concerns the strength of these tests alone.

**What worked.** The derivative determinant and a branch-safe phase integral certify the maximum over all projections, including those tangent at an axis. **What failed.** Selecting a finer scalar phase or finer angular sample grid cannot improve the fourteen-ray bound at this frequency. A stronger exclusion here needs information beyond the existing one-projection spectral and area comparisons.

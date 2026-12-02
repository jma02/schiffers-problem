# A rectangle with only two low modes identifies every planar obstacle with kR at most 1.36

Let the true compact sound-soft obstacle have connected exterior and an admissible wall as in the short paper. Suppose it fits inside a closed disk of radius \(R\), and let \(kR\le34/25\). The complete complex far field of one prescribed traveling plane identifies it among all admissible obstacles, including disconnected rivals of unrestricted size. This improves the earlier sufficient radius \(1/k\). [Shifted disk estimate](161-shifted-enclosure.md)

In units \(k=1\), move the center of the true enclosing disk to the origin and take the first coordinate in the incident direction. The proof certifies that the native total pressure has modulus greater than \(1/1024\) throughout the complement of the open rectangle

\[
 Q=(-19/8,67/8)\mathbin{\times}(-25/8,25/8).
\]

For a reference touching its enclosing circle the same proof gives the non-strict lower bound \(1/1024\) by a limit. Both bounds keep the whole exterior of the rectangle in the nonzero chamber accessible from infinity. All bounded chambers and all rivals therefore lie in \(Q\). Equivalently one can exclude a protruding rival directly at its extremal support point on the offending coordinate axis.

The side lengths of \(Q\) are \(L=43/4\), \(H=25/4\). For Dirichlet modes with vertical index at least two the eigenvalue is at least \(\pi^2(L^{-2}+4H^{-2})\). For vertical index one and horizontal index at least three it is at least \(\pi^2(9L^{-2}+H^{-2})\). Both exceed \(1.0213\). A bounded chamber would have three eigenvalues at most one, counting its ground state and the two independent real pressure phases. Zero extension and the min-max principle would then give a third rectangle eigenvalue at most one. Hence there is no bounded chamber and the exact list is a singleton. [Chamber theorem and spectral bound](../../finite_list_short.tex)

## Excluding zero total pressure by its measured phase

A separate interval check using a shifted disk reaches \(kR=1.175\). Replacing that disk by the rectangle above uses the third eigenvalue and gives the bound in this note. [Shifted-disk check](163-shifted-phase.py)

Write \(a=34/25\), \(H_n=J_n+iY_n\), \(w_0=1\), \(w_n=2\) for \(n\ge1\), and let \(r,\theta\) denote polar radius and angle relative to incidence. For each multiplier \(\lambda\ge0\) giving positive weights, put \(q_n=J_n(a)/(\lambda J_n(a)-Y_n(a))\). The trace variational inequality places the scattered pressure at each physical point in the complex disk with center and radius

\[
 C=-\frac{\lambda+i}{2}\sum_{n\ge0}w_nq_n i^n H_n(r)\cos(n\theta),\qquad
 V=\frac{\sqrt{1+\lambda^2}}2
 \sqrt{\left(\sum_{n\ge0}w_nq_n\right)
             \left(\sum_{n\ge0}w_nq_n|H_n(r)|^2\right)}.
\]

Since the incident field is prescribed, each multiplier gives the lower bound \( |U|\ge|e^{ir\cos\theta}+C|-V\). It retains the angular *and* the relative phase of the measured pressure. The maximum of the bounds is valid even when the best multiplier varies with position. All expressions above are invariant under \(\theta\mapsto-\theta\) regardless of the obstacle's symmetry. The proof of the trace disk requires \(a<j_{0,1}\) for energy minimization and positivity of its mode weights. [Trace variational inequality](../quantitative-trace.md) · [Complex center formula](161-shifted-enclosure.md)

For the order tails the old elementary estimate extends to \(0<a\le3/2\). The alternating series gives
\[
 \frac{aJ_{n+1}(a)}{J_n(a)}
   \le \frac{a^2}{2(n+1)\left(1-a^2/(4(n+1))\right)}<1
          \qquad (n\ge1).
\]
Thus \(aJ_n'/J_n=n-aJ_{n+1}/J_n>0\). The recurrence \(aH_n'/H_n=aH_{n-1}/H_n-n\) and Nicholson's order monotonicity imply
\[
 b_n=aJ_n'/J_n-a\Re(H_n'/H_n)+2\lambda/(\pi|H_n|^2)\ge n-a,
 \qquad q_n=\frac{2}{\pi b_n|H_n(a)|^2}.
\]
In particular the geometric tails used above order eight apply here for every admitted multiplier. For clarity, put \(M=|H_8(2)|\), \(A=|H_8(a)|^2\), \(s=(16/a-1)^{-1}\), \(h=(16/2+1)s\), and \(b_j=s^{2-j}h^j\). The recurrence, order monotonicity and radial monotonicity give for every \(r\ge2\)
\[
   \sum_{n>8}2q_n |H_n(r)|^j
      \le \frac{4 M^j}{\pi(9-a)A}\frac{b_j}{1-b_j},
      \qquad j=0,1,2.
\]
Indeed \(1/|H_{n+1}(a)|\le s/|H_n(a)|\) and the ratio \( |H_{n+1}(2)/H_{n+1}(a)|\) is at most \(h|H_n(2)/H_n(a)|\); both one-step bounds decrease beyond \(n=8\). [Nicholson integral](https://dlmf.nist.gov/10.9.E30)

## Continuous interval verification

The inner disk \(r<2\) is entirely inside \(Q\). For \(r\ge9\), replacing all Hankel moduli by their values at nine in the first nine terms, and using the same tails, gives \( |w|<0.995\). On \(2\le r\le9\) a polar cell is discarded when it lies strictly inside the rectangle or when one multiplier proves a lower bound exceeding \(1/1024\) throughout it. The code uses the finite set \(\{3/4,1,3/2,2,5/2,3,4,6,10\}\) and admits only multipliers with certified positive denominators for all initial orders.

At each radial midpoint the code encloses the Bessel functions by their power series. On a cell with lower radius \(l\) and half-width \(\delta\), each complex Hankel value moves by at most \(\delta|H_{n+1}(l)|\). This follows from \(2H_n'=H_{n-1}-H_{n+1}\) (and \(H_0'=-H_1\)) and both Nicholson monotonicities. The absolute square needed for the trace radius is bounded directly at \(l\). The plane and cosine factors are enclosed with Taylor remainders and the Lipschitz bounds for sine and cosine. Rational intervals are used for the fixed constants and tails. The grid calculation uses IEEE binary64 interval arithmetic with a one-ulp outward step after each basic operation, and elementary series remainders. Membership and subdivision are decisions on whole boxes. The demonstration for a true obstacle meeting its enclosing circle follows by applying the same estimates to strict homothetic contractions and letting the factor tend to one, using continuity of the physical field in positive frequency after rescaling.

From the repository root run

```sh
uv run --offline --python 3.11 --with numpy python -IB scratchpad/unconditional-round/164-rectangle.py
```

The result applies to an arbitrary fixed incident direction after a rotation and to an arbitrary center after multiplication by the known constant phase. The argument gives a sufficient radius. It leaves open the optimal radius and the unrestricted uniqueness problem. [Verifier](164-rectangle.py)

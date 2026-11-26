# One soft plane wave identifies the 2D sound-soft disk for every ka < j_{1,1}

**Theorem.** Let \(D=\{|x|<a\}\subset\mathbb R^2\) be a sound-soft disk and
fix \(k>0\) with
\[
                    0<ka<j_{1,1}=3.831705\ldots
\]
Then for **every** incident direction \(d\), the far field of the single
plane wave \(e^{ikx\cdot d}\) scattered by \(D\) determines \(D\) among
**all** admissible sound-soft obstacles (the class \(\mathcal O\) of the
problem statement: bounded open sets with \(C^2\) boundary and connected
exterior). The rival may have any size, position, number of components
or shape. Nothing is assumed about it.

This is a computer-assisted proof. The interval certificate covers
\(2^{-7}\le ka\le3.875\). An analytic lemma covers \(0<ka\le0.01\). The
computer part takes **about 15 s on 8 cores**.

Compare: [soft-small-2d.md](soft-small-2d.md) handles arbitrary small
references (\(kR\le0.08\)). [finite-waves.md](finite-waves.md) and
Colton–Sleeman need *both* obstacles inside a known ball. The
floating-point scan in [neumann-arcs.md §4](neumann-arcs.md) predicted
this result for \(ka<2.405\). See the remark on its "vortices" below.

## Notation

Scale to \(k=1\) and write \(z=ka\). Put \(D\) at the origin and take
\(d=(1,0)\); the disk is rotation invariant, so this loses nothing.
\(H_n=H_n^{(1)}\), \(\varepsilon_0=1\), \(\varepsilon_n=2\). Then
\[
u(r,\theta)=e^{ir\cos\theta}-\sum_{n\ge0}\varepsilon_n i^n b_n H_n(r)\cos n\theta,
\qquad b_n=\frac{J_n(z)}{H_n(z)} .
\]
Nicholson's formula
\(|H_\nu(x)|^2=\frac8{\pi^2}\int_0^\infty K_0(2x\sinh t)\cosh 2\nu t\,dt\)
gives:

> **(N)** \(|H_\nu(x)|\) is decreasing in \(x>0\) and increasing in \(\nu\ge0\).

Two consequences follow.

* For \(r\ge z\), \(|b_nH_n(r)|\le|J_n(z)|\le(z/2)^n/n!\). This uniform
  tail bound needs no truncation estimate.
* From the recurrence, \(|H_{n+1}(z)|\ge(2n/z-1)|H_n(z)|\).

The Wronskian gives \(b_n'(z)=-2i/(\pi zH_n(z)^2)\) and
\(\partial_ru(z,\theta)=-\frac{2i}{\pi z}\sum\varepsilon_ni^n\cos n\theta/H_n(z)\).

## Proof

**Step 1 (outward: no protrusion).** Let \(D'\in\mathcal O\) have the
same far field, with total field \(u'\). Let \(E\) be the unbounded
component of \(\mathbb R^2\setminus(\overline D\cup\overline{D'})\).
Rellich's lemma and unique continuation give \(u=u'\) on \(E\). Put
\(\Omega=\{|x|>z\}\).

*Claim:* if \(u\) has no zeros in \(\Omega\), then \(D'\subset D\).

Take \(p\in\Omega\cap\overline E\setminus E\). Then \(p\in\partial D'\),
because an interior point of \(D'\) has a neighbourhood that misses
\(E\). The field \(u'\) is continuous up to the \(C^2\) boundary and
vanishes there, so \(u(p)=\lim u'=0\), which is impossible. Hence
\(E\cap\Omega\) is relatively open and closed in the connected set
\(\Omega\). It is nonempty, so \(\Omega\subset E\). The open set \(D'\)
misses \(E\), so \(D'\subset\overline D\), and therefore
\(D'\subset\operatorname{int}\overline D=D\).

The certificate gives more than this: \(u\) has *no* exterior zeros.
Isolated zeros would also suffice, since \(\Omega\) minus a closed
discrete set is still connected. That route is not needed here.

**Step 2 (inward: multiplicity).** Now \(D'\subset D\), so
\(E=\Omega\) and \(u'=u\) on \(\Omega\). Put \(G=D\setminus\overline{D'}\).

* If \(G=\emptyset\), then \(\overline{D'}=\overline D\). For \(C^2\)
  domains this gives \(D'=\operatorname{int}\overline{D'}=D\).
* Otherwise \(u'\in C^1(\mathbb R^2\setminus D')\) by boundary regularity
  for \(C^2\) boundaries, and \(u'\) is smooth across \(\partial D\setminus\overline{D'}\).
  It vanishes on \(\partial D'\) by the boundary condition, and on
  \(\partial D\) because there \(u'=\lim u=0\). So \(w_1=\Re u'\) and
  \(w_2=\Im u'\) are Lipschitz on \(\overline G\), smooth in \(G\) and zero
  on \(\partial G\).

  The truncations \(\operatorname{sign}w\,(|w|-\epsilon)_+\) have compact
  support in \(G\), so \(w_j\in H^1_0(G)\). Each satisfies
  \(\int\nabla w_j\cdot\nabla\varphi=\int w_j\varphi\) for all
  \(\varphi\in H^1_0(G)\). Hence every \(f=\alpha w_1+\beta w_2\) has
  Rayleigh quotient exactly \(1=k^2\).

  The two are independent. If \(\alpha w_1+\beta w_2\equiv0\) on \(G\),
  then \(\Re((\alpha-i\beta)u')\) vanishes on the connected set
  \(\mathbb R^2\setminus\overline{D'}\), by real analyticity. Far out it
  equals \(\alpha\cos x_1+\beta\sin x_1+O(r^{-1/2})\), a contradiction.

  By min–max, \(\lambda_2(G)\le1\). Since
  \(H^1_0(G)\subset H^1_0(D)\), \(\lambda_2(D)=(j_{1,1}/z)^2\le\lambda_2(G)\le1\).
  So \(z\ge j_{1,1}\). (\(G\) may be disconnected or irregular; nothing
  above uses its regularity.)

Faber–Krahn alone would give only \(z<j_{0,1}\). Using **two** real
eigenfunctions is what reaches \(j_{1,1}\).

**Mixed rivals.** A rival that is neither inside nor outside \(D\)
protrudes, so Step 1 excludes it. Steps 1 and 2 together give
\(D'=D\) whenever \(z<j_{1,1}\) **and** \(u\ne0\) on \(\Omega\). The
second condition is proved below for all \(0<z\le3.875\).

## Lemma (small z, analytic): \(u\ne0\) on \(r>z\) for \(0<z\le0.01\)

Put \(\ell(x)=\ln(2/x)-\gamma\) and \(a=\frac2\pi\ell(z)\ge3.006\). From
the series, for \(0<x\le0.02\):

* \(Y_0(x)=-\frac2\pi\ell(x)+e(x)\) with
  \(0\le e(x)\le\frac{x^2}{2\pi}(\ell(x)+1)\le4\cdot10^{-4}\);
* \(|Y_1(x)+\frac2{\pi x}|\le\frac x\pi(\ln\frac2x+0.1)\);
* \(1-x^2/4\le J_0\le1\), \(0\le J_1\le x/2\), and \(|J_n|\le(x/2)^n/n!\).

*(A) Region \(r\ge2z\).* Use (N) and \(|J_n(z)|\le(z/2)^n/n!\):
\[
|u^s|\le\frac{|H_0(2z)|}{|H_0(z)|}+2(e^{z/2}-1)
\le\sqrt{\frac{1+(A-\Delta)^2}{A^2}}+1.01z,
\]
where \(A=a-4\cdot10^{-4}\) and \(\Delta=\frac2\pi\ln2-8\cdot10^{-4}=0.4405\).

Since \(A\ge(1+\Delta^2)/\Delta=2.71\), the square root is at most
\(1-\Delta/(2A)\). Also \(A\le\frac2\pi\ln\frac2z\). So \(|u^s|<1\) as
soon as \(z\ln(2/z)<0.3425\). This holds for \(z\le0.01\), where the
left side is at most \(0.053\) and increasing in \(z\).

*(B) Region \(z<r<2z\).* Write
\(u=\sum\varepsilon_ni^ng_n(r)\cos n\theta\) with \(g_n(z)=0\), and
\(g_0=iC_0(r)/H_0(z)\). Here
\(C_0=J_0(r)Y_0(z)-J_0(z)Y_0(r)\) is **real**.

* The bounds above give \(-C_0'(\rho)\ge\frac{1}{\pi z}-0.061\ge\frac{0.98}{\pi z}\)
  on \([z,2z]\). Hence \(|g_0(r)|\ge0.98(r-z)/(\pi z(1+a))\).
* For \(n\ge1\), \(|g_n'|\le|J_n'|+|J_n(z)|(1+n/z)\) by (N). This gives
  \(\sum_{n\ge1}2|g_n(r)|\le3.1(r-z)\).

So \(|u|>0\) as soon as \(z(\pi+2\ell(z))<0.98/3.1\). The left side is
at most \(0.126\) for \(z\le0.01\). \(\square\)

## Certificate (`soft_disk_cert.py`): \(u\ne0\) on \(r>z\), \(2^{-7}\le z\le3.875\)

**Variables.** The certificate works in \((z,s,\theta)\) with
\(s=r-z\ge0\) and \(\theta\in[0,\pi]\) (\(u\) is even in \(\theta\)). Let
\(U(s,\theta,z)=u(z+s,\theta;z)\). It vanishes identically at \(s=0\), so
\(U_z\to0\) at the wall. Treating \(z\) as a box variable therefore costs
nothing near the wall.

The range is split into 95 dyadic \(z\)-bins: 8 per octave below
\(1/2\), 16 above. Each bin is subdivided adaptively in all three
variables.

1. **Far field.** For \(r\ge R_0\), (N) gives
   \(|u^s|\le\sum_{n\le20}\varepsilon_n\sup_z|b_n||H_n(R_0)|+4(z/2)^{21}/21!\).
   \(R_0\ge z\) is chosen per bin so that this bound is \(<0.9\).
2. **Wall boxes** (\(s\in[0,2h_s]\)). Since \(U(s)=\int_0^sU_s\), it is
   enough that a disk around \(u_r(c)\) of radius
   \(M_{ss}h_s+M_{s\theta}h_\theta+M_{sz}h_z\) misses 0. The disk is
   convex, so it contains every average of \(U_s\).
3. **Other boxes.** A second-order Taylor bound around the centre:
   \(|U(c)|>\sum_i|\partial_iU(c)|h_i+\frac12\sum_{ij}M_{ij}h_ih_j\).
4. **Centre values** \(U,U_s,U_\theta,U_z\) use orders \(n\le20\), plus
   tails from \(|b_nH_n^{(j)}(r)|\le|J_n(z)|\cdot\)poly\((n,1/z)\) and
   \(|H_{n+1}(z)|\ge(2N/z-1)|H_n(z)|\).
5. **Second-derivative bounds** \(M_{ij}\) on a box come from the Bessel
   ODE and recurrence. They use \(|H_n(r)|\le|H_n(r_{\min})|\) by (N),
   and the bounds \(\sup|b_n|\), \(|b_n'|\) and \(|b_n''|\) from
   \(|H_n(z_{\max})|\) and \(|H_n(z_{\min})|\).

**Arithmetic** (`soft_disk_cert_ia.py`). The certificate uses vectorised
float intervals with `nextafter` outward rounding after every correctly
rounded IEEE operation.

* \(\sin,\cos,\log\) come from interval Taylor/atanh series with
  explicit remainders after interval range reduction. No libm
  transcendental is used except `pow`, and only inside bounds that carry
  a \(\ge10^{-12}\) relative safety factor.
* For \(x<12\), \(J_n\) (all orders, at the wall radius) and
  \(Y_0,Y_1\) come from the ascending series with geometric remainders.
* For \(x\ge12\), \(J_{0,1},Y_{0,1}\) come from the Hankel expansion. Its
  remainder is bounded by the first neglected term (DLMF 10.17(iii)),
  doubled for safety.
* Higher orders use forward recurrence.

**Results** (default run):

| \(z\)-range | far radius \(R_0\) | boxes | min lower bound for \(\lvert u_r\rvert\) on wall boxes |
| --- | ---: | ---: | ---: |
| \([0.0078,0.0107]\) | \(0.016\)–\(0.020\) | 256 per bin | \(19\)–\(23\) |
| \([0.5,0.53]\) | 1.38 | 1 403 | 0.587 |
| \([1.0,1.06]\) | 4.23 | 4 239 | 0.255 |
| \([1.875,1.94]\) | 10.78 | 10 322 | 0.105 |
| \([2.5,2.625]\) | 17.71 | 29 948 | 0.0627 |
| \([3.25,3.375]\) | 29.31 | 52 386 | 0.0393 |
| \([3.75,3.875]\) | 31.43 | 84 074 | **0.0299** |
| **all 95 bins** | \(\le31.43\) | **835 637** | 0.0299 |

* Every far-field bound is \(\le0.900\).
* Run time is 15 s on 8 cores (42 s while another job was running).
* All margins are strictly positive; the smallest value-test margin is
  \(3\cdot10^{-9}\). These are box-level margins, not a measure of the
  field: \(\min|u|/\min(r-z,1)\approx0.028\) at \(z=3.84\) in floating point.

**Optional extension past \(j_{1,1}\)** (outward containment only):
`python3 -I scratchpad/soft_disk_cert.py 8 3.875 6`.
It certifies \(u\ne0\) on \(r>z\) for all \(3.875\le z\le6\): 9 bins,
\(5.14\cdot10^6\) boxes, 119 s on 8 cores, \(R_0\le92.7\), min \(|u_r|\) on
wall boxes \(\ge0.0115\). By Step 1, **every soft rival lies inside
\(D\) for all \(0<ka\le6\)**. Only the inward Step 2 stops at \(j_{1,1}\).

**Checks** (`soft_disk_cert_check.py`, about 3 s, SciPy, not part of the
proof):

1. Interval \(J_n,Y_n\) (\(n\le20\), \(0.003\le x\le80\)), \(\sin\), \(\cos\)
   and \(\log\) contain the SciPy/NumPy values.
2. The centre enclosures of \(u,u_r,u_\theta,U_z\) on 400 random boxes
   contain the SciPy values to \(10^{-11}\). Here \(b_n'\) comes from the
   quotient rule, not the Wronskian.
3. Finite-difference second derivatives are at most \(0.995\,M_{ij}\).
   The bound is nearly tight: at \(\theta\approx0\) the plane-wave term
   alone gives \(|u_{rr}|\approx1\).
4. Sampled \(|u^s|\) on \(r\ge R_0\) is at most \(0.998\times\) the far
   bound. The triangle inequality is tight in the forward direction.
5. **Negative control:** forced onto 2000 wall-touching boxes (where
   \(U=0\)), the value test passes on none.
6. The lemma's inequalities hold on \([10^{-8},0.01]\). The true
   \(\sup_{r\ge2z}\) bound there is \(\le0.963\).

## What worked and what failed

**Worked:**

* **No exterior zeros at all.** For every \(0<z\le3.875\) the soft-disk
  field has no exterior zeros, so the nodal-arc criterion reduces to an
  exclusion certificate. No zero enclosure or Krawczyk step is needed.
* **The variables \((s,\theta,z)\) with \(s=r-z\).** The wall is fixed and
  \(U_z\) vanishes there. With \(r\) as a variable instead, \(z\)-bins
  would have to be about \(10^{-4}\) wide near the wall.
* **Nicholson monotonicity** turns all box suprema and all tails into
  one-point evaluations.
* **Float intervals with self-made transcendentals** are fast enough:
  \(8\cdot10^5\) boxes in seconds.

**What failed / caveats:**

* **The "vortices near \(r\approx20z\)" are artifacts.** The scan in
  [neumann-arcs.md](neumann-arcs.md) reported them at \(ka=2.3,2.4\) at
  the edge of its grid. They are not real. The certified far bound
  already gives \(|u^s|<0.9\) for \(r\ge10.8\) at \(z\le1.94\), and
  \(r\ge17.7\) at \(z\le2.625\). A fresh float scan finds
  \(\min|u|\) on \(r-z\ge1\) to be \(0.064\) at \(z=2.4\), attained at
  \(r-z=1\).
* **The global-phase route fails** beyond \(z\approx1.5\)
  ([neumann-arcs.md](neumann-arcs.md)), and \(|u^s|<1\) fails near the
  wall. Neither is used.
* **Small margins near \(j_{1,1}\).** \(\min_\theta|\partial_ru(z,\theta)|\)
  falls from 0.27 at \(z=1\) to 0.030 at \(z=3.8\), near
  \(\theta\approx0.23\). The certificate cost grows with
  \(R_0\sim\)(forward amplitude)\(^2\).
* **The barrier at \(j_{1,1}\) is the inward step, not the numerics.**
  For \(z\ge j_{1,1}\), Step 2 gives no contradiction. A rival strictly
  inside the disk would need a subdomain \(G\subset D\) with a double
  eigenvalue at 1 carried by \(\Re u',\Im u'\). Excluding that needs a
  new idea, for example the structure of \(u'\) as plane wave plus
  outgoing field.
* **Trusted ingredients.** The proof relies on Nicholson's formula, the
  Hankel-remainder theorem (DLMF 10.17(iii)) and IEEE-754
  round-to-nearest. libm `pow` is used only under explicit safety
  factors.
* Only sound-soft rivals are covered. The hard disk is
  [disk-equator.md](disk-equator.md) / [neumann-arcs.md](neumann-arcs.md).

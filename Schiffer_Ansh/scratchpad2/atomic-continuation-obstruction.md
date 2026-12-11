# Atomic singularities of a continued joint-zero curve

Take the [circular continuation setup](hardy-natural-boundary.md) with
\(X(A)=f(e^A)\), \(Y(B)=f^\#(e^B)\) on the right half-planes and true log radius \(L>0\). Here the tail \(\phi\) need only have **bounded characteristic**, meaning
\[
                    \log^+|\phi|\le \mathcal P\nu
\]
for a finite positive boundary measure, possibly with atoms. Take the universal covering disk of a complex curve of joint zeros of the two continued quadratures. We require both projections \(A,B\) to be nonconstant. The result below applies even without a natural boundary condition.

Suppose \(\Re A\) has an atom at a disk angle. Use a right half-plane coordinate \(D\) on the disk taking that point to infinity. The angular asymptotic is \(A=hD+o(D)\), \(h>0\). Then necessarily

1. \(\Re B\) has **no** atom there, and \(B=ib+\gamma/D+o(1/D)\) angularly for some real \(b\) and \(\gamma>0\).
2. The reflected majorant measure for the \(Y\) tail has an atom at \(e^{-ib}\).
3. If near \(ib\) one has the angular asymptotic
   \[
                   \log Y(B)=\frac{d+o(1)}{B-ib},\qquad d>0,           \tag{1}
   \]
   then **\(h=d/\gamma\)**. In (1) a holomorphic log on each sufficiently small Stolz sector is meant.

The result with the two coordinates exchanged also holds. A model for (1) is an inverse singular inner factor with one point mass, plus an additive Smirnov tail. In fact the latter has logarithmic size \(o(1/\Re B)\) in the sector by the atom-free majorant, and so is negligible compared with the leading exponential. The theorem distinguishes the critical equality of the two exponential rates from unequal rates, even when the actual sheet counts are unbounded.

## 1. Locating the opposite endpoint

By the positive harmonic representation, \(B=jD+o(D)\) angularly for \(j\ge0\). These statements and their differentiated forms follow by dividing the half-plane Herglotz integral by \(D\), or by isolating the appropriate disk atom in the Poisson kernel and using Cauchy estimates. In particular \(A'\to h,\ B'\to j\) uniformly on bounded translates of the positive ray.

Suppose \(j>0\). Both physical projections are large on exterior determinations. Write \(H=\Re A,\ J=\Re B\). If \(|H-J|\) is unbounded on the positive ray, pass to a sequence where one dominates by an unbounded amount. A bounded imaginary shift of \(D\) rotates the larger physical coordinate to give the growing incident modulus \(\exp(c\, e^{\max(H,J)})\) for some \(c>0\), preserving the real parts up to \(o(1)\). This follows from the derivative limits and \(X\sim c_0e^A,\ Y\sim c_0e^B\) for \(c_0>0\). The scattered layer bound on the logarithmic scale is \(O(e^{(H+J)/2}+\log(2+|D|))\), since the turn counts are \(O(|D|)\). This is impossible. If \(|H-J|\) stays bounded, shift \(D\) by a bounded imaginary increment to make \(XY\) positive real, using the limiting phase derivative \(h+j>0\). Now both scattered layers are \(O((1+|D|)|XY|^{-1/4})=o(1)\). Indeed each compact source changes the positive distance \(\sqrt{XY}\) by a bounded amount since the ratio is bounded in both directions. Use the two large-argument Hankel estimates with the linear sheet corrections as in the [exterior mass proof](no-singular-characteristic-mass.md). The scattered product on a joint zero must equal one. This proves \(j=0\).

Put \(r=\Re B\). If \(T r(T)\to\infty\) along the positive ray \(D=T\), the radial supremum
\[
    M(B)=1+\sup_{s\ge0}|\phi^\#(e^{-B-s})|
\]
has \(\log M(B)=o(T)\), since the Poisson upper bound is \(O(1+1/r)\). This persists on bounded imaginary shifts of \(T\), by Harnack for \(r\). The [mixed scattered estimate, §2](hardy-natural-boundary.md) then gives log size at most \(\exp(hT/2+o(T))\). That estimate uses only the actual radial supremum. Here \(Y\) has modulus \(\exp(o(T))\) at most. A bounded imaginary shift again gives the impossible incident lower bound at \(X\).

Consequently \(T r(T)\) is bounded on some sequence tending to infinity. The half-plane Schwarz–Pick inequality between 1 and \(T\) bounds \(|B(T)-B(1)|^2\) by \(C T r(T)\), so a subsequence tends to some \(ib\). The Julia–Carathéodory theorem, or Schwarz–Pick followed by the Herglotz representation for \(1/(B-ib)\), gives \(B=ib+\gamma/D+o(1/D)\) angularly, with \(0<\gamma<\infty\). Indeed for fixed \(D\) the inequality with \(T\) along that sequence gives
\[
            \frac{|B(D)-ib|^2}{\Re B(D)}\le C/(\Re D).
\]
Thus \(1/(B-ib)\) has a positive linear coefficient at infinity. If the reflected measure has no atom at \(e^{-ib}\), its maximal Poisson integral on the radial segment ending at \(e^{-B}\) is \(o(T)\), uniformly on the bounded imaginary shifts. To see this, first isolate an arbitrarily small boundary arc at \(e^{-ib}\). Its contribution is at most the mass of the arc times \(C T\), while the remainder is bounded for that fixed arc. The preceding incident contradiction applies again.

## 2. Two characteristic traces at a logarithmic tract

Assume (1). Translate the physical characteristics to
\[
             Z=Y-Y_0,\qquad V=X-X_0
\]
with \(Y_0\) an ordinary physical exterior point and \(X_0=X(2L-ib)\) on its exterior sheet. Write \(G(Z,V)\) for the complex total, \(\lambda=k^2/4\), so \(G_{ZV}=-\lambda G\). The origin represents exterior choices of the two coordinates, with the initial lifts fixed. Each axis below uses one chosen continuation, and the resulting rectangle is the given continued solution by uniqueness. For \(\tau=\log Z\), (1) gives a tract
\[
           B(\tau)=ib+\frac d\tau(1+o(1)),\qquad
               B'(\tau)=-\frac d{\tau^2}(1+o(1)).                   \tag{2}
\]
It contains all sufficiently far points on every fixed bounded interval of \(\Im\tau\). Indeed in the coordinate \(1/(B-ib)\) the logarithm is asymptotically linear with derivative tending to \(d\) on smaller sectors. On a narrower convex truncated sector the derivative estimate implies injectivity by segment integration, and Rouché on disks of radius a fixed small fraction of the modulus gives the inverse there after another narrowing. Subtracting the constant \(Y_0\) does not alter the asymptotic.

The axis traces \(u(Z)=G(Z,0)\), \(q(V)=G(0,V)\) satisfy on bounded argument intervals
\[
 |u(Z)|\le C e^{C\sqrt{|Z|}},\qquad
 q(V)=a e^{\sigma V}+O(e^{C\sqrt{|V|}}),\qquad a\sigma\ne0.           \tag{3}
\]
The second estimate follows directly on the exterior. For the first, the primary zero track in \(V\) is
\[
                    g(Z)=X(2L-B(\log Z))-X_0.
\]
It tends to zero and has finite length on each terminal ray, uniformly on these intervals, by (2). In a small fixed \(V\)-disk use \(F=G_V\), \(F_Z=-\lambda\int_{g(Z)}^V F\). The [ordered integral bound](two-pole-track-rigidity.md) gives cost at most \(\sum_{n\ge0}(C|Z|)^n/(n!)^2\) for \(F\). For clarity, the ordered \(Z\)-times supply \(|Z|^n/n!\) up to constants. For those times take the successive \(V\)-primitives along the contour following \(g\) from the earliest time to the last and then to the evaluation point. Their nested integration region lies inside the ordered simplex on this bounded-length contour. Integrating \(F\) from the primary zero gives (3). Compact accesses to the two traces can be fixed once, avoiding isolated critical points, since the product continuation exists throughout the parameter half-planes. Formula (2) supplies the same terminal log tract throughout every fixed finite number of turns.

Along the putative secondary zero one has \(\tau=(d/\gamma)D+o(D)\) in a sector, with derivative tending to \(d/\gamma\). Invert again as in (2). Thus the exact zero identity is on a holomorphic graph
\[
         Z=e^\tau,\qquad V=e^{v(\tau)},\qquad
         v(\tau)=p\tau+o(\tau),\quad v'(\tau)\to p,\quad
                    p=h\gamma/d>0,                                  \tag{4}
\]
on every far horizontal strip. Here \(v\) uses the actual exterior lift, up to the fixed starting choice. The contradiction below only uses (3), (4) and the regular Bessel period for a turn of \(V\).

If \(p>1\), rotate the larger \(V\) by a bounded imaginary change of \(\tau\) to obtain incident log size at least \(c|V|\). After subtracting the incident field the two axes have log sizes \(O(1+|Z|)\) and \(O(1+\sqrt{|V|})\) on bounded turns by (3). The rectangle along fixed initial contours and terminal rays costs \(O(\sqrt{(1+|Z|)(1+|V|)})\) on the log scale by the two ordered integrations. Extra \(V\)-turns cost a linear factor in \(1+|v|\) multiplying the regular Bessel period with the same rectangle bound. All these log costs are \(o(|V|)\). Hence \(p\le1\).

## 3. A logarithmic graph of unequal orders

Let \(0<p<1\). The [unequal-track Laplace proof](unequal-track-laplace-test.md) applies with two modifications. The order \(1/p\) need not be integral and the lifted arguments of \(V\) need not be bounded. We give the details needed for both changes.

For each large \(T>0\), choose \(\tau_T=T+i\theta_T\) with \(\theta_T\) bounded and \( -\lambda ZV>0\) there. This is possible by (4) since the derivative of the phase with respect to \(\theta_T\) tends to \(1+p\). At that point choose
\[
 R=2\sqrt{-\lambda ZV}>0,\qquad s=R/(2V),\quad
   K=|R|,\quad r=|s|,\qquad
            \arg Z=\theta_T,\quad \arg V=\pi-\theta_T .
\]
The excess \(V\)-sheet number \(m_T\) from (4) is \(o(T)\) up to a fixed integer. Define \(x=\log s\) using \(\arg s=\theta_T-\pi\). In a fixed small \(x\)-disk about this value \(R\) is holomorphic, \(|R|\asymp K,\ |\arg R|<1/10,\ |s|\asymp r\). Indeed \(dx/d\tau\to(1-p)/2\), so the inverse on a fixed disk follows from (4). Uniformly at the centers,
\[
  \log r=(1-p)T/2+o(T),\qquad
  \log K=(1+p)T/2+o(T),\qquad K/r\ge r^{c}
\]
for some fixed \(c>0\). In addition
\[
      \log r=\tfrac12\big(\log\lambda+T-\Re v(T)\big)+o(1),            \tag{5}
\]
since \(v'\to p\) real.

Let \(P(Z,V)\) be the entire Bessel period for one \(V\)-turn, and \(G_m=G+mP\) on the bounded-turn choices. The moment transform of [§1 of the Laplace proof](unequal-track-laplace-test.md) is
\[
 \mathcal H_m(\zeta)
    =G_m(0,0)+
      \int_0^\infty e^{-\zeta V}\partial_VG_m(0,V)\,dV+
      \int_0^\infty e^{\lambda Z/\zeta}\partial_ZG_m(Z,0)\,dZ
    =\mathcal H_0(\zeta)+m\mathcal H_P(\zeta).
\]
At the center use terminal rays of arguments \(-\arg\zeta\) for \(V\) and \(\pi+\arg\zeta\) for \(Z\), matching the above choices. The compact accesses and the log lifts thus define the **same** two transforms for all centers. The \(Z\)-tract need only contain sufficiently distant points on each bounded argument interval. Rotations are done beyond that interval's common starting radius. The transform \(\mathcal H_P\) is single-valued on \(\mathbb C^*\), since both period traces are entire with square-root exponential growth and a full turn returns to the same rays and integrals. The transform \(\mathcal H_0\) on the log cover has a genuine pole over \(\sigma\), by (3) and the elementary transform \(a\sigma/(\zeta-\sigma)\). Both are bounded by \(C e^{C|\zeta|}\) on any fixed angular interval at infinity by (3) and the same optimization of the decaying ray integrals as in that proof.

For each large \(T\) the Laplace estimate gives
\[
       |\mathcal H_0(e^x)+m_T\mathcal H_P(e^x)|
                    \le e^{-c_1 r\log r}                              \tag{6}
\]
throughout a fixed smaller \(x\)-disk, with \(c_1>0\) independent of \(T\). Here is a check of uniformity in applying [§§2–4 of that estimate](unequal-track-laplace-test.md).

* After removal of \(m_T\) turns the graph is an exact zero of \(G_{m_T}\) on the disk, since the period is entire. The trace bounds and the transform bound cost at most an additional factor \(1+|m_T|=O(1+\log r)\). The compact accesses and rays stay in fixed argument intervals. The contour reduction to the growing angular window uses \(|V|=K/(2r)\), \(\sqrt{|Z|}=O(\sqrt{Kr})\), both \(o(K)\), and the same small angular range for \(R\). Its discarded part is still \(O(e^{-c_2 K})\).
* With \(N=\lfloor r\rfloor\), the Taylor remainder in that window is at most \(e^{Cr}(CN/K)^N\), absorbing the turn factor. The coefficient recurrence and the differential equation for the truncated polynomial are linear and unchanged. The normalized inverse radius \(K/R(x)\) and its first two derivatives are uniformly bounded on smaller disks by Cauchy's inequality. The integrated differential equation therefore gives the same iterated bound \(e^{Cr+O(N)}(CN/K)^N\) up to enlarging the exponential constant and the corresponding propagated remainder bound. Since \(\log(K/r)\ge c\log r\), both are \(O(e^{-c_1 r\log r})\) after decreasing \(c_1\). These are the only places the relation of orders and the graph regularity enter.

The fixed-width smallness disks in (6) may be propagated to all \(|\Re x-\log r|<\epsilon\), with \(\Im x\) in any fixed bounded interval, using a fixed chain of three-circle estimates and the \(e^{Cr}\) upper bound. The loss only decreases \(c_1\) by a fixed factor for each such interval. By (5) the centers for \(T=T_0+n\Delta\) have successive real increments tending to \((1-p)\Delta/2\). Fix \(\Delta>0\) small enough that successive real intervals overlap and cover every sufficiently large real part.

If \(\mathcal H_P\not\equiv0\), two successive integers \(m_T\) cannot differ at large \(T\). Otherwise subtract the two inequalities on the overlap, using a full interval of arguments \(0\le\Im x\le2\pi\). This would bound the single-valued function \(\mathcal H_P\) by \(2e^{-c_3 r\log r}\) on an entire circle of radius comparable to \(r\), for arbitrarily large \(r\). A nonzero Laurent coefficient forbids this by Cauchy's inequality. Consequently a single integer \(m\) works in (6) at all the selected centers after a finite starting interval. If \(\mathcal H_P\equiv0\) take \(m=0\).

The resulting fixed transform has decay \(e^{-c_4 |\zeta|\log|\zeta|}\) throughout a sector wider than \(\pi\). The [half-plane Jensen argument](two-pole-track-rigidity.md) forces it to vanish identically. Indeed after mapping that exterior sector by a power less than one onto an exterior half-plane sector, the bounded function decays faster than \(e^{-t^{1+\epsilon}}\) on one real tail in the new coordinate. The negative log integral with weight comparable to \(1/(1+t^2)\) diverges. This contradicts the pole over \(\sigma\). Thus \(p<1\) is impossible, completing the proof.

The argument leaves the matched exponential rate in (1), singular measures without atoms on the covering disk, and opposite logarithmic singularities lacking the sector assumption (1).

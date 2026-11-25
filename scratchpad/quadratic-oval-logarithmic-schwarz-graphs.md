# A quadratic oval versus a Schwarz graph on the logarithmic cover

Fix \(K>4\), \(D=(t+t^2/K)(\mathbb D)\), one prescribed real incident direction and any positive wavenumber. Write \(e=-1/K\) for the interior accumulation point of the measured reflection singularities. A regular analytic arc of any admissible equal-data \(C^2\) rival determines the whole true component if its Schwarz function has a single-valued meromorphic continuation in the variable \(\xi=\log(z-e)\) on the entire logarithmic plane. Thus all branches under winding about \(e\) are allowed, with no initial monodromy or growth bound. A second result identifies the entire component from an arc whose ordinary Cartesian coordinates have an entire parametrization of finite order. Both conclusions transform by physical similarities.

We use independent characteristic coordinates \(z,w\) with \(w=\bar z\) on the real arc. Set \(M=\{e,c_b\}\cup\{x_j:j\ge1\}\), \(c_b=-K/4\), where
\[
     x_j=e+\frac{B\lambda^j}{(1-\lambda^j)^2},\qquad B>0,\quad 0<\lambda<1 .
\]
On any connected surface carrying a joint meromorphic continuation of an arc, \(z=x_j\) forces \(w\in M\cup\{\infty\}\), and the converse holds with the coordinates reversed. If either projection attains \(e\), the arc is algebraic. These are the [all-sheet local fiber implications](quadratic-oval-transcendental-rival-arcs.md). Every algebraic arc then determines its whole component by the [quadratic rigidity theorem](quadratic-oval-algebraic-rival-rigidity.md).

## A meromorphic graph above the logarithmic plane

Suppose \(z=e+e^\xi\) and \(w=w(\xi)\) is meromorphic on \(\mathbb C\). Assume the physical arc is nonalgebraic. The companion must omit \(e\), so \(F(\xi)=1/(w(\xi)-e)\) is entire, including at any poles of \(w\). Put
\[
      L_j=\log(x_j-e)=\log B+j\log\lambda-2\log(1-\lambda^j).
\]
The allowed preimages under \(F\) of all four target numbers \(1/(x_j-e)\), \(1\le j\le4\), belong to
\[
        \bigcup_{n\ge1}(L_n+2\pi i\mathbb Z)
           \ \cup\ \big(\log|c_b-e|+\pi i+2\pi i\mathbb Z\big).
\]
Indeed \(z\) is everywhere finite and omits \(e\). These source points have a positive uniform separation: the \(L_n\) are strictly decreasing with successive gaps at least \(|\log\lambda|\), and the additional column is shifted by half an imaginary period.

The family of all translates \(F(v+\cdot)\) is normal in the spherical metric. In any test disk of diameter less than the separation, each member takes at most one of the four target values. Splitting the family into finitely many subfamilies omitting three fixed values and applying Montel gives local normality. In particular \(|F'|\) is bounded on \(\{|F|=1\}\), since otherwise translating offending points to the origin yields a spherically convergent subsequence with finite value there and bounded derivatives by Cauchy on a smaller disk.

This implies \(|F(v)|\le e^{C(1+|v|)}\). For a direct proof let \(\Omega=\{|F|>1\}\) and \(u=\log|F|\) there. Nonconstant entire \(F\) meets the unit circle (otherwise apply Liouville to \(F\) or its reciprocal). At \(v\in\Omega\) choose a nearest point \(p\) of \(\{|F|=1\}\), \(r=|p-v|\). In \(B(v,r)\) the positive harmonic function \(u\) obeys
\[
             u(v+\theta(p-v))\ \ge\ \frac{1-\theta}{1+\theta}u(v),
             \qquad 0<\theta<1 .
\]
Dividing by \((1-\theta)r\) and taking the limit at \(p\) gives \(u(v)\le2r|\nabla u(p)|\). The boundary derivative bound and the distance to any one fixed point of \(\{|F|=1\}\) now give the claimed growth throughout the plane.

If \(F\) has no zero, \(F=\exp(a\xi+b)\) by the entire logarithm and the growth bound. For instance, the real part of that logarithm is bounded above by \(O(1+R)\) on radius \(R\), so Borel–Carathéodory and Cauchy's estimates kill its derivatives of order two and above. At \(\xi=L_j+2\pi i n\) the values \(w-e=\exp(-a\xi-b)\) are bounded for all \(j,n\), since \(w\) has no pole and must belong to \(M\). As \(n\to\pm\infty\) this forces \(a\) real. Since \(L_j\to-\infty\), nonconstancy gives \(a<0\). On the regular real arc \(F(\xi)=e^{-\bar\xi}\); logarithmic differentiation along it gives \(|a|=1\). Consequently \(a=-1\) and \(\bar\xi-\xi\) is constant on the arc. Its physical image is a straight ray, already excluded by algebraic-arc rigidity.

If \(F\) has a zero of order \(r\), set \(F^\#(v)=\overline{F(\bar v)}\). On the physical arc choose the branch \(\eta=-\log F\) which equals \(\bar\xi\). Then
\[
                     F^\#(-\log F(\xi))=e^{-\xi}
\]
holds on an open complex neighborhood by analytic continuation. The identity continues along any path avoiding the discrete zeros of \(F\). One circuit about the chosen zero changes \(\eta\) by \(-2\pi i r\) and preserves the right side. The open mapping and identity theorems give \(2\pi i r\) as a period of \(F^\#\) and hence also of \(F\). Thus \(F(\xi)=h(e^{\xi/r})\) for \(h\) holomorphic on \(\mathbb C^*\). On a period strip the exponential-type estimate gives \(h(v)=O(\max(|v|^N,|v|^{-N}))\) for some integer \(N\). Hence \(h\) is a Laurent polynomial. The rational pair \((e+v^r,e+1/h(v))\) places the arc on an algebraic curve, again contradicting the assumption. This proves the logarithmic-plane criterion.

## Exponentials of meromorphic functions on compact parameter surfaces

More generally **no** regular physical arc of the form \(z=e+\exp P,\ w=e+\exp Q\) can occur, where \(P,Q\) are nonconstant meromorphic functions on one compact connected Riemann surface. This statement uses the logarithm of the actual physical displacement from \(e\); the logarithm of the [linearizing conformal coordinate](quadratic-oval-transcendental-rival-arcs.md) has a different two-sided lattice. On the complement of the poles of \(P,Q\) both physical projections are finite and omit \(e\). If \(P\) is in the set \(\mathcal L=\bigcup_{j\ge1}(L_j+2\pi i\mathbb Z)\), then \(Q\) belongs to \(\mathcal L\) or the one additional half-shifted column displayed above. The reverse holds with \(P,Q\) exchanged. Write \(\mathcal L_+\) for that enlarged set. It has quadratic counting growth in disks, positive density in any fixed sector strictly in the left half-plane, and bounded real part from above.

A pole of \(P\) is a pole of \(Q\). On a local inverse branch \(P\to-\infty\) the source hits \(L_j\) for all large \(j\). If \(Q\) had a finite limit there, it would take infinitely many values in a bounded part of the discrete \(\mathcal L_+\), with finite local valence, an impossibility. The reverse holds as well. At a common pole take a convergent Puiseux branch \(Q=\gamma P^h(1+o(1))\), \(h>0\) rational. A truncated sector \(R<|P|<2R\) strictly in the left half-plane contains \(\gtrsim R^2\) members of \(\mathcal L\). Their \(Q\)-values lie in \(\mathcal L_+\) at distance \(O(R^h)\), hence admit \(O(R^{2h})\) choices. The finite degree of \(Q\) on the compact surface bounds their multiplicities. Therefore \(h\ge1\) and the reverse estimate gives \(h=1\).

Continue the chosen Puiseux branch throughout a sector containing the left half-plane away from the origin. On every strict leftward ray there are source grid points at bounded distance from that ray tending to infinity along it. The real parts of their \(Q\)-values are bounded above. The leading coefficient \(\gamma\) must therefore send the open left half-plane into its closure. It is a positive real number.

At the pair \(P=L_j,\ P=L_j+2\pi i\) the \(Q\)-values each have real part \(\gamma L_j+o(|L_j|)\), so both belong to the ordinary columns, of indices \(\gtrsim j\). The asymptotic
\[
             L_n=\log B+n\log\lambda+O(\lambda^n)
\]
shows that their difference belongs to the rectangular lattice \((\log\lambda)\mathbb Z+2\pi i\mathbb Z\) up to an error \(O(e^{-c j})\). But the Puiseux expansion gives \(Q(P+2\pi i)-Q(P)\to2\pi i\gamma\). By lattice discreteness the difference at \(L_j\) is \(2\pi i\gamma+O(e^{-cj})\) for all large \(j\), and \(\gamma\) is an integer. A convergent Puiseux germ at infinity which is exponentially small along this sequence vanishes identically, since a first nonzero term has power size. Thus \(Q(P+2\pi i)-Q(P)\equiv2\pi i\gamma\). By taking the highest nonconstant term of the periodic Puiseux germ \(Q(P)-\gamma P\), whose finite difference would have a nonzero leading power, we obtain \(Q=\gamma P+C\). This equality holds on the full connected parameter surface. The reverse calculation makes \(1/\gamma\) an integer, hence \(\gamma=1\). On the physical arc \(e^{\bar P}=e^{P+C}\), so \(\Im P\) is locally constant. The image is on a line through \(e\), and the quadratic oval permits no straight rival arc. This proves the exclusion.

Finally suppose a real physical arc has an entire Cartesian parametrization of finite order on the parameter plane. The two characteristic projections are then entire of finite order. If one attains \(e\) its component is already determined. Otherwise each difference from \(e\) has an entire logarithm which is a polynomial, by Borel–Carathéodory applied to its polynomially bounded real part from above and Cauchy's estimates. Take those two polynomials for \(P,Q\) on the parameter sphere. The preceding exclusion finishes the proof. No periodicity assumption on this parametrization is needed.

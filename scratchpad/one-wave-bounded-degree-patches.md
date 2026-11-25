# Generic finite Laurent bodies exclude every algebraic rival patch of a given degree

Fix a positive integer \(q\). Let \(p\) be such that
\[
             m=p+1>D_q=\binom{q+2}{2}-1 .
\]
Consider planar sound-soft obstacles whose exterior conformal chart is
\[
    F(\zeta)=a\zeta+a_0+\sum_{j=1}^p c_j\zeta^{-j},
            \qquad a c_p\ne0,
\]
regular and one-to-one on and outside the unit circle. Even with
\(a\) specified, there is an **open dense set of these charts** for
which the following holds simultaneously at every \(k>0\) and every
real incident direction. Any other bounded admissible sound-soft
obstacle having even one relatively open wall arc on **any real
algebraic curve of total degree at most \(q\)** has a different full
complex far field for that one traveling wave. All curve coefficients,
positions, orientations, scales, and all of the remaining rival walls
are unrestricted. For example \(p=5\) suffices for all lines and
conics, and these true shapes may be arbitrarily close to a circle in
any prescribed fixed \(C^r\) norm.

The choices of admissible charts do not depend on the frequency.

## A necessary finite incidence relation

For an irreducible real algebraic wall curve, let \(X\) be its compact
complex normalization and let \(z=x_1+ix_2,\ w=x_1-ix_2\) on \(X\).
Both maps are nonconstant. If the supplied real polynomial is
reducible, pass to a smaller regular arc on a single irreducible
complex factor. Such a factor has a real form: the factor and its
real-coordinate conjugate both vanish on the arc, and two distinct
irreducible affine plane curves meet in finitely many points.
Multiplying by a complex scalar therefore gives a factor with real
coefficients in \(x_1,x_2\). Its total degree is still at most \(q\).

Write \(P=\{b_1,\ldots,b_m\}\) for the distinct finite critical
values of \(F\), restricting for now to the locus with \(m=p+1\)
of them. Let \(f(X)\) denote the image of a set under a meromorphic
coordinate only where its values are finite if finite values are in
question. A necessary condition for a rival arc is
\[
       P\subseteq \operatorname{CritVal}(z:X\to\mathbb P^1)
              \ \cup\ z\big(w^{-1}(\bar P\cup\{\infty\})\big).
       \tag{1}
\]

This follows by continuing the physical total and its conjugate on the
two inverse Laurent charts. Their growth on a native branch at infinity
forces the full normal closure of the native inverse cover to occur
in the composed cover through the wall curve. Its ramification
therefore gives (1). [Branch-value inclusion and proof](algebraic-arc-translation-test.md)

## Algebraic control of the exceptional marks

For each real polynomial \(H(x_1,x_2)\) as above use its
characteristic-coordinate polynomial
\[
 h(z,w)=H\!\left((z+w)/2,(z-w)/(2i)\right)
        =\sum_{j=0}^r h_j(z) w^j .
\]
Its degree \(r\) in \(w\) is positive. Every *finite*
\(z\)-critical value and every finite \(z\)-coordinate of a pole of
\(w\) is a zero of the nonzero polynomial
\[
                 D_h(z)=h_r(z)\operatorname{Res}_w(h,\partial_w h).
\]
Indeed at a nonzero value of this product the \(r\) solutions in
\(w\) are finite and simple, giving \(r\) disjoint regular graph
sheets by the implicit function theorem. No additional normalized
point there has a \(w\)-pole by the leading coefficient. The
resultant is nonzero by irreducibility and separability.
Thus (1) implies, for each \(i\), at least one of
\[
       D_h(b_i)=0,\qquad
       h(b_i,\overline{b_j})=0\ \text{ for some }1\le j\le m .
       \tag{2}
\]
The number of real coefficient parameters here is at most \(D_q\).
There are \(\binom{q+2}{2}\) real coefficients for the total-degree
bound, and an arbitrary nonzero real scalar fixes the same curve.
Cover the projective parameter space by finitely many ordinary
charts by setting one nonzero coefficient equal to one. Complexifying
the coordinate variables to form \(h\) does not double this parameter
count. If complex-coefficient wall equations were allowed, the real
factor argument reduces them to the same family.

Split these charts by the finitely many possible values of \(r\).
The coefficients of the resultant on each stratum are polynomial in
the real coefficient parameters with fixed complex constants. Complex
irreducibility of \(h\) is a semialgebraic condition: on each fixed
total-degree stratum exclude existence of a complex factorization
into two positive degrees via their polynomial coefficient equations
in real and imaginary parts. One can also explicitly impose
nonconstancy of both coordinates. Equations (2) and any finite
selection of which disjunct to use are consequently semialgebraic
in the coefficients and the real and imaginary parts of the \(b_i\).

## Dimension of the critical-value configurations

For fixed \(h\), pin an index when the first disjunct in (2) is
selected. Otherwise select one of the eligible \(j\)'s and draw a
directed edge \(i\to j\). Whenever \(b_j\) is known, the possible
\(b_i\) on an incoming edge are finite: \(h(z,\overline{b_j})\)
cannot vanish identically as a polynomial in \(z\), since \(h\) is
irreducible and is not a horizontal line. A real arc of positive
length precludes a horizontal or vertical characteristic line.

Each component of this finite directed graph terminates in a pin
or a directed cycle. A pin has finitely many values by \(D_h\ne0\)
and all vertices leading to it then have finite choices. For a cycle
of length at least two, fix one complex coordinate on it. Working
back around the cycle and then through the remaining vertices leaves
only finitely many choices. This component contributes at most two
real dimensions, at most its number of vertices. A cycle of length
one must satisfy \(h(b_i,\bar b_i)=H(\Re b_i,\Im b_i)=0\). Its
real dimension is at most one since \(H\) is a nonzero real
polynomial. All trees leading into it again add only finite choices.
Projecting each graph configuration onto its selected cycle variables
thus has finite fibers and image of real dimension at most \(m\).
The finite union over all disjunct choices has the same bound for
every fixed polynomial.

Semialgebraic fiber dimension and projection now give dimension at
most \(D_q+m<2m\) for the set of ordered critical-value configurations
in \(\mathbb C^m\) compatible with any of these curves. The closure
has the same dimension and hence empty interior. Its complement is
open dense and invariant under relabeling the critical values.
This closure step is what gives openness even when curve coefficients
degenerate in a sequence.

## Transfer to physical exterior maps

For fixed nonzero \(a\), at any map with \(p+1\) simple critical
points \(\zeta_i\) and distinct finite values \(b_i=F(\zeta_i)\),
choose a local labeling. Its holomorphic Jacobian with respect to
\(a_0,c_1,\ldots,c_p\) is
\[
      \frac{\partial b_i}{\partial c_j}=\zeta_i^{-j}
      \quad (0\le j\le p),\qquad c_0=a_0 .
\]
The derivative through \(\zeta_i\) vanishes by criticality. Since
the \(\zeta_i\) are nonzero and distinct this is an invertible
Vandermonde matrix. The local critical-value map is therefore
biholomorphic. A generic coefficient vector in every such chart
takes its values in the preceding open dense complement.

The regular distinct-value locus itself is open dense among
admissible coefficient vectors. The excluded coincident critical
points or critical values satisfy polynomial discriminant equations,
and these are not identically zero. For example
\(F(\zeta)=a\zeta+\epsilon\zeta^{-p}\) has \(p+1\) distinct critical
points \(\zeta_i^{p+1}=p\epsilon/a\) and distinct critical values
\(a(1+1/p)\zeta_i\). For \(p|\epsilon|<|a|\) this map is injective
on \(|\zeta|\ge1\) by
\(|\zeta^{-p}-\xi^{-p}|\le p|\zeta-\xi|\) there, and is regular
on that set. Admissibility is open in the coefficients: the regular
Jordan boundary persists under small \(C^1\) perturbations and
degree one at infinity with the argument principle gives the
exterior conformal parametrization. In particular positive curvature
can also be retained by starting sufficiently close to the disk.
This completes the proof. The argument excludes algebraic wall degree
up to the specified \(q\); it does not classify rivals whose exposed
walls have larger degree or are transcendental.

## Explicit strictly convex examples

Fix any \(p\) satisfying the stated inequality and take \(a=1\). Let \(\ell_1,\ldots,\ell_{2p+2}\) be the first \(2p+2\) primes and put
\[
 \epsilon=\frac1{100(p+1)^3},\qquad
 c_j=\epsilon\left(e^{-\sqrt{\ell_{2j+1}}}
                   +i\,e^{-\sqrt{\ell_{2j+2}}}\right)
       \quad (0\le j\le p),\qquad a_0=c_0 .
\]
These coefficients give the promised exclusion for every \(k,d\). To check this, all the semialgebraic conditions above are defined over the real algebraic numbers once \(a=1\). The same holds for the critical-value graph, using polynomial equations for the labeled critical points and their images. On the simple distinct-value locus the local invertible Jacobian makes the preimage of the closed exceptional critical-value set have dimension less than \(2p+2\). Adding the discriminant locus preserves that strict inequality. The resulting semialgebraic exceptional set in coefficient space is contained in the zero set of a nonzero polynomial with real algebraic coefficients. Indeed in a quantifier-free sign description each nonempty sign cell with no nontrivial polynomial equality is open, which the dimension bound rules out.

The real and imaginary parts in the displayed formula are algebraically independent over the algebraic numbers. The square roots of distinct primes are linearly independent over \(\mathbb Q\), as seen by the independent sign changes in the multiquadratic field. The Lindemann–Weierstrass theorem makes their exponentials algebraically independent: distinct monomials have distinct algebraic exponents and their exponential values are linearly independent over the algebraic numbers. The nonzero rational scaling preserves independence. Thus the specified vector avoids the exceptional set. [Weierstrass, original theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/35AA560122030173E3DFBB023C241830/9781139567817c17_p341-362_CBO.pdf/zu_lindemanns_abhandlung_uber_die_ludolphsche_zahl.pdf)

Finally \(\sum_{j\ge1}j|c_j|<1/50\), giving injectivity on the closed exterior disk by the difference estimate for reciprocal powers. On its boundary the perturbation of the circle has first and second angular derivatives of norm less than \(1/50\) each, since \(|c_j|\le\sqrt2\,\epsilon\) and \(\sum_{j=1}^p j^2<(p+1)^3\). The signed-curvature numerator \(\Im(\overline{\gamma'}\gamma'')\) therefore stays positive. For \(p=5\) this gives one fully specified strictly convex obstacle whose single traveling-wave column excludes every rival with any nonempty line or conic arc, at all positive frequencies and real directions.

# Which functions of one measured field can satisfy Helmholtz again?

Let \(U=I+w\) be the total field of a nonempty bounded sound-soft array with connected exterior \(E\), at one fixed real incident plane \(I(x)=e^{ikd\cdot x}\), in dimension \(n\ge2\). Every position-independent function of \(U\) alone which is \(C^1\) and solves the Helmholtz equation on \(E\) equals \(aU+b\overline U\) there. This applies at every chamber multiplicity. Allowing nonlinear functions of finitely many Cartesian derivatives gives the following more general conclusion.

## Rigidity for a finite set of derivatives

Write \(J^mU=(\partial^\alpha U)_{|\alpha|\le m}\) and \(v(\eta)=((ik\eta)^\alpha)_{|\alpha|\le m}\). Suppose \(\Phi\) is a complex-valued \(C^1\) function of the complex jet variables in the real sense, defined on an open set containing the realized jets and the circle \(\{zv(d): |z|=1\}\). If \(V(x)=\Phi(J^mU(x))\) solves \((\Delta+k^2)V=0\) distributionally on \(E\), then on \(E\)

\[
 V=P(\partial)U+Q(\partial)\overline U,\qquad
 P(\xi)=\sum_\alpha\Phi_{z_\alpha}(v(d))\xi^\alpha,\quad
 Q(\xi)=\sum_\alpha\Phi_{\bar z_\alpha}(v(d))\xi^\alpha .                 \tag{1}
\]

The subscripts denote Wirtinger derivatives. For real-analytic \(\Phi\), it suffices that \(V\) satisfy Helmholtz on one nonempty open subset of \(E\). Its Helmholtz residual is real analytic on the connected exterior. In particular this local conclusion applies to every differential polynomial in \(U,\overline U\) with constant coefficients.

**Proof.** Put \(s=(n-1)/2\). On a bounded set of translated coordinates \(y\), the outgoing expansion gives, uniformly there,

\[
 r^s J^mw(r\omega+y)=e^{ikr}F(\omega)e^{ik\omega\cdot y}v(\omega)+O(r^{-1}). \tag{2}
\]

Green representation on an enclosing sphere proves (2) by differentiating the outgoing fundamental solution a fixed number of times. Its Hankel asymptotic and its differentiated expansions are uniform as the source ranges over the fixed sphere. The far coefficient \(F\) is real analytic and is nonzero on a dense open set. An identically zero coefficient would force \(U=I\) throughout \(E\), contrary to its zero wall values. [Hankel expansions and their derivatives](https://dlmf.nist.gov/10.17) · [Exterior representation and Rellich's lemma](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress-2009.pdf)

Choose \(\omega\) with \(F(\omega)\ne0\) and \(t=d\cdot\omega\) irrational. For every unit \(\lambda\) one can choose \(r_j\to\infty\) with \(e^{ikr_j}=\lambda\) and \(e^{ikr_jt}\to1\), by density of the multiples of \(t\) modulo one. The translates of \(V\) converge locally uniformly to \(f(e^{ikd\cdot y})\), where \(f(z)=\Phi(zv(d))\) on the unit circle. Their limit is an entire Helmholtz solution. In the single real coordinate \(u=kd\cdot y\), its equation is \(f(e^{iu})''+f(e^{iu})=0\), with derivatives taken in \(u\). Hence \(f(z)=az+b\bar z\).

The difference \(V-aI-b\bar I\) also solves Helmholtz. On the above translates, multiply it by \(r_j^s\) and expand \(\Phi\) to first order about the **actual** plane jet \(e^{ikr_jt}e^{ikd\cdot y}v(d)\). Compactness of the phase circle gives a uniform little-oh remainder. Set \(z=e^{ikd\cdot y}\) and define

\[
 A(z,\omega)=\sum_\alpha\Phi_{z_\alpha}(zv(d))(ik\omega)^\alpha,\qquad
 B(z,\omega)=\sum_\alpha\Phi_{\bar z_\alpha}(zv(d))(-ik\omega)^\alpha .
\]

By (2) the limit is

\[
 \lambda F(\omega)e^{ik\omega\cdot y}A(z,\omega)
 +\bar\lambda\overline{F(\omega)}e^{-ik\omega\cdot y}B(z,\omega).
\]

Taking \(\lambda=1,i\) separates the two summands as entire Helmholtz solutions. With \(a_0(u)=A(e^{iu},\omega)\), the first obeys \(a_0''+2it a_0'=0\). Its only \(2\pi\)-periodic solutions are constant since \(2t\notin\mathbb Z\). The second obeys the same conclusion with \(t\) replaced by \(-t\). These distributional ordinary differential equations require only continuity of the coefficients \(a_0\) and its counterpart. The good directions are dense on \(S^{n-1}\), so continuity gives for every \(\omega,z\)

\[
 A(z,\omega)=P(ik\omega),\qquad B(z,\omega)=Q(-ik\omega).
\]

Differentiate \(f(e^{iu})=ae^{iu}+be^{-iu}\) in \(u\). Substituting \(\omega=d\) in these identities gives \(a=P(ikd)\) and \(b=Q(-ikd)\) by comparing the two exponentials. Thus the right side of (1) reproduces both the circle values and the first-order outgoing and incoming terms of \(V\) at infinity. Expansion on the unshifted spheres, uniform in \(\omega\), shows that the difference in (1) is \(o(r^{-s})\).

Any exterior Helmholtz solution with this uniform decay vanishes. Indeed each spherical harmonic coefficient outside a large ball is a linear combination of the two radial Hankel waves. After multiplication by \(r^s\) its leading part is \(c_+e^{ikr}+c_-e^{-ikr}\), which tends to zero only if both coefficients vanish. Harmonic completeness and continuation finish the proof.

## Consequences for two candidate walls

Assume two distinct genuine arrays match at the prescribed plane. Let \(h\) be the complex dimension of their space of common local solutions with zero native wall values, as in the [enclosing-sphere construction](common-sphere-test.md). The functions \(U,\overline U\) below denote the corresponding native pairs. At order zero, (1) leaves just their two-dimensional span. In particular products or nonlinear functions that preserve zero wall values cannot produce a third common Helmholtz state this way.

For a constant-coefficient linear differential operator \(P(\partial)\) acting on \(U\) alone, vanishing on the whole boundary of one native array forces \(P(\partial)U=P(ikd)U\). Indeed the difference is outgoing and satisfies the homogeneous Dirichlet problem. Its far coefficient is \([P(ik\omega)-P(ikd)]F(\omega)\), so \(P(ik\omega)=P(ikd)\) on the whole sphere. Here and below a differentiated candidate must have the finite energy and zero trace required for admissible Dirichlet fields. This condition accommodates the given \(C^2\) walls.

**Two normalizations of the same incident plane suffice.** Suppose the same rule gives Helmholtz fields with zero native wall values for both \(J^mU\) and \(J^m(cU)\), where \(|c|=1\) and \(c\notin\mathbb R\). Then \(\Phi(J^mU)=aU+b\overline U\) at every chamber multiplicity. In fact the proof of (1) shows that the values \(A(z,\omega),B(z,\omega)\) on the entire phase circle are independent of \(z\). Evaluating the first-order expansion for the rephased field at \(czv(d)\) therefore gives

\[
 \Phi(J^m(cU))=cP(\partial)U+\bar cQ(\partial)\overline U .
\]

The two sides have equal constant-order and first-order terms, and the difference is a Helmholtz field of uniform decay \(o(r^{-s})\). The coefficient matrix from this identity and (1) is invertible since \(c\ne\bar c\). Hence \(P(\partial)U\) and \(Q(\partial)\overline U\) separately have zero trace on the native array. Applying outgoing uniqueness to the first and incoming uniqueness to the second proves the claim. In particular it covers a single product of any number of derivatives of \(U\) and \(\overline U\), and every sum of such products transforming by the same phase factor. For these expressions the second normalization follows from the first by multiplication by a constant. For a general rule, the condition at the second phase is an additional hypothesis. Its incident field is a known scalar multiple of the original plane.

For mixed expressions as in (1), subtract \(P(ikd)U+Q(-ikd)\overline U\) and write \(p(\omega)=P(ik\omega)-P(ikd)\), \(q(\omega)=Q(-ik\omega)-Q(-ikd)\). The resulting field is \(O(r^{-s})\), with outgoing coefficient \(pF\) and incoming radial coefficient \(q\bar F\). If it vanishes on the native walls, Green's identity on either native truncated exterior gives

\[
 \int_{S^{n-1}}|p|^2|F|^2=\int_{S^{n-1}}|q|^2|F|^2.                \tag{3}
\]

The cross terms in the radial flux have zero imaginary part. The allowed symbol pairs \((p,q)\) form a linear space. Equation (3) and polarization make each coordinate projection injective and identify the two projected spaces isometrically in \(L^2(|F|^2d\omega)\). Distinct symbol pairs give distinct fields by separating the radial exponentials. Conversely zero symbols give a zero field, by the vanishing-decay argument above. These decaying fields are independent of the two plane quadratures, since a linear combination of \(I,\bar I\) which decays at infinity is zero. The allowed symbol-pair space therefore has complex dimension at most \(h-2\), even across all finite orders. At \(h=2\) both symbols must vanish. At larger multiplicity (3) alone leaves open whether a mixed expression has zero trace on **both** native walls.

There is also a constraint confined to a single bounded discrepancy chamber \(C\). If two complex Dirichlet modes \(U,V\in H_0^1(C)\) at \(k^2\) are continuous with zero boundary values and \(V=aU\) for any bounded real multiplier \(a\), then \(V=cU\) on connected \(C\). On \(\{|U|>0\}\) the ratio is smooth and the two real component equations give \(\operatorname{div}(|U|^2\nabla a)=0\). Use a cutoff \(\chi_\epsilon\) equal to zero for \(|U|\le\epsilon\), one for \(|U|\ge2\epsilon\), linear between. Testing by \(a\chi_\epsilon^2\), of compact support in \(C\), gives

\[
 \int\chi_\epsilon^2|U|^2|\nabla a|^2
 \le16\|a\|_\infty^2\int_{\epsilon<|U|<2\epsilon}|\nabla U|^2\to0.
\]

The multiplier is constant on each nonzero component, and equality on any one such component continues through \(C\).

A real multiplier of fixed sign even permits an unbounded ratio. Reverse its sign if needed and choose a real phase \(u=\Re(e^{i\gamma}U)\) which is nontrivial. Write \(v=\Re(e^{i\gamma}V)\), so \(uv\ge0\). At every interior zero of \(u\), it takes both signs arbitrarily nearby, as its first nonzero Taylor term is a nonconstant harmonic homogeneous polynomial. Continuity forces \(v=0\) there. On a positive nodal domain of \(u\) (reverse the phase if needed), \(u\) and \(v\) thus have continuous zero boundary values. Truncation away from zero puts their restrictions in \(H_0^1\) of that nodal domain. Its positive eigenfunction \(u\) spans the simple ground eigenspace, giving \(v=cu\) there. Since \(v=au\), this gives \(V=cU\) on that open domain and hence throughout \(C\). The two-trace tests available after continuation to a clear surface require additional Cauchy information. [Continued-room moment analysis](../../Schiffer_Ansh/scratchpad/continued-room-moment-completion.md)

These conclusions leave the central question open. No multiplicity count forces the original two quadratures to lose their common zero wall. Excluding their simultaneous realization for a prescribed plane requires a geometric condition on those two fields themselves.

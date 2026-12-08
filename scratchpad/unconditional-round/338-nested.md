# The two shell quadratures are algebraically independent over the spatial coordinates

Let \(U=e^{ikd\cdot x}+w\) be the total field of a unit traveling plane for a nonempty bounded sound-soft solid with connected exterior \(E\), in any dimension \(n\ge2\). Assume the usual outgoing exterior solution and Dirichlet trace. A bounded regular-closed variational solid with the usual zero extension also suffices. On **every nonempty open subset** of \(E\),
\[
  \Re U,\quad \Im U\quad\text{are algebraically independent over }\mathbb C(x_1,\ldots,x_n).             \tag{1}
\]
Equivalently, the graph of the two real pressures above any such subset is Zariski dense in \(\mathbb C^{n+2}\). In particular (1) persists over algebraic extensions of the coordinate field in a common field of germs, and after any invertible real change of the two clocks. A second consequence is that **each single real clock** \(\Re(cU)\), \(c\ne0\), is transcendental even over \(\mathbb C(x,e^{ikd\cdot x})\).

## Two oscillations along one measured far ray

Put \(a=(n-1)/2\) and write the physical far field in the convention
\[
 w(r\xi)=r^{-a}e^{ikr}(F(\xi)+O(r^{-1})).
\]
The analytic function \(F\) is nonzero on an open set. If it vanished identically, outgoing uniqueness would leave the incident plane alone on the entire exterior, contrary to the Dirichlet trace. In the variational case the modulus of the zero extension would equal the characteristic function of the exterior, which cannot be locally \(H^1\) on a connected ball meeting both fluid and material interiors. Only the far-field expansion outside an enclosing ball is needed below.

Write \(H=U\bar U-1\). If a nonzero polynomial in \(x,\Re U,\Im U\) vanished on an exterior open set, real analytic continuation would extend the identity throughout \(E\). The linear change to \(U,\bar U\), followed by the birational change \(\bar U=(1+H)/U\) and clearing powers of \(U\), would give a nonzero identity
\[
 \sum_{j,h}c_{jh}(x)\,U^jH^h=0,\qquad c_{jh}\in\mathbb C[x].                \tag{2}
\]
Choose \(\xi\) with \(F(\xi)\ne0\), with \(\beta=d\cdot\xi\) irrational, and with the top homogeneous part of every nonzero \(c_{jh}\) nonzero at \(\xi\). Each homogeneous polynomial cuts out a proper closed subset of the real unit sphere with empty interior, and the rational latitudes form a countable union of such subsets. On this ray
\[
 U=e^{ik\beta r}+o(1),\qquad r^a H=2\Re\big(F(\xi)e^{ik(1-\beta)r}\big)+o(1).             \tag{3}
\]
Because \(\beta/(1-\beta)\) is irrational, the two rotations in (3) have the whole two-torus as their limit set as real \(r\to\infty\). The limit set of \((U,r^aH)\) is therefore \(S^1\times[-2|F(\xi)|,2|F(\xi)|]\). This product is Zariski dense in \(\mathbb C^2\) by the one-variable polynomial identity theorem in each variable.

Let \(M=\max_{j,h}(\deg c_{jh}-ah)\) over the nonzero terms. Divide (2) by \(r^M\) and pass to the limits (3). It follows that
\[
 \sum_{\deg c_{jh}-ah=M} c_{jh}^{\rm top}(\xi)\,Z^j T^h=0
\]
throughout that product. Its distinct monomials and nonzero coefficients give a contradiction. This proves (1). Algebraic extension of the base field preserves transcendence degree.

For the single-clock assertion put \(P=e^{ikd\cdot x}\) and \(V=\Re(cw)=\Re(cU)-(cP+\bar c P^{-1})/2\). The pair \((P,r^a V)\) has limit set \(S^1\times[-|cF(\xi)|,|cF(\xi)|]\), using the independent frequencies \(\beta,1\). Applying the same highest-weight argument to \(\sum c_{jh}(x)P^j V^h\) proves that \(P,V\) are algebraically independent over \(\mathbb C(x)\). Translating by the displayed rational function of \(P\) proves the assertion for \(\Re(cU)\).

## An eigenspace test at every size

Suppose a smaller solid \(K\) and a larger solid \(W\) give the same full complex far field for this one incidence. On any nonempty open shell component \(Q\subset E_K\) for which the two native quadratures restrict to Dirichlet eigenfunctions at \(k^2\), let \(E_k(Q)\) be the real eigenspace. Then
\[
 \operatorname{trdeg}_{\mathbb C(x)}\mathbb C(x)\big(E_k(Q)\big)\ \ge 2 .             \tag{4}
\]
For a strict smooth nesting \(K\Subset W^\circ\) the assertion applies to every component of \(W^\circ\setminus K\). Equality of the outgoing columns gives equality of the totals in the exterior of \(W\), hence the smaller obstacle's field has the outer Dirichlet trace. It has its own inner Dirichlet trace, and (1) follows by continuation on the connected exterior of \(K\), including across the outer wall. For rough walls one may use a chamber already justified to carry those two Dirichlet restrictions. The proof imposes no smoothness requirement on the boundary of such a chamber. If an exact finite-list enclosure supplies a tentative pair, (4) can be applied separately to each of its charged chambers for which the native restrictions are known.

This gives a test on a proposed shell eigenspace without knowing the physical clocks. If all its basis modes belong to a field of transcendence degree at most one over the spatial coordinates, the shell cannot occur. For a real double eigenvalue any real basis can be used directly. Given an interior ball \(B\Subset Q\), fixed integers \(L,D\ge0\), and such a basis \(u,v\), the Gram matrix in \(L^2(B)\) of
\[
 \{x^\alpha u^j v^h:\ |\alpha|\le L,\ j+h\le D\}
\]
must be positive definite, of order \(\binom{n+L}{n}\binom{D+2}{2}\). A single exact dependence rejects the candidate. Analyticity makes linear dependence in \(L^2(B)\) equivalent to a polynomial identity on the ball. For multiplicity greater than two the physical plane in the eigenspace is unknown. A dependence on just one trial pair then does not suffice to reject the shell. Earlier product tests establish quadratic ranks for up to four phases and higher *homogeneous* ranks in particular planar pockets. Here the two phases of one physical total admit all degrees together, including polynomial coordinate weights, in every dimension. [Earlier pocket product ranks](../../Schiffer_Ansh/scratchpad/pocket-product-rigidity.md)

## A strictly nested model passing the rank test

In the plane take the two closed squares \([-\pi,\pi]^2\subset(-2\pi,2\pi)^2\), with the outer solid the closure of the larger square. The real entire fields
\[
 u(x,y)=\sin x\sin(2y),\qquad v(x,y)=\sin(2x)\sin y
\]
vanish on both walls and solve the Helmholtz equation at \(k^2=5\). Their complex combination is a finite standing-wave superposition, so both squares return that same incidence with zero scattered wave. These two shell modes satisfy (1). In fact the periodic map \((x,y)\mapsto(u,v)\) has invertible Jacobian at \((\pi/4,\pi/4)\), with diagonal entries \(1/\sqrt2\). To exclude a polynomial relation in \(x,y,u,v\), take a ray with coordinates of irrational ratio and with the leading homogeneous coefficient of each active monomial nonzero on its direction. By real analytic continuation the relation holds along the entire ray. After dividing by the highest coordinate degree, torus density forces a nonzero polynomial in \(u,v\) to vanish on their full periodic image, which contains an open subset of \(\mathbb R^2\). This is impossible.

Thus even exact algebraic independence on the whole shell is compatible with two closed separated Lipschitz walls and a regular incident field. The one traveling plane supplies the specific two asymptotic oscillations (3). Passing (4) leaves the exterior Cauchy matching problem open.

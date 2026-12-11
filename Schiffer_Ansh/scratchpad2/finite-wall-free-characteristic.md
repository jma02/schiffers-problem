# A joint complex zero reaching one wall with a free second characteristic forces an analytic arc

Let \(K\) be any bounded planar \(C^2\) sound-soft obstacle with connected exterior \(E\), \(k>0\), and one prescribed traveling incident wave. Use independent characteristic coordinates \(z=x+iy,\ w=x-iy\) and write \(E^*=\{\bar z:z\in E\}\). Continue the two real quadratures of the total field together in \(E\times E^*\), starting at the physical graph \(w=\bar z\).

**Theorem.** Suppose a nonconstant path of joint zeros tends to \((z_0,w_*)\) with \(z_0\in\partial K\) and \(w_*\in E^*\). Every relative neighborhood of \(z_0\) in the wall contains a nonempty real analytic open subarc. The interchanged result holds as well. In particular on a wall patch with no analytic subarc, a complex zero curve cannot exit through one coordinate of that patch with the other coordinate still free. No approach rate, analytic parametrization at the endpoint, or fixed global logarithmic sheet is assumed.

The two component solutions are denoted by \(U=(U_1,U_2)^T\), real on the physical graph. Their equation is \(U_{zw}=-pU\), \(p=k^2/4>0\). This wall statement complements the [escape test at infinity](unrestricted-positivity.md).

## 1. A second zero graph up to a wall interval

The convergent tail stays on one local sheet in a small exterior half-patch at \(z_0\) times a disk about \(w_*\). Each component and its first derivatives admit continuous extensions to the \(z\)-edge. More generally one may fix a local exterior \(z\)-patch and use the universal cover in \(w\), taking as base the physical sheet near the conjugate wall and as remote point whichever lift of \(w_*\) gives the sheet of the path. Here and below a bounded continuation region in this cover can include a short arc of the physical edge. This prescription works because the outgoing single layer and its reflected conjugate have only the logarithms of \(z-y\) and \(w-\bar y\) as multivalued terms, for source points \(y\in\partial K\). A change of branch in either variable adds the corresponding integer period to the same sum of logarithms. For several components a path in the second coordinate can realize the requisite winding numbers around the individual conjugate components.

For details, use the order-zero Bessel series to write the layer kernel as an entire function of \((z-y)(w-\bar y)\) plus another entire function of that product times the sum of the two logarithms. On bounded patches each logarithm is locally integrable against the wall conormal uniformly up to one side of the wall. Its derivative contributes a Cauchy integral with Hölder density, continuous up to that side. Indeed the conormal is Hölder by boundary \(C^{1,\alpha}\) regularity, and the coefficient multiplying \(1/(z-y)\) can be replaced by its value at \(z=y\) modulo a smooth kernel, and likewise for the second variable. This proves the asserted joint boundary regularity even when both variables approach their respective walls. The mixed derivative extends as \(-pU\).

For each fixed \(z\) up to that edge, \(U_1(z,\cdot)\) is nontrivial on every open free patch. Continue in \(w\) to infinity in a fixed sector on a fixed branch. The layer terms are bounded by \(\exp(C\sqrt{|w|})\) after increasing \(C\), by the Bessel series, the integrability of the fixed logarithm and bounded source support. The incident cosine grows as \(\exp(c|w|)\) on a suitable ray. The same reasoning with the variables reversed precludes \(U_1(\cdot,w)\equiv0\) for a fixed free \(w\).

Choose a small circle about \(w_*\) isolating the finite-order zero of \(U_1(z_0,\cdot)\). At all nearby \(z\) up to the edge this circle is zero-free. The roots inside are encoded by a monic polynomial via contour integrals of \(w^j U_{1,w}/U_1\) and Newton's identities. Its coefficients are holomorphic in the exterior half-patch and \(C^1\) up to the boundary. The product of the values of \(U_2\) over these roots, counted with multiplicities, is holomorphic there, for instance by holomorphic matrix calculus on the companion matrix. The path with a continuum of \(z\)-values makes this product identically zero. The projection cannot be locally constant throughout the tail since it approaches the edge from the open exterior.

On a smaller open boundary interval the distinct roots can be followed separately as holomorphic graphs, \(C^1\) up to that interval. Indeed let \(d\) be the maximum distinct-root count on the open patch. The determinant of the \(d\)-by-\(d\) matrix of root power sums in orders \(i+j,\ 0\le i,j<d\), is nonzero somewhere by the Vandermonde formula with the positive multiplicities. It cannot vanish on a whole edge interval, by one-sided uniqueness (extend the zero boundary value by zero, or flatten the edge conformally). At a boundary point where it is nonzero there are exactly \(d\) distinct roots by continuity. Isolate each by a contour. Each cluster remains a single distinct root and the cluster mean gives its graph. The product identity selects one graph
\[
                         U(z,T(z))=0 .                           \tag{1}
\]
This construction works arbitrarily near \(z_0\).

The graph is nonconstant by the preceding growth test. On a further interval \(U_w(z,T(z))\ne0\). Otherwise \(U_{1,w}\) would vanish identically along the graph by one-sided uniqueness. Along a nonconstant regular part the first component would have zero Cauchy data on a noncharacteristic holomorphic curve, impossible by the analytic equation. Also on a smaller interval \(U_w(z,\bar z)\ne0\) on the physical sheet by boundary Cauchy uniqueness. The two physical conormals are real and their projective ratio is never constant on any regular interval. A constant ratio would make a nonzero real quadrature have zero Cauchy data and then vanish throughout the exterior, contradicting its traveling incident asymptotics.

## 2. A characteristic evolution with two zeros

Use a local conformal coordinate \(\tau\) taking real values on the edge. Let \(g(\tau)\) map an upper half-disk to the free \(w\)-side of the conjugate physical arc, with \(C^1\) boundary values and nonvanishing derivative. Such a coordinate follows from local harmonic flattening with Hopf's lemma on a smooth auxiliary subdomain with the given \(C^2\) boundary arc. Write \(z(\tau)=\overline{g(\bar\tau)}\) in the **lower** half-disk and \(Z(\tau)=T(z(\tau))\) there. At first only their real-axis values will be used. Use on the \(w\)-cover the physical lift of \(g\) and the remote lift of \(Z\).

For real \(\tau\) put \(Y(w)=U(z(\tau),w)\), suppressing \(\tau\) in the notation. Set
\[
 q=Y_w(g),\qquad r=Y_w(Z),\qquad H=\int_g^Z Y(w)\,dw .
\]
Both \(Y(g)\) and \(Y(Z)\) vanish. Integrating \(U_{zw}=-pU\) in \(w\) and differentiating the two zeros gives the exact identities
\[
 \frac{dY(w)}{d\tau}=-qg'-p z'\int_g^w Y(v)\,dv,\qquad
                  r Z'=qg'+p z'H .                              \tag{2}
\]
All vector products below are complex bilinear. We show on some interval that (2) determines \(z',Z'\) analytically from \(Y,Z\) and quantities already available from the upper half-disk.

* If \(r,H\) are independent at some point, solve the two linear equations in (2) there and nearby.
* Suppose they are dependent throughout. Since \(g'\ne0\), \(q,r\) are then collinear. Choose the component labels so that \(q_2 r_2\ne0\) on a smaller interval. There
  \[
                    e=\frac{r_1}{r_2}=\frac{q_1}{q_2}
  \]
  is real since the physical derivatives are the two real conormals times the same nonzero complex factor. The first ratio is holomorphic in the lower half-disk. Thus \(e\) extends through the interval by Schwarz reflection, and \(e'\ne0\) on a smaller interval by the nonconstant projective ratio. At the secondary zero the equation gives \(U_{zw}=0\), hence
  \[
        Z'=\frac{e' r_2}{Y_{1,ww}(Z)-eY_{2,ww}(Z)} .
  \]
  The denominator is nonzero since \(e'r_2\ne0\). If \(H\) is nonzero somewhere, solve one component of (2) there for \(z'\).
* Finally suppose \(H=0\) throughout this last interval. Differentiating that identity and using (2) gives
  \[
            0=-(Z-g)qg'-p z'\int_g^Z(Z-w)Y(w)\,dw .
  \]
  The first term is a nonzero vector since \(Z\) lies strictly on the free side and \(g\) is on the wall. Thus some component determines \(z'\). Integration by parts here uses the base coordinate \(w\) and its differential on the cover, and works along any chosen lifted path.

## 3. Continuing the physical boundary

In each case the differential identities for \((Y,z,Z)\) give a locally well-posed holomorphic ODE on the **upper** half-disk with continuous coefficients up to its real diameter. The following details justify this when \(Y\) is an unknown function and one evaluation is on the edge. Take a small simply connected bounded continuation region in the \(w\)-cover joining the two lifts, with the short physical arc in its boundary and the remote point strictly inside. For instance thicken a simple joining path and include a small one-sided \(g\)-chart at the initial end. Use the Banach norm \(\sup|Y|+\sup|Y_w|\) of functions holomorphic inside and \(C^1\) up to the closure. The primitive from a fixed basepoint is bounded in this norm by path lengths on the fixed region. Subtract its value at \(g\) to obtain the integral in (2). Evaluation of \(Y_w\) at \(g\) is bounded and continuous for each \(Y\), and interior evaluations including \(Y_{ww}(Z)\) are holomorphic in the function and in \(Z\), by Cauchy estimates. All denominators stay separated from zero near the chosen initial data. The field in (2) is jointly continuous up to the diameter, uniformly locally Lipschitz in the unknowns, and holomorphic in the open half-disk. The actual boundary family is differentiable in the indicated norm by the joint first-derivative regularity and the mixed equation.

Starting at a real point, Picard iteration by integration on straight segments in a sufficiently small closed upper half-disk gives a continuous solution holomorphic in its interior. Holomorphy of each primitive follows by moving the initial point slightly inside and taking a locally uniform limit. Uniqueness of the real-axis ODE identifies the traces with the original family. In particular \(z(\tau)\) now continues from the lower half-disk across the real interval by gluing continuous holomorphic functions. Its derivative on that interval is nonzero, so the corresponding physical wall arc is real analytic. This proves the theorem.

**Scope.** This obstruction permits a second zero to escape simultaneously to two wall coordinates, to approach a wall and infinity together, or to meet an analytic arc. It does not assert that a competing wall must supply a path ending with just one free finite characteristic. The argument uses both independent quadratures at the same wave and the nonzero Helmholtz coupling in the last case.

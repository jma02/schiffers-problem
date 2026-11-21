# Smooth Dirichlet wall germs at singular nodal points

## Experiment 1. Test a single marked point on each boundary component

Let \(K\subseteq D\) be admissible obstacles with identical single-plane-wave sound-soft data. Their common exterior is \(E_D\), hence \(u_D=u_K\) there. Suppose \(p\in\partial D\setminus\overline K\). A whole ball about \(p\) lies in \(E_K\). By continuity \(F=\Re u_K\) vanishes on the entire germ of \(\partial D\) there. It is a nonzero real-analytic germ: if it vanished on a ball, unique continuation on \(E_K\) and the oscillating incident real part at infinity would contradict each other.

In rotated affine coordinates a \(C^\infty\) wall germ is the graph \(x_N=f(x')\). Malgrange's Chapter VI, Proposition 3.11 states that a smooth manifold germ contained in a real-analytic set germ of equal dimension agrees with one of its irreducible analytic components. His Example 3.11.2 applies this directly to a nonzero analytic germ \(F\) satisfying \(F(x',f(x'))=0\). There is no regular-point hypothesis on \(F^{-1}(0)\). Thus the embedded wall is analytic at \(p\), even when \(\nabla F(p)=0\) or when other nodal sheets intersect the wall. The graph over its tangent plane is analytic by projection and the analytic inverse-function theorem. [Malgrange, *Ideals of Differentiable Functions*, Ch. VI §3, Prop. 3.11 and Ex. 3.11.2](https://mathweb.tifr.res.in/Documents/Publications/Studies/SM_03-Ideals-of-Differentiable-Functions.pdf)

It follows that every smooth nonanalytic germ marked on \(\partial D\) lies in \(\partial K\). Nesting ensures same-sided exposed contact there. Applying the [Dirichlet contact theorem](cusp.md) to one such point on every connected component of \(\partial D\) gives \(\partial D\subseteq\partial K\). If \(D\setminus\overline K\) contained a point, a path from that point to infinity in the connected exterior of \(K\) would have to cross \(\partial D\subset\partial K\). Regular openness now gives \(K=D\). This conclusion only needs smoothness in neighborhoods of the marked points, with the ordinary \(C^2\) regularity elsewhere. Combining it with the [connected exterior nonzero-set criterion](connected-field.md) supplies the nesting premise.

**What worked.** The result controls the germ at the marked point itself. It neither assumes an analytic normal derivative nor requires the entire analytic zero set to be a manifold. Both the nontrivial analytic germ and vanishing on a full boundary germ are essential; a merely one-sided solution with zero boundary trace has no such consequence.

**Where the local test stops.** At a marker already on \(\partial K\) there may be no two-sided analytic continuation. Local agreement of the obstacles in that case comes from the separate contact theorem. If new markers are needed on several unmarked components, planting them deforms each of those components.

## Experiment 2. Remove smoothness at the planar markers

In \(N=2\), a \(C^1\) embedded curve germ everywhere nodal for a nonzero real Helmholtz solution \(F\) on a neighborhood of \(p\) is analytic, including at critical zeros. Translate \(p\) to the origin and let \(m\) be the vanishing order of \(F\). Its leading homogeneous term is harmonic, by the equation. In signed polar coordinates the convergent Taylor expansion gives a real-analytic function
\[
 H(s,\theta)=s^{-m}F(s\cos\theta,s\sin\theta),\qquad
 H(0,\theta)=A\cos(m\theta)+B\sin(m\theta)
\]
with \(A,B\) not both zero. The tangent direction \(\theta_0\) to the curve is a root of \(H(0,\cdot)\), and it is simple. The analytic implicit function theorem gives the unique nearby root \(\theta=\theta(s)\) for signed \(s\) near zero. On both sides of \(p\), the \(C^1\) curve can be expressed with signed radius so that \(\theta\to\theta_0\). Hence it lies in this one regular analytic parametrized arc and agrees with its whole germ, by local projection onto the tangent line.

**What worked.** This proves the one-marker-per-boundary-component conclusion in the plane directly for admissible \(C^2\) walls with a nonanalytic point on each component. It also justifies arbitrary finite-order or smooth nonanalytic markers there.

## Experiment 3. Test finite differentiability for the higher-dimensional scalar lemma

Every \(N\ge3\) and \(k>0\) admit a real-analytic scalar solution of Helmholtz with an embedded separating nodal graph of any prescribed finite differentiability which fails to be analytic at the origin. This distinguishes the planar argument from the general local theorem.

Write \(x=(y,z)\), \(\rho=|y|\), and take an integer \(M\ge5\). Use the real homogeneous harmonic polynomials
\[
 H_3=z\big(\rho^2-(N-1)z^2/3\big),\qquad P_M(y)=\Re(y_1+iy_2)^M .
\]
Here \(\Re(y_1+iy_2)^M\) denotes the real part of the full \(M\)-th power. For each degree \(\ell\), let \(A_\ell(s)=\sum_{j\ge0}b_js^j\) with \(b_0=1\) and \(b_{j+1}=-k^2 b_j/[2(j+1)(2\ell+N+2j)]\). Direct differentiation shows that
\[
 F=A_3(|x|^2)H_3+A_M(|x|^2)P_M
\]
solves Helmholtz and is real analytic. Put \(y=\rho\omega\), \(z=\rho^{M-2}v\). Dividing \(F\) by \(\rho^M\) gives a real-analytic function of \((\rho,\omega,v)\) that at \(\rho=0\) equals \(v+P_M(\omega)\). By compactness of the sphere and the implicit function theorem there is a uniform small interval on which the zero graph is \(z=\rho^{M-2}v(\rho,\omega)\) with \(v\) analytic in these polar variables. Its derivatives in \(y\) of order \(j\le M-3\) are \(O(\rho^{M-2-j})\) off zero. By extension and induction those derivatives are continuous at the origin. The graph is \(C^{M-3}\) there.

If the graph were \(C^{M-2}\), its leading homogeneous term would be a polynomial. The directional limit instead gives \(-\rho^{M-2}P_M(\omega)=-P_M(y)/|y|^2\). Divisibility by \(|y|^2\) fails already after restricting to the \(y_1,y_2\) plane, as substitution \(y_2=i y_1\) in the complexified polynomials shows. Thus the graph fails to be \(C^{M-2}\). Taking \(M\) arbitrarily large tests every fixed finite regularity. Its differential as a graph is regular, while \(F\) has a critical zero of order three.

**What worked.** Malgrange applies in every dimension with a \(C^\infty\) marker. In \(N\ge3\), this scalar local argument cannot cover arbitrary nonanalytic \(C^2\) markers. The example is a local scalar solution and makes no scattering nonuniqueness claim.

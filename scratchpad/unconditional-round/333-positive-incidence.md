# How much of a returning positive illumination can come from one direction?

Fix two distinct bounded sound-soft solids at the same positive wavenumber. Write
\(A(\omega)=F_1(\cdot,\omega)-F_2(\cdot,\omega)\) for the difference of their full complex plane-wave patterns, in \(Y=L^2(S^{n-1})\). A finite nonnegative angular measure \(\mu\) illuminates the pair with the field \(\int e^{ik\omega\cdot x}d\mu(\omega)\). All its amplitudes have the same phase at the chosen spatial origin. Use the same origin in every calculation below. Set
\[
 \alpha(d)=\max\{\mu(\{d\}):\mu\ge0,\ \mu(S^{n-1})\le1,\
                                \textstyle\int A(\omega)d\mu(\omega)=0\}.
\]
The zero illumination is allowed. A value of one means that the single prescribed plane at \(d\) itself gives equal patterns. A value \(0.3\), for example, means that at most 30 percent of any returning positive illumination can come from \(d\). Rephasing the origin can change these intermediate fractions. Whether the fraction is one is independent of origin.

The maximum exists. If \(\mu_j\) converge weakly and \(d_j\to d\) with \(\mu_j\ge a_j\delta_{d_j}\), \(a_j\to a\), positivity tested against nonnegative continuous functions gives \(\mu\ge a\delta_d\). Returning subprobabilities are weakly compact, since \(A\) is continuous and testing its integral against a fixed receiver is a continuous scalar constraint. In particular \(\alpha\) is upper semicontinuous. For a fixed pair that separates every plane there is a strict upper bound less than one, common to all directions. This asserts a margin for that pair.

## All directions share one mass budget

Let \(r\) be the real dimension of the span of the returning positive measures. It is at most the complex multiplicity of \(k^2\) in any fixed nonempty connected region of disagreement: matched incoming distributions inject into its complex Dirichlet eigenspace, and linearly independent real measures remain independent upon complexification. This works at crossing walls as well. [Discrepancy injection](320-agreement-jet.md)

There is one positive measure \(\lambda\) of mass \(r\) such that **every** returning positive subprobability satisfies \(\mu\le\lambda\). When \(r=0\) take \(\lambda=0\). Otherwise choose \(r\) returning probabilities of largest absolute determinant in any real coordinates on their span. The normalized set is compact in this finite-dimensional space: weak convergence and ordinary coordinate convergence agree there. A nonzero determinant is available by definition. Writing any further returning probability in this basis, replacing one column bounds the absolute value of its coefficient by one. Positivity of each basis measure thus gives domination by their sum, including for subprobabilities by scaling. Consequently
\[
               \sum_{d\in S^{n-1}}\alpha(d)\ \le\ r .
\]
Here the sum is the supremum over finite subsets. Only finitely many directions can carry a specified positive fraction, even if the illumination is allowed an arbitrary diffuse part. For any \(\epsilon>0\) at most \(\lfloor r/\epsilon\rfloor\) directions can carry fraction \(\epsilon\) or more.

## Finite tests with the pressure inside a proposed outer wall

For the following way to calculate the bound assume strictly nested smooth solids \(K\Subset W^\circ\) with connected shell and connected outer interior. Center the incident phases at a point inside \(W^\circ\), denoted by zero. For \(v\) in the complex Dirichlet eigenspace of \(W^\circ\setminus K\) at \(k^2\), let \(H_v\) be the interior outgoing single layer on the outer wall of its conormal. This is an analytic field depending linearly and injectively on \(v\). When \(H_v\) is the incident field on an interior ball, the exterior layer and the shell state glue to the matching scattering solutions. Conversely every returning measure supplies such a \(v\). [Interior layer and proof of both implications](../finite-list-interior-layer-test.md)

For multi-indices \(\beta\) form the linear readings
\[
 m_\beta(v)=(ik)^{-|\beta|}\partial^\beta H_v(0),\qquad
 M_L(v)=(m_{\gamma+\kappa}(v))_{|\gamma|,|\kappa|\le L},\qquad
 q_L(d)=(d^\gamma)_{|\gamma|\le L}.
\]
For each fixed \(d\), maximize \(a\ge0\) over \(a,v\) with
\[
 0\le m_0(v)\le1,\quad m_\beta(v)\in\mathbb R\ (|\beta|\le2L),\qquad
               M_L(v)-a\,q_L(d)q_L(d)^{\mathsf T}\succeq0.       \tag{1}
\]
Denote the supremum by \(\alpha_L(d)\). This semidefinite problem uses derivatives of one layer per eigenspace basis element. Its order can grow without adding any new obstacle scattering experiments. One can discard polynomial redundancies from \(|\omega|^2=1\).

For all sufficiently large \(L\) the supremum is attained. The bounds decrease to \(\alpha(d)\) and
\[
        \lim_{L\to\infty}\max_{d\in S^{n-1}}\alpha_L(d)
                       =\max_{d\in S^{n-1}}\alpha(d).              \tag{2}
\]
In particular the finite problem at some order gives a strict bound below one simultaneously for all directions if the pair separates all individual planes. The bound may be much smaller than one despite the presence of exactly matching positive illuminations.

To prove these claims first note that a returning measure with an atom of mass at least \(a\) makes (1) hold by integrating squares against \(\mu-a\delta_d\). Helmholtz gives the sphere relations \(\sum_jm_{\beta+2e_j}=m_\beta\). The principal squares of \(M_L\) are nonnegative. The relations imply \(m_{2\gamma}\le m_0\le1\) for \(|\gamma|\le L\), by descending from a child monomial to its parent. Cauchy–Schwarz now bounds every \(|m_\beta|\le1\) through degree \(2L\). On the finite-dimensional shell space a finite jet of \(H_v\) at zero is injective, since all jets together are injective by analyticity. Once (1) includes this finite jet, its bounds put \(v\) in one fixed compact ball. The feasible sets with \(d\) also variable are then compact and nested.

At an infinite-order feasible limit \((v,a,d)\), apply the moment functional \(m_\beta(v)-a d^\beta\) to real polynomials. It is positive on squares and vanishes on multiples of \(1-|x|^2\). For completeness, the square seminorm gives a Hilbert space after taking the quotient and completing. Multiplication by every coordinate is a well-defined contraction since the sum of the squared norms of all coordinate multiples of a polynomial equals its squared norm. The resulting bounded commuting selfadjoints satisfy \(\sum_j X_j^2=I\). Their joint spectral measure in the constant-polynomial vector gives a positive measure on the unit sphere with exactly the residual moments. Adding \(a\delta_d\) gives total mass \(m_0(v)\le1\). Its entire incident wave has the same Taylor coefficients as \(H_v\), hence agrees on an interior ball and returns. The same argument applies to any convergent subsequence of optimizers with varying directions, which proves (2). If the eigenspace vanishes the only feasible mass is zero.

## A receiver certificate for crossing pairs and approximate equality

This version works for any pair in the finite-list theorem without a shell-layer construction. Fix a proposed fraction \(0<a\le1\). Let \(C\) be the set of all integrals of \(A(\omega)\) against probability measures on the incoming sphere. This is its compact convex hull in \(Y\): uniform finite-rank approximation of the continuous pattern map on the compact sphere upgrades weak convergence of the measures to norm convergence of their integrals. The possible pattern differences for a probability with atom at least \(a\) at \(d\) form precisely \(aA(d)+(1-a)C\). Their minimum norm is
\[
 \eta_a(d)=\max_{\|q\|_Y\le1}
   \bigg[a\,\Re\langle q,A(d)\rangle+
       (1-a)\min_{\omega\in S^{n-1}}\Re\langle q,A(\omega)\rangle\bigg].
                                                                    \tag{3}
\]
Project zero onto the compact convex set to get the maximizing receiver, taking zero when the minimum distance vanishes. Normalization shows \(\eta_a(d)>0\) exactly when \(\alpha(d)<a\). This strict margin rules out all such illuminations with a predicted pattern difference smaller than the margin. Any strict lower bound below \(\eta_a(d)\) can be witnessed by a finite spherical-harmonic receiver, by approximating \(q\) and using \(\sup_\omega\|A(\omega)\|<\infty\); when normalizing the receiver use norm at most one. For a compact set of directions where all the distances are positive, one finite bank suffices by continuity and compactness. Formula (3) uses forward calculations for the proposed pair. The original measured column alone does not supply \(A(\omega)\) at other incidences.

## Exact finite calculation on two analytic walls

For the two planar analytic walls constructed from the annular nodal domain of \(\cos x\cos y+t(\cos(\sqrt2x)+\cos(\sqrt2 y))\), \(t>0\) sufficiently small, the entire returning space is one-dimensional. Calibrate at the origin of that formula. Its positive unit generator has four diagonal atoms of mass \(1/[4(1+2t)]\) and four axial atoms of mass \(t/[2(1+2t)]\). This gives \(\alpha\) at all eight directions and zero everywhere else. The sum bound is exactly one. [Construction of the walls and the shell ground state](333-atomic-control.md)

For this pair, (1) with polynomial degree four already recovers **every** value of \(\alpha\) exactly. On the unit circle use the equivalent Laurent basis of degrees \(-L,\ldots,L\), the same complexified polynomial space as restrictions of real-coordinate polynomials through degree \(L\). At \(L=4\) it interpolates arbitrary values on the eight equally spaced nodes, by Vandermonde invertibility. The Laurent polynomial \(z^4-z^{-4}\) vanishes exactly at those eight points of the circle. Testing its square modulus forces \(a=0\) at every other direction. At an actual node test an interpolant which is one there and zero at the other seven; this bounds \(a\) by that node's mass, which is attained. At \(L=3\) the Gram matrix is positive definite since a nontrivial Laurent polynomial of degrees \(-3,\ldots,3\) cannot vanish at eight points. Thus a small positive \(a\) passes (1) even off the support. Degree four is the first exact order for the full function in this example. At degree one, fourfold symmetry makes the three Laurent modes orthonormal for the returning probability. Equation (1) already bounds the fraction by \(1/3\) in **every** direction. [Exact symbolic check](333-positive-incidence.py)

The choice \(t=1/4096\) works explicitly, giving diagonal fraction \(512/2049\) and axial fraction \(1/8196\). Here are estimates ensuring that the nodal annulus in the construction persists all the way to that \(t\). Around each of its twelve grid crossings take the coordinate square of half-width \(b=1/8\). In a cell away from its edge strips the unperturbed absolute pressure is at least \(\sin^2 b>2t\). On an edge strip outside the crossing squares the transverse derivative has absolute value at least \(\sin b\cos b>\sqrt2\,t\) before perturbation, preserving a unique transverse zero. In each crossing square the unperturbed field is \(\pm\sin u\sin v\) in centered coordinates. If \(J\) is its signed off-diagonal Hessian at the center, the perturbed Hessian stays within \(b^2+2t+1-\cos^2 b<1/16\) of \(J\) in the row-sum norm. The map \(y\mapsto y-J^{-1}\nabla P_t(y)\) contracts that square into itself, since its displacement at the center is at most \(\sqrt2\,t\). Its unique fixed point is a saddle within \(2t\) of the center in the maximum norm. Its value differs from \(t\) times the perturbing profile at the old crossing by at most \(10t^2\), using \(|\sin u\sin v|\le4t^2\) and the first derivative bound for the perturbation. The central profile values are below \(-1\), and the outer ones exceed \((\sqrt3-\sqrt2)/2>1/8\), by the angles in the construction and \(3\pi/\sqrt2-2\pi<\pi/6\). Thus along \(0<t\le1/4096\) the zero set never meets a critical point in these squares and crosses their sides transversely away from corners. The signs and the connected arcs cannot change as \(t\) increases from a small positive value: on any compact positive parameter interval the implicit-function charts give an isotopy of the regular arcs with their transverse ends on the square sides. This preserves the four bands forming the annular nodal domain. [Rational bounds and Fourier calculation](333-positive-incidence.py)

For the unconditional problem the remaining claim is \(\alpha(d)<1\) for every pair of distinct admissible solids and every direction. The finite tests identify what a strict certificate would require on a given pair. The simple-shell example shows that an order-zero positive source can return with a substantial atom. It leaves open the value one on a shell of higher multiplicity.

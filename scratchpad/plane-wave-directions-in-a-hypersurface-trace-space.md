# Finite jets of plane waves on a hypersurface

Let \(W\) be a smooth complex hypersurface germ at \(p\in\mathbb C^n\), \(n\ge2\). Denote its Taylor jets of order \(N\) by \(J_N=\mathcal O_{W,p}/\mathfrak m_p^{N+1}\). For \(k>0\) and a complex subspace \(L\subset J_N\) of dimension at most \(h\), consider the real unit directions
\[
 A_N(L)=\{d\in\mathbb S^{n-1}: j_N(e^{ikd\cdot(z-p)})\in L\}.
\]
The factor used to center the exponential has no effect on membership in a linear subspace. The order \(N=h^2\) gives the explicit elementary bound
\[
       |A_{h^2}(L)|\le \big(\max(4,2h^2)-1\big)^{\min(h,n)}
       \qquad(h\ge1).
\]
If the directions have affine hull of dimension at most two, the bound improves to \(2h^2\). For \(h=0\) the set is empty. For some finite order \(N_*(h)\), independent of \(n,k,W,p\), the sharp bound is \(2h\).

## An explicit jet order

Translate \(p\) to zero. In any local analytic chart of \(W\) based at zero, the jet coefficients of the exponential are polynomials in \(d\) of degrees at most \(N\). Annihilating linear functionals of \(L\) supply finitely many polynomial equations, so \(A_N(L)\) is real algebraic and compact.

Suppose \(A_N(L)\) contains a nonconstant regular real-analytic arc \(\gamma(t)\). Its tangent directions at two parameters are linearly independent over \(\mathbb R\), since an arc all of whose tangents are parallel lies in a line, and a line meets the sphere in at most two points. At either parameter the derivatives of orders \(0,\ldots,h\) of the jet-valued curve lie in \(L\) and are linearly dependent. Factor out the invertible exponential jet from such a dependence. The result is a polynomial \(P(z)\) vanishing in \(J_N\) whose top homogeneous term is a nonzero multiple of \((\dot\gamma(t)\cdot z)^m\), where \(1\le m\le h\) is the highest derivative in the dependence. Indeed the \(m\)-th derivative of the exponential divided by the exponential has top term \((ik\dot\gamma(t)\cdot z)^m\), and the zeroth jet is a unit.

This gives two polynomials \(P_1,P_2\) with top forms powers of independent linear forms. Choose a complex two-plane through zero on which these linear forms are independent and which is transverse to \(W\). Both choices impose nonempty open conditions in the Grassmannian. The restrictions of \(P_1,P_2\) to the two-plane have relatively prime top forms and hence no common polynomial factor. Their local intersection length at zero is at most \(\deg(P_1)\deg(P_2)\le h^2\) by plane Bézout. The slice of \(W\) is a smooth curve germ. Restriction to that curve gives a surjection from the local intersection algebra to \(\mathbb C\{s\}/(s^{N+1})\), because both polynomials vanish to that order on the curve and any curve parameter extends holomorphically to the plane germ. Thus the length is at least \(N+1\), a contradiction when \(N=h^2\). An infinite semialgebraic set contains a regular analytic arc, so \(A_N(L)\) is finite.

To count the isolated points, first let \(t\) be the dimension of their real affine hull. Their constant-normalized first-jet differences lie in a complex subspace of \(T_p^*W\) of dimension at most \(h-1\). Their ambient frequency differences span a \(t\)-dimensional complex space, since the differences are real. Restriction to \(T_pW\) loses at most one dimension. Thus \(t\le\min(h,n)\).

In this real affine hull let \(F\) be the sum of squares of the sphere equation and of the real and imaginary parts of the jet equations. Its degree is at most \(D=\max(4,2h^2)\) and its real zeros are isolated strict minima. If \(t>0\) and the set is nonempty, choose small disjoint closed balls around its zeros. For every sufficiently small real \(v\), the function \(F(x)-v\cdot x\) has an interior minimum in each ball by the strict boundary gaps. Hence the complex polynomial map \(\nabla F:\mathbb C^t\to\mathbb C^t\) is dominant, since its image contains a real open ball. Its general fibers are finite. Choose a real \(v\) in this ball outside the proper complex exceptional locus. Affine Bézout bounds the number of points of the fiber by \((D-1)^t\), proving the first bound. For \(t\le1\) the sphere already gives at most two points. For \(t=2\) its section in the affine hull is a circle. At least one jet equation is nonzero on this circle since the joint zero set is finite. Its trigonometric degree is at most \(N\), and it has at most \(2N\) zeros.

## The sharp count at order \(2h\) on noncharacteristic walls

Assume the complex normal covector \(\xi\) of \(W\) satisfies \(\sum_i\xi_i^2\ne0\) at \(p\), as on the complexification of every regular real wall. If \(M=2h+1\) distinct directions had jets in \(L\) through order \(N=2h\), let \(V\) be the span of their ambient exponentials. Then \(\dim V=M\), and the ambient \(N\)-jet at \(p\) is injective on \(V\). Indeed the directional derivatives of orders \(0,\ldots,M-1\) on one line with all \(d_j\cdot v\) distinct form an invertible Vandermonde matrix, up to nonzero factors.

Choose a constant direction \(\nu\) transverse to \(W\). Ambient differentiation \(\partial_\nu\) preserves \(V\). Hence
\[
    u\longmapsto (j_N(u|_W),j_N((\partial_\nu u)|_W))
\]
has rank at most \(2h\) on \(V\), giving a nonzero \(u\) in its kernel. Its full ambient \(N\)-jet is zero. To see this, straighten \(W\) along \(\nu\), so both the tangential jet and the jet of the first transverse derivative vanish. The coefficient of the pure second transverse derivative in the transformed Helmholtz equation is nonzero. Successive differentiation of that equation recovers derivatives with two or more transverse differentiations, in increasing order of transverse degree through total order \(N\), from the vanishing data. This contradicts ambient jet injectivity. The proof also applies to jets of real \(C^{2h}\) hypersurfaces. Thus every \(2h+1\) distinct prescribed directions suffice for real hypersurface exclusion by elementary constant-coefficient PDE alone.

## The sharp count at a dimension-independent jet order

The exact restrictions of any \(M\) distinct real unit plane waves to any complex hypersurface germ span at least \(\lceil M/2\rceil\) dimensions. This also holds for any nonzero common frequency \(k\) by scaling. An elementary proof uses Helmholtz Cauchy uniqueness at noncharacteristic points and null tangent lines on characteristic hypersurfaces. An affine hyperplane with \(h\) reflected pairs attains the bound. A second proof using the differential Ax theorem and a Newton edge gives the exact minimum rank for each directional configuration. [Elementary restriction theorem](plane-wave-restriction-rank.md) · [Configuration-dependent rank](exact-plane-wave-rank-on-hypersurfaces.md)

Fix \(M=2h+1\). Consider all planar analytic systems
\[
      F_i(u,v)=\sum_{j=1}^M c_{ij}\exp(a_j u+b_j v),\qquad 1\le i\le M.
\]
Allow arbitrary complex parameters \(a_j,b_j,c_{ij}\). Write \(\mathfrak m=(u,v)\) and \(I=(F_1,\ldots,F_M)\) in the planar power-series ring. In parameter space the subsets
\[
 S_N=\{\dim_{\mathbb C}\mathbb C[[u,v]]/(I+\mathfrak m^{N+1})\ge N+1\}
\]
are Zariski closed. The length is the codimension of the span of the truncated monomial multiples of the \(F_i\), whose coefficients are polynomial in the parameters. The sets are nested. If a Hilbert layer \(\mathfrak m^j/\mathfrak m^{j+1}\) of the quotient by \(I\) first vanishes, all subsequent layers vanish by Nakayama. If none has vanished through order \(N\), the length at that order is at least \(N+1\). Consequently membership in all \(S_N\) is equivalent to infinite local length. Noetherianity supplies \(N_*(h)\) for which \(S_{N_*}=\bigcap_N S_N\). In particular an isolated planar zero of any such system has truncated length at most \(N_*\) at that order.

Suppose \(M\) distinct plane waves have jets in \(L\) to order \(N_*\). Choose at least \(M-h\) independent coefficient rows whose linear combinations vanish in the jet space, and let the corresponding entire functions be the defining equations of a spatial analytic germ at \(p\). Their exact common zero germ has complex codimension at least two. Otherwise the row relations on a hypersurface would bound the exact trace rank there by \(h\), contrary to the exact rank theorem. Choose a complex two-plane through \(p\) transverse to \(W\) that intersects this zero germ only at \(p\) locally. For example, the projective line of its directions can avoid the projectivized tangent cone of the zero germ, of dimension at most \(n-3\). The restricted equations have the displayed planar form after centering and padding by zero rows. But the local quotient at truncation \(N_*\) surjects onto the smooth curve jet algebra of the slice of \(W\), of length \(N_*+1\). This contradicts the choice of \(N_*\). Thus the sharp bound holds uniformly at finite order. This argument gives no numerical value of \(N_*(h)\).

## A consequence for preassigned illuminations

For every list of \(2h+1\) distinct directions and any independent constant phase factors, the free plane-wave vector cannot lie in an \(h\)-dimensional complex subspace on any real-analytic hypersurface patch. Such a patch complexifies to a complex hypersurface germ. In particular the inverse image of any such subspace has local real dimension at most \(n-2\). This holds for all spatial translates, all accumulating translation phases and all positive common frequencies. One may therefore use the first \(2h+1\) distinct directions of any preassigned sequence for the free-space part of the far-field localization argument. The interaction with a hard obstacle on bounded spatial sets requires the separate physical argument. [Finite illuminations near compact hard limits](generic-finite-waves-near-arbitrary-hard-limits.md)

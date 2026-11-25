# A radiation test at a double shell eigenvalue

Let \(D_-\Subset D_+\) be two smooth sound-soft candidates with connected exteriors, and let \(C=D_+\setminus\overline{D_-}\) be connected. Use the real Dirichlet eigenspace \(E_C(k^2)\). An analogous restriction argument applies to a smooth Neumann shell. The construction in section 2 is Dirichlet.

## 1. A decaying state uses one of the available dimensions

Suppose \(\dim E_C(k^2)=2\) and the shell admits a nonzero real eigenfunction \(v\) that extends to a real Helmholtz solution on all of \(E_-=\mathbb R^N\setminus\overline{D_-}\), with \(v(x)=o(1)\) uniformly as \(|x|\to\infty\). Then **every** single plane wave distinguishes this pair at the resonant frequency.

Indeed, equal data for direction \(d\) would place the real and imaginary parts of the smaller candidate's total field \(u\) in the shell eigenspace. These functions are independent by unique continuation and the incident asymptotic along the ray \(rd\). In dimension two as an eigenspace they therefore span it. A real linear combination \(v=\alpha\Re u+\beta\Im u\) continues throughout \(E_-\). Along \(rd\) its leading term is \(\alpha\cos(kr)+\beta\sin(kr)\), which can tend to zero only if both coefficients vanish. More generally, even if the eigenspace has higher multiplicity, a collision requires at least two real dimensions beyond the space of all such decaying states. Linear combinations of the latter still decay. The same proof works if decay is replaced by vanishing limiting mean-square mass per unit volume on large balls.

A sufficient special case is a nonzero real shell eigenmode consisting of a finite sum of cylindrical or spherical standing waves and radiating from finitely many internal multipoles in the sense of spatial decay. No Sommerfeld condition is required on this real continuation. In fact a nonzero real solution cannot be purely outgoing on the whole exterior with a homogeneous obstacle condition.

**What worked.** A resonant shell can support just the two real dimensions that a single plane wave needs, yet have no space for its incoming asymptotic. It suffices to continue *one* real eigenfunction to obtain this test. **Where it stops.** Arbitrary pairs of shell eigenfunctions need not have a decaying real combination in the smaller obstacle's exterior. A pointwise linear dependence at a single observation ray for a single phase of the incidence does not supply one.

## 2. Two nested nonsymmetric analytic walls with exact multiplicity two

Here is a construction at any prescribed \(k>0\) of two strictly nested, strictly convex, noncircular analytic planar obstacles. Their shell eigenvalue at \(k^2\) is double, their full patterns coincide for one nonzero smooth Herglotz illumination, and their patterns differ for **every single plane-wave direction**. The outer obstacle has no nonidentity Euclidean symmetry. This tests the radiation criterion without any symmetry orbit of the incident direction.

Initially use the circular annulus \(A_s=\{s<r<1\}\). Write \(\lambda_{n,j}(s)\) for its \(j\)-th radial eigenvalue at angular order \(n\ge0\). At angular order zero this is one eigenfunction per radial eigenvalue. Each positive angular order has both a sine and cosine. Conjugation by \(\sqrt r\) gives the radial Dirichlet operator \(-\partial_r^2+(n^2-1/4)/r^2\) on \((s,1)\). The simple radial eigenvalues are analytic in \(s\) on \(0<s<1\), by the initial-value ODE and the simplicity of each Dirichlet root. They increase strictly with \(n\) by min–max.

Take \(m=13\), and let \(\lambda(s)=\lambda_{0,2}(s)\). At \(s=1/2\), \(\lambda(s)\le16\pi^2<m^2\le\lambda_{m,1}(s)\). The last estimate follows directly from the angular energy term \(m^2/r^2\) in the area-weighted planar form. For \(s\) sufficiently close to 1, \(\lambda(s)>\lambda_{m,1}(s)\); the conjugated operators give lower and upper bounds \(4\pi^2/(1-s)^2-1/(4s^2)\) and \(\pi^2/(1-s)^2+(m^2-1/4)/s^2\), respectively. Choose an isolated sign-changing crossing \(s_0\) and a short closed interval \(I\) containing it in its interior, with opposite signs at the endpoints. At \(s_0\) precisely the radial state and these two angular states occur. Indeed all orders \(n>0\) have their second radial eigenvalue strictly above \(\lambda\), while their first radial eigenvalues are strictly ordered. All other eigenvalues stay separated from the three-mode cluster on a sufficiently small \(I\).

Let \(R_s(r)\) be a real radial eigenfunction at \(\lambda(s)\), smoothly normalized with nonzero radial derivatives at both walls, and let \(\kappa_s=\sqrt{\lambda(s)}\). For a small real \(\epsilon>0\) construct an exact real Helmholtz solution at \(\kappa_s\) of the form
\[
v_{s,\epsilon}(r,\theta)=R_s(r)+\epsilon Z_s(r,\theta).
\]
Use angular orders \(2,3,2m\) for \(Z_s\), with radial terms linear combinations of \(J_n(\kappa_s r)\) and \(Y_n(\kappa_s r)\). Prescribe
\[
Z_s(s,\theta)=-R_s'(s)\,h_i(\theta),\qquad
Z_s(1,\theta)=-R_s'(1)\,h_o(\theta),
\]
\[
h_i=\tfrac15\cos2\theta,\qquad
h_o=\cos(2m\theta)+\tfrac1{10}\cos2\theta+\tfrac1{10}\cos(3\theta+\pi/4).
\]
The radial two-point interpolation systems for those orders are invertible throughout a smaller \(I\) by the spectral separation. By the analytic implicit function theorem two exact zero curves have polar graphs \(s+\epsilon h_i+O(\epsilon^2)\) and \(1+\epsilon h_o+O(\epsilon^2)\), uniformly in \(C^2\) on \(I\). They give nested strictly convex analytic boundaries for small \(\epsilon\). The frequency \(\lambda(s)\) remains an exact shell eigenvalue through this perturbation, with \(v_{s,\epsilon}\) as a pinned eigenfunction.

The shell operator on the orthogonal complement of this pinned vector has an isolated two-eigenvalue cluster near \(\lambda_{m,1}(s)\). For small \(\epsilon\) its two eigenvalues are
\[
\lambda_{m,1}(s)\ \pm c(s)\epsilon +O(\epsilon^2),\qquad
\inf_{s\in I}c(s)>0.
\]
Here are details of the splitting, including the issue at the triple circular eigenvalue. Pull the smooth graph domains back unitarily to a fixed annulus by a radial cutoff interpolation, including the square root Jacobian in the \(L^2\) pullback. The normalized pinned vector varies smoothly in that space. Align its span with a fixed line by a smooth orthogonal change of basis locally in the parameters. The aligned operator restricted to the fixed orthogonal complement has a smooth two-dimensional spectral projection given by a separating resolvent contour. Indeed the pulled-back variational forms depend smoothly on parameters, and the inverse on a contour varies smoothly by the resolvent identity. Projecting the original angular basis into the cluster and orthonormalizing gives a symmetric two-by-two matrix with uniformly bounded second \(\epsilon\)-derivatives. Derivatives of the basis-change terms cancel in its first variation on the unperturbed eigenspace, where the operator acts as a scalar. This remains true at \(s=s_0\), since the pinned vector has already been split off.

For normalized real angular basis functions \(u,v\), the first variation is the boundary integral \(-\int_{\partial A_s}V_\nu\,\partial_\nu u\,\partial_\nu v\), where \(V_\nu=h_o\) at \(r=1\) and \(V_\nu=-h_i\) at \(r=s\). To see the formula directly, the pullback by a deformation field \(X\) gives the difference of the energy and \(\lambda_{m,1}\) times mass variations as the integral of
\[
\operatorname{div}\big((\nabla u\cdot\nabla v-\lambda_{m,1}uv)X
 -(X\cdot\nabla u)\nabla v-(X\cdot\nabla v)\nabla u\big).
\]
At the zero walls its flux is the stated negative boundary product. The sine and cosine states of order \(m\) have the same radial profile \(\psi_s\). Products of their normal derivatives contain only frequencies zero and \(2m\). Only the outer \(\cos(2m\theta)\) remains, producing opposite diagonal entries of magnitude \(c(s)=(\pi/2)|\psi_s'(1)|^2>0\) and zero off-diagonal entry. The uniform expansion follows by diagonalizing the resulting symmetric two-by-two matrix and bounding the operator norm of its Taylor remainder.

For each sufficiently small \(\epsilon>0\), choose the *lower* of these split eigenvalues. Its difference from the pinned \(\lambda(s)\) still has opposite signs at the endpoints of \(I\). Continuity gives a point \(s_\epsilon\) where it equals \(\lambda(s_\epsilon)\). The second split eigenvalue is separated by at least \(\epsilon\inf_I c\), and all remaining states stay separated by the original spectral gap. Thus the full shell eigenvalue has multiplicity **exactly two**. This argument uses a sign change and does not assume that the circular crossing was transversal.

Both constructed boundaries are noncircular. To check symmetry without accidentally prescribing the unknown rotation center, use the area centroid of the outer obstacle, fixed by each of its Euclidean symmetries. Its displacement from the origin is \(O(\epsilon^2)\) since \(h_o\) has zero first angular Fourier coefficient. The radial Fourier coefficients about the centroid in orders \(2,3\) therefore remain \(\epsilon\widehat h_o(2)+O(\epsilon^2)\), \(\epsilon\widehat h_o(3)+O(\epsilon^2)\). Both are nonzero, forbidding nontrivial rotations since 2 and 3 are coprime. Under a reflection about any line through the centroid, a real invariant radial graph must have \(\widehat h(2)^3\overline{\widehat h(3)}^2\) real. The first-order coefficients above make its leading term nonzero purely imaginary. Thus no reflection is possible. For the inner wall the centroid displacement is likewise \(O(\epsilon^2)\) and the nonzero coefficient at order two rules out a circle.

The pinned eigenfunction consists of finitely many real standing cylindrical modes, so its extension across the outer curve decays uniformly at infinity. Its possible singularity at the origin is contained in the smaller obstacle. Section 1 excludes every pure incident direction. To check that this is a physical countermodel for a different illumination, write each of its radial terms as \(aJ_n+bY_n\). The incident term \((a+ib)J_n\) differs from it by an outgoing Hankel wave, since \(aJ_n+bY_n-(a+ib)J_n=-ibH_n^{(1)}\). The resulting finite expansion in regular cylindrical waves is the Herglotz wave of a smooth trigonometric-polynomial angular density. It is nonzero because at least one real pair \((a,b)\ne(0,0)\) occurs. On both zero curves the total field \(v_{s,\epsilon}\) vanishes. The same outgoing expansion in both exteriors gives exactly equal far fields for that Herglotz wave. Finally scale lengths by \(\kappa_{s_\epsilon}/k\) to obtain any prescribed \(k>0\).

**What worked.** Pinning one mode by defining both walls as its zero curves and tuning a second mode within its orthogonal complement achieves exact double resonance while breaking Euclidean symmetry. Its spatial decay then separates the smooth illumination from any individual plane wave. **Where it stops.** The construction deliberately supplies a decaying mode. A general concentric or asymmetric shell could have a two-dimensional eigenspace in which neither real dimension has a decaying extension. The calculation does not settle that possibility.

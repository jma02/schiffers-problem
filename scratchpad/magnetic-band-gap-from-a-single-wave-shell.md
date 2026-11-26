# A finite magnetic flux test for a shell supporting a prescribed traveling wave

Let two strictly nested smooth sound-soft obstacles have the same complex far field for one prescribed traveling plane wave at wavenumber \(k>0\). In their bounded comparison shell the smaller obstacle's physical total has independent real and imaginary parts in the real Dirichlet eigenspace \(E\) at \(k^2\). Independence follows by continuation to the connected exterior and the nondecaying sine and cosine at infinity. The following test works on a proposed smooth connected shell \(C\), or on an individual smooth chamber where the total is nonzero and has zero boundary trace. It places no symmetry condition on the obstacles or incidence.

For any real orthonormal pair \(u,v\in E\) put \(W=u+iv\), \(\rho=|W|\), and

\[
 T(u,v)=\int_{\rho>0}\frac{|u\nabla v-v\nabla u|^2}{u^2+v^2}\,dx,
 \qquad T_E=\min_{u,v\in E\ {\rm orthonormal}}T(u,v)>0 .
\]

Real orthonormalization of the two physical quadratures by a positive-determinant matrix preserves their common zeros and every phase winding. Indeed the induced map on the circle is an orientation-preserving diffeomorphism. The minimum depends only on the specified eigenspace. The integrand is bounded by \(|\nabla u|^2+|\nabla v|^2\). Smooth interior convergence of eigenfunctions under convergence of their coefficients gives lower semicontinuity by Fatou off the common zero set, which has volume zero. Vanishing of \(T\) would make the phase constant on a ball, contradicting independence by continuation. Compactness of the orthonormal frames gives positivity.

**The test.** Suppose first that \(W\) is zero-free inside \(C\). Write its phase as \(e^{ig\theta}\), where \(g\) is the positive generator of its winding subgroup and \(\theta\) is a primitive circle-valued phase. For \(0<t<1\) give the flat complex line bundle on \(C\) the character \(\gamma\mapsto \exp(2\pi i t\operatorname{wind}_\gamma e^{i\theta})\). Let \(\lambda_j(t)\) be its Dirichlet eigenvalues with multiplicity for the ordinary local Laplacian. With \(\delta=\min(t,1-t)\),

\[
 \boxed{\quad
 \lambda_{2g}(t)\ \le\ k^2-
 \frac{1-(1-\delta/g)^2}{4g}\,T_E .
 \quad}                                                        \tag{1}
\]

In a planar annulus the primitive character is the usual magnetic flux through the specified hole, up to reversal, which leaves the spectrum unchanged by conjugation. Half a flux quantum, for example, requires \(\lambda_2(1/2)\le k^2-3T_E/16\) for winding one. This is a fixed-frequency calculation on a proposed geometry. The same index band must lie strictly below the tested energy throughout \(0<t<1\). The previous zero-flux derivative test requires nonzero initial splitting at an exact doublet. The example below satisfies that derivative test and fails (1). [Infinitesimal flux splitting](zero-free-chamber-stream-and-flux.md)

At the **first planar shell resonance** \(k^2=\lambda_2(C)\), there is a version allowing interior zeros. The two-charge theorem gives exactly one positive and one negative phase charge. Each occurs at a wall or at a transverse interior vortex, including the possibility of two vortices and neutral walls. Put any inner-wall charge in its hole, put an outer-wall charge at infinity, and puncture \(C\) at the actual interior vortices. Use flux \(+t,-t\) at the two charges with these conventions. Then

\[
                 \lambda_2(t)\le k^2-
                    \tfrac14[1-(1-\delta)^2]T_E.              \tag{2}
\]

Here the magnetic operator uses its Dirichlet Friedrichs realization at a puncture. In particular both charged walls fix the complete magnetic problem from geometry, with no points to locate. In the other cases winding measurements on any known loop constrain the possible positions, and every proposed placement must satisfy (2). At half flux the signs of the two poles give the same character. No frequency derivative or extra incident field is used. The two-charge classification, including zeros of the boundary conormals, holds for bounded planar \(C^2\) shells with finitely many boundary curves. [Two-charge theorem, sections 6–8](../Schiffer_Ansh/scratchpad/soft-outer-current-first-doublet.md)

## Phase trial spaces with nonintegral holonomy

Put \(M=\int_C \rho^2=2\). On the nonzero fluid the current
\(J=g\rho^2\nabla\theta\) has zero divergence. Testing against a smooth periodic function of \(\theta\), with a cutoff vanishing where \(\rho<\epsilon\) and equal to one above \(2\epsilon\), shows that \(\rho^2|\nabla\theta|^2 dx\) pushes forward to uniform angular measure of total mass \(T(u,v)/g^2\). The cutoff error is bounded by a constant times \(\int_{0<\rho<2\epsilon}|\nabla W|^2\to0\). The winding subgroup is nonzero. Otherwise testing with the arctangent of a global real phase lift and the same cutoff would force a constant phase. [Phase energy identity](../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

For each integer \(m\), the function on the universal cover
\(s_m=\rho\exp(i(m+t)\theta)\) is a section of the same flat bundle. It has finite energy in its local flat trivializations. Multiplication by the cutoff at \(\rho<\epsilon\) approximates it in the form norm, since the differentiated cutoff term is dominated in squared norm by a constant times \(\int_{0<\rho<2\epsilon}|\nabla W|^2\). These approximants vanish near the compact zero boundary, including any punctures in (2), and are approximated by smooth compactly supported sections. This verifies the claimed Friedrichs form domain.

For \(s=\sum_m a_ms_m\) the local amplitude equation
\(-\Delta\rho=(k^2-g^2|\nabla\theta|^2)\rho\) gives

\[
 Q_t(s)-k^2\|s\|_2^2=
    \frac{T(u,v)}{g^2}\sum_m\big[(m+t)^2-g^2\big]|a_m|^2 .
\]

To integrate by parts in this identity, use the test \(\rho|\sum a_m e^{i(m+t)\theta}|^2\) times the cutoff. The squared profile is periodic and the preceding bound removes the cutoff. Products in the polarized angular energy likewise have integral frequencies, so uniform angular measure eliminates every off-diagonal term. The \(2g\) integers with \(|m+t|<g\) have maximum absolute shifted order \(g-\delta\). Their sections are independent since the primitive phase covers the circle. Pointwise Cauchy–Schwarz gives \(\|s\|_2^2\le 2gM\sum|a_m|^2\). The min–max principle gives (1). For (2) the two charges identify this primitive character and give \(g=1\) on the punctured shell. The cutoff proof works there directly.

## The two physical phase charges have a minimum Euclidean separation

At a planar first shell resonance let a **charge carrier** be the point of an actual interior vortex, the closed filled component of a charged inner hole, or the closed unbounded complement of the filled outer wall if it is charged. There are exactly two such carriers. Set

\[
 L_E^2=\sup_{x\in C}\sum_{j=1}^{\dim E}|\nabla e_j(x)|^2
\]

using any real orthonormal eigenspace basis. Smooth boundary regularity makes \(L_E\) finite. If \(b\) is the Euclidean distance between the two carriers, then

\[
 \boxed{\displaystyle b^2(\pi^2/4+k^2 b^2)\ \ge
               \frac{T_E}{216\pi L_E^2}.}                    \tag{3}
\]

This includes a vortex approaching a charged wall, two approaching vortex points, and two charged walls passing close to each other. It uses the minimum distance anywhere along the two walls. Concavity and intervening pieces of boundary cause no difficulty. The constants are computed at the original shell frequency without solving a magnetic problem.

For a direct test, suppose that on two disjoint closed disks contained in the proposed shell the physical field from the inner candidate has boundary degrees \(+1,-1\), respectively, with no boundary zero. At a first-resonance match this forces a vortex in each of the two disks. Write \(c_i,r_i\) for their centers and radii and \(b_* = |c_1-c_2|+r_1+r_2\). If \(b_*^2(\pi^2/4+k^2b_*^2)<T_E/(216\pi L_E^2)\), the one prescribed wave distinguishes the pair. The original two-charge count permits these opposite signs. Only loop values of the physical field enter this test. The spectral constraints apply to all independent shell eigenpairs; using the charge locations or conormal windings of the prescribed wave makes them collision tests.

Take \(g=1,\ t=1/2\) and \(s=\rho(a e^{i\theta/2}+b' e^{-i\theta/2})\) with \(|a|^2+|b'|^2=1\). Its shifted energy is \(-3T(u,v)/4\), and \(|s|^2\le2\rho^2\). Choose any Lipschitz \(0\le\chi\le\pi/2\) such that the character is trivial on the open set \(\{\chi<\pi/2\}\), with the branch cut contained in the interior of the plateau \(\{\chi=\pi/2\}\). There the sections become ordinary scalar functions after a flat trivialization chosen once per component. Extend \((\cos\chi)s\) by zero across the plateau. This gives an ordinary Dirichlet test. For example multiply first by cutoffs away from \(\rho=0\) as in the form argument above, and approximate \(\cos\chi\) by its positive truncations away from zero before extending across the plateau. Thus no regularity of a cut or of its endpoints is needed. Completing the square in the gradient expansion, with \(\eta=\cos\chi\), gives

\[
 Q_0(\eta s)-k^2\|\eta s\|^2
 \le -3T(u,v)/4+
             2\int_C\rho^2\big(|\nabla\chi|^2+k^2\sin^2\chi\big).
\]

Indeed the discarded gradient coefficient is \(-(1-\eta^2)|\nabla s|^2\), and absorbing the cross term leaves \(|\nabla\eta|^2/(1-\eta^2)\le |\nabla\chi|^2\). Only one ordinary Dirichlet eigenvalue lies strictly below \(k^2\). Strict negativity of the displayed bound would give a two-dimensional ordinary strictly negative space, by using every coefficient pair in the same trivialization. Consequently every such cut costs at least

\[
     \int_C\rho^2\big(|\nabla\chi|^2+k^2\sin^2\chi\big)
                             \ \ge\ 3T(u,v)/8.               \tag{4}
\]

One may replace \(\rho^2\) by the known larger function \(\sum_j e_j^2\), and the right side by \(3T_E/8\).

Choose representatives \(p,q\) in the two closed carriers attaining their distance \(b\). Winding numbers of loops in \(C\) about a point in a filled hole are independent of the representative, including its boundary. Points in the unbounded complement have winding zero. On the complement of the straight segment \([p,q]\) the windings about \(p,q\) agree, so the character of the two opposite charges is trivial there. The segment can leave the shell. Take \(\chi=\pi/2\) on \(B_{2b}(p)\), tapering linearly to zero by radius \(3b\). The zero extension of \((u,v)\) across the shell boundary is in \(W^{1,\infty}(\mathbb R^2)\) with operator norm of its differential at most \(L_E\), and vanishes at \(p\) in each of the three types of carrier. Hence \(\rho\le3bL_E\) on the cutoff support. Its area is at most \(9\pi b^2\), and \(|\nabla\chi|\le\pi/(2b)\). Substitution into (4) gives (3).

## A first doublet that passes the zero-flux slope test and fails the half-flux gap

There are smooth planar annuli with \(\lambda_2=\lambda_3=k^2\) for which the two magnetic slopes at zero flux are nonzero, but \(\lambda_2(1/2)>k^2-3T_E/16\). Thus a zero-free first-doublet field is excluded on these annuli even though the local splitting has the necessary sign. The example concerns the geometry of the shell spectrum.

Start with the unit disk. Its two first dipoles are \(u_0=R(r)\cos\varphi,\ v_0=R(r)\sin\varphi\) with common normalization and eigenvalue \(\lambda_*=j_{1,1}^2\), where \(R\) is a positive constant times \(J_1(j_{1,1}r)\). The normalized phase energy is strictly positive already on \(1/3<r<1/2\). Put a small circular hole at \(p=(a,0)\), with \(a<1\) close to one. Deform the outer radius to \(1+s\cos(2\varphi)\). Reflection in the horizontal diameter splits the two dipoles into separate parity spaces. The two eigenvalues are simple within these spaces and isolated from the remaining spectrum. In the unperforated family their difference has nonzero derivative at \(s=0\). Indeed the Hadamard integrand for the difference is a nonzero constant times \(\cos^2(2\varphi)\). [Hadamard perturbation formula](https://www.jstage.jst.go.jp/article/jmath/76/4/76_1087/_article/-char/en)

For this fixed \(p\), holes of radius \(\epsilon\downarrow0\) preserve convergence of the two parity eigenvalues uniformly for small \(s\) with \(p\) staying strictly inside. For a direct compactness proof take any convergent sequence of \(s\)'s. The zero-extended sublevel spaces are bounded in \(H^1\) on an ambient disk. The weak limits have zero trace outside the limiting smooth outer domain. Conversely compact smooth tests there can be cut off at \(p\) with logarithmic cutoff energy tending to zero. Symmetrizing these approximations preserves the parity. Compact embedding and min–max give spectral convergence. Continuity with \(s\) at fixed small hole radius follows by a smooth change of outer coordinates fixing a neighborhood of the hole. The intermediate value theorem between opposite signs of the unperforated splitting consequently gives choices \(s\to0\) realizing an exact isolated doublet for arbitrarily small holes. Its even and odd normalized modes, with signs chosen consistently, converge strongly in \(H^1\) to the disk dipoles, by convergence of the norms of their gradients and weak convergence. Interior estimates give smooth convergence on the fixed central annulus.

For fixed \(p\) the zero-flux derivative on this doublet is a Hermitian two-by-two matrix with diagonal zero and off-diagonal entries, up to sign, \(\pm i\int\nabla\arg(x-p)\cdot(u\nabla v-v\nabla u)\). The integral converges to

\[
                  2\pi\int_a^1 R(r)^2\,\frac{dr}{r}>0 .
\]

Indeed on a circle of radius \(r\) about the disk center, the angular derivative of \(\arg(x-p)\) integrates to \(2\pi\) exactly for \(r>a\), and to zero for \(r<a\). The singular functional at fixed \(p\) is continuous under strong \(H^1\) convergence after zero extension. In polar coordinates centered at \(p\) it is \(\int dr/r\int(u\partial_\varphi v-v\partial_\varphi u)d\varphi\). Subtract the circular means from both undifferentiated factors and use the circle Poincaré inequality and Cauchy–Schwarz. Its absolute value is bounded by \(2\|\nabla u\|_2\|\nabla v\|_2\). Thus the slopes remain nonzero at sufficiently small holes for each fixed \(a<1\).

Now take \(a_j\uparrow1\), and for each fixed center choose the retuned hole small enough that the slopes remain nonzero, \(s_j\to0\), \(k_j^2\to\lambda_*\), and the normalized modes are as close to the disk dipoles on the central annulus as desired. Since the doublet is exactly two-dimensional, \(T(u,v)\) is invariant under every orthonormal basis change, and the central annulus gives a common positive lower bound on \(T_{E_j}\).

Put \(b_j=1+|s_j|\). By Dirichlet domain inclusion the annulus's half-flux second eigenvalue is at least that of the disk of radius \(b_j\) punctured at \(p_j\) with the same half flux. Extension by zero of form tests proves this comparison. Scaling to radius one puts the pole at \(p_j/b_j\to(1,0)\). As a pole approaches the boundary, each ordered magnetic eigenvalue converges to the corresponding ordinary Dirichlet eigenvalue, also at a multiple limit. Thus \(\liminf_j\lambda_2(1/2)\ge\lambda_*\), which gives the claimed strict failure for all sufficiently large \(j\). A common dilation sets any desired positive physical wavenumber. The result excludes a zero-free collision in these shells. If a match has interior vortices, the flux must instead follow the two actual charges in (2). [Bonnaillie-Noël, Noris, Nys and Terracini, Theorem 1.1](https://arxiv.org/abs/1310.1211)

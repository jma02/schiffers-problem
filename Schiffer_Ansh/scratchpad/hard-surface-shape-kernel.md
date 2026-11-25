# Tangential inversion, topology, and singular gap measures on a hard surface

Fix one positive-frequency traveling plane wave on a smooth three-dimensional sound-hard obstacle. On each connected oriented boundary surface \(\Gamma\) write \(U=a+ib\), \(g_a=\Delta_\Gamma a+k^2a\), \(g_b=\Delta_\Gamma b+k^2b\). An invisible real displacement satisfies \(\operatorname{div}_\Gamma(h\nabla_\Gamma U)+k^2hU=0\), and exterior uniqueness gives the converse. All differential operators below are intrinsic to the surface.

## 1. A finite-dimensional kernel and a one-point curvature test

Let \(J=*(da\wedge db)\). On \(J\ne0\) define \(\eta=g_a *db-g_b *da\) and \(\beta=\eta/J\). The two real equations give \(dh=h\beta\). A solution on any connected regular cell vanishes everywhere there or is determined by one real constant. The latter requires \(d\beta=0\) and all periods zero. If the wall is real analytic, the physical boundary trace is analytic by elliptic analytic Neumann regularity. When \(J\) is not identically zero its complement of zeros is dense and has finitely many connected components, by compactness and local finiteness of the connected components of semianalytic sets. Consequently the dimension of the smooth real kernel is bounded by this finite number. [Bierstone and Milman, section 2](https://www.numdam.org/item/PMIHES_1988__67__5_0/)

In fact a single regular point with \(Jd\eta-dJ\wedge\eta\ne0\) makes the kernel zero on the whole connected analytic wall. The two-form extends analytically across every rank drop and agrees with \(J^2d\beta\) on the regular set. By analytic uniqueness it cannot vanish on any regular open cell when nonzero at the designated point.

If \(J\equiv0\), the current one-form \(\alpha=a\,db-b\,da\) is closed even at zeros of \(U\), since \(d\alpha=2da\wedge db\). Whenever \([\alpha]=0\) in real cohomology the real kernel is zero. Indeed the positive and negative parts of a real \(h\) separately solve the real equations weakly by the Lipschitz chain rule. Multiplying the equation for \(b\) by \(a\) and subtracting the opposite product gives \(\operatorname{div}(h_+\alpha^\sharp)=0\). Test with a primitive of \(\alpha\) to obtain \(\int h_+|\alpha|^2=0\). The form \(\alpha\) cannot vanish throughout an open patch: locally where \(U\ne0\) this would give constant phase, contradicting zero Cauchy uniqueness for one projected field and the physical plane at infinity. Continuity now gives \(h_+=0\), and similarly \(h_-=0\).

In particular **every real-analytic wall of genus zero has a finite-dimensional real kernel**, with no assumption on zeros or winding of its physical trace. Every surface of revolution of genus zero with axial incidence has zero kernel for arbitrary displacements: rotational invariance of the scattering solution forces rank at most one and the first cohomology vanishes. This last argument only uses smoothness.

## 2. Nonlinear certificates from positive gap measures

Two distinct equal-data normal graphs converging to a reference produce a nonzero probability measure \(\lambda\) on some reference component with \(\operatorname{div}(\lambda\nabla U)+k^2U\lambda=0\). The collar subtraction and weak limit in [the planar proof](hard-planar-shape-kernel.md) apply in surface coordinates in the same way; use \(C^{3,\alpha}\)-small smooth graphs to ensure uniform convergence of the physical gradients. The following tests exclude these measures, giving local injectivity of the full map if used on each component.

The support of \(\lambda\) is invariant under each of the local gradient flows of \(a,b\). In a flow box for \(X=\nabla a\), the measure equation \(\operatorname{div}(X\lambda)=-k^2a\lambda\) is a scalar transport equation. Multiplying by a smooth positive integrating factor gives translation-invariance in the flow coordinate. Thus the support contains the short flow segment through each support point. The same holds with \(b\).

*Suppose \(J\equiv0\) and \([\alpha]=0\).* The primitive test concentrates \(\lambda\) on \(\{\alpha=0\}\). Near any rank-one point one of the two components is a submersion \(s\) and the other is a smooth function of \(s\), by the constant rank theorem. Thus \(\alpha=L(s)ds\); \(L\) cannot vanish on any open interval by physical Cauchy uniqueness. The gradient flow of \(s\) crosses those levels with nonzero speed, so its orbit cannot stay in \(\{\alpha=0\}\). Every remaining support point has \(dU=0\). Substituting into the measure equation then gives \(U\lambda=0\). Hence all positive gap measures are precisely those supported on common \(U=dU=0\). Absence of such a point gives nonlinear local injectivity on this component even when the complex trace has zeros.

*Suppose the wall is analytic, \(J\not\equiv0\), and the one-point two-form test in section 1 succeeds.* On every regular cell a measure locally has a smooth density satisfying \(dh=h\beta\). To verify absolute continuity, use both measure equations in smooth surface coordinates. Multiplication by the smooth inverse coefficient matrix expresses both partial derivatives of the coordinate measure as smooth multiples of that measure, the derivatives of the coefficient matrix being zero-order terms. Local elliptic regularity (differentiate once and bootstrap with the scalar Laplacian) makes the coordinate density smooth. Expressing it relative to surface area yields the displayed equation. It vanishes on the regular set by section 1.

The support is thus in the analytic zero set of \(J\), which in a compact analytic surface is a finite union of analytic arcs and points after stratifying. Suppose on each one-dimensional open stratum there is a point where \(\nabla a\) or \(\nabla b\) is transverse to it. Analytic continuation along the stratum then gives transversality except at a discrete subset. Support invariance excludes all transverse points. The remaining possible support is countable; more directly no nonstationary gradient orbit can lie in that remaining set. Thus \(dU=0\) throughout the support and once again \(U\lambda=0\). Absence of common critical zeros suffices. These tests are sufficient conditions on an actual measured trace from a specified candidate; automatic transversality for arbitrary scattering solutions has not been proved.

## 3. Curvature detects a second-order variation in higher dimensions

Suppose an invisible speed \(h\) is nowhere zero on a closed wall component with definite second fundamental form \(B(X,Y)=\langle\nabla_X\nu,Y\rangle\). Its far-field second derivative cannot be canceled by any choice of acceleration. This also holds for a wall in any ambient dimension.

In fact, choose material coordinates with normal velocity \(h\nu\) at zero. The physical first derivative vanishes, so the material derivative of the wall trace is zero. The metric and area variations are \(\dot g=2hB\) and \(\dot{dS}=hH\,dS\), where \(H=\operatorname{tr}B\). Write \(v_t\) for instantaneous normal speed. Differentiate the weak Neumann trace of the first outgoing shape derivative using fixed smooth test functions in the material coordinates. If the second outgoing field also vanished, the result would require

\[
 \operatorname{div}(f\nabla U)+k^2 fU=2\operatorname{div}(h^2 B^\sharp\nabla U),\qquad f=\dot v_0+Hh^2 .
\]

The moving conormal terms on the left side of the differentiated boundary condition vanish because that first field and its spatial derivatives are zero, as in [the planar proof](hard-planar-quadratic-detection.md). Using the original equation for \(h\), the left side of the displayed identity equals \(h\nabla(f/h)\cdot\nabla U\).

After possibly changing its sign, \(h>0\). A nonconstant real projection \(a\) of the physical trace has positive maximum since \(\int ha=0\) by its boundary equation. At a maximizer the left side for \(a\) is zero. On the right one has \(2h^2 B:\nabla^2 a\), which is nonzero: the Hessian is negative semidefinite and has trace \(-k^2 a<0\) there, and \(B\) is definite. This contradiction proves the claim. It suffices that \(B\) be definite at such a maximizer. The proof does not assert that a general nonzero kernel element has global support.

One geometric way to verify the support condition is for the two gradient flows of \(a,b\) to have a single orbit on the connected component. The transport equations for \(h\) along each flow are scalar linear ordinary differential equations. A nonzero initial value then determines a unique value up to its one scale everywhere, and it never vanishes. This first-order argument requires smoothness only.

## 4. Failure models and pushforwards

There is an infinite-dimensional local Helmholtz example on an analytic embedded torus of revolution. In meridional arclength \(s\bmod L\) and azimuth \(\phi\), its metric is \(ds^2+R(s)^2d\phi^2\). Choose scale with \(kL=2\pi n\), \(n\ge1\), and prescribe \(U=e^{iks}\) with zero normal derivative. The analytic noncharacteristic Cauchy theorem realizes a Helmholtz solution in a two-sided collar; compactness and uniqueness glue the chart solutions. For every smooth real periodic \(H\), the displacement \(h=H(\phi)/R(s)\) solves the tangential equation by differentiating \(R(s)hU_s\). Here \(\alpha=k\,ds\) is closed with nonzero period. This construction does not prescribe a traveling wave at infinity.

Even on a genuine scattering problem with different illumination, the finite-dimensional kernel can be nontrivial. Illuminate a radius-\(R\) ball with a single regular spherical harmonic wave \(j_l(kr)Y_l\) whose two real angular parts are independent. The sound-hard outgoing total has wall trace proportional to \(Y_l\) with nonzero coefficient by the radial Wronskian. If \(k^2R^2=l(l+1)\), a constant normal displacement solves the shape equation exactly. The analogous regular cylindrical harmonic on a disk has the same property at \(kR=|n|\).

For every real \(h\) in the kernel and every real \(C^2\) function \(\Phi\) on the trace plane, testing the two equations with the partial derivatives of \(\Phi(a,b)\) gives

\[
 \int h_+\big[\operatorname{Hess}\Phi(a,b):(\nabla a,\nabla b)^T(\nabla a,\nabla b)
 -k^2(a,b)\cdot\nabla\Phi(a,b)\big]=0 .
\]

The same holds for any positive gap measure. For nonvanishing \(U=r e^{i\theta}\), even without a global phase lift, \(\Phi=\log r\) gives \(\int h_+(|d\theta|^2-|d\log r|^2-k^2)=0\). Therefore a strict phase-speed bound \(|d\theta|<k\) everywhere rules out all such displacements or measures, including on surfaces with nontrivial topology. The angular one-form \(d\theta=\alpha/r^2\) is defined intrinsically without a choice of branch.

**What worked.** The two real measured traces determine a first-order linear system off the fold set. Exactness of the physical current deals with the opposite global rank-one case even in the presence of zeros. Positive-measure transport gives nonlinear conclusions under explicit additional tests. **Where it stops.** A nontrivial current period can support arbitrarily many normal deformations for true Helmholtz Cauchy germs on a torus. The relation such exceptional germs would have to the prescribed traveling wave at infinity remains a separate condition.

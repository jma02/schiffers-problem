# Where a strictly buried filling can approach the complete outer wall

Fix a bounded connected sound-soft solid \(D\subset\mathbb R^n\), \(n\ge2\), with connected exterior and real-analytic boundary \(\Gamma\). Use any plane with parameters \(\lambda=(k,d)\) in a compact positive band times the incident sphere. A buried filling is an admissible \(K\Subset D^\circ\) having the same full complex far column at that plane. No shape, component-count or curvature bound is imposed on \(K\).

Let \(\nu\) point into \(D\), and let \(P_h(\lambda)\subset\Gamma\) consist of those \(q\) for which the normal segment \(q+(0,h]\nu(q)\) meets at least one buried filling at that wave. The union over all fillings is taken *before* the estimate. There are constants depending only on \(D\) and the parameter band such that for every outer-wall surface ball of radius \(\rho\),
\[
 \mathcal H^{n-1,*}\big(P_h(\lambda)\cap B_\Gamma(q,\rho)\big)
             \ \le\ C h\rho^{n-2},\qquad 0<h\le\rho\le\rho_0 .
 \tag{1}
\]
Outer measure suffices. In the plane these potentially occupied footpoints in fact lie in at most \(N\) intervals of length \(Ch\) over the whole wall. In any dimension the union of buried material at normal depths at most \(h\) accounts for at most \(C h^2\rho^{n-2}\) volume above such a surface ball. All constants are uniform in the wave parameter, including the exceptional waves where a common zero hypersurface of the measured field is already present in the outer fluid. The proof localizes the footpoints with the complexified conormal of the original column.

As a geometric consequence, every ball \(\overline B(x,r)\subset K\) satisfies
\[
            r\le C_1\operatorname{dist}(\overline B(x,r),\Gamma).
 \tag{2}
\]
In particular a ball tangent inside \(K\) at a closest approach of depth \(h\) has radius at most \(C_1 h\), even when all the other parts of \(K\) are unrestricted. Equivalently throughout the material of every filling,
\[
    \operatorname{dist}(x,\partial K)
            \le \frac{C_1}{1+C_1}\operatorname{dist}(x,\Gamma).
\]
The strict uniform factor, including when the wave and the filling vary, is the content here. For a fixed \(C^\infty\) outer solid in any dimension, and for a fixed \(C^2\) planar outer solid, the conclusions also apply: a single strict match already makes its full boundary analytic. Indeed a buried native field is regular through that entire boundary, and its nonzero real quadrature carries the wall. In dimension two use the planar nodal-arc theorem; for smooth traced hypersurfaces use Malgrange's equal-dimension analytic-set theorem. [Regularity of traced walls](61-common-core.md) · [Earlier clearance and conormal tests](../../Schiffer_Ansh/scratchpad/soft-varying-wave-inner-clearance.md)

## A shallow first hit gives a complex conormal zero

In finitely many analytic charts write normal coordinates as \(\Phi(y,t)=\gamma(y)+t\nu(\gamma(y))\), with \(y\in\mathbb R^p,\ p=n-1\). Reserve a larger chart and a complex neighborhood around each smaller chart. The native total \(U_\lambda\) continues into a fixed collar, jointly analytically in space and in local real wave parameters on the compact band. This follows by analytic boundary estimates for the homogeneous Dirichlet problem on the analytic outer wall and analytic dependence of the exterior solution on the incident plane and positive frequency, followed by finite chart covering. Write \(g_\lambda(y)=\partial_t U_\lambda(\Phi(y,0))\) and \(g_\lambda^*(z)=\overline{g_\lambda(\bar z)}\) in its holomorphic extension. Define
\[
       F_{\lambda,a,b}=a U_\lambda+b\overline{U_\lambda},
           \qquad |a|^2+|b|^2=1,
\]
and use its holomorphic spatial continuation from real space. No such field vanishes identically in any chart. Otherwise continuation to infinity would give
\(a e^{ikd\cdot x}+b e^{-ikd\cdot x}=o(1)\), and averaging its squared modulus on the incident axis gives \(a=b=0\). This is where the two distinct angular atoms of the traveling plane and its conjugate enter. In particular no \(a g_\lambda+b g_\lambda^*\) vanishes on a full real chart, by zero Cauchy uniqueness. [Fixed analytic collar](../nonanalytic-inner-wall-uniform-frequency-gap.md) · [Joint parameter estimates](../../Schiffer_Ansh/scratchpad/soft-varying-wave-inner-clearance.md)

For each chart there are finitely many real unit tangential coordinate directions \(v\), constants \(C_2,h_0>0\), and the following test. If the normal at \(y\) has its first material hit at depth \(0<\tau\le h_0\), then for **each** normalized \((a,b)\) at least one of these directions has
\[
        (a g_\lambda+b g_\lambda^*)(y+\zeta v)=0
                    \quad\text{for some } \zeta\in\mathbb C,\quad
                     |\zeta|\le C_2\tau .                         \tag{3}
\]
In particular, absence of such zeros for just one member of this pencil excludes all buried material on the measured normal to that depth. In one tangential dimension there is just one direction. The continued field equals the buried native field up to and including the first hit by continuation along the segment from the common exterior and by the inner Dirichlet trace. Thus \(F_{\lambda,a,b}(\Phi(y,\tau))=0\) for every member of the pencil. This argument makes no continuation assumption inside \(K\).

Here are the uniform details. Compactness, nontriviality, and analyticity give an \(M\) and \(c>0\) such that the maximum magnitude of the spatial Taylor coefficients through order \(M\) of \(F_{\lambda,a,b}\circ\Phi\) at \((y,0)\) is at least \(c\) on all smaller charts, for all parameters and all normalized pencils. Choose the finitely many line directions so that every nonconstant polynomial of degree at most \(M\) is nonconstant on at least one line through the origin in this list. The normalized nonzero points of a tensor interpolation grid suffice, by applying polynomial unisolvence to each positive-degree homogeneous part.

If (3) failed uniformly, there would be a sequence \(\tau_j\downarrow0\) of first hits failing with allowed constants tending to infinity. About each footpoint rescale \((y,t)=(y_j+\tau_j Y,\tau_j T)\). Divide by the largest magnitude of the scaled Taylor coefficients through degree \(M\), which is at least \(c\tau_j^M\). A subsequence converges on each fixed complex polydisk, with derivatives, to a nonzero polynomial \(H(Y,T)\) of degree at most \(M\). Indeed the scaled coefficients are bounded, one has magnitude one, and uniform holomorphic Taylor remainder bounds give \(O(\tau_j)\) for the normalized tail on that polydisk. The limit satisfies the constant-coefficient elliptic equation
\[
         \partial_T^2 H+\sum_{i,l}G^{il}\partial_{Y_iY_l}H=0
\]
for the limiting inverse tangential metric \(G\). Normal coordinates remove principal mixed terms, and the scaled lower-order terms vanish. We have \(H(Y,0)=0\) and \(H(0,1)=0\). Its conormal polynomial \(Q(Y)=\partial_T H(Y,0)\) must be nonconstant. Constant Cauchy data would instead give \(H=TQ\), by successive normal differentiation of this displayed equation, and the second zero would force \(H=0\). Some \(Q(\zeta v)\) is therefore a nonconstant complex polynomial. It has a complex zero, and uniform holomorphic convergence of the scaled conormal on a surrounding circle gives an actual zero there by Rouché. This is (3), contradicting the assumed failure.

## Measuring the projection and counting its alternatives

Take \(a=1,b=0\) in (3). On each listed direction foliate the real chart by lines \(y=y'+s v\) with \(y'\perp v\). For fixed \(y'\) and fixed wave, the one-variable function \(s\mapsto g_\lambda(y'+s v)\) has at most \(N\) distinct complex zeros in the required enlarged compact slice, unless it vanishes identically on the slice. The bound is uniform in all parameters and all slices: on the compact real and imaginary coordinate boxes the zero sets of these jointly analytic functions are globally subanalytic, and their fibers have uniformly bounded numbers of connected components. Use convex boxes slightly inside the extension domain to count isolated zeros. For a fixed wave, identically vanishing real lines contribute a null set of transverse parameters by Fubini and the fact that the native conormal cannot vanish on a whole chart. In one tangential dimension the identically zero case is impossible. [Bierstone and Milman, uniform finiteness of fibers](https://www.numdam.org/articles/10.1007/BF02699126/)

Along every other real line the allowable real \(s\)'s detected by this particular direction lie within \(C_2h\) of the real parts of the at most \(N\) complex zeros. Their total length is at most \(2NC_2h\). The transverse projection of a surface ball has \((p-1)\)-measure at most \(C\rho^{p-1}\) in the chart. Integrate this line estimate, sum over the fixed directions and charts, and use the bounded chart Jacobians to obtain (1). Even if a point was detected on a different slice, the union bound covers it. The volume bound follows in tubular coordinates by integration up to depth \(h\), since each material point on such a segment has a first hit on the same segment. For the plane the finite interval cover also follows directly from the finitely many charts.

For (2), if a sequence of inscribed balls violated the bound, put \(\delta_j=\operatorname{dist}(\overline B(x_j,r_j),\Gamma)\). Then \(\delta_j\to0\), \(r_j/\delta_j\to\infty\) as \(D\) is bounded. At a nearest wall point \(q_j\), their centers are \(q_j+(r_j+\delta_j)\nu(q_j)\). Fix a large number \(L\). Every footpoint \(q'\in B_\Gamma(q_j,L\delta_j)\) has its normal point \(q'+2\delta_j\nu(q')\) inside the inscribed ball for all large \(j\). In coordinates based at \(q_j\) the lateral displacement is \(O_L(\delta_j)\), and the normal coordinate equals \(2\delta_j+O_L(\delta_j^2)\) by the fixed smooth wall geometry. Its squared distance to the ball center minus \(r_j^2\) is \(-2r_j\delta_j+O_L(\delta_j^2+r_j\delta_j^2)<0\). Consequently the whole patch projects onto material at depth at most \(2\delta_j\). Its area is at least \(c(L\delta_j)^p\), whereas (1) bounds it by \(C(2\delta_j)(L\delta_j)^{p-1}\). Taking \(L\) large yields the contradiction. No nearest-point condition on the ball relative to the rest of \(K\) was used.

## The two physical quadratures give a projective test on one column

At an actual first hit apply (3) to the entire complex pencil. On the complex disks \(y+\{|\zeta|\le C_2\tau\}v\), either one disk contains a common zero of \(g_\lambda,g_\lambda^*\), or the union of the projective images
\[
       \zeta\longmapsto[g_\lambda(y+\zeta v):g_\lambda^*(y+\zeta v)]
\]
is the full Riemann sphere. Indeed the value \([-b:a]\) is attained for every pair \((a,b)\) by (3) if there is no common zero. In this second case the sum of the spherical areas on these disks, counted with multiplicity for the unit round sphere, is at least \(4\pi\). This follows from the change-of-variables formula for holomorphic maps. A constant image contributes zero area. In the plane the single meromorphic ratio must cover the sphere on that one disk. Thus a disk free of common conormal zeros and with spherical area less than \(4\pi\) certifies a material-free normal segment of the corresponding length. All tests here concern the two quadratures of the original calibrated column.

For disjoint such disks in one planar boundary chart, the number that can signal a genuine first hit is bounded by the number of common zero locations in their union plus the spherical area of the ratio over their union divided by \(4\pi\). The meromorphic ratio on the whole chart is formed after canceling common factors. This gives a single budget for disjoint proposed approaches even with varying depths and different buried fillings at the same datum.

The order of the collar estimates can already be seen locally. In \(n\ge3\), \(U=e^{ikw}y(x^2-y^2/3+a)\), \(a>0\), is an exact Helmholtz germ with independent phases and primary zero wall \(y=0\). Its upper zero wall \(y=\sqrt{3x^2+h^2}\), \(h=\sqrt{3a}\), approaches through a band of width \(2h\) at depth \(2h\), with unrestricted remaining tangential coordinates. The material side above this graph contains an interior tangent ball of radius \(h/3\) at \((0,h)\): its lower spherical cap is at least \(h+3x^2/(2h)\), which dominates the graph on its footprint. These two features attain the powers of \(h\) in (1) and (2). The complex conormal has the expected roots \(x=\pm i\sqrt a\). This is a local model; it supplies no closed obstacles with the prescribed physical scattering asymptotics. [Earlier local pinching model](../../Schiffer_Ansh/scratchpad/soft-varying-wave-inner-clearance.md)

For a verified arbitrary outer candidate these tests constrain all its strictly buried fillings, including at waves where the known clearance argument has an exceptional parameter set. They give no contradiction for an individual filling separated from the outer wall by a substantial collar, and no universal lower bound on the relative size of a putative inner tangent ball that would contradict (2). The strictly nested calibrated pair remains unresolved.

# A strict margin for four prescribed waves at the second disk quadrupole

There is a universal \(\epsilon_4>0\) such that four distinct prescribed incident plane waves distinguish planar sound-soft solids contained in a common closed disk of radius \(R\) whenever \(kR\le j_{2,2}+\epsilon_4\). The solids have \(C^2\) walls and connected exteriors. The margin is qualitative and independent of the directions, their spacing and the number of material components.

## The limiting nodal cuts

Put \(a=j_{2,2}\), \(z=j_{2,1}\), \(p=z/a\), and let \(B\) be the unit disk. If the margin failed, relaxation of a sequence of collision chambers with frequencies tending to \(a\) from above would give a nonnegative capacitary measure \(\mu\) on \(B\). The form \(Q_\mu(v)=\|\nabla v\|_2^2+\int|\tilde v|^2\,d\mu\) on \(X=H^1_0(B)\cap L^2(\mu)\) has at least 13 eigenvalues through \(a^2\), including at least eight at \(a^2\). Indeed, the four native pairs of quadratures give the eight threshold modes and the chamber count gives the 13 through threshold. The disk has twelve strict lower eigenvalues and its second order-two doublet at indices 13 and 14. The fifteenth disk level is strictly higher, so subsequences fix the relevant chamber indices and norm-resolvent convergence gives these counts. Write \(N\in\{13,14\}\) for the relaxed count through \(a^2\). [Chamber count and disk ordering](three-to-five-prescribed-waves-in-a-disk.md) · [Relaxation argument](two-prescribed-waves-above-the-disk-sextupole.md)

The projection of the relaxed low space onto the twelve strict lower disk modes has a kernel of dimension at least \(N-12\). On this kernel one has \(a^2\|v\|^2\le Q_0(v)\le Q_\mu(v)\le a^2\|v\|^2\). Each kernel vector is an ordinary disk quadrupole with zero measure energy. After rotating, take one such real vector \(g=J_2(ar)\cos(2\theta)\). Its four nodal rays and the circle \(\Gamma=\{r=p\}\) divide \(B\) into eight cells. The functions \(g_i=g\mathbf1_{C_i}\) belong to \(X\), have zero measure energy and span a space with constant Rayleigh quotient \(a^2\). Orthogonality to the at most \(N-8\) strict lower relaxed modes leaves a coefficient space \(P\) of dimension at least \(16-N\) on which \(\sum_i c_i g_i\) is a relaxed threshold eigenfunction.

If some \(c\in P\) differs across a cell edge, all \(v\in X\) have zero trace on that edge. To see this, test the weak eigenfunction equation against a smooth cutoff times \(v\), supported near a compact open subarc away from the vertices. The measure pairing vanishes. Integration by parts in the neighboring cells leaves the integral of the trace against the cutoff, the coefficient jump and the nonzero normal derivative of \(g\). Varying the cutoff proves the trace assertion. Call these edges cut. On each connected group of cells joined along uncut edges, every \(c\in P\) is constant. Thus there are at least \(\dim P\) groups. The inclusion in the ordinary Dirichlet form on the cut regions follows from the trace characterization on the individual sectors and annular sectors, gluing across the free edges. The finitely many vertices have zero planar \(H^1\)-capacity.

If \(N=14\), both ordinary quadrupoles have zero measure energy. The sum of their squares is proportional to \(J_2(ar)^2\), so \(\mu\) is carried by \(\Gamma\), up to the polar center. Smooth functions supported away from \(\Gamma\) belong to \(X\), excluding every radial edge from the cuts. Since \(\dim P\ge2\), some pattern differs between the two rings, forcing zero trace along all of \(\Gamma\). The disk of radius \(p\) and the complementary annulus each have five Dirichlet eigenvalues through \(a^2\). On the inner disk these are the first radial levels of orders \(0,1,2\), the last two double. On the annulus \(J_2(ar)\) has a fixed sign between its two endpoint zeros and hence gives the first radial level of order two. The first radial level strictly increases with angular order. The second radial level for order zero exceeds \(a^2\), by the one-dimensional lower bound \((2\pi/(1-p))^2-1/(4p^2)>a^2\) after conjugation by \(\sqrt r\). Here \(0.60<p<0.62\) and \(a<8.42\). The total of ten excludes \(N=14\).

Suppose \(N=13\). There are at least three groups, so there is a radial cut. If there is no circular cut, each pattern takes the same value on the inner and outer cells of a given quadrant. Its radial jumps therefore extend along whole rays. At least three whole rays must be cut to produce three groups. The resulting disk sectors have angles \(\pi/2\) or \(\pi\). A quarter disk has three eigenvalues through \(a^2\), from angular orders two and four at the first radial root and order two at the second. A half disk has six, from orders one through four at the first root and orders one and two at the second. These follow from \(j_{4,1}<a<j_{5,1}\) and \(j_{0,3}>a\). Their total is twelve for either three or four cut rays.

It remains to treat one circular quarter-arc cut together with one open radial cut. The following estimate applies to any relative placement of these two cuts.

## A negative Green form on a quarter-circle

Rotate the coordinates so that the cut arc is \(|\theta|<\pi/4\) on \(\Gamma\). Write \(q_0(u,v)=\int_B(\nabla u\cdot\nabla v-a^2uv)\) and put
\[
 F(v)=\int_{-\pi/4}^{\pi/4}\sin(2\theta)v(p,\theta)\,d\theta .
\]
This bounded trace functional annihilates the ordinary threshold doublet \(E\), which vanishes on \(\Gamma\). Let \(w\in H^1_0(B)\) be the unique lift perpendicular in \(L^2\) to \(E\) such that \(q_0(w,v)=F(v)\) for all \(v\in H^1_0(B)\). We will show \(q_0(w,w)<0\).

For \(f(\theta)=\mathbf1_{|\theta|<\pi/4}\sin(2\theta)\), set \(I_n=\int_{-\pi}^{\pi}e^{-in\theta}f(\theta)\,d\theta\). The separated radial Green kernels and Parseval give
\[
 2\pi F(w)=\sum_{n\in\mathbb Z}d_{|n|}|I_n|^2,\qquad
 d_n=\frac{\pi}{2}J_n(z)\left[J_n(z)\frac{Y_n(a)}{J_n(a)}-Y_n(z)\right]\quad(n\ne2).
\]
Indeed, the two radial solutions at wavenumber \(a\) can be taken as \(J_n(ar)\) and \(J_n(ar)Y_n(a)-Y_n(ar)J_n(a)\). Their Wronskian gives this diagonal kernel with respect to the radial energy measure \(r\,dr\). For order two, use the same formula at wavenumber \(\kappa\) with \(z\) replaced by \(\kappa p\) and let \(\kappa\to a\). Since \(J_2(a)=J_2(ap)=0\) and the root at \(a\) is simple, the limit is \(d_2=0\). The source annihilates the resonant mode, so the limit gives the reduced Green pairing.

For \(n\ge11\) the radial energy controls evaluation at \(p\). In fact
\[
 \int_0^1\!\left(|u'|^2+\frac{n^2}{r^2}|u|^2-a^2|u|^2\right)r\,dr
 \ \ge\ (1-a^2/n^2)\,2n|u(p)|^2 .
\]
The unshifted bound follows by completing squares with \(u'-nu/r\) on the inside and \(u'+nu/r\) on the outside, using the Dirichlet condition at \(1\) and regularity at \(0\), first on smooth modes and then by density. Thus \(d_n\le n/[2(n^2-a^2)]<0.110\). The same estimate justifies summing the high angular harmonics of the trace lift.

For integers \(n\ge1,\ n\ne2\), direct integration gives the paired weights
\[
 |I_n|^2+|I_{-n}|^2=\frac{8n^2\cos^2(n\pi/4)}{(n^2-4)^2}.
\]
The constant weight is zero, the resonant pair carries \(\pi^2/8\), and the total mass is \(\pi^2/2\). Only \(n=1,3,4,5,7,8,9\) contribute to the Green sum through \(|n|=10\). Their combined contribution is less than \(-0.056\), and the weight of the remaining tail is less than \(0.411\). Hence \(2\pi F(w)<-0.056+0.110(0.411)<-0.01\).

The finite bounds use rational interval arithmetic. The endpoint signs of the \(J_2\) series place a zero in each interval of width \(10^{-12}\) starting at \(5.135622301840\) and \(8.417244140399\). These are the first two positive zeros because \(j_{2,3}>j_{1/2,3}=3\pi\). These brackets contain the first two roots because \(j_{2,3}>j_{1/2,3}=3\pi>8.42\) by monotonicity in the order. The \(J_0\) and log-subtracted \(Y_0\) series, their derivatives and the order recurrence evaluate \(d_n\) on these intervals. Subtracting a common multiple of \(J_n\) from \(Y_n\) leaves the kernel invariant, so only \(\log(a/z)\) is required. The tail weight bound uses \(\pi<22/7\). [Exact-arithmetic certificate](../Schiffer_Ansh/scratchpad/disk_quadrupole_quarter_arc.py)

## Counting with both cuts

The negative vector \(w\) is \(q_0\)-orthogonal to \(H_F=\ker F\). Since \(F(w)<0\), the full disk form splits into this negative line and \(H_F\). The restricted form on \(H_F\) thus has eleven strictly negative directions and kernel exactly \(E\). The radial cut imposes zero trace on the relaxed low space. Within \(E\), that trace condition leaves precisely one dimension because \(J_2(ar)\) is nonzero on the interior of the chosen radial edge and the two angular factors have no common zero.

The relaxed low space lies in \(H_F\) and is nonpositive for \(q_0\). Its projection onto the eleven strict negative directions of the restricted form has a kernel lying in \(E\), by the spectral decomposition of that form. The radial trace bound permits at most one dimension in this kernel. The relaxed count is therefore at most twelve. This excludes the last limiting configuration and proves the positive four-wave margin.

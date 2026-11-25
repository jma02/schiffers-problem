# One-wave uniqueness for a planar soft solid from a local Yukawa capacity test

For a bounded admissible planar sound-soft solid \(K\), let \(p_k\) be its Yukawa equilibrium potential, equal to one on \(K\), tending to zero at infinity, and solving \((-\Delta+k^2)p_k=0\) in its exterior. Its positive finite equilibrium measure \(\mu_k=(-\Delta+k^2)p_k\) includes the interior area density \(k^2\) and the positive exterior wall flux. Set
\[
 h_2(K,k)=\sup_{x\in\mathbb R^2}
            \int (1+k|x-y|)^{-1/2}\,d\mu_k(y).
\]
If \(h_2(K,k)\le1/6\), the far-field pattern of any one traveling plane wave at \(k\) identifies \(K\) among all admissible bounded planar sound-soft rivals, of any topology. There is no separate bound on the enclosure, diameter, total equilibrium mass, or component count. The test concerns the true geometry. It is invariant under rescaling the problem to \(k=1\).

## Experiment 1. Control the dynamic boundary correction at all distances

Work in the scaled plane \(k=1\), and write \(p,\mu,h\) for \(p_1,\mu_1,h_2(K,1)\). The decaying and outgoing kernels are \(Y(r)=K_0(r)/(2\pi)\) and \(G(r)=iH_0^{(1)}(r)/4\); \(p=Y*\mu\). For a continuous wall trace \(f\), let \(V[f]\) solve the homogeneous Yukawa equation separately inside and outside with this common trace and decay. The maximum principle across all constant-phase real projections gives \(|V[f]|\le\|f\|_\infty p\): outside compare to the equilibrium potential, and inside use its constant value one as a supersolution. The charge \(\sigma=(-\Delta+1)V[f]\) is a compactly supported distribution on the interface. The resolvent identity \(G*\sigma=V[f]+2G*V[f]\) follows as in [the three-dimensional comparison](intrinsic-capacity-yukawa-independent-audit.md).

For an explicit weighted bound on the convolution, Nicholson's positive integral at orders zero and \(1/2\), with the explicit half-integer formula, gives \(|G(r)|\le\sqrt{2/\pi}/(4\sqrt r)\). The integral \(K_0(s)=\int_0^\infty e^{-s\cosh t}dt\) and \(\cosh t\ge1+t^2/2\) give \(Y(s)\le e^{-s}/(2\sqrt{2\pi s})\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Modified Bessel integral](https://dlmf.nist.gov/10.32.E9)

Put \(s=|y|\) and \(r=|x-y|\). From \(1+|x|\le(1+s)(1+r)\) obtain \(\sqrt{1+|x|}/\sqrt r\le\sqrt{1+s}(1+r^{-1/2})\). The majorant \(s\mapsto\sqrt{1+s}\,e^{-s}/\sqrt s\) decreases radially, so its convolution with \(r^{-1/2}\) is maximal at the origin by layer cake and centered ball rearrangement. Consequently
\[
 C_\Phi=\sup_x\sqrt{1+|x|}\,(|G|*Y)(x)
 \le\frac14\int_0^\infty e^{-s}\sqrt{1+s}(1+\sqrt s)\,ds
 \le\frac{2+\sqrt{\pi}}4<1 .
\]
The integrable singular majorants also give continuity of the volume field. Therefore the global norm of \(f\mapsto 2G*V[f]\) is at most \(q=2C_\Phi h<1/3\). Inverting \(f+(2G*V[f])|_{\partial K}=-I|_{\partial K}\) on continuous traces gives \(\|f\|_\infty\le(1-q)^{-1}\). With \(w=G*\sigma\), the physical scattered field satisfies
\[
                       |w(x)|\le \frac{p(x)+q}{1-q}.
\]
In particular \(I+w\ne0\) on \(\{p<t\}\) for any \(1/4<t<1/3\).

**What worked.** Exponential Yukawa decay and the \(r^{-1/2}\) outgoing tail control the entire radiating correction by a single geometry-dependent row. **Limit.** Yukawa potentials can have bounded sublevel components. One cannot assume here that every point of \(\{p<t\}\) is accessible from infinity.

## Experiment 2. Every filled high-potential component stays below one wavelength

Choose a regular \(t\in(1/4,1/3)\). Then \(L=\{p\ge t\}\) is a compact smooth planar solid with finitely many components; all level points are outside \(K\), where \(p\) is analytic. Suppose one component had diameter at least one. Being path connected, it contains a compact continuum \(A\subset\bar B_1(x_0)\) with two points \(x_0,x_1\) at distance exactly \(1/2\): follow a path from one member of a diametral pair up to its first radius-\(1/2\) contact. Projection onto the corresponding diametral direction covers the interval of length \(1/2\) between their coordinates. Lift the uniform probability on this interval to \(A\) by a measurable choice in each fiber (for example take the lowest vertical coordinate in the compact fiber). Distances in the lift dominate projected distances and \(Y\) decreases radially. The trial probability has energy at most the uniform interval energy
\[
 E_{1/2}=\frac2{\ell^2}\int_0^\ell (\ell-s)Y(s)\,ds
      \le\frac4{3\sqrt\pi},\qquad\ell=\tfrac12 .
\]
The last inequality uses \(Y(s)\le1/(2\sqrt{2\pi s})\). The Bessel capacity of \(A\) thus satisfies \(\operatorname{cap}_Y(A)\ge E_{1/2}^{-1}\), by the standard equilibrium energy characterization. Equivalently use the energy Cauchy–Schwarz inequality against this probability for each capacity test.

Split \(\mu\) into its restrictions to \(B_2(x_0)\) and its complement. The near mass is at most \(\sqrt3 h\) from the definition of \(h\) at \(x_0\). For \(x\in A\) the far contribution to \(p(x)\) is at most \(C_Y h\), where
\[
             C_Y=\sup_{r\ge1}\sqrt{1+r}\,Y(r)
                             \le\frac1{2\sqrt\pi\,e}.
\]
Integration of \(p\ge t\) against the equilibrium measure of \(A\), whose potential is bounded by one, gives
\[
    (t-C_Yh)\operatorname{cap}_Y(A)
        \le\int (Y*\mu_{\rm near})\,d\mu_A
        \le\mu_{\rm near}(\mathbb R^2)\le\sqrt3 h .
\]
It follows that \(t\le(C_Y+\sqrt3 E_{1/2})h <(3/2)(1/6)=1/4\), a contradiction. In the displayed strict inequality one can use \(\pi>3,\ e>2\). Hence every component of \(L\) has diameter less than one.

Fill the bounded complementary regions of \(L\) to form \(L^{\rm fill}\). Every component of \(L^{\rm fill}\) is the fill of one of the original components, and its diameter is no larger than that component's diameter. Indeed each connected compact smooth planar component has a single outer Jordan curve. The insides of the distinct outer curves are either nested or disjoint, and the maximal ones constitute the filled set. A single fill stays inside its original convex hull by separating lines. Thus every filled component has diameter less than one, independently of the number of particles or their total spread.

If \(K'\) has the same data, the unbounded exterior of \(L\) lies in the unbounded common exterior: it is in the actual free region and admits paths from infinity on which the total field is nonzero. A first encounter with \(K'\) would contradict its zero trace by continuation. Any unequal pair has a bounded connected Dirichlet discrepancy at frequency one inside \(L^{\rm fill}\). It must lie in one of the diameter-less-than-one components. Extending its eigenfunction by zero into a slab of width at most one gives \(\lambda_1\ge\pi^2>1\) by one-dimensional Poincaré, a contradiction. [Discrepancy lemma](ambiguity.md)

**What worked.** A connected planar continuum of macroscopic diameter costs a definite amount of *local* Bessel capacity. Filling the unobserved holes of a planar regular level cannot enlarge the diameter of an enclosing component. **Limit.** This continuum argument is particular to dimension two. Curves can have zero Newtonian capacity in dimension three.

## Experiment 3. The number and total mass of components can grow

Take any fixed sufficiently small disk \(B_a\) with Yukawa equilibrium mass \(c<1/24\). Such disks exist by a logarithmic capacity cutoff in \(B_{\sqrt a}\). For every \(m\) put \(m\) disjoint translates of this disk very far apart. The capacity potential of their union is bounded above by the sum of their individual equilibrium potentials by comparison. To transfer this comparison to the geometric kernel without a positivity-preserving convolution representation, one can instead use direct flux comparison. On each ball boundary the union and individual potential equal one, and on the exterior the union potential exceeds that single-ball potential. The exterior normal derivative of their difference is nonnegative there; hence the union equilibrium wall charge on that ball is no greater than its single-ball wall charge. The interior volume charge is the same. Thus the union measure is dominated by the sum of the translated measures. For any given \(m\), increase separations until the geometric interaction from all but a nearest ball is below \(1/24\) everywhere (for instance use the half-minimal-separation bound and \(m c\)). Then \(h<1/12\), uniformly in \(m\). Nonetheless the equilibrium **mass** is at least the sum of the interior volume charges \(m\pi a^2\), so it tends to infinity along this construction.

**What worked.** The planar criterion allows arbitrarily large diameter, volume, total Yukawa capacity, and number of components simultaneously. Low total scattered norm is not an assumption. **Limit.** The packing example uses separation growing with component count. The intrinsic criterion itself uses only the stated weighted measure.

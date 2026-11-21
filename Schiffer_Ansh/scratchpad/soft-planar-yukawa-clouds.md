# A one-wave criterion for arbitrary planar sound-soft configurations

Scale the actual compact soft solid by its wave number, \(K=k\bar D\subset\mathbb R^2\), so the frequency in this note is one. Write \(Y(x)=K_0(|x|)/(2\pi)\) for the Yukawa kernel and \(G(x)=iH_0^{(1)}(|x|)/4\) for the outgoing Helmholtz kernel. Let \(p=Y*\mu\) be the Yukawa equilibrium potential of \(K\), one on \(K\), tending to zero at infinity and satisfying \((1-\Delta)p=0\) off \(K\). Its positive equilibrium measure \(\mu=(1-\Delta)p\) includes unit density in the solid interior as well as the wall contribution. Put
\[
 h=\big\|\,|G|*p\,\big\|_\infty,\quad
 m=\inf_{0<r\le3}|G(r)|,\quad
 b=\int_{|y|\le1}Y(y)\,dy,\quad C_0=m^{-1}(1+b^{-1}).
\]
Here \(m,b>0\). The Hankel function has positive modulus for every positive radius by the Wronskian of \(J_0,Y_0\) and its modulus diverges at zero.

If \(h\le\min\{1/9,1/(100C_0)\}\), one prescribed incident travelling plane wave determines the true obstacle \(D\) among all admissible sound-soft rivals. The theorem imposes no bound on total diameter, number of components, total capacity or the rival. The hypothesis depends only on the true geometry and frequency.

## Experiment 1. A bounded continuous trace on each actual smooth wall

On the complex Banach space \(C(\partial K)\) with the supremum norm, let \(V[f]\) solve the Yukawa equation with boundary trace \(f\) in both the interior and exterior, decaying at infinity. Its continuous extension has compactly supported distributional charge \(\sigma=(1-\Delta)V[f]\) on the wall. On the exterior \(|V[f]|\le\|f\|_\infty p\) by the maximum principle applied to each rotated real part, and the same holds inside because \(p=1\). The outgoing potential of this charge has the exact form
\[
                         G*\sigma=V[f]+2G*V[f].
\]
This is the free resolvent identity \((G-Y)=2G*Y\) composed with \(\sigma\); \(V[f]=Y*\sigma\). Equivalently integrate by parts first for smooth traces and use the uniform maximum principle to approximate continuous ones. The convolution \(G*V[f]\) converges absolutely and continuously since \(p\) decays exponentially for this fixed compact set and the kernel has a locally integrable logarithmic singularity. The identity keeps the radiation condition even though \(V[f]\) by itself is a Yukawa field. This is the positive-reference argument of [the three-dimensional comparison](soft-yukawa-comparison.md).

The trace operator \(f\mapsto(2G*V[f])|_{\partial K}\) has norm at most \(2h\). Solve \(f+(2G*V[f])|_{\partial K}=-I|_{\partial K}\) for the prescribed incident \(I=e^{id\cdot x}\). The resulting true field has \(\|f\|_\infty\le(1-2h)^{-1}\). Choose a regular level \(1/3<t<1/2\) of \(p\) in the free exterior, and put \(L=\{p\ge t\}\). Outside \(L\) the scattered magnitude is at most
\[
                   (t+2h)/(1-2h)<1 ,
\]
since \(h\le1/9<1/8\). Only the positivity of the geometric equilibrium measure has been assumed. There is no bound on total variation of the complex physical charge and no uniform boundary regularity requirement over a family of admissible solids.

**What worked.** The smoothing convolution \(2G*V[f]\) is controlled directly by the positive envelope \(p\). **Where it stops.** The ordinary harmonic minimum principle for sublevels does not apply to \(p\), which solves the Yukawa equation. A bounded component with \(p<t\) is possible and cannot be discarded without another argument.

## Experiment 2. The capacity of every local piece forbids a large filled room

Since \(|G|*Y(z)\ge mb\) for \(|z|\le2\) and \(|G(z)|\ge m\) there, at every \(x\)
\[
             \mu(B_2(x))\le h/(mb),\qquad
             \int_{B_2(x)}p\le h/m .
\]
Choose the real Lipschitz cutoff \(\zeta\) equal to one on \(B_1(x)\), decreasing linearly to zero at radius two. Testing the global equilibrium equation by \(\zeta^2p\), and using \(0\le p\le1\), gives
\[
 \|\zeta p\|_{H^1}^2
   =\int\zeta^2 p\,d\mu+\int|\nabla\zeta|^2p^2
   \le C_0h\le1/100 .
\]
The measure pairing is valid in the Yukawa energy space; \(p\) is continuous on the smooth physical solid and its exterior. In particular the local portions of the level \(L\) have small relative capacity uniformly throughout space.

Suppose a component of the compact regular superlevel \(L\) has diameter at least \(1/2\). It is path connected, being a connected component of a smooth compact domain with boundary. Start a path at \(x\) and stop it at the first point \(y\) at distance \(1/2\). On this subpath \(\zeta p\ge t>1/3\). The orthogonal projection onto the line of \(y-x\) contains the full interval between the projected endpoints. On almost every perpendicular line over this interval choose a subpath point. The continuous function \(\zeta p\) there has value at least \(1/3\) and is zero outside \(B_2(x)\); the one-dimensional Sobolev fundamental theorem and Cauchy–Schwarz give line derivative energy at least \((1/3)^2/4\). Integrating over projected length \(1/2\) yields \(\|\nabla(\zeta p)\|_2^2\ge1/72\), a contradiction.

The regular level has finitely many compact boundary curves. Each connected component of \(L\), together with all its planar holes filled, lies in its convex hull and hence still has diameter less than \(1/2\). Take the outermost of the resulting Jordan disks; they have pairwise disjoint closures and open connected exterior by the Jordan curve theorem. Indeed the distinct outer curves were boundary components of one regular level and hence are disjoint; any nesting can be removed by keeping just the outer disks. Every exterior point of this union can be reached from infinity through nonzero true field. Rellich and the soft trace exclude any first encounter with an equal-data rival on such a path. Consequently any connected discrepancy lies in one of the disks. It has transverse width less than \(1/2\), giving first Dirichlet eigenvalue greater than one by the slab Poincaré inequality, incompatible with a nonzero physical discrepancy mode. [Discrepancy lemma](finitely-many.md)

**What worked.** In the plane a connected path spanning a fixed distance has a uniform lower relative energy cost. The estimate on each local superlevel portion therefore controls each filled component independently of the overall configuration. **Where it stops.** In higher dimensions a long thin continuum can have zero Newton capacity, so this projection estimate cannot give the same diameter conclusion.

## Experiment 3. An explicit planar packing quantity and an unbounded-capacity class

There exist universal \(0<c<C<\infty\) such that
\[
          c(1+|x|)^{-1/2}\le (|G|*Y)(x)\le C(1+|x|)^{-1/2}.
\]
On bounded sets the convolution is positive and continuous: both kernels have locally square-integrable logarithmic singularities and \(Y\) has exponential decay. At large radius use \(|G(r)|\asymp r^{-1/2}\) and the positive Yukawa mass inside \(B_1\) for the lower bound. For the upper bound split \(|y|\le|x|/2\), where \(|G(x-y)|=O(|x|^{-1/2})\), from the remainder. There \(Y(y)\le C e^{-|x|/8}e^{-|y|/4}\), and \(\int|G(x-y)|e^{-|y|/4}dy\) is uniformly bounded by local integrability and boundedness off the unit ball. [Bessel asymptotics at zero](https://dlmf.nist.gov/10.7) · [Hankel asymptotics at infinity](https://dlmf.nist.gov/10.17) · [Modified Bessel asymptotics](https://dlmf.nist.gov/10.40)

Thus the criterion is equivalent, up to absolute constants, to smallness of the positive scalar \(\sup_x\int(1+|x-y|)^{-1/2}d\mu(y)\). For any finite cover of \(K\) by smooth \(K_i\), including intersecting sets, \(p_K\le\sum_i p_{K_i}\) by Yukawa comparison. One sufficient upper bound is therefore
\[
 C\sup_x\sum_i\frac{C_Y(K_i)}{(1+\operatorname{dist}(x,K_i))^{1/2}},
 \qquad C_Y(K_i)=\mu_{K_i}(K_i).
\]
For a dimensionless disk of radius \(r\), the Yukawa potential is \(1\) inside and \(K_0(|x|)/K_0(r)\) outside. Its capacity is \(\pi r^2+2\pi r K_1(r)/K_0(r)\sim 2\pi/\log(1/r)\) as \(r\downarrow0\). [Modified Bessel behavior at the origin](https://dlmf.nist.gov/10.30)

At any fixed physical frequency, take arbitrarily many copies of one sufficiently small disk with centers separated far enough for the displayed row to be small. A nearest-disk estimate bounds the contribution of every other disk by its separation row with a universal factor. Their total Yukawa capacity can grow without bound: for each finite count, the equilibrium energy of the sum of the individual measures approaches the sum of the self energies as all mutual distances tend to infinity, since the Yukawa kernel decays exponentially. The dual energy principle then lower bounds capacity of the union by arbitrarily close to the sum of the individual capacities. The true cluster cover need not be supplied to the rival.

**What worked.** The Yukawa equilibrium is positive and the angular decay of the two-dimensional radiating kernel survives averaging by \(Y\). Both local crowding and long-range interactions appear in a single positive geometric estimate. **Where it stops.** A connected planar obstacle with diameter bounded below cannot itself make this scalar arbitrarily small at fixed frequency, as the same local projection argument shows.

## Experiment 4. The Newton-envelope comparison in every dimension \(n\ge3\)

Again put \(k=1\) by scaling. Let \(N\) be the positive Newton kernel, \(Y=(1-\Delta)^{-1}\) the positive Yukawa kernel and \(G\) the outgoing Helmholtz kernel in dimension \(n\). Use now the *Newton* equilibrium measure \(\mu_N\) of the actual solid and \(p_N=N*\mu_N\). Set
\[
          a=\|(N-Y)*\mu_N\|_\infty,\qquad
          b=\||G|*Y*\mu_N\|_\infty .
\]
The two bounds \(a\le1/8,\ b\le1/24\) suffice for uniqueness from one travelling plane wave against all soft rivals. The bounds have neither an enclosure nor a multiplicity restriction and use absolute kernels accessible from the true geometry. For \(n=3\) the [specialized Yukawa comparison](soft-yukawa-comparison.md) gives stronger constants.

Use the same continuous boundary trace series. Its static Yukawa solution obeys both \(|V[f]|\le\|f\|_\infty p_N\) and \(|V[f]|\le\|f\|_\infty (Y*\mu_N)/(1-a)\). Both are positive Yukawa supersolutions bounding \(|f|/\|f\|_\infty\) on the actual boundary after rotation: \(p_N=1\) there and \(Y*\mu_N=p_N-(N-Y)*\mu_N\ge1-a\). The kernel difference \(N-Y\) is positive, for example from the heat representations. Thus the dynamic operator \(2G*V\) has norm at most \(q=2b/(1-a)\le2/21\), and the trace inverse has norm at most \((1-q)^{-1}\). Its scattered modulus outside \(L=\{p_N\ge1/2\}\) is bounded by \((1/2+q)/(1-q)<1\). The exterior of \(L\) is connected by the ordinary harmonic minimum principle.

On \(L\) one has \(Y*\mu_N\ge1/2-a\). The static resolvent identity \(N*Y=N-Y\) thus gives
\[
             \|N*\mathbf1_L\|_\infty\le a/(1/2-a)\le1/3 .
\]
The Newton Schur estimate of [the three-dimensional intrinsic proof](soft-capacitary-clouds.md) holds verbatim in \(n\ge3\), and excludes any nonzero Dirichlet mode at frequency one inside \(L\). The convolution identity \(G*\sigma=V+2G*V\) is valid in distributions; \(G\) is locally integrable in every dimension and \(V\) for the continuous trace is bounded, continuous and exponentially decaying. Thus its dynamic convolution is continuous even in dimensions where \(G*Y\) itself is singular at the origin.

These two tests admit a single sufficient scalar. In every \(n\ge3\) one has \(|G(r)|\ge c_n N(r)\) for all \(r>0\). The ratio approaches a positive constant at zero, is positive and continuous away from zero by the Bessel Wronskian, and behaves as a positive constant times \(r^{(n-3)/2}\) at infinity. Thus \(a\le b/c_n\) by \(N-Y=N*Y\). The single requirement \(b\le\min(1/24,c_n/8)\) suffices.

**What worked.** The two positive estimates control the radiation correction and the Newton potential of available discrepancy volume, with no differentiated singular kernels. **Where it stops.** In dimensions \(n\ge4\), \(G\) decays more slowly than \(N\) at infinity, so distant contributions to the radiating bound may dominate those of the static one.

## Experiment 5. Unbounded longitudinal extent at fixed positive thickness in \(n\ge4\)

Let \(1\le q<(n-1)/2\) and let \(\Pi\) be any affine \(q\)-plane. There is \(c_{n,q}>0\) such that **every bounded admissible soft solid within distance \(b\) of \(\Pi\) is determined by one travelling plane wave whenever \(kb<c_{n,q}\)**. There is no bound on its extent parallel to \(\Pi\), component count or total capacity. Neither plane nor tube is required of any rival. In particular, in dimension four any sufficiently thin fixed-radius cylinder supports arbitrarily long connected examples at the same frequency.

Scale \(k=1\), put \(m=n-q\ge3\), and write \(\rho=\operatorname{dist}(x,\Pi)\). For \(b\le1/4\) the continuous Yukawa supersolution
\[
  P_b(\rho)=
  \begin{cases}1,&\rho\le b,\\Y_m(\rho)/Y_m(b),&\rho>b,\end{cases}
\]
is one on the infinite tube; \(Y_m\) is the radial Yukawa fundamental solution in the \(m\) transverse dimensions. It is nonincreasing in \(\rho\) and solves the homogeneous equation on \(\rho>b\); the interior volume and outward normal jump give a positive distributional Yukawa source. Comparison on the actual bounded solids, and the decay of their static extensions at infinity, gives \(|V[f]|\le\|f\|_\infty P_b\) everywhere. Using an infinite cylinder as an upper barrier does not alter the compact support of the actual charge or the radiation of its Helmholtz potential.

Set \(s=(n-1)/2\). The absolute Helmholtz kernel is bounded by \(C_n r^{2-n}\) for \(r\le1\) and \(C_n r^{-s}\) for \(r\ge1\). Integrating these bounds in the \(q\) longitudinal coordinates gives
\[
 \int_{\mathbb R^q}|G_n((u,z))|du
 \le C_{n,q}
 \begin{cases}|z|^{2-m},&0<|z|\le1,\\
               |z|^{q-s},&|z|\ge1 .
 \end{cases}
\]
For small \(|z|\) substitute \(u=|z|v\) in the Newton bound and use \(n-2>q\), then bound the far tail by \(q<s\). For large \(|z|\) the same substitution integrates the far power. The piecewise majorant is radial decreasing in the transverse \(m\)-space. Its convolution with the radial decreasing \(P_b\) is largest at zero, by rearrangement.

For \(0<b\le1/4\), \(Y_m(b)\asymp b^{2-m}\). For \(b\le \rho\le1\), \(P_b(\rho)\le C(b/\rho)^{m-2}\); for \(\rho\ge1\), \(P_b(\rho)\le C b^{m-2}Y_m(\rho)\). The latter decays exponentially in \(\rho\). The preceding convolution is therefore bounded by
\[
 C_{n,q}\left[b^2+b^{m-2}\int_b^1 \rho^{3-m}d\rho+b^{m-2}\right]
 =
 \begin{cases}O_{n,q}(b),&m=3,\\
 O_{n,q}(b^2\log(1/b)),&m=4,\\
 O_{n,q}(b^2),&m\ge5 .
 \end{cases}
\]
Call this upper bound \(e_b\); it controls \(\||G_n|*P_b\|_\infty\), independently of the actual longitudinal extent. Choose \(b\) small enough that \(2e_b<1/8\) and \(P_b(1/2)<1/2\). The continuous trace equation gives \(\|f\|_\infty\le(1-2e_b)^{-1}\). At every point of transverse distance greater than \(1/2\) the scattered modulus is less than \((1/2+1/8)/(1-1/8)=5/7\). The exterior of this infinite tube is connected since \(m\ge2\), and every point there has a path to infinity remaining outside the tube. Consequently every discrepancy must lie inside the tube. Each transverse coordinate has width at most one inside it. The elementary slab Poincaré inequality gives first Dirichlet eigenvalue at least \(\pi^2>1\) on such a discrepancy, which excludes it.

**What worked.** Absolute radiating decay is integrable along the entire longitudinal plane once \(q<(n-1)/2\). The infinite tube's transverse Yukawa envelope therefore controls an arbitrary finite section uniformly. **Where it stops.** At \(q=(n-1)/2\) the longitudinal majorant diverges logarithmically. A three-dimensional wire is exactly such a borderline case.

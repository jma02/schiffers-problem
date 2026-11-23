# Which single native receivers order the capacity of nearby nested solids?

In three dimensions fix \(k>0\) and a traveling incident plane \(e^{ikd\cdot x}\). Write \(F(\omega)\) for its scattered coefficient in \(e^{ikr}/r\). At electrical sphere size **\(kR=4\)** there is a strictly increasing analytic family of strictly convex soft solids starting at the round sphere for which **both complex numbers \(F(d),F(-d)\) are exactly constant**. The Newtonian capacity increases strictly. Yet one real projection of this same one-wave column, with a fixed angular weight of degree nine and \(L^2(d\omega/4\pi)\) norm below **2.166**, estimates every nearby nested pair's capacity increment with relative error below **0.000004113** in a sufficiently small common shape neighborhood. No modified coating, Born coefficient or additional physical illumination enters either conclusion. The neighborhood radius is not evaluated. [Outward-rounded verifier](sphere_capacity_receivers.py)

## A phase test for finite differences and its converse

Let \(q_e=\partial_\nu U_e\) denote the outward total-field conormal for mathematical plane \(e\) on the known reference. For a fixed possibly complex receiver weight \(w\) on the observation sphere set \(R_w(F)=\int F(\omega)w(\omega)d\omega/(4\pi)\). A point receiver has the evident evaluation version. Put \(q_w=\int q_{-\omega}w(\omega)d\omega/(4\pi)\). For normal speed \(h\), the Dirichlet shape derivative and reciprocity give
\[
 D[-4\pi R_w(F)]h=\int_\Gamma h\,q_d q_w\,dS.
\]
With capacity normalized by \(\operatorname{Cap}(B_R)=4\pi R\), its Hadamard derivative is \(\int_\Gamma h c^2\,dS\), where \(c>0\) is the outward derivative of the static potential equal to zero on the wall and tending to one at infinity. It follows from static Green's identity and differentiating the zero Dirichlet condition. [Reciprocal shape derivative](soft-backscatter-slope-and-conformal-moments.md)

If the continuous quotient \(\Re(q_d q_w)/c^2\) lies in a strict interval \((m,M)\) on a smooth reference, the same bounds hold throughout a sufficiently small \(C^2\) shape neighborhood. The moving conormals for the fixed incident and receiver waves, as well as the static conormal, depend continuously in \(C^0\) under pullback, by exterior elliptic boundary estimates and uniqueness. For two nested graphs in one tubular chart, interpolate the ordered graph heights linearly. The physical normal speed is the nonnegative height difference times the positive cosine between reference and moving normals. Integrating the two derivatives gives
\[
 m\,\Delta\operatorname{Cap}\le -4\pi\Re\,\Delta R_w(F)
                                     \le M\,\Delta\operatorname{Cap}.
\]
For proper nesting among these regular solids, the static increment is strictly positive. A constant phase can be incorporated in \(w\). For a single complex point receiver such a strictly positive lower comparison is possible if its conormal products all lie in an open half-plane through the origin. Conversely, concentrating nonnegative smooth speeds near a point tests that half-plane condition pointwise for any uniform positive lower factor.

If zero lies instead in the interior of the convex hull of the complex products, there exist genuinely strictly nested shapes with *identical complex point readings*. The same applies to several readings when the real vector of all products surrounds the origin in their common real coordinate space. In the simplex case, choose positive normalized analytic bumps at the marked surface points, concentrated enough that their integral vectors retain rank and positive barycentric coordinates. On the sphere one may use normalized \(e^{-\lambda |p-p_j|^2}\), or their latitude averages. The smooth shape-to-reading map on these finitely many analytic heights has a strictly positive null velocity and surjective derivative. The implicit function theorem through the exact reference gives an analytic level curve with all these height coefficients strictly increasing locally. This proves strict nesting of the actual filled solids for every pair on this curve and keeps strict convexity near the sphere. When only the full convex-hull condition is known, use finitely many spanning vectors with a strictly positive linear dependence and solve on a complementary subspace. Full column differences in the \(kR=4\) example are guaranteed by the capacity receiver below.

## Certified transitions for the ordinary forward and backscatter directions

For \(x=kR,\ t=\widehat p\cdot d\) on the reference sphere, its scaled conormal is
\[
 q(t)=R q_d(p)=-\frac{i}{x}\sum_{\ell\ge0}
             \frac{(2\ell+1)i^\ell}{h_\ell^{(1)}(x)}P_\ell(t).
\]
This follows from the Wronskian after differentiating the separated plane minus its outgoing Dirichlet correction at radius \(R\). Thus the normalized forward product equals \(Q_F(s)=q(\sqrt s)q(-\sqrt s)\) on \(0\le s\le1\), and the normalized backscatter product equals \(Q_B(t)=q(t)^2\) on \(-1\le t\le1\). These are the **first failures of uniform local capacity ordering as the electrical size increases from zero**, independent of the direction of the original plane:

| Native point | Window of proof | Unique critical \(kR\) within the window |
|---|---|---|
| Forward | \(3.53959\) to \(3.53961\) | \((3.53960024557,3.53960024559)\) |
| Backscatter | \(0.30325\) to \(0.30340\) | \((0.30328097954,0.30328097956)\) |

In the shown window below its critical size a fixed real rotation of that receiver orders **every nested pair in a common neighborhood** of the given sphere, with a strictly positive capacity lower bound. Above the critical size, the complex point receiver is constant along a strictly increasing analytic family through the sphere. At the critical size the phase width equals \(\pi\), so the uniform positive lower comparison fails there. We make no assertion that such a family through the exact critical sphere exists. Nearby nonspherical ellipsoids and other strictly convex shapes inherit each strict test on the corresponding side.

The positive assertion extends all the way down to \(kR=0^+\). With \(\texttt{--positive-bands}\) the verifier enclosed all \(x\in[.05,3.53959]\) for the forward product and all \(x\in[.05,.30325]\) for the back product. It selected a phase rotation on each electrical interval from the two endpoint angular values at its midpoint. For its midpoint finite product polynomial the Bernstein coefficient at index \(i\) is \(\sum_{j=0}^i a_j\binom ij/\binom Dj\) for monomial coefficients \(a_j\) and degree \(D\) on \([0,1]\). Use \(u=(t+1)/2\) for backscatter. Every real Bernstein coefficient after that rotation exceeds the sum of the truncation and electrical-interval errors. Indeed if \(C\) is the midpoint finite conormal coefficient mass and \(D_0\) is the enclosed variation of those coefficients plus their uniform omitted tail, the modulus change of its product is at most \(D_0(2C+D_0)\). The run used 35,763 accepted electrical intervals for forward, 179 for back. For \(0<x\le.05\), the monopole is \(e^{-ix}\), while \(|x h_1^{(1)}(x)|=\sqrt{1+x^{-2}}\) gives first-order coefficient at most \(3x\). The degree-to-degree bound from the Hankel recurrence costs ratio at most \((5/3)/59<.029\) on the remaining coefficient tail. Hence \(|e^{ix}q(t)-1|<3.1x\) throughout the sphere. Each product, rotated by \(e^{2ix}\), has positive real part there.

Here are the enclosures behind both transitions. On each entire window the program proves \(\Im(\bar Q\,\partial_s Q)>0\) (respectively \(\Im(\bar Q\,\partial_t Q)>0\)) throughout the full angular interval. Hence the phase has a strictly increasing lift with width \(W(x)\). For \(A,B\) its two endpoint values the program checks \(\Re(\bar A B)<0\) and \(\partial_x\Im(\bar A B)<0\). At midpoint electrical size \(W(x)\in(3,3.3)\), by summing the enclosed changes on 1,024 angular intervals, each lying in the open half-plane of its left endpoint. Continuity therefore keeps the total phase near the same negative-axis crossing throughout the window. Opposite endpoint signs at the refined radii prove precisely one crossing of \(W=\pi\). A strictly increasing phase sweep of width below \(\pi\) lies in an open half-plane, whereas one of width above \(\pi\) has its convex hull containing zero in its interior.

At \(x=4\) the five physical latitudes \(t=-1,-5/8,-1/4,0,1\) give a nonsingular real four-dimensional affine simplex of \((Q_F(t^2),Q_B(t))\). The exact barycentric coordinates of zero are enclosed around
\[
   0.10640611,\quad0.23227426,\quad0.10202432,\quad0.10255542,
                         \quad0.45673988 .
\]
Each is rigorously above \(0.10\). Thus even *joint* forward and backwards receivers have the exact strictly nested ambiguity described above. The simplex persists when the true sphere is perturbed slightly, including genuinely triaxial ellipsoids. Constancy applies to the complete complex values, hence also to forward extinction, total scattering cross section and both point intensities. No far-away satellites are needed.

## One low-gain receiver for a capacity measurement at \(kR=4\)

Use the zonal angular receiver \(w(\omega)=\sum_{\ell=0}^9 w_\ell\sqrt{2\ell+1}P_\ell(d\cdot\omega)\) with rational complex coefficients. The list of real/imaginary integer pairs, divided by \(10^6\), is
\[
 (144356,-136288),\ (115749,-257676),\ (415550,-28544),\
 (934820,-29252),\ (1119801,29735),\ (977488,317832),\
 (624910,567567),\ (237440,561449),\ (3993,339712),\ (-34978,103817).
\]
Let \(c_\ell\) be the Legendre coefficients of the dimensionless \(q(t)\) above. By the spherical addition theorem the scaled reciprocal conormal is exactly
\[
 W(t)=R q_w(p)=\sum_{\ell=0}^9
          (-1)^\ell w_\ell c_\ell P_\ell(t)/\sqrt{2\ell+1}.
\]
Its rigorous relative capacity-density error on the sphere is
\[
 \sup_{-1\le t\le1}|\Re(q(t)W(t))-1|
       <0.000004112321,\qquad
       (\sum |w_\ell|^2)^{1/2}<2.166 .
\]
Here the sphere static conormal is \(1/R\). The first section therefore gives the native one-real-reading capacity estimate stated at the outset. The weights were fit once by regularized real least squares on the known sphere, rounded to the displayed rationals, then validated independently on the entire angular interval. No noise gain smaller than this fixed \(L^2\) norm bound is assumed. The reference calibration is axisymmetric about the prescribed plane direction; changing that direction rotates the preset.

## A general criterion for receiver design, and a limit of complex calibration

For any smooth regular reference solid with connected exterior, a fixed frequency and incident direction, the condition \(q_d\ne0\) everywhere on its wall is necessary and sufficient for the following assertion. For *every* \(\delta>0\) there is a smooth receiver using finitely many harmonics so that the real observable \(-4\pi\Re R_w(F)\) estimates capacities of all nearby nested pairs with relative error below \(\delta\). Necessity already follows from any such uniform error below one, by the concentrated speed test at a zero of \(q_d\).

For sufficiency the reciprocal conormals of finite spherical harmonic receiver weights are complex-linearly dense in \(C(\Gamma)\). If a finite complex measure \(f\) on \(\Gamma\) annihilates all of them, the far field of the unique exterior radiating Dirichlet solution with boundary datum \(f\) vanishes against all angular harmonics by reciprocal Green's identity. This distributional solution and its smooth far trace can be defined by the exterior Poisson solution operator on \(H^{-s}(\Gamma)\) for any \(s>\dim\Gamma/2\), extending the smooth-data reciprocity identity by continuity. Exterior Rellich and the prescribed distributional trace give \(f=0\). Hahn–Banach and measure duality prove the density. Approximate \(c^2/q_d\) uniformly to a tolerance small compared to \(\min c^2/\max|q_d|\), then apply the neighborhood and shape-path argument above. This is a mathematical design/calibration on the specified reference. Only one native incident column is used in the resulting measurement. No uniform bound on the needed receiver norm follows from density.

Alternatively fix in advance any nonempty open observation aperture. Smooth weights compactly supported in that aperture still suffice, because their annihilator's real-analytic Dirichlet far-field pattern would vanish throughout the aperture, hence throughout the sphere. A finite complex combination of point measurements from the same aperture suffices as well, by the pointwise version of this annihilator argument or quadrature of the smooth weight. These aperture conclusions assert existence without the degree-nine receiver's numerical gain bound.

There is an analytic obstruction to **exact complex** capacity derivative calibration even on a sphere at any \(kR>0\). For any \(L^2\) receiving weight, its rotational average about \(d\) yields a reciprocal conormal \(W(t)\) entire in the complex latitude \(t\): angular coefficients of the receiver grow at most polynomially, and each is multiplied by \(1/h_\ell^{(1)}(x)\), which decreases factorially for fixed \(x\). The physical conormal \(q(t)\) itself is an entire function of exponential type, by \(|P_\ell(t)|\le(2|t|+1)^\ell\) and that same bound. It has at least one complex zero. Otherwise Hadamard factorization gives \(q(t)=e^{A t+B}\). The \(\ell\)-th Legendre coefficient of such an exponential, for \(A\ne0\), is asymptotic to \((2\ell+1)e^B A^\ell/(2\ell+1)!!\) by the regular modified spherical Bessel series; \(A=0\) has only the constant coefficient. The actual one is asymptotic to \((2\ell+1)(ix)^\ell/(2\ell-1)!!\); comparing absolute values would require \((2\ell+1)(x/|A|)^\ell\) to tend to a fixed nonzero constant, which is impossible. Exact complex equality of the two Hadamard densities would imply \(q(t)W(t)=1\) on the real interval after rotational averaging, hence everywhere by analyticity, contradicting that zero. This particular obstruction does not address equality of **only the real part**. The working degree-nine design exploits this distinction. The verifier also tests full complex reciprocal interpolation: degrees 12 and 40 give error bounds 0.586 and 0.00610 with respective gains above \(10^3\) and \(10^{31}\) in these particular interpolants.

## Interval details

Run the verifier with \(\texttt{--check}\). It uses 320-bit Arb throughout certificate evaluations. Set \(n=29\), or \(n=40\) for the last complex trial. For degrees \(\ell>n\), recurrence gives \(|H_{\ell+1}|\ge((2\ell+1)/x-1)|H_\ell|\) after the checked starting pair satisfies \(|H_{n+1}|>|H_n|\). Legendre derivative suprema through degree two on \([-1,1]\) are bounded by \(1,\ell^2,\ell^4\), using the endpoint derivative formula or the Markov inequality twice. For the electrical derivative, \(c'_\ell=c_\ell(H_{\ell+1}/H_\ell-(\ell+1)/x)\), and its tail costs at most \(((3\ell+2)/x+1)|c_\ell|\). Each weighted coefficient majorant decreases in ratio below \(1/2\); twice its first term controls the rest. Bounds for \(q\) and both angular derivatives give the products' truncation errors. For the forward product the discarded angular error is even, so its \(t^2\)-derivative is bounded by half the supremum of its second \(t\)-derivative. On each short electrical window, use its midpoint coefficient polynomial and the radius times the sum of differentiated Legendre coefficients for the uniform variation. The endpoint electrical derivatives use the direct Legendre sum. The sign and angular increments are checked using the product polynomial on each of 1,024 subintervals. The sensitivity formulas are analytic across \(s=0\).

For capacity calibration, \(q_nW-1\) is a finite polynomial of known degree. Evaluate it and its discrete Chebyshev transform using exact enclosed cosine nodes. The requested supremum is bounded by the sum of the coefficient magnitudes (using the real polynomial for the degree-nine test), plus the actual omitted conormal tail times \(\sum|W_\ell|\) in the ordinary Legendre basis. Numerical fitting is not invoked in validating the given ten rational weights.

**What worked.** The phase sweep distinguishes strict capacity ordering from actual scalar ambiguity at the first transition of each point receiver. At \(kR=4\) a low-gain receiver resolves the capacity change missed by the two unweighted point evaluations. **Where it stops.** Electrical sizes above the displayed critical windows were not classified in general. A positive capacity difference distinguishes nested candidates; it does not identify every nonnested shape. All comparisons of actual capacities here are local in the geometry of the candidate pair.

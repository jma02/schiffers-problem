# One common plane wave excludes skew rotation axes

Let \(d\in S^2\), \(k>0\). Suppose two bounded admissible bodies of revolution give the same nonzero complex far field \(F(\omega,d)\) at this incidence. Let \(c_a+\mathbb R a\) and \(c_b+\mathbb R b\) be their respective nonparallel rotation axes, and assume \(a,b\) are both nonparallel to \(d\). Then the two affine axes meet. At their intersection \(c\) the centered round harmonic coefficients satisfy

\[
 |(F_c)_{lm}|\le C^{l+1}/(l!)^{3/2},\qquad
 F_c(\omega)=e^{ikc\cdot(\omega-d)}F(\omega,d).
\]

In particular \(c\) is the genuine, unique puncture of the real scattered Helmholtz field. It belongs to the closure of every competing admissible obstacle. There is no assumption on the angle between the two meridional planes or the placement of \(d\) in the direction plane of the two axes. This specializes to perpendicular transverse axes through heights \(z_1,z_2\), where it gives \(z_1=z_2\). The argument uses only the holomorphic rotation symmetry and the joint growth available for either homogeneous boundary condition.

## 1. Two entire functions in different meridional coordinates

Use the bilinear complex quadric \(Q=\{\omega\in\mathbb C^3:\omega\cdot\omega=1\}\). With \(x=a\cdot\omega,\ z=d\cdot\omega\), the centered column of the first candidate is an entire function \(f(x,z)\) on \(\mathbb C^2\). Indeed reflection in the plane spanned by \(a,d\) through \(c_a\) preserves the obstacle and the incident wave after centering. Over the \((x,z)\)-plane the two quadric sheets are interchanged by this reflection. The branch conic is smooth since the real span of \(a,d\) has positive definite metric, so an even holomorphic series in the normal coordinate descends through its branch. The same assertion for the other candidate gives an entire \(g(y,z)\), \(y=b\cdot\omega\). Nonzero data make both nonzero functions.

The complex rotation estimate in [the one-axis proof, Experiment 1](oblique-axis-growth.md) yields

\[
 \log^+|f(x,z)|\le C(1+|x|+\sqrt{|z|}),\qquad
 \log^+|g(y,z)|\le C(1+|y|+\sqrt{|z|}).
\]

The affine phase relationship on \(Q\) is

\[
   g(b\cdot\omega,d\cdot\omega)
       = e^{ik(c_b-c_a)\cdot(\omega-d)} f(a\cdot\omega,d\cdot\omega). \tag{1}
\]

## 2. Linear-scale growth sees only the axial coordinate

For \(t\to\infty\), say positive integers, put \(u_t(x,z)=t^{-1}\log|f(tx,tz)|\) and \(v_t(y,z)=t^{-1}\log|g(ty,tz)|\). These are locally uniformly upper-bounded plurisubharmonic functions. Each has bounded \(L^1\)-norm on compact sets: choose a fixed point \((x_0,z_0)\) at which \(f\ne0\), apply the submean inequality on a fixed sufficiently large ball centered at \((x_0/t,z_0/t)\), and use the local upper bound for the positive part. Its center value is \(O(1/t)\). Apply this separately for \(g\). Plurisubharmonic compactness gives a common subsequence with \(L^1_{\mathrm{loc}}(\mathbb C^2)\) limits \(U,V\), with their unique plurisubharmonic representatives. The upper estimates pass to these representatives by the ball submean inequality. They give \(U(x,z)\le C|x|\), \(V(y,z)\le C|y|\). For a fixed first coordinate the restriction in \(z\) is bounded-above subharmonic on the entire plane or is identically \(-\infty\). Liouville thus gives \(U=U(x)\) and \(V=V(y)\). Both are finite almost everywhere. [Demailly, *Complex Analytic and Differential Geometry*, Chapter I, subharmonic and plurisubharmonic compactness](https://www-fourier.ujf-grenoble.fr/~demailly/source_files/analgeom/agbook.pdf)

Pass (1) to the nonzero regular part of the limiting quadratic cone \(C_0=\{\zeta\cdot\zeta=0\}\). It is important that for \(t<\infty\) the identity is on the displaced cone \(C_t=\{\zeta\cdot\zeta=t^{-2}\}\). Choose a patch of \(C_0\) where the two projections

\[
  \zeta\mapsto(a\cdot\zeta,d\cdot\zeta),\qquad
  \zeta\mapsto(b\cdot\zeta,d\cdot\zeta)
\]

are both regular. Their critical sets are the sections by the corresponding meridional planes, which have empty interior. Parametrize nearby \(C_t\) using the first projection and the local branch of its normal square root. For \(t\to\infty\) the resulting \(\zeta_t(x,z)\) tends holomorphically and locally uniformly with derivatives to \(\zeta(x,z)\). The second projection then gives local biholomorphisms \(T_t:(x,z)\mapsto(b\cdot\zeta_t,z)\) converging with first derivatives to the nonsingular \(T\). On smaller compact patches \(v_t\circ T_t\to V\circ T\) in \(L^1\). For the term \(v_t-V\) use the uniform inverse-Jacobian bound and the \(L^1\) limit. For \(V\circ T_t-V\circ T\) approximate \(V\) in \(L^1\) on a slightly larger compact by continuous functions and use the same Jacobian bound.

Evaluating (1) at \(t\zeta_t\), taking logarithmic moduli, and dividing by \(t\) now yields on every such patch, almost everywhere,

\[
 V(b\cdot\zeta)-U(a\cdot\zeta)
       =-k(c_b-c_a)\cdot\Im\zeta. \tag{2}
\]

The exceptional proper analytic subsets have measure zero. In particular one can use (2) at a generic \(\zeta\) and at its reflection \(\zeta'\) in the real two-plane spanned by \(a,b\), extended complex-linearly. Their axial coordinates agree, and \(\zeta-\zeta'=2(n\cdot\zeta)n\) for a real unit normal \(n\). Subtracting gives \(2k((c_b-c_a)\cdot n)\Im(n\cdot\zeta)=0\) almost everywhere on a nonempty open cone patch. The imaginary factor is nonzero on an open set; for example the cone contains \(\zeta=p+in\) for every real unit \(p\perp n\). The excluded projection singularities can be avoided by perturbation. Consequently \((c_b-c_a)\cdot n=0\). The nonparallel affine axes are coplanar and hence intersect.

**What worked.** The order-\(1/2\) growth in the incident coordinate disappears at the linear scale where a translation has nonzero growth. A bounded-above subharmonic function of that coordinate must be constant. Reflection on the limiting cone then compares the two possible signs at a fixed pair of axial coordinates, even though reflection in the axes' direction plane need not preserve either physical body.

## 3. The quantitative estimate once the axes meet

Set their intersection \(c\) as origin. Project \(Q\) onto \((x,y)=(a\cdot\omega,b\cdot\omega)\), and write \(s=n\cdot\omega\), \(s^2=1-q_2(x,y)\) for the positive definite real quadratic form of the planar component. The meridional square-root estimates now hold for the same normalized \(F_c\) on both sheets. Since \(|d\cdot\omega|\le C(1+|x|+|y|)\), those sheet values both obey

\[
 \log^+ |F_c|\le C(1+|x|+\sqrt{|y|}),\qquad
 \log^+ |F_c|\le C(1+|y|+\sqrt{|x|}).
\]

Write \(F_c=A(x,y)+sB(x,y)\), with the even sheet trace and the odd sheet difference divided by \(s\). Both functions are entire by the smooth branch conic and the convergent local even and odd Taylor series in \(s\). The same bounds hold for \(A\), and for \(B\) whenever \(|s|\ge c_0>0\). For a uniform bound everywhere, fix \(x,y\). As a polynomial of \(x'\) the factor \(1-q_2(x',y)\) has two roots and nonzero constant leading coefficient independent of \(y\). Choose \(1\le r\le4\) such that the circle \(|x'-x|=r\) is at distance at least \(1/4\) from both roots; the two excluded radial intervals have total length at most one. Hence \(|s|\) has a fixed positive lower bound on this circle. The maximum principle for \(B(\cdot,y)\), with \(|x'|\le|x|+4\), proves both desired estimates at its center.

Cauchy for the coefficient of \(x^iy^j\) of either function, on radii \((i+1,(j+1)^2)\) and then \(((i+1)^2,j+1)\), gives respectively \(C^{i+j+1}/[i!(j!)^2]\) and \(C^{i+j+1}/[(i!)^2 j!]\). Taking the geometric mean and summing over \(i+j=m\) yields the real-sphere uniform degree-\(m\) bound \(C^{m+1}/(m!)^{3/2}\), using the binomial coefficient bound. The factor \(s\) in \(sB\) is one linear function of \(\omega\); its shift by one in degree costs only a polynomial. Projecting the tail after deleting all polynomials below degree \(l\) proves the announced round coefficient estimate.

The spherical outgoing multipliers on any compact positive radius interval grow at most \(C^{l+1}l!\). Therefore the exterior scattering field extends as a single-valued analytic solution to all of \(\mathbb R^3\setminus\{c\}\). Entire outgoing uniqueness and the nonzero column make that point nonremovable. The exterior of a competitor remains connected when the point is deleted; if it lay there, the competitor field would supply a removable extension. A second distinct candidate puncture would remove the first by the same continuation argument. In particular all generating nonaxial candidate axes with at least two distinct directions pass through this single data-determined point; the position can also be read from the [great-circle log moments](unknown-center-indicator.md).

**Where it stops.** A \(3/2\) factorial bound gives a unique puncture, and does not identify every body about axes passing through that point. The two-variable test model in [the one-axis paper, Experiment 4](oblique-axis-growth.md) reaches this exponent in the coplanar incidence case. No physical uniqueness conclusion for arbitrary unknown profiles follows solely from that decay.

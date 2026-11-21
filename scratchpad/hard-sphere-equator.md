# One plane wave identifies a 3D hard ball for every 0 < ka <= 1

Suppose the full complex far field at one prescribed \(k,d\) comes from
a 3D sound-hard ball of radius \(a\), with \(0<ka\le1\). **The ball
is the only admissible hard obstacle with those data, and no admissible
soft obstacle has those data either.** There is no
assumption on the position, size, topology or symmetry of the rival,
and in particular it need not contain a prescribed concentric core.
Translations only rephase the data, so center the proof at the true
center. Rescale to \(k=1\), write \(z=ka\) for the ball radius, \(r\)
for dimensionless radial distance, \(t=\hat x\cdot d\), and take \(d\)
as the vertical axis. Only a single constant boundary type on each
candidate is considered.

The new point concerns what happens **inside** the ball. The field
continues to punctured space, but may grow enormously near the center.
Rather than try to prove it has a phase lift there, test which walls
can cross its **equatorial plane**. At all interior equatorial radii the
two real gradients of the continued field span the meridian plane.
On the sphere itself the imaginary part has nonzero meridian slope
at every nonpolar latitude. Together those facts force any matching
wall to include the whole sphere.

## 1. A sufficient test on the radial coefficients

Let \(j_l,y_l\) be spherical Bessel functions, \(h_l=j_l+i y_l\).
The radial coefficient of the total field at \(r=z\) is
\[
 b_l=j_l(z)-\frac{j_l'(z)}{h_l'(z)}h_l(z)=\frac{i}{z^2h_l'(z)}
\]
by the Wronskian. Its phase is independent of the observation radius:
\[
 u(r,t)=\sum_{l=0}^\infty (2l+1)i^l b_l w_l(r)P_l(t),\qquad
 (r^2w_l')'=(l(l+1)-r^2)w_l,\qquad w_l(z)=1,\quad w_l'(z)=0.
\]
The \(w_l\) are **real**, including on the inside. This is the usual
plane-wave expansion, not a single angular mode. It and its derivatives
converge locally at every \(r>0\): for the scattered series the
[punctured-space bound](hard-ball.md) follows from the positive inverse
power formula for \(|r h_l(r)|^2\) and the Poisson bound for \(j_l\);
local uniform convergence plus interior Helmholtz estimates gives the
derivatives. Nothing is continued *through* \(r=0\).

Here are four real coefficient tests; the last section certifies them
uniformly for \(0<z\le1\). Write \(B_l=\Re b_l>0\),
\(q_l=\Im b_l/B_l\), \(\delta=\sup_l |q_l|\), and
\[
 \begin{split}
 C_{\rm out}&=\sum_{l\ge0}(2l+1)|b_l-j_l(z)|<1,\\
 \gamma&=\frac{z^2 B_0}{(5/2) B_2(6-z^2)},\qquad
 1-\gamma-\delta^2(1+\gamma)>0,\\
 L&=3 B_1-\sum_{l\ge2}(2l+1)|\Im(i^l b_l)|\,l(l+1)/2>0 .
 \end{split}                                                        \tag{1}
\]

First, \(|P_l(t)|\le1\) and \(|h_l(r)|\le |h_l(z)|\) for \(r\ge z\)
give \(|u^s|\le C_{\rm out}<1\) there. Thus the exterior total field
has the global phase \(x\cdot d+\arg(1+e^{-ix\cdot d}u^s)\), the last
argument in the right half-plane. The [current comparison](phase-obstruction.md)
implies that every matching hard obstacle lies inside the ball. Indeed
a protrusion gives an entire bounded discrepancy component in the
ball's exterior; its nonzero field must have a phase-winding loop and
cannot inherit a global phase. This is used only in the ball exterior.

## 2. The gradients cannot lose meridian rank on the punctured inner equator

For \(l\ge1,\ 0<r<z\le1\), the ODE gives \(w_l(r)\ge1,\ w_l'(r)<0\):
integrate \(r^2w_l'\) backwards while \(w_l>0\); the solution only
increases going inward, so no first zero is possible. In particular
\[
          -r^2w_2'(r)\ge (6-z^2)(z-r).
\]
For the monopole \(r w_0=z\cos(z-r)-\sin(z-r)\).
For \(0\le s\le z\le1\), \(\cos s+z\sin s\ge1\), since
\(\tan(s/2)\le s\le z\) (also \(\tan(s/2)=\sin s/(1+\cos s)\)).
Thus \((rw_0)'\ge1,\ w_0\le1\). The ODE yields
\(r^2w_0'(r)=\int_r^z x^2w_0(x)\,dx\le z^2(z-r)\).
There is no lower bound of zero assumed for \(w_0'\).

At \(t=0\), \(i^lP_l(0)>0\) for even \(l\), while odd values vanish.
For odd \(l\), \(i^{l-1}P_l'(0)>0\), while even derivatives vanish.
These are the Legendre values at zero and \(P_l'(0)=l P_{l-1}(0)\).
Put \(A=u_r(r,0)\), \(C=-i u_t(r,0)/r\). The odd terms give
\(\Re C>0,\ |\Im C|\le\delta\Re C\).
Let \(S>0\) be the sum of the absolute real parts of all **negative**
real contributions to \(A\) (including degree zero if negative).
Every even term of degree at least two contributes negatively, and
degree two alone gives \(S\ge(5/2)B_2(6-z^2)(z-r)/r^2\).
Only the monopole can contribute positively, by at most \(\gamma S\).
Since each term has imaginary-to-real ratio of modulus at most
\(\delta\), one has
\[
 \Re A\le-(1-\gamma)S,\qquad |\Im A|\le\delta(1+\gamma)S .
\]
The signed meridian determinant is therefore
\[
 \Im(\bar A u_t/r)=\Re A\,\Re C+\Im A\,\Im C
 \le-[1-\gamma-\delta^2(1+\gamma)]S\,\Re C<0.                       \tag{2}
\]
There is no small-gap asymptotic here; (2) also holds arbitrarily
close to the center and arbitrarily close to the sphere from inside.

One more fact excludes an empty intersection of the obstacle with
the equatorial disk. Along this equator, \(\Re u(r,0)\to+\infty\)
as \(r\downarrow0\). The even \(l\ge2\) **value** terms are all positive.
The degree-two term grows like a positive multiple of \(r^{-3}\):
\[
 w_2(r)=z^2\{y_2'(z)j_2(r)-j_2'(z)y_2(r)\},\qquad j_2'(z)>0 .
\]
Here \(y_2(r)\sim-3/r^3\); positivity of \(j_2'\) follows from
\((r^2j_2')'=(6-r^2)j_2\) and positivity and increase near zero,
propagating this property through \(r\le1\). The monopole is
\(O(1/r)\). No bound on the absolute value of the whole multipole
tail near the singularity is needed for this one-sided estimate.

## 3. The equatorial disk forces contact, then the meridians force equality

In the rival's connected exterior minus the center the punctured-space
ball field equals the physical rival field by continuation from infinity;
removing one point does not disconnect a connected open set in 3D.
At a rival wall point different from the center, the analytic ball
field thus has zero normal derivative by exterior trace. There are
two ways to use (2). By [axial symmetry recognition](axial-data.md)
the rival is a body of revolution: off the axis its normal is meridional
and cannot annihilate both gradients at any interior equatorial point.
The connected punctured disk then lies in the open rival or in its
exterior. The exterior alternative contradicts the equatorial blow-up
and boundedness up to a \(C^2\) wall.

Alternatively, one can prove inclusion of the disk **without** first
recognizing the rival's symmetry. The following path test is useful
for any one-wave germ \(F\) continuing to punctured space. Put
\(X=\nabla\Re F,\ Y=\nabla\Im F\). Any path \(\eta(s)\) there
with \(\eta'=a(s)X(\eta)+b(s)Y(\eta)\) for continuous real controls
stays on the same side of a compatible hard wall (or stays on the
wall). Indeed \(V(s,x)=a(s)X(x)+b(s)Y(x)\) is tangent to the wall
at **every** wall point, for every \(s\). On compact path intervals
the ambient ODE is locally Lipschitz in \(x\). Local existence on the
wall and uniqueness forwards and backwards preclude crossing or
reaching the wall from either side. No property of \(V\) such as
pointing radially is needed *off the designated path*. If the path
approaches a finite puncture with unbounded \(F\), it must therefore
lie in the **open interior** of every hard realization: the physical
field is bounded locally in the exterior and on its \(C^2\) boundary.
The branch assumption matters: a declared single-valued continuation
on punctured space agrees on each rival exterior minus the puncture;
an arbitrary branch reached through a hidden cavity need not.

For any fixed equatorial unit vector \(v\), take \(\eta(s)=s v\),
\(0<s<z\). At each point of that path, (2) gives a real invertible
two-by-two matrix for \(X,Y\) in the fixed meridian frame \((v,d)\).
Apply its inverse to \((1,0)\) to give the time functions \(a(s),b(s)\);
they are bounded on compact subintervals. The preceding test and the
blow-up put the entire punctured disk inside the rival. No prescribed
core is used in either proof. Its outer rim belongs to the closure and,
by containment in the ball, to the rival's boundary.

On the sphere the real vector field \(\nabla\Im u\) is meridional,
tangent by Neumann, and nonzero for \(-1<t<1\). Indeed
\(\partial_t\Im u(z,t)\ge L>0\) from (1), since
\(|P_l'|\le l(l+1)/2\) on \([-1,1]\). The latter follows by iterating
\(P'_{l+1}-P'_{l-1}=(2l+1)P_l\) and \(|P_l|\le1\).
The **same analytic ambient vector field** is tangent to the rival's
wall away from the center. Its unique local flows preserve both walls.
Starting from the equatorial rim, the flow on the sphere runs along
each meridian and \(dt/ds=|\nabla t|^2\partial_t\Im u
=(1-t^2)\partial_t\Im u/z^2\); it reaches
every specified intermediate latitude in finite positive or negative
time. It stays away from the center throughout. Thus both walls
contain the whole sphere off its poles, then the poles by closure.
A connected exterior cannot reach an omitted interior ball point
without crossing that sphere. Hence the rival closure is the closed
ball and, by regular openness, the rival is the ball itself.

**Also exclude a soft rival.** On the entire equatorial ray the
continued field has positive real part. For \(r\ge z\) this follows
from \(e^{ix\cdot d}=1\) and \(C_{\rm out}<1\). For \(0<r<z\) it
follows from \(\Re A<0\) proved in step 2 and the positive value at
\(r=z\). Fix any one ray in this plane and distinguish two cases.
If the closed soft obstacle meets it at any positive radius, the
outermost contact exists and is preceded from infinity by an exterior
segment. Its field would have to vanish there, contradicting the
positive real part. If the obstacle **misses the whole punctured ray**,
the center cannot be interior. At an exterior center the physical
field is analytic, and at a boundary center it is bounded from the
exterior by \(C^2\) regularity. In either case its values on the ray
contradict the equatorial blow-up. This argument for the
opposite type does not need symmetry or outer containment of the rival.

## 4. Uniform, rational verification of the coefficient tests

`sphere_equator.py` proves (1) on 256 closed rational bins covering
\([0,1]\); the included zero is only the limit of **scaled**
coefficients. No floating-point test or radial sampling enters the
proof. Details to reproduce or audit the interval computation follow.
Write \(D_l=(2l-1)!!,\ D_0=1\), and introduce
\[
 J_l=D_{l+1}j_l(z)/z^l,\quad Y_l=-z^{l+1} y_l(z)/D_l,\quad
 E_l=(2l+1)Y_{l+1}-lY_l=z^{l+2}y_l'(z)/D_l .
\]
For \(J_l\), the series starts at 1 with successive terms in ratio
\(-z^2/[2s(2l+2s+1)]\) at step \(s\). It lies in \([0,1]\) and
decreases in \(z\) (the normalized regular Bessel Poisson integral
is a positive weighted average of \(\cos(zt)\), \(|t|\le1\)).
Alternating partial sums at the two bin endpoints enclose it.
The other recurrence is
\[
 Y_0=\cos z,\quad Y_1=\cos z+z\sin z,\quad
 Y_{l+1}=Y_l-\frac{z^2Y_{l-1}}{(2l-1)(2l+1)}\quad(l\ge1).
\]
Put \(H_l=lJ_l-z^2 J_{l+1}/(2l+3)\). Then
\[
 q_l=\frac{j_l'}{y_l'}=\frac{z^{2l+1}H_l}{D_lD_{l+1}E_l},\qquad
 \beta_l=B_l/z^l=\frac{1}{D_l E_l(1+q_l^2)}.
\]
This removes all division by \(z\) and negative powers near zero.
In particular \(B_2\sim z^2/9\), **not** \(z^4/9\): the factor \(z^{-2}\)
in the Wronskian trace is essential. The monopole ratio tends to \(3/5\),
not infinity.
Through degree eight the script directly bounds these formulas,
\(|b_l-j_l|=z^l|(\beta_l-J_l/D_{l+1})+i\beta_l q_l|\),
\(\gamma=\beta_0/[(5/2)\beta_2(6-z^2)]\) and \(L/z\).
Sine and cosine are bounded by alternating Taylor sums using their
monotonicity on the bins. Rational arithmetic rounds interval ends
outwards; upper square roots use integer square root plus one unit.

For the infinite tails one has \(1\le Y_1\le1.5,\ 0<Y_0\le1\).
For the upper bound maximize \(Y_1\) at 1 using \(Y_1'=z\cos z\),
then \(\cos1\le1-1/2+1/24,\ \sin1\le1-1/6+1/120\).
The recurrence inductively gives \(1/4\le Y_l\le1.5\) for all
\(l\ge1\): the cumulative decrement is at most
\(1.5\sum_{j\ge1}[(2j-1)(2j+1)]^{-1}=3/4\).
In particular, for \(l\ge3\),
\[
 E_l=(l+1)Y_l-z^2Y_{l-1}/(2l-1)\ge (l+1)/4-1.5/(2l-1)\ge l/8 .
\]
Using \(0\le lJ_l,z^2J_{l+1}/(2l+3)\le l\), this gives
\(|q_l|\le 8/(D_l D_{l+1})\) for \(l\ge3\). For \(l\ge9\) the
stronger \(E_l\ge l/4\) follows from the same inequality, so
\[
   |q_l|\le4/(D_l D_{l+1}),\qquad
   |b_l|/z^l=1/[D_l E_l\sqrt{1+q_l^2}]\le4/(lD_l).
\]
The tail contribution to \(C_{\rm out}\) per degree is at most
\([4(2l+1)/l+1]/D_l\le 10/D_l\) for \(l\ge9\). For \(n=9\) its
whole tail is at most \(20/D_n\) since successive majorant ratios
are \(1/(2l+1)<1/2\). The tail in \(L/z\) per degree is at most
\(2(2l+1)(l+1)/D_l\); its ratio at the next degree is
\((2l+3)(l+2)/[(2l+1)^2(l+1)]\), at most \(1/8\) for \(l\ge9\).
Thus the whole tail is bounded by \(4(n+1)(2n+1)/D_n\) as used by the
script. The \(q_l\) bound decreases throughout the tail.

The certified uniform results, rounded outwards for display, are
\[
 C_{\rm out}<0.971,\quad \delta<0.220,\quad \gamma<0.601,\quad
 1-\gamma-\delta^2(1+\gamma)>0.395,\qquad L/z>0.595.
\]
The margin in the fourth bound is evaluated **within each bin**, not
by pretending the separately reported upper bounds occur at the same
radius. The analytic signs and these interval enclosures are all that
the proof uses.

## What worked and what failed

`sphere_equator_check.py` independently forms the physical outgoing
coefficients using SciPy and compares (2) with centered differences
of the plane wave plus scattered field at displaced spatial points.
At \(z=1\), the signed determinant is about \(-9.97\,10^{10}\) at
\(r=0.08\) and \(-0.0120752\) at \(r=0.99\), despite the very
different scales. Relative differences are below \(10^{-8}\) in these
checks; they are diagnostics, not a certificate at untested radii.

**Worked:** parity and the radial ODE control both real gradients on
an entire interior disk, right up to the singularity. Equatorial
contact then propagates to both poles without assuming any inner core.
**What failed:** the exterior equatorial determinant actually changes
sign (positive at \(r=1.8\), negative at 5 for \(z=1\)). A blanket
no-zero rank assertion in the exterior is false. We needed the
separate exterior phase test, and this proof supplies no all-radius
ball theorem or uniqueness for arbitrary nonball references.

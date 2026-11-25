# Independent audit of the sound-soft sphere certificate through \(ka=\pi\)

The audited program was the degree-8 version of **soft_sphere_outer.py** in the peeling worktree, with \(x=ka\) binned from \(1\) to \(101/32\), \(y=k|p|\) from 4 to 18, and \(\mu=\hat p\cdot d\) from \(-1\) to 1. This audit concerns that specific version. It uses spherical harmonics in three dimensions.

## Experiment 1. Try to break the enclosure or the arithmetic

The soft field is
\[
u=e^{iy\mu}-\sum_{l=0}^{\infty}(2l+1)i^lP_l(\mu)j_l(x)\,h_l(y)/h_l(x).
\]
Writing \(h_l(t)=(-i)^{l+1}e^{it}p_l(1/t)/t\), the factor common to the scattered terms is \(e^{i(y-x)}x/y\). The incident argument after its removal is \(x-y(1-\mu)\), as implemented. The real and imaginary parts of \(p_l(1/y)\overline{p_l(1/x)}\) and all four powers of \(i\) agree with the code.

All occurrences of complex division are implemented as a real positive polynomial denominator, \(\lvert p_l(1/x)\rvert^2\ge1\). Its coefficients follow the radial-ODE recurrence. Their maximum through degree 8 is \(4108830350625<2^{53}\) (the recurrence coefficients are integers and the finite lists can also be checked directly). All factorial quotients in the complex polynomials are smaller still. Converting the coefficients to binary64 is exact. At higher truncation degrees, outward interval conversion or exact representability must be rechecked.

The binary64 elementary arithmetic expands every computed endpoint by one step outward. A reciprocal is called only after asserting the denominator is strictly positive. The sine and cosine evaluation uses Taylor at the midpoint divided by 64, with modulus smaller than one. At orders 19 and 18 the two errors are bounded by \(1/21!\) and \(1/20!\) respectively, smaller than \(2^{-55}\). Six interval doublings and then the radius error from the global Lipschitz bound are valid. The alternating spherical Bessel remainder after term 10 has the sign of term 11 and no greater magnitude, since the terms past that point decrease. Intersections with \([-1,1]\) are valid for the Legendre polynomials, sine and cosine. The endpoint doubling/subdivision numbers and the threshold \((1-2^{-9})^2\) are exact dyadics. Every accepted box has either the strict scattered-modulus bound or one rotated complex component bounded away from the incident cancellation including the full tail.

For \(y\ge x+\pi\), all relevant points with \(1\le x\le\pi\), \(y\le18\), lie in the mesh; removing boxes with \(y_{\rm high}<x_{\rm low}+3\) is safe. The omitted scattered tail is bounded by
\[
\sum_{l\ge9} \frac{x}{y}\frac{x^l}{(2l-1)!!}\le
\frac{(101/32)^9}{17!!}\frac{1}{1-(101/32)/19}<0.001082<2^{-9}.
\]
This uses the Riccati-Hankel ratio bound \(|h_l(y)/h_l(x)|\le x/y\), the Poisson integral bound for \(j_l(x)\), and \(y\ge x\). For \(y\ge18\), the sum of \((2l+1)|j_l|\) over \(0\le l\le4\) is at most 5 by Cauchy–Schwarz and \(\sum(2l+1)j_l^2=1\). The tail starts at \(x^5/9!!\) and its ratios are at most \(x/11\). The entire scattered modulus is at most \(17.249/y<1\) even with \(x=101/32\). For \(x<1\) the preexisting small-soft-ball uniqueness theorem already applies; the mesh makes no claim for parameters below its lower edge.

**What worked.** An independent run gave 115456 initial boxes with 110 unresolved, 816 next-level boxes with 2 unresolved, and 10 final boxes with none unresolved. The local runtime reports binary64 with 52 fraction bits and subnormal \(2^{-1074}\). There is no use of platform trigonometric implementations or a mesh-only interpolation assumption.

**Where an extension needs care.** The coefficient representability and mode-tail bound are specific to this degree and parameter range. A plot or finer mesh without outward enclosures would not give the same conclusion.

## Experiment 2. Remove the equatorial-contact hypothesis for the \(\pi\) theorem

Scale lengths so \(k=1\). A farthest competitor wall at radius at least \(x+\pi\) has its outward radial ray in the unbounded common exterior. Equality there forces the sphere's physical total field to vanish at the wall, contrary to the certificate. Thus both obstacles are contained strictly inside \(B_{x+\pi}\).

Write \(E=\mathbb R^3\setminus\overline B_x\) and \(G\) for the unbounded common exterior. If a competitor protrudes beyond the sphere, its open interior supplies a nonempty component of \(E\setminus\overline G\), in the sense that some such component contains some open part of the protrusion. Every such component \(C\) lies within the open shell \(x<|p|<x+\pi\), and the real and imaginary parts of the true field lie in \(H^1_0(C)\). At the inner sphere this is the physical wall condition. At a point of \(\partial C\) in \(E\), the common exterior approaches a competitor wall, where its total field vanishes. The component functions vanish on \(\partial C\) by continuity, so the standard truncation argument gives the required zero extensions. They are real-linearly independent by exterior continuation and the incident asymptotics. The whole shell has first Dirichlet eigenvalue exactly 1, since \(\sin(r-x)/r\) is positive on it and zero at both ends. Its second eigenvalue is strictly greater than 1 by ground-state simplicity. The two independent eigenfunctions in \(C\), zero-extended to this shell, contradict min–max. Hence every rival lies inside the true ball.

If that inclusion were strict, the exterior of the smaller obstacle inside the ball would have a discrepancy component with two independent Dirichlet eigenfunctions at 1. For \(0<x\le\pi\) the encompassing ball has first eigenvalue \((\pi/x)^2\ge1\) and strictly larger second eigenvalue. This gives the second contradiction, including \(x=\pi\). The only zero-trace, dimension-two property used here is the ordinary Dirichlet discrepancy argument. The reasoning allows multiple competitor components and disconnected common exteriors.

**What worked.** Protrusion and indentation can be tested separately against explicit spectral bounds in the outer shell and inner ball. This bypasses equatorial wall propagation and rules out all detached components for the \(\pi\) theorem.

**Where this proof stops.** If one extends the exterior certificate to higher \(x\), the same inner argument works while the third ball eigenvalue exceeds 1, because a discrepancy would also have a ground state below 1. It does not by itself extend past the first positive root of \(j_1\).

## Experiment 3. Recheck the replacement degree-11 certificate through \(ka=5\)

The replacement **soft_sphere_outer.py** has \(1\le x\le5,\ 4\le y\le40,\ -1\le\mu\le1\), still excluding only boxes certainly below \(x+3\). Its norm-polynomial coefficients now use a one-ulp enclosure of each integer-to-float conversion. The factorial quotients in \(p_l\) for \(l\le11\) are at most \(21!!=13749310575<2^{53}\). Taylor midpoint division by 128 is followed by exactly seven doublings. The same Taylor error applies. The discarded \(l\ge12\) absolute tail is at most \(5^{12}/[23!!(1-5/25)]<0.000966<2^{-9}\). For \(y\ge40\), use the prefix through degree six and the Poisson tail bound to obtain \(|w|\le5[7+5^7/(13!!(1-5/15))]/y<40/y\). No omitted region remains for \(x\ge1,\ y\ge x+\pi\).

Independent run with binary64 gradual underflow gave:

| Level | Tested boxes | Unresolved |
|---:|---:|---:|
| 0 | 559584 | 8175 |
| 1 | 63884 | 17911 |
| 2 | 140826 | 38991 |
| 3 | 308528 | 45165 |
| 4 | 357432 | 5002 |
| 5 | 39144 | 0 |

For the needed interior equatorial sign when \(\pi<x\le5\), put \(F_l(y,x)=xy[j_l(y)n_l(x)-j_l(x)n_l(y)]\). For \(l\ge2\) this is positive whenever \(0<y<x\), because \(j_l>0\) through 5 and \(d(n_l/j_l)/dy=1/(y^2j_l^2)>0\). To see \(j_l>0\), integrate \((t^{l+2}j_{l+1})'=t^{l+2}j_l\), first starting with positive \(j_0\) up to \(\pi\), then starting with the \(j_2\) estimate below beyond \(\pi\). On \(x-y\le\pi\) the backward ODE with normalization \(F_l(x,x)=0,\ \partial_y F_l(x,x)=-1\) gives
\[
F_l(y,x)=\sin(x-y)+\int_y^x\sin(s-y)\,l(l+1)F_l(s,x)/s^2\,ds
\ge \sin(x-y)=F_0(y,x).
\]
The equatorial imaginary radial coefficients are proportional to \(j_l(x)F_l(y,x)/|h_l(x)|^2\) with positive even angular weights. A potentially adverse monopole on \(x-y<\pi\) is strictly dominated by \(l=2\). Indeed
\[
\frac{(5/2)j_2(x)/|h_2(x)|^2}{|j_0(x)|/|h_0(x)|^2}
=\frac{5}{2}\frac{1-3/x^2-3\cos x/(x|\sin x|)}{1+3/x^2+9/x^4}>1 .
\]
On \([\pi,3\pi/2]\), \(\cos x\le0\) and \(x\ge\pi>3\) give the strict inequality (at \(\pi\) the denominator before taking the ratio is zero and the quadrupole is positive). On \([3\pi/2,5]\) use \(\cos x\le1/3,\ |\sin x|\ge0.9,\ x\ge4.5\); the ratio is larger than \(2.5(1-3/4.5^2-1/(0.9\cdot4.5))/(1+3/4.5^2+9/4.5^4)>1\). For instance the trigonometric bounds follow from \(0\le x-3\pi/2<0.29\), \(\sin t\le t,\ \cos t\ge1-t^2/2\). If \(x-y>\pi\), both the monopole weight and \(F_0\) are negative and all even imaginary contributions are nonnegative. At \(x-y=\pi\) the higher modes are positive. These calculations establish nonvanishing on the full punctured interior equator. At \(y\downarrow0\) the imaginary quadrupole diverges positively like \(y^{-3}\) (all higher even modes are positive, and the monopole is \(O(y^{-1})\)).

Inclusion of the rival into the ball still follows from Experiment 2 for this enlarged interval. The nonzero equatorial field forbids the rival wall anywhere on the punctured open disk, and its singular growth excludes placing that disk in the rival's exterior. Thus the rival touches the sphere along its equator. It remains to justify contact propagation at arbitrary latitude; the axial symmetry result ensures that the meridian reduction applies. At positive cylindrical radius the continued analytic field solves \(\operatorname{div}(\rho\nabla u)+k^2\rho u=0\). A nontrivial real component vanishing on the sphere has leading homogeneous harmonic polynomial \(c\operatorname{Im}(s+it)^n\) in tangent-normal coordinates to its meridian. The normal derivative has a strict sign throughout any \(t=o(s)\) strip on each side of the tangency. It cannot vanish in integrated difference between two distinct Dirichlet walls there (their endpoint values would both be zero). This establishes local propagation, hence all of the sphere off the poles by open-and-closedness, then both poles by closure. An exterior point of the rival inside the whole spherical wall could never connect to infinity, so connected exterior yields equality.

**What worked.** Separate components, the endpoint \(x=5\), and a possible rival boundary through the center all have explicit tests. The analytic equatorial argument covers the part past the inner ball's first angular resonance.

**Where this proof stops.** The quadrupole sign eventually reverses beyond the first positive zero of \(j_2\), and the outer interval certificate has been verified only through 5.

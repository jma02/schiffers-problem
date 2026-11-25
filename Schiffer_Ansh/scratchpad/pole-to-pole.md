# A closed hard wall touching a small rigid sphere

Scale the true ball to radius 1 and remove the constant incident phase at its center. Its wavenumber is now \(t=ka\). Coordinates are \(z=x\cdot d\), \(\rho=|x-zd|\), \(r=|x|\), and \(\mu=z/r\). Let \(u\) be the true three-dimensional total field, continued analytically to \(r>0\) by the outgoing partial-wave expansion. A rival's physical field equals this continuation throughout its exterior by connectedness and unique continuation. The incident field is \(e^{itz}\).

## Experiment 1. How can an interior meridional determinant test force contact?

Suppose the following three facts have been established for the chosen \(t\).

1. Every equal-data rival \(D'\) is contained in the true ball.
2. Each rival is invariant under all rotations about the incident axis.
3. At every punctured equatorial point \(z=0,\ 0<\rho<1\), the meridional gradients of \(\Re u,\Im u\) are independent. Along that ray \(|\nabla u|\to\infty\) as \(\rho\downarrow0\).

Then the entire equatorial circle of the unit sphere belongs to \(\partial D'\). To see this, fix a radial ray in the equatorial plane. There is no rival boundary point with radius in \((0,1)\). Its normal at positive cylindrical radius would be meridional by axial invariance. The independent gradients and the Neumann condition rule out such a normal. The connected interval \((0,1)\) therefore lies wholly in the obstacle or wholly in the exterior. The latter is impossible. The rival has a \(C^1\) physical field up to its compact \(C^2\) boundary by local elliptic boundary regularity, so its gradient is bounded on bounded subsets of its closed exterior. But along that exterior ray its field equals \(u\) and its gradient would be unbounded. This also applies if the center itself lies on the rival boundary. The ray is consequently inside \(D'\) up to radius 1. Inclusion in the ball then puts its endpoint on the rival boundary. Rotations sweep out the full equator.

**What worked.** Blowup of the derivative along a single ray settles the issue of a potential rival whose boundary goes through the singular center. **Where it stops.** Independence of the gradients at an equatorial point alone cannot determine the outermost rival radius if the containment hypothesis is missing.

## Experiment 2. Can the surface be propagated from that contact?

For \(0<t\le10^{-3}\), the trace \(U(\mu)=u(1,\mu)\) satisfies

\[
\partial_\mu\Im U(\mu)>0\quad(-1\le\mu\le1).
\]

Write \(j_l,y_l,h_l=j_l+i y_l\) for the spherical Bessel, Neumann and Hankel functions, with derivatives taken at \(t\). The Neumann sphere and the Wronskian give

\[
U(\mu)=\sum_{l=0}^\infty (2l+1)i^l A_l P_l(\mu),\qquad
A_l=\frac{i}{t^2 h_l'(t)}=\frac{1}{t^2 y_l'(t)(1-iq_l)},\quad q_l=\frac{j_l'(t)}{y_l'(t)}.
\]

Here is a uniform elementary bound. Set \(D_l=-t^{l+1}y_l(t)/(2l-1)!!\), including \((-1)!!=1\). The first values are \(D_0=\cos t,\ D_1=\cos t+t\sin t\) and

\[
D_{l+1}=D_l-\frac{t^2D_{l-1}}{(2l-1)(2l+1)}\qquad(l\ge1).
\]

The reciprocals in this recurrence sum to \(1/2\). Induction gives \(1-2t^2\le D_l\le1+t^2\). Indeed, as long as earlier terms are positive, the total decrease from \(D_1\) is at most \(t^2(1+t^2)/2\). For \(l\ge1\),

\[
\frac{t^{l+2}}{(2l-1)!!}\,y'_l(t)=(l+1)D_l-\frac{t^2D_{l-1}}{2l-1}.
\]

In particular this last quantity lies between \(0.99(l+1)\) and \(1.01(l+1)\). From the Poisson integral \(|j_l(t)|\le t^l/(2l+1)!!\), and the recurrence \(j_l'=lj_l/t-j_{l+1}\), we obtain \(|q_l|\le2t^{2l+1}\). Thus \(3\Re A_1>1.48t\), and \(|A_l|\le t^l/[0.99(l+1)(2l-1)!!]\) for \(l\ge1\).

For every \(-1\le\mu\le1\), \(|P_l'(\mu)|\le l(l+1)/2\). For example, telescope \(P_l'-P_{l-2}'=(2l-1)P_{l-1}\) and use \(|P_j|\le1\). The absolute error from \(l\ge2\) when differentiating the trace is bounded by \(\sum_{l\ge2} H_l\), where

\[
 H_l=\frac{(2l+1)l}{1.98\,(2l-1)!!}t^l,\qquad
 \frac{H_{l+1}}{H_l}=t\frac{(2l+3)(l+1)}{(2l+1)^2 l}\le t\quad(l\ge2).
\]

It is at most \(H_2/(1-t)<1.69t^2\), strictly smaller than the imaginary derivative of the degree-one term, \(3\Re A_1\). This also justifies termwise differentiation. All constants are conservative.

The vector field \(X=\nabla\Im u\) is smooth near the true sphere and tangent to it by the true Neumann condition. At every rival boundary point near the sphere it is also tangent to that boundary. Indeed, \(u\) continues across the rival boundary there, and its exterior derivatives agree with the physical field. Thus the trajectory of \(X\) starting at a common point remains in both boundaries, by uniqueness of solutions of the tangent flow. On the true sphere the meridian trajectory starting at an equatorial point has

\[
\dot\mu=(1-\mu^2)\,\partial_\mu\Im U(\mu)>0\qquad(-1<\mu<1).
\]

It passes through every latitude from \(-1\) to 1, since on any compact interval of interior latitudes its speed is bounded below. The sphere is compact and the trajectories exist for all time. Sweeping the equator's trajectories and closing the resulting surface puts the entire sphere in \(\partial D'\). A connected open exterior cannot then contain any point in the ball, since it would be separated from infinity by that sphere. Regular openness of a one-sided \(C^2\) obstacle now gives \(D'=B_1\), using its previously established containment.

**What worked.** The degree-one trace dominates its full angular-derivative tail, so the tangential gradient of a single real component propagates one whole equatorial circle to the complete surface. The rival may have several initially allowed components and any interior geometry. **Where it stops.** At general \(ka\), partial-wave cancellations can make the same degree-one majorization fail. This propagation argument also needs an independently established common point.

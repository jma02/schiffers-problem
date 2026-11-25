# A small three-dimensional hard ball against arbitrary obstacles

**Proposition.** Fix an incident plane wave, with full complex observation data, and let the true sound-hard obstacle in three dimensions be a single ball of radius $a$. If $0<ka\le 10^{-3}$, it is the only admissible obstacle producing the data. The competitor may have arbitrary shape, size and number of components. The numerical bound comes from the accompanying low-frequency hard-obstacle inclusion result. The proof uses the inclusion $D'\subset B_a$ for arbitrary competitors established there and the axial symmetry of every competitor established in the zonal-data experiment.

## Experiment 1. Audit the flux through the joint exterior

Here is the flux step used in the inclusion result. Let $G$ be the unbounded component of the joint exterior and write $q=\Re u$ after the common phase normalization. Suppose both candidates are strictly in an enclosing ball, and $q>0$ throughout the part of one candidate's exterior in that ball. Let $\ell(x)=\min(\operatorname{dist}(x,\overline D),\operatorname{dist}(x,\overline {D'}))$ on $G$. Test the Helmholtz equation on $G$ against a compactly supported radial outer cutoff times a Lipschitz cutoff rising from zero for $\ell<\epsilon$ to one for $\ell>2\epsilon$. Its support in $G$ stays away from the boundary. The gradient error at almost every point in the layer is bounded by $C\epsilon^{-1}\omega(2\epsilon)$, where $\omega$ bounds the moduli of continuity of both field gradients up to their respective boundaries on a fixed compact set. Indeed the distance gradient is a nearest-point normal of one obstacle. Use that obstacle's field in $G$ and its vanishing normal derivative at the nearest point. The two individual tubular neighborhoods have combined volume $O(\epsilon)$. The error therefore tends to zero. Comparing with the same test in the individual exterior gives zero integral of $q$ on the bounded discrepancy, since all outer cutoff gradients act where the two fields agree. Positivity implies that the rival has no open protrusion into this exterior. Regular openness of the obstacles gives $D'\subset D$.

**What worked.** The cutoff uses normal projections on the two separate smooth surfaces, even if their union has cusps or infinitely many contacts. **Where it stops.** Inclusion permits smaller nested rivals. Positivity of the actual exterior field gives no sign control on a continuation beyond its physical boundary.

## Experiment 2. Use the phase of each mode on the equatorial plane

Translate the center to zero and set $d=e_z$, $x=ka$, $y=k|p|$, and $s=p_z/|p|$. Let $j_l,n_l$ be spherical Bessel functions of the first and second kind, respectively, with primes denoting argument derivatives. Write

\[
 q_l=\frac{j_l'(x)}{n_l'(x)},\qquad A_l(y)=j_l(y)-q_l n_l(y).
\]

The continued total field of the ball is

\[
 u(p)=\sum_{l\ge0}(2l+1)i^l P_l(s)\frac{A_l(y)}{1-iq_l}.
\]

This is the regular plus outgoing expansion imposing zero radial derivative at $x$. It converges with derivatives on compact subsets of punctured space, by the fixed-argument large-order estimates in the partial-modes experiment. On the rival's exterior with the center removed, this continuation equals the physical field by Rellich and unique continuation. Removing one point from a connected open set in three dimensions preserves path connectedness.

For $0<t\le10^{-3}$, $j_l(t)>0$ for every $l$, $j_l'(t)>0$ for $l\ge1$, and $j_0'(t)<0$. The series for $j_l$ starts with $t^l/(2l+1)!!$; successive absolute terms have ratio $t^2/[2(m+1)(2l+2m+3)]$ after index $m\ge0$. For the differentiated series with $l\ge1$ this ratio gains the factor $(l+2m+2)/(l+2m)\le3$. These alternating series give the signs and $j'_2(t)\le2t/15$. Put $m_l=-n_l$. Here $m_0=\cos t/t>0$ and $m_1/m_0=1/t+\tan t\ge1/t$. The recurrence $m_{l+1}/m_l=(2l+1)/t-m_{l-1}/m_l$ inductively gives $m_l>0$ and $m_l/m_{l-1}\ge1/t$. Thus $n_l'=(l+1)m_l/t-m_{l-1}>0$ for $l\ge1$; also $n_0'>0$. In particular $q_0<0$ and $q_l>0$ for $l\ge1$.

For clarity, denote the ratio at a variable argument by $Q_l(t)=j_l'(t)/n_l'(t)$. The Bessel equation and the Wronskian give

\[
 Q_l'(t)=\frac{l(l+1)-t^2}{t^4 n_l'(t)^2},\qquad
 A_l'(y)=n_l'(y)[Q_l(y)-Q_l(x)].
\]

For $0<y<x$ the monopole has $A_0'(y)>0$ and every higher degree has $A_l'(y)<0$. The equatorial radial angular weights $(2l+1)i^lP_l(0)$ vanish for odd $l$ and are positive real for even $l$. In particular the first two are $1,5/2$. The quadrupole dominates the opposite-sign monopole in the real radial derivative:

\[
 \frac{5}{2}\frac{|A_2'(y)|}{1+q_2^2}>
 \frac{A_0'(y)}{1+q_0^2}.
 \tag{1}
\]

Here are uniform elementary bounds, including arbitrarily close to the wall. The identities

\[
 t^2 n_0'(t)=\cos t+t\sin t,\qquad
 t^4 n_2'(t)=(9-4t^2)\cos t+(9t-t^3)\sin t
\]

bound the first expression between $0.99$ and $1.01$ and the second between $9(0.99)$ and $9(1.01)$. These bounds and the bound on $j_2'$ give $q_2<0.01$. Integrating $Q'_l$ from $y$ to $x$ gives

\[
 A_0'(y)\le\frac{1.01}{3(0.99)^2}\frac{x^3-y^3}{y^2},\quad
 |A_2'(y)|\ge\frac{0.99(6-10^{-6})}{45(1.01)^2}\frac{x^5-y^5}{y^4}.
\]

Since $x^5-y^5=5\int_y^x t^4dt\ge(5/3)y^2(x^3-y^3)$, the displayed constants imply (1), with the lower bound for its left side exceeding $1.5$ times the upper bound for its right side.

Use cylindrical coordinates $(\rho,z)$. At $z=0$ one has $u_\rho=k\partial_y u$. By (1), $\Re u_\rho<0$. Also $\Im u_\rho<0$, because $A_0' q_0<0$ and $A_l'q_l<0$ for each higher even degree. The equatorial angular weights $(2l+1)i^lP_l'(0)$ vanish for even $l$ and equal $i$ times a positive number for odd $l$. Since $A_l(y)>0$ for $l\ge1$, all axial contributions have positive imaginary and negative real parts, including the positive factor $1/|p|$ converting angle derivative to $z$ derivative. Thus $\Re u_z<0<\Im u_z$. In particular

\[
 (\Re u)_\rho(\Im u)_z-(\Im u)_\rho(\Re u)_z<0,
 \qquad z=0,\quad 0<\rho<a .
\]

The meridional normal of any competing surface of revolution at such a point would have to annihilate two independent meridional vectors. Hence its boundary avoids the entire punctured open equatorial disk.

**What worked.** The equatorial Legendre signs align all higher modes even where the continuation grows rapidly near the center. Keeping the difference $Q_l(y)-Q_l(x)$ controls the finite-order cancellation at the physical wall. **Where it stops.** The signs and quadrupole bounds use low frequency. A general smooth obstacle does not provide these partial waves.

## Experiment 3. From the disk to the whole boundary

The connected equatorial disk with its center removed is wholly inside $D'$ or wholly in the exterior, since it avoids the rival boundary. In the second case its real field must remain bounded towards zero. Indeed the physical field extends continuously to the closure of the rival's exterior, including any point of its $C^2$ boundary. Yet on this disk all even degrees $l\ge2$ contribute positively to the real part, as $A_l(y)>0$. The positive quadrupole diverges as a positive multiple of $y^{-3}$ for $y\downarrow0$, while the monopole is $O(y^{-1})$. This excludes the exterior case.

Hence $D'$ contains the open punctured equatorial disk, lies inside the true ball, and its boundary touches the true sphere on the equator. The two boundaries agree all along the spherical meridian by the following local contact argument. Away from the axis, restriction of the axisymmetric analytic continued field to a meridian solves $\operatorname{div}(\rho\nabla u)+k^2\rho u=0$ in its two Euclidean coordinates. Both profile curves impose the Neumann condition. At any common tangency rotate its planar coordinates to horizontal tangent, choose either ray direction for the tangent coordinate $s$, and choose a nontrivial real phase component $v=\Re(\alpha u)$ vanishing there. No such component vanishes identically, by continuation to infinity and the traveling incident wave. Its first nonzero Taylor polynomial about the contact has positive degree $n$, is harmonic from the differential equation (also automatic at degree one), and has vanishing normal derivative on the tangent line by the spherical Neumann condition. Therefore it is $c\Re(s+it)^n$ in the tangent-normal coordinates for some nonzero real $c$.

In a thin gap between the tangent profiles above $s>0$ one has $t=o(s)$. After possibly changing $v$'s sign, $v>0$ and $v_s>0$ throughout this gap for all sufficiently small $s>0$. If there is a positive gap at $s=b$, take its connected interval back to its left endpoint, where the walls meet. Integrating the meridional equation over the strip from that endpoint to $b$, the two curved faces give zero normal flux. The shrinking left face gives zero flux in the limit. The right face gives strictly positive flux $\int\rho v_s\,dt$, while the interior gives strictly negative flux $-k^2\int\rho v\,ds\,dt$. This contradiction rules out splitting on either side of contact.

Beginning at the equator, the spherical meridian points whose neighborhoods agree form an open and closed subset of the open meridian joining the poles. At limit points the rival boundary and tangent persist by compactness and $C^2$ regularity, and the argument applies again. The closure includes the poles. Consequently the entire sphere is part of the rival boundary. There is an interior collar of the sphere in $D'$, by the smooth one-sided boundary condition and compactness. Any missed exterior point inside the ball would belong to a bounded component of the rival exterior. Its connectedness gives $D'=B_a$.

**What worked.** The singular equatorial trace fixes which side of the rival wall faces the center. The weighted meridian equation propagates first contact without assuming analyticity of the rival. **Where it stops.** The equator argument used the prior inclusion and rotational-symmetry results. It gives no unrestricted-frequency conclusion for a general shape.

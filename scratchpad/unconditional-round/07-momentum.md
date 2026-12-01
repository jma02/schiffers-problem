# Adding a sound-soft ball can leave every component force unchanged

Fix one traveling plane wave \(p=e^{ikd\cdot x}\). In three dimensions an analytic array can gain a whole ball of positive radius while the old ball retains exactly the same force and the new ball has exactly zero force. Every torque agrees as well. There are also examples with two different nonempty fillings of one component, either strictly buried or transversely crossing. In every dimension \(n\ge2\), both configurations can have exactly equal total force. All the examples have connected exterior and distinct full complex far fields.

Use the outward solid normal, \(q=\partial_\nu U\), and the scattered coefficient \(F\) of \(r^{-(n-1)/2}e^{ikr}\). The translation identity gives

\[
 P=\int_{\partial K}\nu |q|^2
   =2k^2\int_{S^{n-1}}(\omega-d)|F(\omega)|^2\,d\omega .
\]

Thus \(d\cdot P<0\) for every nonempty obstacle. In an actual nested collision, applying conservation of stress in the shell gives equal translation moments on its two walls. A detached added component would have zero resultant. An affine multiplier can give a strictly positive directional shell energy, but its wall moment also depends on the location of the pressure. The measured translation moment supplies no such ordering. [Physical force identity](../../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md) · [Directional shell identity](../../Schiffer_Ansh/scratchpad/buried-affine-multipliers.md)

## Component forces in three dimensions

Take a base ball of radius \(\epsilon\) at the origin and an axial satellite of radius \(t\epsilon\) centered at \((z/k)d\). Compare it with the base ball and a satellite of radius \(s\epsilon\) at the same center. The case \(s=0\) omits that ball. All component forces are parallel to \(d\) by reflection symmetry, and each torque about the origin vanishes since the traction is normal to its sphere and the centers lie on the axis.

For the difference of axial resultants, take the configuration with parameter \(t\) minus the one with \(s\), and divide by \(-8\pi k^2\epsilon^2(t-s)\). For fixed \(t>s\) and \(z>0\) the normalized total and base-ball differences are, respectively,

\[
 T=t+s+2C(z)+O(\epsilon),\qquad
 B=H(z)/z^2+O(\epsilon),\qquad
 H(z)=2z\sin(2z)+\cos(2z),\quad C(z)=\frac{H(z)-1}{2z^2}.
\]

Indeed the leading far field is
\[
 F_t(\omega)=-\epsilon[1+t e^{iz(1-d\cdot\omega)}]+O(\epsilon^2).
\]
The sphere average of \((1-\mu)\cos(z(1-\mu))\), \(\mu=d\cdot\omega\), is \(C(z)\). This gives \(T\). For the base force let \(v_t\) denote the field incident on the base, including the scattered field of the satellite. On a fixed neighborhood of the origin it is
\[
 v_t=p+\epsilon t w+O(\epsilon^2),\qquad
 w(x)=-e^{iz}\frac{e^{ik|x-(z/k)d|}}{|x-(z/k)d|}.
\]
These monopole expansions follow by scaling the single layers to unit spheres. The self blocks, with the physical densities multiplied by their radii, have the invertible unit Newton single layer as their limit. The other blocks are \(O(\epsilon)\). The densities at order zero are the negatives of the incident center values, since the unit sphere has constant Newton potential one for density one with kernel \(1/(4\pi|x-y|)\). Inversion by a Neumann series gives the indicated remainders, including fixed spatial derivatives away from the satellite. The scaled kernels and inverses are analytic in \((\epsilon,t,z)\) near positive \(t,z\) down to \(\epsilon=0\). For the omitted ball simply use the single-base solution. [Small sound-soft scatterer expansion](https://arxiv.org/abs/1308.3228)

For any regular exciting field \(v\), expansion of the spherical Dirichlet solution at the base wall gives
\[
 q(\epsilon\nu)=\epsilon^{-1}v(0)-ikv(0)+3\nu\cdot\nabla v(0)+O(\epsilon).
\]
The constant term uses the outgoing radial logarithmic derivative \(ik-1/\epsilon\). For the linear spherical harmonic the leading reflected radial power is \(r^{-2}\), giving the factor three. The remaining harmonics start at order \(\epsilon\) in the conormal, by the same scaled layer expansion and Taylor expansion of the trace. Integrating \(\nu|q|^2\) gives \(4\pi\epsilon\nabla |v|^2(0)\) with an \(O(\epsilon^2)\) quadratic remainder bounded on bounded sets of regular exciting fields on a fixed larger ball. Its difference at \(v_t,v_s\) is \(O(\epsilon^3)\) by polarization. Since \(\partial_d\Re(\bar p w)(0)=-k^2 H(z)/z^2\), this proves the formula for \(B\). The normalized functions have real analytic extensions at zero by the layer expansion.

Choose the zero \(z_0\in(\pi/4,\pi/2)\) of \(H\). Its endpoint signs are opposite and \(H'=4z\cos(2z)<0\) there. For any fixed \(0\le s<1/(2z_0^2)\), set \(t_0=z_0^{-2}-s>s\). At \(\epsilon=0\), \((T,B)=(0,0)\) at \((t_0,z_0)\), with Jacobian determinant \(H'(z_0)/z_0^2\ne0\) in \((t,z)\). The implicit function theorem gives exact equality of both resultants for every sufficiently small positive \(\epsilon\). Subtracting them also gives equality of the satellite resultants. The forward far fields differ by \(-\epsilon(t_0-s)+O(\epsilon^2)\). For \(s>0\), shifting only the new satellite center by \(t\epsilon d\) preserves both limiting functions and their Jacobian. The exact construction then gives a transverse intersection of the two satellite spheres, since their center separation lies strictly between the difference and the sum of their radii.

## Total force in every dimension

Write \(\langle\cdot\rangle\) for spherical average, and put \(C_n(z)=\langle(1-\mu)\cos(z(1-\mu))\rangle\). This function takes negative values. Stationary phase for the two poles gives
\[
 C_n(z)=c_n z^{-(n-1)/2}\cos(2z-(n-1)\pi/4)+O(z^{-(n+1)/2}),\qquad c_n>0 .
\]
The weight vanishes at the forward pole and equals two at the backward pole.

Choose such a \(z\). Use ball radius \((hb)^{1/(n-2)}\) for strength \(b>0\) when \(n\ge3\), and radius \(\exp[-1/(hb)]\) when \(n=2\), in coordinates scaled to \(k=1\). The leading far field divided by a common nonzero constant times \(h\) is \(1+t e^{iz(1-\mu)}+o(1)\) for the base of strength one and the satellite of strength \(t\), uniformly for \(t\) in compact positive intervals. In dimensions three and higher the diagonal single layer on the unit sphere, with transported density of fixed total mass, is \(r^{2-n}(S_0+o(1))\), where \(S_0\) is the invertible Newton layer. Separated off-diagonal blocks stay bounded. In two dimensions the mean block is \(|\log r|/(2\pi)+O(1)\) acting on the total mass. The zero-mean block limits to the invertible unit-circle logarithmic layer on zero-mean densities. The constant part of each off-diagonal kernel acts only on the means, and the nonconstant remainder is \(O(r_i+r_j)\) between the fixed-sphere trace spaces. Thus the means give the stated monopoles and the other terms are lower order. [Two-dimensional small-disk scattering](https://www.fresnel.fr/perso/cassier/papers/Foldy-Lax.pdf)

Up to a fixed positive normalization, the transport cross-section difference divided by \(h^2(t-s)\) tends to \(t+s+2C_n(z)\). For \(0\le s<-C_n(z)\) this changes sign on a compact interval of \(t>s\). Continuity gives exact equality of the total forces for all small \(h>0\). The forward coefficients differ at order \(h(t-s)\). The same axial displacement by one new satellite radius gives the crossing example for \(s>0\).

The examples eliminate strict longitudinal force monotonicity and even componentwise force comparison in three dimensions. They leave the angular dependence of the complex column available. An argument using stress would still have to extract from that angular dependence a boundary constraint beyond these rigid-motion moments.

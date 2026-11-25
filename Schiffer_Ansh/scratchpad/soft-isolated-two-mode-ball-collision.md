# Isolated full far-field coincidence for two smooth balls under a prescribed Herglotz wave

This control experiment changes the illumination in Problem 1 to expose which property of the prescribed **single traveling plane wave** must enter a proof. The obstacles, radiating exterior solutions, frequencies and measurements are physical. A Herglotz wave is a superposition of incident plane waves with a fixed angular density. Here the density uses two spherical harmonic degrees.

## Experiment 1. Tune a pair of bounded Dirichlet balls to an isolated common zero wall

Set \(k_*=1\), \(T=2\pi\), and
\[
 p=\frac{\sqrt{40T^2-375}-15}{4},\qquad a=\frac{\sqrt{T^2+4p}-T}{2},\qquad R=a+T .
\]
The radii are approximately \(0.7048047053\) and \(6.9879900124\). At this frequency, **the two balls give exactly the same full complex far field** for a fixed Herglotz incident wave whose real and imaginary total phases are independent.

Let \(h_l=j_l+i y_l\) be the outgoing spherical Hankel function. For incident partial wave \(j_l(kr)Y_l(\theta)\) on the ball of radius \(a\), its radial total coefficient is
\[
   j_l(kr)-\frac{j_l(ka)}{h_l(ka)}h_l(kr)
       =\frac{i}{h_l(ka)}\{ y_l(ka)j_l(kr)-j_l(ka)y_l(kr)\}.
\]
It vanishes at \(R\) precisely when \(h_l(kR)\overline{h_l(ka)}\) is real. Degree zero gives \(k(R-a)\in\pi\mathbb Z\). For degree three,
\[
 z h_3(z)=e^{iz}(1+6i/z-15/z^2-15i/z^3).
\]
With \(B=A+T\), \(P(A)=A^3-15A+i(6A^2-15)\), direct expansion gives
\[
 \operatorname{Im}(P(B)\overline{P(A)})
   =-3T\,\big[2(AB)^2+15AB+75-5T^2\big].
\]
Our choice \(A=a,B=R\) is the positive root. Both degrees therefore have zero total trace on the larger sphere. Exterior uniqueness for the outgoing scattering problem gives exact equality of the two far fields. Choose one real spherical harmonic of degree three and use incident coefficients \(b_0=h_0(a)/i\) and \(b_3=h_3(a)\) in the elementary regular spherical waves. The total field at \(k_*\) consists of the real degree-zero radial solution plus \(i\) times the real nonzero degree-three solution. Both coefficients, and hence the Herglotz density, are fixed as frequency varies.

The collision is isolated even if the outer sphere may move smoothly with frequency near \(k_*\). For a common zero near \(r=R\), degree zero forces \(r=a+2\pi/k\). Substitution into the degree-three equation takes \(A=ka\) and \(B=ka+T\). The polynomial increases strictly with \(A>0\) and has its only positive root at \(A=a\), hence \(k=1\). The exact algebra proves isolation. A numerical check gives degree-three residual magnitudes \(0.00094355\) at \(k=0.99\), below \(10^{-15}\) at \(k=1\), and \(0.00094161\) at \(k=1.01\), on the moving degree-zero sphere. The code also certifies \(0.70<a<0.72\) by rational bounds on \(\pi\). [Reproducible check](soft_herglotz_sphere_collision_check.py)

**What worked.** The example supplies two genuine bounded obstacles, two independent real physical phases, the same far field, and an isolated exceptional frequency. It shows that ruling out a persistent exterior wall in a frequency interval still permits isolated collisions under a different illumination. **Limit.** The prescribed incident density uses spherical harmonics. It is not the incident plane wave required by Problem 1.

## Experiment 2. Determine all the invisible incident modes and test an actual plane wave

At \(k=1\), the space of Herglotz incident densities giving the coincidence for these two particular balls consists exactly of degrees zero and three. Its complex dimension is eight. Indeed the radial Dirichlet operator on \((a,R)\) is the ordinary one-dimensional Dirichlet Laplacian plus \(l(l+1)/r^2\) after multiplying the radial wave by \(r\). At \(l=0\) eigenvalue 1 is the second mode. All \(l>0\) have their second eigenvalue strictly greater than 1. At \(l=3\) the eigenvalue 1 established above is therefore the first. The first eigenvalue is strictly increasing in \(l\), ruling out \(l=1,2\) and every \(l>3\). Orthogonality on the sphere separates the modes in the actual far field, and all seven azimuthal orders of degree three participate.

Every traveling plane wave has nonzero degree-one content for every incident direction. That degree already distinguishes the balls: \(z h_1(z)=-e^{iz}(1+i/z)\), and for \(R-a=2\pi\) the imaginary part of the reduced product is \(1/R-1/a\ne0\). More generally the degree-zero and degree-one equations alone exclude every pair of distinct concentric spheres at any frequency under a single traveling wave.

**What worked.** One explicit angular coefficient distinguishes every individual traveling plane wave in a model passing the two-phase, exact-radiation and double-eigenvalue tests. **Limit.** On arbitrary shapes the different spherical harmonic components of a single incidence interact. The spherical selection by angular degree does not carry over directly.

## Experiment 3. Classify the entire soft candidate list for the control datum

The same phase choice makes these two balls the **only** admissible soft generators of this Herglotz column in three dimensions. The explicit native total field is analytic on \(\mathbb R^3\setminus\{0\}\). In the connected exterior of an arbitrary smooth equal-data obstacle, deleting a point preserves connectedness, so continuation from infinity identifies the physical field there with the explicit field. The real part of its trace forces every positive wall radius to be one of the zeros of \(w_0\): these are exactly \(a+j\pi\), \(j\ge0\). They stay away from zero. Every connected wall therefore has fixed radius, is open and closed in that sphere by equal dimension, and is a full centered sphere. The connected exterior then permits just one solid ball. For a positive gap \(T'\in\pi\mathbb N\), the degree-three condition is
\[
 (2a^2-5)(T')^2+(4a^3+15a)T'+2a^4+15a^2+75=0.
\]
The leading coefficient is negative, the constant is positive, and \(2\pi\) is a root. There is exactly one positive root, so the only admissible radii are \(a\) and \(a+2\pi\).

**What worked.** Real phase separation forces every possible rival into the same radial family directly from the datum, even though its boundary was allowed to be nonspherical and disconnected. The control has exactly two generators. **Limit.** The proof purposely arranges the real and imaginary incident phases; a single traveling incidence contains the distinguishing adjacent orders from Experiment 2.

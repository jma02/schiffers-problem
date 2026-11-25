# Nine fixed receiver amplitudes suffice for the Rayleigh ellipsoid test

For a sound-soft ellipsoid \(E_A=c+A^{1/2}B_1\subset\mathbb R^3\), take one prescribed direction \(d\) and the same frequency \(k>0\) throughout. For any fixed \(a>0\) there is \(\epsilon_a>0\) such that the following nine **moduli** of the actual far field uniquely determine the full symmetric shape matrix \(A\), whenever the largest semiaxis gives \(kR\le\epsilon_a\) and the ratio of smallest to largest semiaxis is at least \(a\):
\[
 \pm e_1,\quad \pm e_2,\quad \pm e_3,\quad
 e_{12},\,e_{13},\,e_{23},
 \qquad e_{ij}=(e_i+e_j)/\sqrt2 .
\]
The same nine **complex** readings also determine the globally unbounded center exactly. The center is invisible to the moduli. No rotation of the measurement frame to match the principal axes is needed.

## The odd angular correction can be measured from the axial pairs

First translate \(c\) to zero, choose common length units, and assume \(a^2I\le A\le I\). Define \(\ell(\omega)=\log |F_A(\omega,d)|\). The static boundary single layer is invertible from \(H^{-1/2}\) to \(H^{1/2}\); pulling back by \(A^{1/2}\) to the unit sphere gives analytic dependence locally in \(A\) and small \(k\), uniformly on this compact positive-definite box. In two different real coordinates for a repeated axis the positive-definite square root is smooth and analytic, since its linearized Sylvester operator is invertible. The centered equilibrium measure is the pushforward of normalized uniform sphere area by \(A^{1/2}\), times \(\operatorname{cap} E_A\), as follows from the interior-constant homoeoidal potential. Its mean is zero, its second moment divided by its mass is \(A/3\).

Expand the centered far-field integral \(-\int e^{-ik\omega\cdot x}q_k(x)\,dS/(4\pi)\), where \(q_k\) is the single-layer solution with incident data \(e^{ikd\cdot x}\). The constant leading term is nonzero uniformly on the box. At order \(k^2\), the only quadratic in the receiver direction is the static source's second moment. The logarithm introduces no further degree-two dependence at this order because its order-\(k\) receiver term is zero by the centered static first moment. The product of the order-\(k\) source correction with \(\omega\cdot x\) is linear in the receiver. Real-frequency conjugation makes \(\ell\) even in \(k\). Thus there are a real \(C(A,k,d)=\log(\operatorname{cap}E_A/(4\pi))+O_{C^1_A}(k^2)\) and \(p(A,d)\in\mathbb R^3\) for which
\[
 \ell(\omega)=C(A,k,d)
     +k^2\big[p(A,d)\cdot\omega-\omega^TA\omega/6\big]+O_{C^1_A}(k^4).
 \tag{1}
\]
All remainders are uniform on the box and unit incidence sphere; the analytic inverse and compactness give the same order after one shape derivative. Adding an arbitrary center leaves the measured \(\ell\) exactly unchanged.

For the three axial pairs form \(L_i=[\ell(e_i)+\ell(-e_i)]/2\) and \(H_i=[\ell(e_i)-\ell(-e_i)]/2\). At each diagonal receiver use just its positive direction and form \(L_{ij}=\ell(e_{ij})-(H_i+H_j)/\sqrt2\). By (1), all six \(L\)'s equal \(C-k^2\omega^TA\omega/6+O_{C^1}(k^4)\) at their associated directions. Put \(\bar L=\sum_i L_i/3\). The six physical data coordinates for inversion are
\[
 \bar L,\qquad -6(L_i-\bar L)/k^2,\qquad
       -6\big[L_{ij}-(L_i+L_j)/2\big]/k^2 ,
\]
with one redundant diagonal entry omitted. They approximate \(\big(\log(\operatorname{cap} E_A/(4\pi)),\operatorname{dev} A\big)\) in \(C^1\) with error \(O(k^2)\); the off-diagonal formula works because \(e_{ij}^TAe_{ij}-(A_{ii}+A_{jj})/2=A_{ij}\).

For completeness, \(\operatorname{cap}E_A=8\pi[\int_0^\infty\det(A+tI)^{-1/2}\,dt]^{-1}\). Its logarithm has strictly positive directional derivative in \(I\), bounded below uniformly on the box. Hence the limiting map has invertible derivative everywhere, and strict increase on each line parallel to \(I\) gives global injectivity. On the compact convex box this gives a positive lower Lipschitz constant: bounded short secants use uniform continuity and nondegeneracy of the derivative; the remaining secants are separated by injectivity and compactness. The \(C^1\) perturbation has Lipschitz error \(O(k^2)\) on the box, proving physical injectivity there. Only nondegeneracy of the static map was inferred from its derivative; global injectivity was checked separately.

To remove the lower absolute semiaxis bound for two unknown scales, denote the radii by \(R_1\ge R_2\). Scale each shape separately to its own maximum radius first; its capacitance-to-radius ratio is between \(4\pi a\) and \(4\pi\), and (1) gives \(|F|=(\operatorname{cap}E/(4\pi))(1+O_a((kR)^2))\) at each receiver. Matching even a single modulus forces \(R_2/R_1\ge a/2\) for sufficiently small \(kR_1\). Now use \(R_1\) as the *common* scale, with aspect-box lower semiaxis \(a^2/2\) and scaled frequency \(kR_1\). The scaling factor on all far amplitudes is common and cancels in the comparison.

## Exact centers from the same complex receivers

Equality of the complex readings first gives equality of the matrices by moduli. All the relevant centered amplitudes are nonzero. For displacement \(b\) of the two possible centers the remaining equations are \(k(d-\omega)\cdot b\in2\pi\mathbb Z\) at the recorded receivers. Opposite axes imply \(m_i=kb_i/\pi\in\mathbb Z\), and any one axial equation then shows \(k d\cdot b/\pi\in\mathbb Z\). Each positive diagonal gives \((m_i+m_j)/\sqrt2\in\mathbb Z\). Irrationality of \(\sqrt2\) forces all three sums to be zero and hence \(b=0\). This global phase argument concerns exact readings; unbounded centers admit arbitrarily good approximate wraps.

**What worked.** Three axial differences identify the entire linear-in-angle nuisance in the static second-order expansion. Subtracting it at the three positive diagonals replaces the three missing negative diagonals to fourth-order accuracy. Nine observations also match the dimension of the full space of real spherical polynomials through degree two. This dimension count concerns fitting arbitrary coefficients at that order; it does not assert nine is optimal among methods that exploit the special ellipsoid relation between \(p(A,d)\) and \(A\).

## Six magnitudes near any prescribed ellipsoid, even on an open aperture

Six is attainable locally at *any* prescribed SPD reference \(A_0\). Fix \(d\), let \(f(A)=\log(\operatorname{cap}E_A/(4\pi))\), and take a basis for the five-dimensional tangent \(\ker Df(A_0)\). For its elements \(H\) consider
\[
 Q_H(\omega)=(Dp(A_0,d)H)\cdot\omega-\omega^TH\omega/6 .
\]
If \(Q_H\) is constant on a nonempty open spherical aperture, the degree-two spherical harmonic gives \(\operatorname{dev}H=0\). Since \(Df(A_0)I>0\), it follows that \(H=0\). Therefore the five basis functions and the constant are independent on any such aperture. Choose six receiver locations there giving an invertible evaluation matrix. This can be done successively by increasing the rank each time, since otherwise their span would satisfy an identity on the aperture. Invertibility is an open dense condition there by analyticity of its nonzero determinant. Use the first log modulus at its native scale and the five differences from that reading divided by \(k^2\). The limiting derivative is invertible by the choice of receivers and (1), so the physical map is injective on a sufficiently small reference neighborhood for all sufficiently small positive \(k\); this follows by bounding the change in its derivative relative to the invertible reference matrix in that convex neighborhood. Six real measurements is the smallest dimension permitted by invariance of domain on an open set of SPD matrices.

If global center recovery is also desired, the six points can still be taken in the same arbitrarily small aperture. First choose such a nonsingular tuple with the first three vectors \(d-\omega_i\) independent (generic, by analyticity). Their phase wraps restrict a possible displacement to a discrete lattice. Vary the fourth receiver inside its admissible open neighborhood to avoid its countable union of proper phase-wrap circles, one countable family for each nonzero lattice displacement. A sphere patch is a Baire space; equivalently choose a local analytic curve contained in no one of these planes and take any parameter outside the countable root set. This is a deterministic existence result and involves no probabilistic recovery hypothesis.

## An explicit dimension-minimal design in a uniform near-sphere class

Take \(e_3=d\) and an arbitrary orthonormal transverse frame. Use
\[
 e_1,\quad e_2,\quad -e_3,\quad e_{12},\quad e_{13},\quad e_{23}.
\]
For the leading coefficient of (1),
\[
 p(A,d)=\alpha(A)d/\operatorname{cap}(E_A),\qquad
 \alpha_{ij}(A)=\int_{\partial E_A}x_i S_{0,A}^{-1}(x_j)\,dS .
\]
In fact the order-\(ik\) boundary density is \(S_{0,A}^{-1}(d\cdot x)-[\operatorname{cap}(E_A)/(4\pi)]\,S_{0,A}^{-1}(1)\). Its first moment only sees the first term by centering. The order-\(k\) far term is independent of receiver, so passing to log modulus in (1) preserves this mixed term.

At \(A=I\), \(\alpha_{ij}=4\pi\delta_{ij}\) and
\[
 D_Ap[H]=[(3/5)H+(2/15)\operatorname{tr}(H)I]d .
\]
To verify the derivative, the outward speed for matrix displacement \(H\) is \(h(\nu)=\nu^TH\nu/2\). The exterior grounded uniform-field potentials at the sphere are \(x_j(1-|x|^{-3})\), with conormals \(3\nu_j\). The static Hadamard derivative of their dipole response is \(\alpha'_{ij}=\int h(3\nu_i)(3\nu_j)\): the exterior derivative has boundary value \(-h(3\nu_j)\), and reciprocal extraction against the \(i\)th uniform field gives the stated sign for the positive polarization matrix. Equivalently its dipole coefficient is the \(i\)th spherical-harmonic moment of that derivative's trace with the negative normalization inherited from the induced physical dipole. The fourth moment of unit spherical coordinates is \((\delta_{ij}\delta_{mn}+\delta_{im}\delta_{jn}+\delta_{in}\delta_{jm})/15\). Also \(\operatorname{cap}'=4\pi\operatorname{tr}H/6\), by the constant unit static conormal. Combining both derivatives proves the formula.

On traceless matrices at this reference one must therefore interpolate the constant and the five free coefficients of \((3/5)(He_3)\cdot\omega-\omega^TH\omega/6\). In the order \(H_{11},H_{22},H_{12},H_{13},H_{23}\), the [128-bit real interval determinant](check-ellipsoid-six-amplitudes.py) of these six rows with leading constant column is in \((-.0011085940,-.0011085938)\). The map is equivariant under dilation: \(\alpha\) scales as length cubed and capacity as length. In particular \(D_Ap\) has that same value at every isotropic \(A=\rho^2 I\). This numerical nonsingularity consequently gives a uniform near-spherical aspect neighborhood with no lower size bound. More precisely, choose first a compact interval of normalized sphere scales bounded away from zero. The limiting map is an immersion in a neighborhood and is injective on the sphere interval by its first coordinate \(f\). If distinct colliding pairs approached this interval as the aspect and frequency errors tend to zero, compactness would give the same limiting radius and the uniformly invertible local derivative would contradict the collision. For arbitrary absolute radii normalize by the larger and compare the leading capacities as in the nine-point proof; near-unit aspect guarantees a fixed lower normalized radius. Thus some \(a_*<1,\ \epsilon>0\) work for all ellipsoids with aspect ratio at least \(a_*\) and largest electrical radius at most \(\epsilon\). Neither constant has been numerically optimized.

For the six complex readings the center proof for this design is completely explicit. In units \(b=k(c_1-c_2)/(2\pi)\), the first three receivers say \(b_3-b_1=m_1\in\mathbb Z,\ b_3-b_2=m_2\in\mathbb Z,\ 2b_3\in\mathbb Z\). Taking the pairwise differences of the diagonal equations shows \(m_i/\sqrt2\in\mathbb Z\), so \(m_1=m_2=0\). The remaining diagonal equation requires \((1-\sqrt2)b_3\in\mathbb Z\), hence \(b_3=0\). Repeated eigenvalues and unbounded translations cause no exception to matrix and center identification in exact arithmetic.

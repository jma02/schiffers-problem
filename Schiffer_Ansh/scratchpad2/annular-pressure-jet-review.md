# A real-frame check for finite annular pressure jets

Let \(a<r<1\), where \(0<a<1\). Assume a Dirichlet eigenvalue \(k^2\) has exactly the two modes \(R(r)\cos m\theta,\ R(r)\sin m\theta\), with \(m>0\). Move the inner radius by a small real function \(h(\theta)\), keeping the outer circle and the sampling angles fixed. The following checks address normalization, finite Hermite data and localization.

## Which eigenfunctions are being varied?

Near the original annulus the two eigenvalues in the isolated cluster have a smooth joint real spectral projection after transport to fixed coordinates. A basis for its range can be specified by fixing the four real moments against the original two real modes in a fixed interior annular collar, with positive smooth radial weight. The original Gram matrix of these tests is an invertible scalar matrix. A smooth frame results even away from the double-eigenvalue locus. Let \(S\) be its physical \(L^2\) Gram matrix. Multiplication by \(S^{-1/2}\) gives an orthonormal real frame and a real symmetric cluster matrix. The three independent entries of this matrix minus \(k^2 I\) vanish precisely when the entire cluster is the desired double eigenvalue. At the original annulus the three variations \(1,\cos 2m\theta,\sin 2m\theta\) have full rank in these entries by the real Hadamard formula, since \(R'(a)\ne 0\).

In every single high Fourier deformation of order \(l>2m\) the first derivative of the entire cluster matrix vanishes. Writing the basis in complex form, its positive combination \(R e^{im\theta}\) therefore has shape derivative solving the homogeneous interior Helmholtz equation, with zero outer trace and inner trace \(-R'(a)h e^{im\theta}\). The moment gauge removes all homogeneous solutions in the original eigenspace. The remaining angular orders are \(m+l,m-l\). They are orthogonal to both base modes. The derivative of the physical Gram matrix is zero since the moving-boundary integral also vanishes by the two Dirichlet traces. Passing to the physical orthonormal frame consequently leaves the high-frequency response unchanged apart from a fixed nonzero normalization.

## The real rank of finite complex data

Let \(t_n\) denote the outer normal derivative of the radial \(n\)-mode with value one at \(r=a\) and zero at \(r=1\), at the fixed spectral parameter. Only sufficiently high \(n\) occur in the rank test. In \(s=\log(r/a)\), \(L=-\log a\), take \(Y_n(0)=0,Y_n'(0)=1\). The Wronskian gives \(t_n=-1/Y_n(L)\). Comparison between the constant potentials \(n^2-k^2\) and \(n^2\) in \(Y_n''=(n^2-k^2a^2e^{2s})Y_n\) gives \(t_n=-2n a^n(1+O(1/n))\). Thus \(t_{l+m}/t_{l-m}\to a^{2m}<1\).

Multiplying the complex outer conormal by \(e^{-im\theta}\) is invertible on every finite list of pointwise angular Hermite jets. For real \(h=ce^{il\theta}+\bar c e^{-il\theta}\), its derivative, up to a fixed nonzero real factor, is
\[
t_{l+m} c e^{il\theta}+t_{l-m}\bar c e^{-il\theta}.
\]
Suppose the real functional \(\Re\sum_{j,r} b_{jr}q^{(r)}(\theta_j)\) annihilates these derivatives at distinct angles. Varying the complex \(c\) gives
\[
\sum_{j,r}\big[(t_{l+m}/t_{l-m})b_{jr}+\bar b_{jr}\big]\,(il)^r e^{il\theta_j}=0 .
\]
Divide by the highest occurring power of \(l\), multiply by \(e^{-il\theta_j}\), and take Cesàro means over the consecutive positive integers. The coefficient at each distinct angle satisfies \(a^{2m}b+\bar b=0\), forcing \(b=0\). Descending over derivative orders eliminates the entire annihilator. Finitely many real high controls thus span the finite real data space while contributing zero first variation to the cluster. Adding the three low controls gives full rank for the combined differential. The finite-dimensional implicit function theorem enforces the same exact double eigenvalue and independently prescribes all the outer jets close to their original values.

## Localizing the inner deformations

The linearized joint measurement has real-analytic densities against \(h\,d\theta\). For the three cluster conditions these are trigonometric polynomials. For each wall jet the high Fourier coefficients are bounded by a finite power of \(l\) times \(a^l\), and there are only finitely many remaining coefficients. If a real functional annihilates the joint map on all smooth deformations supported in a fixed open inner arc, its analytic density vanishes on that arc and hence identically. The same finite-dimensional argument gives exact interpolation with all displacements supported in the prescribed arc. These deformed walls are smooth. For analytic walls one may hold arbitrarily many prescribed finite inner point jets fixed by multiplying trigonometric controls by a real analytic factor with the corresponding zeros. The full rank proof again follows by testing the analytic density after multiplication.

**What worked.** The two unequal exponential transmission factors decouple the two real jet coordinates under real deformations; this survives true physical orthonormalization and localization. **Limit.** The conclusion is local in the prescribed wall jets and uses a chosen frame in an actual Dirichlet eigenspace. A radiating scattering column and an exact match between obstacles do not follow from this finite interpolation theorem.

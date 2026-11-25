# Directional enclosures and transverse spectral tests from one soft column

Fix \(k>0\) in three dimensions and write the measured outgoing field as \(w(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). The following tests place no size, symmetry or topology constraint on the rival. They distinguish longitudinal extent, local transverse area, and terminal chambers. A fixed-width neck can have arbitrarily large volume while adding no low mode in these tests.

## 1. A direction-sensitive exterior bound from the measured amplitude alone

Choose a unit vector \(e\), origin \(c\), and write \(x-c=x'+ze\), \(x'\perp e\). Use \(F_c(\omega)=e^{ikc\cdot\omega}F(\omega)\). The far pattern of a bounded physical obstacle extends holomorphically to the complex quadric \(\omega\cdot\omega=1\). Indeed its outgoing boundary representation gives the Fourier transform of a compactly supported equivalent surface source there. Its values on the real sphere determine the extension uniquely by the identity theorem on a maximally totally real submanifold.

For \(z>0\), put \(r=|x-c|\), let \(S_e^+=\{\omega:\omega\cdot e>0\}\), and define
\[
\begin{split}
 P_e(r)&=\min\left\{\frac{k}{2\pi}\int_{S_e^+}|F_c|\,d\omega,\
       \frac{2\|F_c\|_\infty+\pi\|\nabla_S F_c\|_\infty}{r}\right\},\\
 A_e(z)&=\frac{1}{2\pi}\int_0^\infty e^{-tz}
    \int_{S^1\subset e^\perp}
    \left|F_c\left(\sqrt{1+(t/k)^2}\,\eta+i(t/k)e\right)\right|
                  \,d\eta\,dt .
\end{split}                                                     \tag{1}
\]
Both suprema can be taken on the closed hemisphere. If \(P_e(r)+A_e(z)<1\), then \(x\) is in the exterior of every physical generator of the column and in the unbounded common exterior of every pair. The parameters \(c,e\) can be changed for different test points.

For the proof, the outgoing fundamental solution has tangential Fourier kernel \(i e^{iqz}/(2q)\) for \(q=\sqrt{k^2-|\xi|^2}\) with nonnegative imaginary part; this follows by solving its one-dimensional Green equation after tangential Fourier transform. Convolution with the equivalent source gives
\[
 w(c+x'+ze)=\frac{i}{2\pi}\int_{\mathbb R^2}
    e^{i(\xi\cdot x'+qz)} F_c((\xi+qe)/k)\,\frac{d\xi}{q}.
\]
Initially this identity is needed only above the entire source. Where the integral in (1) is finite, the displayed field gives a Helmholtz continuation on the strictly higher open half-space, continuous down to the tested height by dominated convergence. The evanescent sector reduces to \(A_e(z)\) after the radial change of variable \(t=\sqrt{|\xi|^2-k^2}\). The propagating sector equals \(ik/(2\pi)\int_{S_e^+} e^{ik\omega\cdot(x-c)}F_c(\omega)\,d\omega\). For the second bound in \(P_e\), take \(s=\omega\cdot(x-c)/r\). At each fixed longitude about this axis, the hemisphere cuts out one interval of \(s\), since \(s/\sqrt{1-s^2}\) is monotone. Its amplitude derivative has modulus at most \(\|\nabla_S F_c\|_\infty/\sqrt{1-s^2}\). Integration by parts along that interval costs at most \(2\|F_c\|_\infty+\pi\|\nabla_S F_c\|_\infty\), divided by \(kr\). Integrate over longitudes. [Weyl angular spectrum for the Helmholtz Green function](https://hfa1.physics.msstate.edu/068.pdf)

Along the ray from \(x\) farther in direction \(e\), both \(r\) and \(z\) increase, hence the same strict bound applies throughout. The continued total is nonzero there. A first encounter with a candidate wall on approaching from infinity would violate its soft trace and equality with the physical field up to that encounter. Applying the argument to every candidate proves the claim. Any nonzero escape by the measured germ, including those from (1), may be combined with other directions. One may use the larger intrinsic accessible set \(A\) of all such nonzero paths and the data enclosure \(H=\mathbb R^3\setminus\bar A\) when available. [Intrinsic enclosure](connected-field-review.md)

**What worked.** The hemisphere and its evanescent continuation separate different outward directions directly from the one column. The bound can certify different transverse radii at different heights. **What failed.** Absolute-value summation of evanescent terms can diverge near a physical obstacle. Exact analytic continuation and a convergent integral at the tested height are substantive data conditions.

## 2. A projected-potential upper bound on cross-sectional area

There is a second input which uses the Newtonian capacity potential directly. Suppose a known test encloses all discrepancy chambers in \(E=\{N*\nu\ge1\}\), where \(N(x)=1/(4\pi|x|)\) and \(\nu\) is a finite positive compactly supported measure. Two examples are a measured source witness, and \(\nu=\mu_K/t\) when an exterior estimate confines all candidates to the \(t\)-superlevel of the true equilibrium potential \(N*\mu_K\). [Source witnesses](one-wave-source-enclosures.md) and [equilibrium-potential confinement](soft-capacity-volume-enclosure.md)

Let \(\nu_e\) be the pushforward of \(\nu\) under \(y\mapsto y\cdot e\). Define \(b(z)\) by the equation
\[
       \int_{\mathbb R}
       \frac{d\nu_e(s)}{\sqrt{b(z)^2+(z-s)^2}+|z-s|}=2\pi.       \tag{2}
\]
Set \(b(z)=0\) if the limiting value at radius zero is at most \(2\pi\). Whenever \(E_z=E\cap\{x\cdot e=z\}\) has positive area, it has area at most \(\pi b(z)^2\). Indeed write its area as \(\pi r^2\) and integrate \(N*\nu\ge1\) over it. For each source point the radially decreasing planar kernel has maximum integral on the disk of radius \(r\) centered above that source. Direct radial integration gives
\[
 \pi r^2\le\tfrac12\int
        \left(\sqrt{r^2+(z-s)^2}-|z-s|\right)d\nu_e(s).
\]
Cancel \(r^2\); monotonicity in the trial radius gives the assertion. The right side in (2) uses only a one-dimensional measure, can be evaluated for atomic or continuous witnesses, and is unchanged by arbitrary transverse relocations of the charge. Direct field measurements can give tighter cross sections.

## 3. A one-dimensional trace budget for the third Dirichlet eigenvalue

Let \(E\) be any bounded open enclosure of every open discrepancy, and \(\nu_\ell(z)\) the ordered Dirichlet eigenvalues of its transverse open section \(E_z\), with multiplicity. The following inequality suffices for uniqueness, for any one slicing direction and any \(h>0\):
\[
       \boxed{\quad
       \int_{\mathbb R}\sum_{\ell\ge1}
              (k^2+h^2-\nu_\ell(z))_+\,dz<6h .\quad}              \tag{3}
\]
For a closed potential superlevel one may use its interior since the discrepancy is open, or use an open containing slice envelope. Empty slices contribute zero. The same argument in \(\mathbb R^n\) uses the \((n-1)\)-dimensional transverse spectrum.

To verify (3), let \(A=-\partial_z^2+h^2\) on the full line, with values in \(L^2(e^\perp)\). An \(H^1_0(E)\) function extends by zero, and almost every slice is in \(H^1_0(E_z)\), by approximation by compactly supported smooth functions. In that transverse space put \(B(z)=(k^2+h^2+\Delta^D_{E_z})_+\), extended by zero to the full plane. The unshifted Helmholtz energy of every test is at least \(\langle Au,u\rangle-\langle Bu,u\rangle\) by the transverse spectral theorem. The positive operator \(A^{-1/2}BA^{-1/2}\) has trace
\[
         \frac{1}{2h}\int\mathrm{tr}\,B(z)\,dz .
\]
For example \(\|B^{1/2}A^{-1/2}\|_{\rm HS}^2\) has that value by the longitudinal Fourier transform, since \(\int_{\mathbb R}(\xi^2+h^2)^{-1}\,d\xi/(2\pi)=1/(2h)\). Positive finite-rank approximations or monotone exhaustion justify the trace computation. The slice Dirichlet forms are measurable: use a countable family of planar rational-ball smooth tests with support contained in \(E_z\), whose admissible \(z\) sets are open, and their finite Galerkin approximations. In applications rectangular or circular slice bounds suffice.

Three independent vectors spanning a nonpositive Helmholtz-form subspace in \(E\) would yield such a three-dimensional subspace after applying \(A^{1/2}\) on which the Rayleigh quotient of \(A^{-1/2}BA^{-1/2}\) is at least one. This forces its trace to be at least three. Every unequal soft pair supplies those three vectors by zero extension of the two independent real discrepancy modes and its lower ground state. This proves (3). [Discrepancy eigenspaces](finitely-many.md)

The strict sign in (3) can be replaced by \(\le\) when \(k>0\) and the chamber is connected: its physical three-dimensional test space contains a ground state with *strictly* negative Helmholtz form. After applying \(A^{1/2}\), the compression of \(A^{-1/2}BA^{-1/2}-1\) to this subspace is positive semidefinite and has a strictly positive direction. Its trace is strictly positive. Thus an actual discrepancy requires the integral to be strictly greater than \(6h\).

In particular if the slice areas are at most \(\pi b(z)^2\) and \((k^2+h^2)\sup b^2<2j_{0,1}^2\), the left side of (3) can be bounded using only
\[
              \int_{\mathbb R}(k^2+h^2-j_{0,1}^2/b(z)^2)_+\,dz . \tag{4}
\]
Faber–Krahn controls the first transverse mode, and two sign sets or disconnected-component accounting give \(\nu_2(z)\ge2j_{0,1}^2/b(z)^2\). Thus sections narrower than \(j_{0,1}/\sqrt{k^2+h^2}\) need no longitudinal length or placement bound. This applies also to nonsymmetric sections of arbitrary topology and transverse center.

For a numerical scale in units \(k=1\), take \(h=3/8\) and \(b(z)\le\max\{2,\sqrt{(R^2-z^2)_+}\}\) on an arbitrarily long interval, \(R=3.16\). The second-mode condition holds since \((1+h^2)R^2<2(2.4)^2\). With \(a=\sqrt{R^2-j_{0,1}^2/(1+h^2)}\), (4) is at most
\[
       2[(1+h^2)a-(j_{0,1}^2/R)\operatorname{atanh}(a/R)]
              <1.90<6h .
\]
One can check the strict bound using \(j_{0,1}>2.4\), replacing it by \(2.4\), and the positive power series for \(\operatorname{atanh}\) through degree 15. Such an enclosure can contain a ball of radius greater than \(\pi\), whose first Dirichlet mode already lies below the probing frequency. It can also have arbitrarily large volume.

**What worked.** A positive one-dimensional resolvent counts transverse states only where they can be excited. The cost of a wide interval depends on its spectral excess and length, while arbitrarily long subcritical sections cost zero. **Where it stops.** The scalar trace only bounds the number of competing low modes. It can overcount widely separated large bulbs; terminal mixed-boundary cells below give a separate count.

## 4. A connected physical family that really has two lower modes

In units \(k=1\), use two terminal circular cylinders of radius 3 and length 6, coaxially joined by one radius-2 cylinder of any finite length \(L\). Include the internal interfaces and take the interior of this solid as the enclosure \(E\). Impose the Dirichlet condition on its external boundary. Introducing Neumann cuts at the two joining planes enlarges the form domain. Each terminal piece is bounded below in eigenvalues by its full cylindrical comparison problem with a Neumann face at the join and Dirichlet on its opposite end and sides. On the annulus of that end outside the actual opening this comparison simply relaxes its Dirichlet condition. The central cylinder has Neumann ends and Dirichlet sides, and its ground energy exceeds \((2.4/2)^2>1\).

In a terminal comparison cell the energies are \((j_{|m|,p}/3)^2+[(2s-1)\pi/12]^2\), \(s\ge1\). All transverse modes beyond the ground exceed one, even by the two-sign-area bound \(2(2.4/3)^2>1\). Since \((2.4/3)^2+(\pi/4)^2>1\), all axial modes beyond the first also exceed one. Each terminal cell contributes at most one eigenvalue \(\le1\), so \(\lambda_3(E)>1\) independently of \(L\).

For a genuine physical realization, take a smooth body of revolution \(D\Subset E\) with the full-length stem of radius, say, \(1.95\), and a straight closed subcylinder of radius \(2.94\), length \(5.79\), strictly inside each terminal bulb. The cap and neck can be rounded in the remaining positive margins. Each subcylinder has first eigenvalue at most \(6/2.94^2+(\pi/5.79)^2<0.99\), by a transverse quadratic \(1-\rho^2/2.94^2\) times the axial first sine. The two disjoint trial modes give \(\lambda_2(D)<1\). Take any incident plane wave nonaxial to this reference. Its exterior nonzero set is connected, and this remains so for every sufficiently tight two-sided rough squeeze of \(D\). For such a true solid \(T\), the one measured germ determines the accessible enclosure \(H=T\), which remains in \(E\); the two strict interior-cylinder modes persist. Every rival lies inside \(E\), and \(\lambda_3(E)>1\) excludes all alternatives. This conclusion permits entirely nonsymmetric true perturbations and unrestricted rivals. The perturbation width may depend on \(L\). [Connected reference field and stability under rough squeezing](soft-rotational-squeezed-neighborhood.md)

For large \(L\), the true obstacle itself exceeds the two-ball volume threshold and has two eigenvalues strictly below one. Its diameter and Newtonian capacity can both grow without bound. For the latter, the fixed-radius stem contains \(m\) identical well-separated fixed balls with linearly spaced centers. The sum of their unit-mass equilibrium probabilities has mass \(m\) and Newtonian energy \(O(m\log(2+m))\), giving a capacity lower bound \(c m/\log(2+m)\). A uniform coaxial containing cylinder of radius at least \(2.94\) and length tending to infinity has arbitrarily many longitudinal levels \(\le1\). Thus neither a single containing ball, a single uniformly wide coaxial cylinder, nor a volume bound explains this example.

**What worked.** The third eigenvalue is essential for this family: two different localized modes really are below the probing energy. The directional partition counts one at each capped end and none in the long connector. **Where it stops.** For a general unknown nonsymmetric solid the measured enclosure or a successful source-potential witness is still needed. An arbitrary list of observed far-field samples provides neither its continuation nor a bound on unmeasured modes.

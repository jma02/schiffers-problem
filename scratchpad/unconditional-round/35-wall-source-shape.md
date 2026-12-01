# One column can exclude a support with a two-mode spectral bracket

Let \(K\subset\overline Q\Subset\Omega\) be a proposed sound-soft generator of a prescribed plane-wave column at \(t=k^2\). Use its continued total \(U\) on \(H=\Omega\setminus\overline Q\) and a real nonnegative cutoff \(\chi\) equal to one near \(\overline Q\) and compactly supported in \(\Omega\). Write \(u_1=\Re U,\ u_2=\Im U,\ \rho=|U|\), and \(J=\Im(\bar U\nabla U)\). Under the hypothesis that \(K\) exists, use its native total in the remaining fluid. Three real functions have zero Dirichlet trace on the same unknown wall,

\[
              z_1=\chi u_1,\qquad z_2=\chi u_2,\qquad z_3=\chi\rho .
\]

The first two are the linear trials of the source-spectrum test. The modulus generally fails to solve Helmholtz, but its **Dirichlet form** has a measured upper bound and its two cross terms with the physical solutions are known exactly. The resulting test works when two verified quasimodes already saturate the earlier bracket. It uses one fixed wavenumber and one incident direction. [Source and window test](29-source-spectrum.md) · [Cutoff modulus trial inside an exact shell](33-phase-splitting.md) · [Homogeneous phase profiles in an exact shell](../../Schiffer_Ansh/scratchpad/nested-first-doublet-phase-flux.md)

## A matrix assembled outside the proposed support

Use the real form \(q_t(v,w)=\int_{\Omega\setminus K}(\nabla v\cdot\nabla w-tvw)\). Write \(f_i=-(\Delta\chi)u_i-2\nabla\chi\cdot\nabla u_i\), supported in \(H\). For \(i=1,2\) and \(1\le j\le3\),

\[
 q_t(z_i,z_j)=\int_H f_i z_j .
\]

For the remaining entry,

\[
 q_t(z_3,z_3)
 \le \int_H |\nabla\chi|^2\rho^2
           -\int_{H\cap\{\rho>0\}}\chi^2\frac{|J|^2}{\rho^2}.
                                                                    \tag{1}
\]

Indeed summing the scalar cutoff-energy identities gives \(\sum_{i=1}^2 q_t(z_i,z_i)=\int|\nabla\chi|^2\rho^2\). The difference of this sum and \(q_t(z_3,z_3)\) is exactly \(\int_{\rho>0}\chi^2|J|^2/\rho^2\) over the full fluid. Its discarded part is nonnegative and finite, bounded by the gradient energy. The complex zero set has measure zero in the connected native exterior. Lipschitz composition gives \(z_3\in H^1_0(\Omega\setminus K)\). Integration by parts in the first two rows requires no second derivative of \(\rho\).

Form the symmetric matrix \(M\) from these entries using the right side of (1) for entry 33. Let \(G_{ij}=\int_H z_i z_j\). For every \(c\in\mathbb R^3\), \(c^t(M-\delta G)c\) bounds \(q_{t+\delta}(\sum c_i z_i,\sum c_i z_i)\) from above. The full Gram matrix dominates \(G\) because their difference is the Gram matrix on the unseen fluid. Thus negative definiteness forces at least three eigenvalues strictly below \(t+\delta\). The Gram integral and the current integral may be restricted to known subsets for a weaker bound.

This also works with lower modes. Extend any \(L\) known trials in \(H^1_0(H)\) by zero. Their own entries and their cross terms with the triple at \(t+\delta\) are integrals on \(H\), including the gradient cross terms with \(\chi\rho\). Pad \(M-\delta G\) with these rows and columns. If it is negative definite and \(N_\Omega^{<}(t+\delta)<L+3\), domain monotonicity excludes every filling. One may take all \(L=N_H^{<}(t-\delta)\) lower modes. A negative definite padded matrix contradicts an upper bracket of two. This argument counts modes below the upper endpoint.

## A bracket of exactly two for actual scattering data

Take the fixed planar column of the centered soft disk \(B_{32}\), \(k=1\), \(d=(1,0)\). Propose any material contained in \(\overline Q=\overline B_{2.5}\) and take

\[
       \Omega=(-4,4)\times(-3.3,3.3),\qquad \delta=0.05 .
\]

The rectangular reporting boundary is Lipschitz, which suffices for the variational proof. Its eigenvalues are \(\pi^2(m^2/8^2+n^2/6.6^2)\), \(m,n\ge1\). Precisely \((1,1),(2,1)\) lie below \(1.05\), and the others lie strictly above. Also \(H\subset B_{5.2}\setminus\overline B_{2.5}\). In that annulus, substituting \(g=\sqrt r\,v\) on radial lines and applying Dirichlet Poincaré gives

\[
       \lambda_1(H)\ge \pi^2/(5.2-2.5)^2-1/(4\cdot2.5^2)>0.95.
\]

The term from angular derivatives is nonnegative. Thus the bracket equals **two**, including multiplicities. The trial support itself already has first eigenvalue below one.

Use \(\chi=1\) through radius \(51/16\), zero from \(105/32\) outward, and \(1-10s^3+15s^4-6s^5\) across the transition with linearly rescaled \(0\le s\le1\). Then \(|\chi'|<22,\ |\Delta\chi|<1800\). The verified partial-wave bounds on that transition are \(|U|<10^{71}\) and \(|\partial_r U|<10^{73}\). Hence every entry in the first two form rows has absolute value below \(10^{148}\), using \(\|f_i\|_\infty<10^{75}\) and \(|\Omega|<54\). The upper bound for entry 33 is also below \(10^{148}\) even if its nonpositive current term is dropped. Thus \(c^t M c<3\cdot10^{148}\) for every unit \(c\).

The source estimates alone would force **two** modes in \([0.95,1.05]\). The measured angular orders 204 and 205 require source variation \(>2\cdot10^{89}\) in every real phase. In the earlier estimate use the same quintic for \(\psi\) transitioning from radius \(2.55\) to \(3.10\). Then \(\|(\Delta\psi+\psi)_+\|_2<450\) and \(450\|f_\alpha\|_2/\delta<10^{80}\) for every phase. These two modes alone are compatible with the bracket. [Two measured source moments](29-guard-example.md)

For the third trial use three known free balls of radius \(10^{-7}\). Their centers have common radius \(161/64\) and angles \(\pi/2+2\arctan(s)\) with \(s=-1/192,0,1/192\). On each **whole ball** the verifier encloses the normalized complex value \(U/(2\cdot10^{87})=X+iY\):

| \(s\) | \(X\) | \(Y\) |
| --- | --- | --- |
| \(-1/192\) | \((0.51,0.56)\) | \((-0.85,-0.80)\) |
| \(0\) | \((-1.02,-0.98)\) | \((-0.01,0.01)\) |
| \(1/192\) | \((0.51,0.56)\) | \((0.80,0.85)\) |

On those balls \((X,Y,\sqrt{X^2+Y^2})\) lies respectively within Euclidean distance \(0.13\) of \((1/2,-\sqrt3/2,1),(-1,0,1),(1/2,\sqrt3/2,1)\). The three reference rows form a matrix of least singular value \(\sqrt{3/2}\), by summing their outer products. For each unit \(c\) one reference row has scalar product of magnitude at least \(1/\sqrt2\). The corresponding whole ball therefore has \(|\sum c_i z_i|>10^{87}\), since \(\chi=1\) there. Its area gives \(c^tGc>10^{160}\). Thus the three-dimensional form is strictly negative at \(1.05\), contradicting the rectangular count. Two real fields and their shared modulus exclude **every** candidate in the trial disk, regardless of its component count and internal geometry.

The verifier reuses the system MPFR Bessel enclosures and infinite Hankel tail estimates from the earlier calculation. At the three centers the unit direction components are rational. Their angular recurrences use exact rationals, and complex multiplication of outward-rounded Bessel intervals encloses the first 420 absolute orders. The omitted value has modulus below \(10^{60}\). On \(r\ge2.5\) the radial and angular derivatives give a spatial Lipschitz bound \(10^{92}\), so each component interval expands by \(10^{85}\) over a whole sample ball. Run the linked Python verifier from the repository root. These continuation and source estimates presume exact far-field data and give no noise tolerance. A general pair can have different spectra or fail the measured matrix inequality. [Three-ball verifier](35-wall-source-check.py) · [Bessel-tail and MPFR verification](29-guard-check.py)

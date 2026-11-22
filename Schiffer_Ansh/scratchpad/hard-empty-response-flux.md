# Empty normal response, fluid eigenvalue counts and tangential pressure in a hard inclusion

Fix \(k>0\) and one traveling incident plane wave in dimension \(n\ge2\). Let \(B\) be a smooth bounded connected test domain containing the prospective compact hard solid \(K\) strictly inside. The measured total solution is known near \(\partial B\). Write \(S=B\setminus K\), \(f_i,g_i\) for the real quadratures of its pressure and outward normal derivative on \(\partial B\), \(i=1,2\). Assume \(k^2\) is off the empty Neumann spectrum of \(B\) and compute the real regular solutions \(p_i\) of \((\Delta+k^2)p_i=0\), \(\partial_\nu p_i=g_i\) on \(B\). Use \(Q_A(v,w)=\int_A(\nabla v\cdot\nabla w-k^2vw)\). Set \(M_{ij}=\int_{\partial B}g_i(f_j-p_j)\); symmetry follows by Green's formula in the physical fluid and the empty enclosure. These tests apply to a buried candidate regardless of its component count, clearance, shape or interior Neumann resonances. They can also use an arbitrary enclosure of a proposed rival. A real linear combination of the two rows is one observable quadrature of the same one-column datum.

## Experiment 1. A computable test entirely in the fluid

For actual compatible \(K\) let \(u_i\) be its physical phase in \(S\), \(z_i=u_i-p_i\). Direct Green identities give

\[
 Q_S(z_i,z_j)=M_{ij}-Q_K(p_i,p_j),\qquad
 Q_S(z_i,\psi)=Q_K(p_i,\psi),\qquad
 \int_S z_i=\int_K p_i
\]

for every real smooth test \(\psi\) on \(\bar B\). Indeed \(Q_S(u_i,\psi)=\int_{\partial B}g_i\psi\) for any \(H^1(S)\) test. For \(p_i\) the ambient identity gives the same value with \(Q_B\). For the first formula equivalently regard \((u_i,0)-p_i\) in \(H^1(S)\oplus H^1(K)\). This difference is \(Q\)-orthogonal to restrictions of all \(H^1(B)\) tests, hence its split energy is \(M_{ij}\). The scalar test one yields the final identity.

Consequently the complete trial matrix for \((z_1,z_2,\psi_1,\ldots,\psi_m)\) in the fluid has top block \(M-Q_K(p,p)\), off-diagonal block \(Q_K(p,\psi)\) and bottom block \(Q_B(\psi,\psi)-Q_K(\psi,\psi)\). All its entries are computable from \(B,K,k\), the empty probes and the measured exterior column, without computing a pressure field for the test obstacle. Its number of strictly negative eigenvalues cannot exceed the number \(N^N_<(S)\) of fluid Neumann eigenvalues strictly below \(k^2\), counted with multiplicity. A negative subspace of the matrix maps injectively to the trial space, even if the displayed vectors have dependencies on the entire coefficient space.

In particular let \(m_i=\int_K p_i\). With just the constant test one obtains

\[
  N^N_<(S)\ \ge\ 1+n_-\!\left(M-Q_K(p,p)
                         +k^2mm^{\mathsf T}/|S|\right).
\]

The parenthesized block is precisely \(Q_S\) of the mean-subtracted \(z_i\). If it has a negative direction, any candidate with \(\lambda_2^N(S)\ge k^2\) is excluded. The formula works for arbitrary candidate geometry, including rooms with arbitrarily small first nonconstant modes. The standard opposite comparison with the ambient empty modes also gives \(N^N_<(B)+n_-(M)\le N^N_<(S)+N^N_<(K)\), but that bound can lose force just by splitting material into many components. The new fluid test has no interior eigenvalue count.

**Outcome.** All the cross terms of this trial space are supplied by one column and integrals only over the trial solid. A negative direction forces a strict fluid eigenvalue at arbitrary wavenumber. Many narrow accessible rooms can meet this requirement, so negativity alone gives no geometry-free exclusion of all buried rivals.

## Experiment 2. The hidden divergence-free velocity and a missing pressure mass

Use one real quadrature \(u\), \(p\) and \(M=\int_{\partial B}g(f-p)\). Put

\[
 e=1_Su-p,\qquad F=1_S\nabla u-\nabla p.
\]

Here \(F\) has zero normal trace on \(\partial B\) and distributional divergence \(-k^2 e\) in \(B\). The hard boundary condition is exactly what removes internal surface measures from the divergence. The function \(e\) has mean zero. Let \(L=-\Delta_N\) on mean-zero functions of \(B\), and put \(\phi=k^2L^{-1}e\), \(Z=F-\nabla\phi\). The field \(Z\) is divergence-free, has zero normal trace and is \(L^2\)-orthogonal to gradients of \(H^1(B)\) functions. The energy from Experiment 1 yields the following exact identity at every allowed frequency:

\[
 \boxed{\quad
 \|Z\|_{L^2(B)}^2=M+k^2\langle e,(I-k^2L^{-1})e\rangle .
 \quad}
\]

To verify it, \(\|F\|^2-k^2\|e\|^2=Q_S(u-p)+Q_K(p)=M\). Orthogonal decomposition gives \(\|\nabla\phi\|^2=k^4\langle e,L^{-1}e\rangle\). The same identities polarize to the two-by-two measured matrices.

At \(k^2<\lambda_2^N(B)\) one obtains, with \(\gamma=1-k^2/\lambda_2^N(B)>0\),

\[
 \int_K|\nabla w|^2
    \ \ge\ \|Z\|^2
    \ \ge\ M+k^2\gamma\|e\|^2
    \ \ge\ M+k^2\gamma\int_K|p|^2
\]

for every \(H^1(K)\) continuation \(w\) of the actual wall pressure trace \(u|_{\partial K}\). Indeed gluing \(u,w\) gives an ambient \(H^1(B)\) field, so \(Z\) is the negative solenoidal projection of \(1_K\nabla w\). The harmonic Dirichlet fill minimizes the left side. For each material component let \(\ell_j=\sup_{x\ne y\in\partial K_j}|u(x)-u(y)|/|x-y|\). A real McShane extension on each component gives the explicitly interpretable consequence

\[
       \sum_j |K_j|\ell_j^2\ \ge\ M+k^2\gamma\int_K|p|^2 .
\]

The chord-distance Lipschitz seminorm matters on a wall with two very close opposing faces. No uniform comparison with just its surface-tangential derivative is asserted. At arbitrary \(k\), subtracting the finite sum over the known positive empty eigenvalues below \(k^2\) in the boxed formula gives

\[
 \|Z\|^2+
 k^2\sum_{0<\lambda_\ell^N(B)<k^2}
       (k^2/\lambda_\ell^N(B)-1)\,|\langle e,\varphi_\ell\rangle|^2
 \ \ge\ M .
\]

Thus a strictly positive measured direction demands either interior pressure-variation energy or coupling to an explicitly specified finite set of empty low modes. If \(M\) has a strictly positive eigenspace of dimension \(p\) and the number of these modes is \(m<p\), its physical two-dimensional data space has a subspace of dimension at least \(p-m\) having zero such couplings and strictly positive solenoidal and fill energies.

**Outcome.** Hard-wall continuation by zero gives an exact positive cost in the velocity field for a measured positive empty-response contrast. At a soft wall the pressure itself can be extended by zero in \(H^1\); its gradient is already an ambient gradient, so this hard-wall solenoidal cost is absent. [Soft scalar zero-extension index](one-column-probe-index.md)

## Experiment 3. Real traveling-wave checks

Fix any nonempty smooth hard solid \(K\Subset B\) with connected fluid \(S\). Remove a spatially constant incident phase by choosing the physical origin. In the fixed-shape low-frequency expansion \(\nabla\Im u/k\to\nabla X\), where \(X\) is the real uniform-flow potential about the solid, \(\partial_\nu X=0\) on \(\partial K\) and \(X-d\cdot x\) is bounded at infinity. Its boundary flux on \(\partial B\) is mean zero. The gradients of the empty normal probes for the imaginary phase satisfy \(\nabla p/k\to\nabla p_0\), with \(p_0\) the empty harmonic normal solution for that flux. For this statement additive constants can be removed first: the mean of \(p\) is \(|B|^{-1}\int_S \Im u\) by the exact divergence identity, so the bounded constant order in the physical phase never causes a \(k^{-2}\) pole. The convergence of the mean-zero part follows by the ordinary bounded empty Neumann inverse on its mean-zero space. In the usual fixed-shape expansion \(\Im u=O(k)\) up to a spatially constant \(o(1)\), so the \(e\)-term in the boxed formula is \(o(k^2)\). Consequently

\[
 k^{-2}M_{\Im,\Im}\longrightarrow
        \|1_S\nabla X-\nabla p_0\|_{L^2(B)}^2>0 .
\]

The limiting field is already divergence-free with zero normal trace. If it vanished, \(\nabla p_0=0\) on the open solid \(K^\circ\), so the harmonic \(p_0\) would be constant throughout \(B\). Then \(X\) would be constant on \(S\) and throughout the physical exterior, contrary to the incident gradient at infinity. In particular the measured positive sign occurs on every fixed nonempty smooth hard generator at sufficiently low frequency for the stated real phase. This does not impose fixed-shape estimates on a varying rival. For the complementary real phase, \(u\to1\), \(p\to |S|/|B|\) and both gradients are \(o(k)\) in the fixed-shape expansion. The contrast is \(M_{\Re,\Re}/k^2\to-|S|\,|K|/|B|<0\) by the identity \(\|F\|^2-k^2\|e\|^2=M\).

For a hard ball of radius \(a\) inside the concentric ball \(B_R\), a plane wave in direction \(d\) has \(X=(d\cdot x)(1+a^n/((n-1)|x|^n))\) up to a constant. With \(t=a/R\), the normalized outer normal trace is \((1-t^n)\,\hat x\cdot d\), and \(p_0=(1-t^n)d\cdot x\) up to a constant. Substitution in the measured boundary integral gives

\[
 k^{-2}M_{\Im,\Im}\ \longrightarrow\
 {|\mathbb S^{n-1}|\over n-1}a^n(1-t^n).
\]

The hidden harmonic fill of \(X\) has energy \(n|\mathbb S^{n-1}|a^n/(n-1)^2\). The coefficient of \(M\) in the solenoidal lower bound is sharp, since \(\|Z\|^2/M\to1\) for this actual plane-wave scattering experiment.

**Outcome.** The sign and its constant are tested by actual plane-wave data. Exact signs restrict every compatible obstacle even when its hidden trace blows up or its fluid has many small Neumann modes. Positive response forces a minimum amount of hidden pressure variation; by itself it does not bound that variation from above.

## Experiment 4. A sharper arbitrary-shape volume alternative and a finite-frequency check

Fix a true smooth hard generator \(D\Subset B\), normalize the incident pressure as above, and test an equal-data rival \(K\subset D\). Write \(V=|B|\), \(A=|D|\), \(a=|K|\), \(m=1-A/V\). For the real quadrature just used, \(p=m+o(1)\) uniformly in \(B\), \(\|\nabla p\|_\infty=o(k)\), and \(M=-k^2 A m+o(k^2)\). These are fixed-generator estimates and are uniform over the proposed \(K\). In the mean-zero block of Experiment 1 this gives

\[
 k^{-2}C_{\Re,\Re}(K)
     =-A m+m^2{Va\over V-a}+o(1)
     ={m V(a-A)\over V-a}+o(1).
\]

Uniformity follows from \(V-a\ge V-A>0\). Thus for every fixed positive volume deficit \(\delta\), all sufficiently low \(k\) impose on **every** compatible buried hard rival

\[
 |D|-|K|\ge\delta \quad\Longrightarrow\quad
                  \lambda_2^N(B\setminus K)<k^2 .
\]

The strict ordinary fluid mode is in the full enlarged measuring room, even though a shell Neumann eigenfunction need not extend as an \(H^1\) Neumann mode upon enlarging the outer wall. At a specified measured \(k\), the exact finite-\(k\) test is the directly computable \(C_{\Re,\Re}(K)<0\), with no asymptotic remainder. One can bound its right side over volume-only trial classes by replacing \(Q_K(p,p)\) and \(\int_Kp\) by the extrema of the known empty probe on \(D\).

A spherical Bessel partial-wave calculation checks the actual complex incident plane wave in three dimensions at \(a=1/2,\ R=1\). The columns are \(k,\ M_{\Re,\Re}/k^2,\ M_{\Im,\Im}/k^2\), the strengthened imaginary fill lower bound divided by \(k^2\), and its actual harmonic fill energy divided by \(k^2\). Twelve-significant-digit agreement in absolute energy was checked between angular truncations 14 and 24. This is a floating-point test; the static sign and inequality proofs above are analytic. [Reproducible partial-wave calculation](hard-empty-response-sphere-check.js)

| \(k\) | Real response | Imaginary response | Imaginary lower bound | Imaginary fill |
|---|---:|---:|---:|---:|
| 0.03 | −0.45803523 | 0.68715711 | 0.68717514 | 1.17809723 |
| 0.10 | −0.45688806 | 0.68648517 | 0.68668495 | 1.17809546 |
| 0.40 | −0.43859031 | 0.67494581 | 0.67798402 | 1.17763875 |
| 1.00 | −0.35284041 | 0.59274317 | 0.60621374 | 1.16010617 |
| 1.80 | −0.20294283 | 0.08113156 | 0.08360108 | 1.01007467 |

**Outcome.** The negative real response forces a low nonconstant fluid mode for a prescribed volume loss, while the positive imaginary response forces hidden pressure variation. The numerical plane-wave example exhibits both at the same frequencies. Neither consequence rules out a thin-neck rival possessing both small modes and large pressure gradients.

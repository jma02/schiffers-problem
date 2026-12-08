# A one-wave match costs screened capacity

Fix a traveling plane at wavenumber \(k>0\) in dimension \(n\ge2\). Suppose two distinct compact regular-closed sound-soft solids \(K,W\), each with connected exterior and the variational Dirichlet condition, have the same full complex far field. Let \(H\) be their union with every bounded component of its complement filled. For \(\kappa>0\), use the whole-space normalization
\[
 \|f\|_\kappa^2=\int_{\mathbb R^n}(|\nabla f|^2+\kappa^2|f|^2),
 \qquad {\rm Cap}_\kappa(A)=\inf_{f\ge1\ {\rm q.e.\ on}\ A}\|f\|_\kappa^2,
 \quad f\in H^1(\mathbb R^n).
\]
Write \(p_{A,\kappa}\) for the minimizing potential. For **each** member \(K\subsetneq H\) the following necessary conditions hold; interchange \(K,W\) when applicable.

* There is one point \(x\in H^\circ\setminus K\) such that, **simultaneously for every \(\kappa>0\)**,
  \[
        p_{H,\kappa}(x)-p_{K,\kappa}(x)>\frac{\kappa^2}{k^2+\kappa^2}.
  \]
* With \(\omega_n=|B_1|\) and \(j=j_{n/2-1,1}\), the capacity increment satisfies
  \[
   {\rm Cap}_\kappa(H)-{\rm Cap}_\kappa(K)>
       D_n(k,\kappa):=\frac{2\omega_n j^{\,n+2}}{n(n+2)}
                     \frac{\kappa^4}{k^n(k^2+\kappa^2)}.                  \tag{1}
  \]
  In the plane at \(\kappa=k\) this is \(\pi j_{0,1}^4/8=13.1339\ldots\). A direct first-eigenfunction estimate gives the simpler bound \(4\pi\) at this scale.

These are geometry tests for a proposed pair at any size. For a nested comparison the upper solid itself is \(H\). For a crossing comparison the capacities of the original pair can be equal; the two directed increments to \(H\) are the quantities in (1).

## Capacity and the comparison inside one chamber

Truncation gives \(0\le p_{A,\kappa}\le1\), equal to one quasi-everywhere on \(A\). It solves \((-\Delta+\kappa^2)p=0\) on the complement. Write \(p_A\) when \(\kappa\) is fixed. The first variation vanishes against any \(H^1\) function zero quasi-everywhere on \(A\). The distribution \(\mu_A=(-\Delta+\kappa^2)p_A\) is a positive measure supported on \(A\), by the one-sided first variation on nonnegative tests. Testing against a cutoff equal to one near \(A\) and using the first variation against the cutoff minus \(p_A\) gives \(\mu_A(A)={\rm Cap}_\kappa(A)\). The whole-space massive Green kernel has integral \(\kappa^{-2}\), so \(p_A=G_\kappa*\mu_A\) and \({\rm Cap}_\kappa(A)=\kappa^2\int p_A\). For \(A\subset B\), \(p_A\le p_B\) by weak comparison; orthogonality also gives
\[
 {\rm Cap}_\kappa(B)-{\rm Cap}_\kappa(A)=\|p_B-p_A\|_\kappa^2
                                      =\kappa^2\int(p_B-p_A).
\]

The filled union \(H\) is a variational match. For \(K\subsetneq H\), choose a ball in \(H^\circ\setminus K\) and a nonzero point of the smaller solid's total field there. Its bounded nonzero chamber \(Q\) lies in \(H^\circ\setminus K\). The two real quadratures restricted to \(Q\) are independent Dirichlet eigenfunctions at \(k^2\), and its positive ground state has \(\lambda_1(Q)<k^2\). The component projection and zero-extension argument applies even when the original solids or \(Q\) have irregular boundaries. [Filled union and rough chamber comparison](../one-chamber-nested-reduction.md) · [Dirichlet chamber trials](312-rough-recovery.md)

For bounded open \(O\), put \(R_{\kappa,O}=(-\Delta^D_O+\kappa^2)^{-1}\), and write \(T_\kappa(O)=\int_O R_{\kappa,O}1\), with \(T_0\) the usual torsional rigidity. Throughout \(Q\),
\[
             1-p_K\ \ge\ \kappa^2R_{\kappa,Q}1 .
\]
Both sides have load \(\kappa^2\) there. Their comparison uses the positive part of the right side minus the left as a test in \(H^1_0(Q)\): it vanishes quasi-everywhere outside \(Q\) after zero extension of the resolvent, since \(1-p_K\ge0\). Both representatives are smooth in \(Q\). This proves the capacity lower bound \(\kappa^4T_\kappa(Q)\) before estimating the chamber.

Choose a smooth connected \(Q'\Subset Q\) with \(\lambda_1(Q')<k^2\), possible by inner exhaustion or a compactly supported strict Rayleigh trial. Normalize its ground state \(\phi\) to have maximum one at \(x\in Q'\). By positivity of the resolvent and domain comparison,
\[
 1-p_K(x)\ \ge\ \kappa^2(R_{\kappa,Q'}\phi)(x)
       =\frac{\kappa^2}{\lambda_1(Q')+\kappa^2}.
\]
This proves the simultaneous pointwise claim. All choices of \(Q',\phi,x\) precede the choice of \(\kappa\). Passing to the inner subdomain avoids requiring that the ground state on a rough \(Q\) attain its supremum.

## Two sign regions and the size of the increment

Choose a nonzero real quadrature in \(Q\). It changes sign by orthogonality to the positive ground state. On a connected positive sign region \(O_+\) and a connected negative sign region \(O_-\), its absolute value is a positive Dirichlet eigenfunction at \(k^2\). The \(H^1_0\) restriction follows from positive-part truncation and component projection of the zero-extended field. Positivity identifies the first eigenvalue on each region as \(k^2\). Testing the variational characterization of screened torsion with the sum of their zero-extended resolvents gives \(T_\kappa(Q)\ge T_\kappa(O_+)+T_\kappa(O_-)\).

For either \(O\), expand the constant load in the Dirichlet eigenbasis. Termwise comparison gives
\[
       T_\kappa(O)>\frac{k^2}{k^2+\kappa^2}T_0(O).
\]
Indeed \(1/(\lambda+\kappa^2)\ge [k^2/(k^2+\kappa^2)]/\lambda\) for \(\lambda\ge k^2\). Some coefficient at a higher eigenvalue must be nonzero, since the constant one does not belong to \(H^1_0(O)\) on a bounded nonempty open set. Kohler–Jobin gives \(T_0(O)\ge T_0(B_{j/k})=\omega_n(j/k)^{n+2}/[n(n+2)]\) at this fixed first eigenvalue, valid for arbitrary finite-measure open sets. Adding the two contributions proves (1). [Brasco's finite-measure form of Kohler–Jobin](https://www.numdam.org/articles/10.1051/cocv/2013065/) · [Unscreened chamber torsion](225-chamber-torsion.md)

In the plane the normalized positive eigenfunction on either sign region has \((\int\phi)^2\ge4\pi/k^2\) by Payne–Rayner. The estimate passes from smooth connected inner exhaustions by convergence of the normalized positive eigenfunctions in \(L^2\) and hence \(L^1\), since \(O\) is bounded. The first spectral term alone gives \(T_\kappa(O)\ge4\pi/[k^2(k^2+\kappa^2)]\). This recovers \(8\pi\kappa^4/[k^2(k^2+\kappa^2)]\) for the pair and \(4\pi\) when \(\kappa=k\). [Payne and Rayner, fixed membrane inequality](https://doi.org/10.1007/BF01593198)

## The original union and its trapped pockets

Put \(U=K\cup W\), and let \(P_i\) be the bounded components of \(\mathbb R^n\setminus U\). The potentials \(p_H,p_U\) agree on the unbounded complementary component: they have identical quasi-everywhere unit data on its frontier in \(U\). More explicitly, their difference projected onto that component is a valid zero-trace test there, and the homogeneous screened equation makes it zero. On \(P_i\), the projection of \(1-p_U\) is in \(H^1_0(P_i)\) and solves the constant-load problem. Use a compact cutoff equal to one on the filled hull before component projection. Thus the exact fill increment is
\[
        {\rm Cap}_\kappa(H)-{\rm Cap}_\kappa(U)
                     =\kappa^4\sum_i T_\kappa(P_i)=:B_\kappa .
\]
The sum is justified by positivity, also for infinitely many components. The trial \(\max(p_K,p_W)\) equals one quasi-everywhere on \(U\); its excess over \(p_K\) vanishes quasi-everywhere on \(K\). Orthogonality therefore gives
\[
 {\rm Cap}_\kappa(U)-{\rm Cap}_\kappa(K)
       \le\|(p_W-p_K)_+\|_\kappa^2,\qquad
        B_\kappa+\|(p_W-p_K)_+\|_\kappa^2>D_n(k,\kappa)
                 \quad(K\subsetneq H).                                  \tag{2}
\]
If both lower solids are proper, the two orientations of (2) give
\(\|p_W-p_K\|_\kappa^2+2B_\kappa>2D_n(k,\kappa)\), since the energies of the positive and negative parts add. When there are no trapped pockets, their correction vanishes exactly. In the nested case the directed norm is exactly the capacity increment.

Finally each strict step of the existing nested chain satisfies (1) for the same \(\kappa\). If the admissible first-wave list has length \(L\ge2\), an inclusion-minimal member and the full list's filled union consequently differ in screened capacity by more than \(D_n(k,\kappa)\lceil\log_2L\rceil\). For \(L_c\ge2\) connected candidates the corresponding chain costs more than \(D_n(k,\kappa)(L_c-1)\). These assertions use the chain theorem in its specified smoothness class; the two-solid estimates above require only the variational hypotheses. [Nested list chain](329-list-chain.md)

In particular, for the full regular-closed class an ambiguous one-wave pattern necessarily has two compatible screened potentials a distance greater than \(1/2\) apart in supremum norm at \(\kappa=k\). They are a proper lower solid and its matching filled union. A pair of crossing originals can be much closer to each other. The [pocket spectrum estimate](335-pocket-window.md) gives a separate test in that case, locating two actual joint-fluid levels strictly above \(k^2\).

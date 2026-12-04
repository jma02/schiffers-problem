# Two nonconvex analytic walls with a genuine common illumination and a two-dimensional shell eigenspace

Fix any planar wavenumber and any incident direction. There are strictly nested, real-analytic, star-shaped Jordan solids, each with trivial Euclidean symmetry and arbitrarily many disjoint concave arcs, with the following three properties simultaneously.

1. The shell has a Dirichlet eigenvalue at the prescribed squared wavenumber of **exact real multiplicity two**.
2. A smooth nonzero Herglotz illumination gives the two obstacles identical, nonzero scattered far fields.
3. Every single traveling plane distinguishes the two obstacles. On every open arc of the outer wall three pressure readings can certify the missing dimension for the prescribed plane. The readings can depend on the direction, and a finite collection of triples suffices for all directions for a given pair.

The outer electrical diameter can be arbitrarily large. The underlying separation criterion applies to any strictly nested smooth shapes, independently of symmetry and without requiring a nonzero gap between their two conormal phase windings. It uses a known mode of the proposed shell. The circular two-mode atom/diffuse examples and imaginary-ray necessity are already in [John's two-wall paper](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/unconditional-round/39-two-walls.md). The construction here keeps one diffuse mode at a symmetry-broken double resonance while allowing both boundary curvatures to change sign.

## 1. A real shell mode can consume a dimension unavailable to an atom

Let \(K\Subset D\) be two smooth solids with connected shell \(D^\circ\setminus K\) and connected individual exteriors. Write \(V\) for the real Dirichlet eigenspace of the shell at \(k^2\). Let \(E\subset V\) consist of modes admitting a single-valued real Helmholtz extension throughout the exterior of \(K\), agreeing on the shell. The continuation is unique. In \(E\) define \(E_0\) by the condition

\[
  \lim_{R\to\infty}|B_R|^{-1}\int_{B_R\setminus D}|w|^2=0.
\]

This is a real subspace. Each matched direction contributes the two real quadratures in \(E\). Outside \(D\) these are \(\cos(kd\cdot x),\sin(kd\cdot x)\) plus \(O(|x|^{-1/2})\). Their classes modulo \(E_0\) are linearly independent. For distinct unoriented axes, *all* the two-dimensional contributions are independent modulo \(E_0\), by the ball averages of finitely many distinct exponentials. Thus twice the number of matched unoriented axes is at most \(\dim E-\dim E_0\). In particular, if \(\dim V=2\), one nonzero mode failing single-valued exterior continuation, or one exterior-continuable mode with vanishing mean square at infinity, excludes **every traveling plane**.

There is a finite exact pressure test. If \(w_1,\ldots,w_s\) are independent members of \(E_0\), their conormals and the two conormal quadratures of the *actual* outer plane-wave total \(U_D\) are independent on every open outer arc. A real linear relation gives zero Cauchy data there, hence zero in the exterior by unique continuation. Averaging there first kills the two plane coefficients. The conormal relation for the other modes gives identically zero also in the shell. Evaluation vectors on the arc consequently span \(\mathbb R^{s+2}\), and \(s+2\) points in any prescribed dense set there give a nonzero determinant. At a match all these columns must lie in the trace of \(V\). For the default doublet and one witness this is a three-point test; compactness of directions and continuity of the outer conormal give a finite collection of triples. These witness computations involve the proposed pair. They do not require measuring a second incident wave, and they do not provide a single triple preassigned for every possible inner wall. The mean-square argument dispenses with bounds on the analytic continuation in complex directions.

## 2. Set up an accidental triple with one radial mode pinned

Scale to \(k=1\). Let \(W_a(r)\) solve the order-zero Bessel equation with \(W_a(a)=0\), \(W'_a(a)=1\), and let \(b(a)\) be its **second** subsequent zero. The two selected circles therefore enclose one intermediate radial zero. Zeros are simple and \(b\) is locally real analytic. Put \(L=b-a\). After the change \(v=\sqrt r\,W\), the radial operator of angular order \(m\) on \(0<t<L\), \(r=a+t\), is

\[
 H_m=-\partial_t^2+(m^2-1/4)/(a+t)^2.
\]

The second Dirichlet eigenvalue of \(H_0\) is fixed at 1. At fixed length the derivative of its potential with respect to \(a\) is strictly positive, and its endpoint derivative with respect to length is strictly negative (the squared nonzero endpoint conormal with a minus sign for an \(L^2\)-normalized mode). Thus \(L'(a)>0\). In contrast, at each fixed \(m\ge1\) both the potential variation and interval length variation strictly decrease the first eigenvalue of \(H_m\).

As \(a\downarrow0\), \(b(a)\to j_{0,2}\). For instance the radial second eigenvalue on \((a,b)\) tends to the disk radial second level \(j_{0,2}^2/b^2\) for fixed \(b\), by the logarithmic cutoff at a point and the Dirichlet min–max principle; sandwich the root using two fixed radii either side of \(j_{0,2}\). As \(a\to\infty\), the uniform potential bound and the fixed second eigenvalue give \(L\to2\pi\); the order-\(m\) first eigenvalue tends to \(1/4\). Choose any integer \(m>j_{0,2}\). Near zero the angular Rayleigh quotient is at least \(m^2/b(a)^2>1\). There is therefore a transverse crossing \(a_0\) with first \(H_m\) level 1 and derivative \(\lambda'<0\). Write \(b_0=b(a_0)\). At the crossing only the radial mode and the first order-\(m\) cosine and sine modes occur, because first levels increase strictly with angular order and every nonradial second level is strictly above the radial second one. Also \(b_0>m\).

For a numerical anchor, the [180-bit Arb verifier](diffuse_mode_crossing_check.py) encloses the order-six crossing at \(a_0=3.693095696688\pm6.5\cdot10^{-13}\), \(b_0=9.956008408492\pm8.85\cdot10^{-13}\). It brackets the second radial zero at each rational trial inner radius and evaluates the signed order-six initial-value solution at that bracket. The isolation of the radial second zero uses the elementary comparison of its Liouville potential with 0 and \(-1/(4a^2)\). The order-six second level exceeds 1 throughout these trials. The nonconvex perturbations in the following sections are proved by inequalities and continuity.

## 3. Split the angular doublet and retain the diffuse mode exactly

Choose an order-\(2m\) real Bessel combination \(Z(r)\) with \(Z(a_0)=0\), \(Z(b_0)=1\). It exists because the first order-\(2m\) Dirichlet eigenvalue exceeds 1. Fix consecutive integers \(l,l+1>2m\) and choose real Bessel combinations \(B_l,B_{l+1}\) of their respective orders, nonzero at both endpoints. Require a nonzero coefficient of the irregular Bessel function \(Y_l\) in \(B_l\); only finitely many real linear conditions are excluded. Set

\[
 F(r,\theta)=Z(r)\cos 2m\theta+B_l(r)\cos l\theta+
 B_{l+1}(r)\cos((l+1)\theta+\delta),\qquad \delta/\pi\notin\mathbb Q.
\]

Use \(W_a+eF\) with \(a=a_0+et\) and small \(e>0\). Its two selected nodal circles persist as analytic embedded radial graphs, uniformly for bounded \(t\), by the nonzero radial conormals. The resulting shell has eigenvalue 1 permanently, via the restriction of that real field. In the isolated three-dimensional spectral cluster use its normalized restriction as first vector and a smooth orthonormal basis on the real rank-two orthogonal complement. Existence follows by pulling back to the fixed annulus, taking the Riesz projection around 1 and projecting and orthonormalizing the base angular modes. The Laplacian has no matrix couplings to the chosen first vector, an exact eigenfunction. The complementary matrix is

\[
 I+e\left[t\lambda'I+\operatorname{diag}(c,-c)\right]+O(e^2),
 \qquad c\ne0,
\]

uniformly for \(t\) in a compact interval, up to interchanging basis labels. Indeed varying \(a\) moves both concentric boundaries, giving the common slope just computed. The \(F\)-driven radial displacements on either circle are \(-F/W'_{a_0}\). In the Hadamard matrix on the two angular modes their boundary derivative products have only harmonics 0 and \(2m\). The order-\(2m\) cosine is absent on the inner wall, and has nonzero coefficient on the outer. Integrating against \(\cos^2m\theta,\cos m\theta\sin m\theta,\sin^2m\theta\) gives opposite nonzero diagonals and zero off-diagonal. Changes of orthonormal basis do not affect this first variation at a scalar matrix. Choose two fixed \(t\)-values straddling one of the simple zeros of \(t\lambda'\pm c\) while staying clear of the other. At these endpoints one complementary eigenvalue changes side of 1 with a margin \(c_1 e\); the other stays on one side of 1 by \(c_1e\) on the entire interval, for some \(c_1>0\).

## 4. Make both walls nonconvex without losing the crossing

Let the integer \(N\to\infty\), put \(e=N^{-3/2}\), and add to the same field

\[
 C N^{-2} Z_N(r)\cos N\theta,\qquad Z_N(a_0)=Z_N(b_0)=1.
\]

Here \(Z_N\) is an order-\(N\) real Bessel combination and \(C>0\) is a fixed large constant. Uniformly in \(O(e)\)-neighborhoods of the two radii it satisfies \(Z_N=1+O(Ne),\ Z_N'=O(N),\ Z_N''=O(N^2)\). To see this start with the pair \(J_N(r)/J_N(b_0), Y_N(r)/Y_N(a_0)\). Its two-endpoint value matrix tends to a permutation matrix by the fixed-positive-argument large-order Bessel estimates. The same estimates uniformly in either layer, or the differentiated recurrences, bound derivatives of the normalized combinations there by the indicated powers. The constants may depend on the originally fixed radii. [Large-order Bessel estimates](https://dlmf.nist.gov/10.19)

The selected two zeros remain simple radial graphs with \(O(N^{-2})\) uniform displacement from their low-frequency graphs, since the added radial derivative is \(O(1/N)\). The shell lies between inward and outward \(O(N^{-2})\) parallel radial offsets of the low-mode shell. These bounding domains are smooth uniformly in \(N,t\) since the low perturbation uses only fixed orders. An \(I+O(N^{-2})\) bi-Lipschitz radial change in the form and mass estimates compares each of their bounded ordered Dirichlet eigenvalues to its low-mode value up to \(O(N^{-2})\). Domain monotonicity sandwiches the corrugated shell between these estimates **without** requiring uniformly small curvature. They preserve at the two endpoints the strict lower-count change established in §3, and the third, separated member cannot reach 1 anywhere in the interval. The manufactured mode remains exactly at 1 for all \(t\). Continuous dependence of the ordered eigenvalues at this fixed \(N\) therefore forces a \(t_N\) of exact multiplicity two. More explicitly, if 1 had constant multiplicity one on the whole interval, the number of eigenvalues below it would be locally constant and hence equal at the two endpoints. At the endpoints the ordered eigenvalue comparison leaves exactly one possible level at 1 and pins it by the manufactured solution. The other spectral clusters stay separated throughout.

For either radial graph \(r=\rho(\theta)\), implicit differentiation gives, uniformly in \(\theta,t\),

\[
 \rho'=O(N^{-1}),\qquad
 \rho''=\frac{C}{W'_{a_0}(r_*)}\cos N\theta+o(1),\qquad r_*=a_0\ \text{or}\ b_0.
\]

Indeed the radial derivative is \(W'_{a_0}(r_*)+o(1)\), the mixed and twice radial derivatives of the full field stay bounded, and its fixed-radius twice angular derivative is \(-C(1+o(1))\cos N\theta+o(1)\). The signed curvature numerator is \(\rho^2+2(\rho')^2-\rho\rho''\). Choosing \(C>2\max_{r_*=a_0,b_0} r_*|W'_{a_0}(r_*)|\) makes it alternate in sign at successive cosine extrema on each individual wall. Thus each has at least \(N\) separated concave arcs.

Both solids have trivial symmetry. Write their centered complex area moments as \(M_j=\int_{S}(z-\mathrm{centroid}(S))^j\,dA\). At each of the two walls, the first-order radial displacements have a cosine of order \(l\) and a phase-shifted cosine of order \(l+1\), with nonzero real amplitudes. No first harmonics occur. By radial integration \(M_j=\int e^{ij\theta}\rho^{j+2}\,d\theta/(j+2)\) before centering, and the uniform \(O(N^{-2})=o(e)\) wall displacement perturbs each fixed moment by \(o(e)\). Centering changes the first-order moments at these orders by \(o(e)\). Thus \(M_l/e\) and \(M_{l+1}/e\) tend to nonzero constants of phases \(0\) and \(-\delta\) modulo \(\pi\), respectively. Every symmetry fixes the centroid. The two nonzero moments exclude any nontrivial rotation by coprimality. A sequence of reflections would give a limiting axis of angle \(\alpha\) with both \(l\alpha\equiv0\) and \((l+1)\alpha\equiv-\delta\pmod\pi\), impossible. Both exclusions are uniform in the selected parameter \(t_N\).

Finally the manufactured real field is a finite sum of cylindrical Bessel waves, smooth on \(r>0\), with \(O(r^{-1/2})\) values at infinity. Each real term \(AJ_j+BY_j=(A+iB)J_j-iB H^{(1)}_j\) is a regular smooth-density Herglotz incident part plus an outgoing part. All singularities are at the origin inside the inner solid, and an order-\(l\) irregular coefficient is nonzero. Both walls therefore really scatter the same smooth Herglotz illumination with the same nonzero scattered field. Section 1 excludes all pure traveling planes. Scaling transfers the example to any prescribed positive \(k\).

Fix a constructed pair and a nonempty open receiver arc. The infimum over all incident directions of the angular \(L^2\) distance between the two outgoing far fields on that arc is positive. Indeed angular analyticity makes every such norm nonzero, and the norm depends continuously on direction on the compact circle. Direct-problem continuity gives a neighborhood of this **pair** in the two independent \(C^2\) shape variables and a positive interval about the selected \(k\) on which half that lower bound works for all directions. This assertion allows both nonconvex walls to change independently. The exact common diffuse illumination and the doublet were constructed at the reference pair only.

**What worked.** One decaying real continuation removes an entire direction from the shell trace space, and a tuned three-mode crossing lets it survive in an exact doublet on nonconvex walls. The high-order corrugation can be much larger in curvature than the smooth perturbation pinning the cluster because only its uniform height enters the eigenvalue sandwich.

**Where it stops.** For an arbitrary hidden inner wall the existence of such a diffuse or obstructed mode is additional information; multiplicity two alone does not produce it. The construction gives exact pairwise separation and a three-point conormal certificate, not a result against every unknown inner rival for each individual constructed outer wall.

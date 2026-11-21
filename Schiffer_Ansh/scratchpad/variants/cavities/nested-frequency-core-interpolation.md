# Smaller rivals as the frequency varies

Fix a bounded sound-soft solid \(D\) with compact analytic boundary, connected exterior, and one fixed traveling plane wave direction \(d\). Write \(u(k,x)\) for its total field. A strict inner rival means a regular compact solid \(K\Subset D\) with connected exterior and the same complete far-field column at that frequency. The compact inclusion is important when there are several true components.

## Experiment 1. A single free collar on every compact positive frequency band

**Theorem.** For every \(I\Subset(0,\infty)\), there is \(\epsilon(D,d,I)>0\) such that every strict inner rival at every \(k\in I\) satisfies \({\rm dist}(K,\partial D)\ge\epsilon\). There is no uniform regularity, topology or component-count assumption on the rivals beyond admissibility.

For a fixed \(k\), use the [critical-value clearance argument](../../soft-analytic-clearance-rough-front-audit.md). If the theorem fails there are therefore distinct \(k_j\to k_*>0\), nearest points \(p_j\in\partial K_j\), and \(p_j\to p_*\in\partial D\). On a common chart around \((k_*,p_*)\), \(u\) is jointly real analytic across the true analytic Dirichlet wall, by analytic boundary regularity with parameter (equivalently the uniform analytic Cauchy series on a smaller chart). The local Dirichlet factorization \(u=t v\) uses signed analytic wall distance \(t\), positive in the exterior. At each \(p_j\) the interior-facing analytic continuation from the outer wall agrees with the actual rival field on a one-sided neighborhood. The nearest-point normal open segment is free, and then the adjacent exterior half-chart is connected. Thus both real phases of \(v(k_j,\cdot)\) vanish on a real hypersurface patch near \(p_j\).

The [joint resultant argument](../../fixed-obstacle-discrete-wall-frequencies.md) provides a nonconstant joint analytic common divisor through \((k_*,p_*)\), having a real representative. Here are details for the residual phases. Prepare both in one spatial variable in which their restrictions to the central frequency are regular. They are nonzero spatial germs by physical independence. The resultant is identically zero in the transverse variables at each \(k_j\), by the finite projection and real hypersurface dimension. Thus it vanishes identically in the joint variables. Their monic gcd over the fraction field descends to the real analytic power series ring in the transverse and parameter variables by integrality. All roots of those prepared factors over the center are zero, so the monic gcd has a positive spatial vanishing order at the center. Write it \(g\).

The initial spatial term of the true first quadrature at \((k_*,p_*)\) is a harmonic homogeneous \(H=L P Q\), where \(L\) is exterior signed linear normal distance and \(P\) is the nonconstant leading homogeneous part of \(g(k_*,\cdot)\). It must take both signs in the open exterior hemisphere \(L>0\). If \(P\) has one sign there and even degree, the integral of \(H L Q=L^2 P Q^2\) over the sphere has that strict sign. For odd degree use \(H Q=L P Q^2\). Both contradict harmonic orthogonality to polynomials of lower degree. The same signs therefore occur at two fixed actual exterior points of the chart for \(g(k,\cdot)\) for all \(k\) near \(k_*\). The zero set of this separating real analytic function has a hypersurface patch in the connected exterior half-chart. This would put every \(k\) near \(k_*\) in the [locally finite exterior-sheet exception](../../fixed-obstacle-discrete-wall-frequencies.md), a contradiction.

There is a stronger field conclusion. On some fixed bilateral collar and at all but finitely many \(k\in I\), the residual \(v=u/t\) has **no** common spatial real zero hypersurface, even one never reached by any admissible rival. At every point of \(I\times\partial D\) the preceding hemisphere argument rules out a joint common divisor germ. Its local Weierstrass resultant \(R(k,y)\) is therefore nonzero, with \(y\) the transverse spatial variables. One Taylor coefficient in \(y\) is a nonidentically zero analytic function of \(k\). A spatial sheet anywhere in a suitably smaller preparation chart forces that coefficient to vanish, and its real zeros are finite on each smaller closed interval. A finite cover of the compact true wall and band supplies the claim. At the exceptional frequencies one still has the fixed-frequency clearance for actual rivals.

For varying directions the same compact clearance holds on any compact set of parameter pairs **disjoint from** the closed exterior-sheet exception. The monic resultant need only be specialized at the limiting pair. The spatial resultant there is identically zero by continuity, giving a real monic common divisor in the limiting slice. The hemisphere argument forces an exterior sheet already at that limiting pair. The argument with a single varying frequency also works along any analytic parameter arc on which exterior-sheet pairs have no interval of accumulation.

**What worked.** Factoring out the true wall before taking a limit prevents its ever-present zeros from being mistaken for a rival sheet. A tangency to the true wall is incompatible with the harmonic initial polynomial and exterior-sheet discreteness. The common eroded core may still have many possible material subsets.

## Experiment 2. A decreasing sequence has an actual limiting scatterer

Suppose \(K_1\supseteq K_2\supseteq\cdots\) are strict inner rivals at frequencies \(k_j\to k_*>0\). Then \(K_*=\bigcap_j K_j\) produces exactly \(D\)'s complex column at \(k_*\) as a variational Dirichlet compact scatterer. Its exterior is connected, it has positive relative Sobolev capacity, and it lies in the strict common core of Experiment 1. Regularity of its boundary is not implied.

Indeed \(E_*=\mathbb R^n\setminus K_*=\bigcup E_j\) is connected. In a large enclosing ball \(B\), use the closed subspaces \(V_j\subset H^1(B)\) of functions vanishing quasi-everywhere on \(K_j\), placing an exact outgoing Dirichlet-to-Neumann map on \(\partial B\). The spaces increase and exhaust densely \(V_*\), by the quasi-everywhere characterization of the closure of smooth functions supported off \(K_*\) locally in \(B\), splitting off a fixed unrestricted outer annulus. Each compact test disjoint from \(K_*\) eventually misses \(K_j\). The total fields, extended by zero on each solid, solve the variational equation in these spaces with the same incident boundary forcing in the limit. The outgoing spherical map is continuous in positive \(k\) in operator norm and has a uniform Gårding bound on compact \(k\)-intervals. If the total fields had unbounded \(H^1(B)\) norm, their normalized subsequence would have weak \(H^1\), strong \(L^2\) limits and the limit would solve the homogeneous variational exterior equation in \(V_*\). The outgoing flux, Rellich's lemma and connectedness of \(E_*\) force it to vanish, hence it vanishes as an element of \(H^1(B)\). The Gårding bound now contradicts normalization (the compact boundary remainder is controlled by compact trace). Without normalization the same limit argument and exterior testing identify the scatterer and the limiting column.

The true plane-wave column is nonzero. If it vanished, Rellich would give the nonvanishing incident exponential on the true soft wall. A polar \(K_*\) scatters no field by the variational formulation. A related compactness consequence drops the chain assumption. All matching \(K\) at all \(k\in I\) have relative capacity bounded uniformly below. Otherwise cutoffs of vanishing \(H^1\) norm equal to one near successive \(K_j\) approximate every smooth unrestricted test by tests vanishing on them. The same compactness proof gives zero scattering in the limit.

**What worked.** A monotone sequence produces a fixed material envelope at its accumulation frequency and forces it to have positive capacity. **Limit.** It does not produce a fixed inner solid reproducing the data at any second frequency. A positive-capacity compact limit may have empty interior.

## Experiment 3. A fixed Herglotz density gives a strictly moving inner wall

For a two-dimensional disk of radius \(a\) illuminated by the Herglotz density \(e^{im\vartheta}\) with fixed \(m\ge1\), the total exterior field is a nonzero complex multiple of

\[
 e^{im\theta}\{Y_m(ka)J_m(kr)-J_m(ka)Y_m(kr)\}.
\]

Let \(\lambda(b)\) be the lowest radial Dirichlet eigenvalue of angular order \(m\) on \(b<r<a\). It is strictly increasing from \(j_{m,1}^2/a^2\) to infinity as \(b\) increases from zero to \(a\). These limits follow from domain monotonicity, cutoff of the regular disk mode at zero, and the radial interval Poincaré inequality as \(b\uparrow a\). Strict positivity of its derivative follows from the endpoint Hadamard formula, since a nonzero radial Dirichlet eigenfunction has nonzero endpoint derivative. Hence for every \(k>j_{m,1}/a\) there is a unique first-radial-index strict rival radius \(b(k)=\lambda^{-1}(k^2)\). The radius varies strictly and analytically. Its wall passes every finite collection of frequency-jet compatibility tests. On compact subintervals the two walls are uniformly separated and enclose a common positive-radius core. No single concentric rival serves any interval. The limiting core as \(k\downarrow j_{m,1}/a\) is a point, where the Herglotz column vanishes. Both real physical phases are independent for this complex incident density.

**What worked.** The fixed incoming law, joint meromorphy at positive frequencies and a uniform annular collar coexist with a moving nested rival. This comparison uses a standing angular superposition of traveling inputs. The plane-wave nonvanishing-column condition rules out its polar endpoint.

## Experiment 4. A nonzero limiting column on a positive-capacity screen

In dimension three take a true fixed oblate spheroid with focal scale \(f\) and outer coordinate \(\xi=A>0\). The level \(\xi=b>0\) bounds a strictly inner confocal solid when \(b<A\). The decreasing limit of these solids as \(b\downarrow0\) is the closed equatorial focal disk of radius \(f\), of positive relative capacity by the Sobolev hyperplane trace estimate. Put \(q=(kf)^2\). Use the analytic normalized angular ground state \(\Phi_q\) of \(-\Delta_{S^2}-q\eta^2\) in the fixed azimuthal subspace \(m\ge1\) (\(\eta=\omega_3\)). Its eigenvalue \(\lambda(q)\) is simple in this subspace; its meridian factor is positive and even, and \(\lambda'(q)=-\int\eta^2|\Phi_q|^2<0\). Use the Herglotz wave with this density. The coordinate and radial separation conventions are those of the [spheroid proof](../../soft-spheroid-all-k.md) and [NIST DLMF](https://dlmf.nist.gov/30.14).

Indeed the plane-wave kernel \(\exp(ik X(\xi,\omega)\cdot\nu)\), with \(X=f(\sqrt{1+\xi^2}\,\omega_\perp,\xi\omega_3)\), intertwines the angular operators in \(\omega,\nu\). Applying \(-\Delta_\omega+\Delta_\nu\) to the kernel gives \(q(\omega_3^2-\nu_3^2)\) times the kernel. Equivariance in the azimuth and simplicity give the entire incident field \(R_{\rm reg}(q,\xi)\Phi_q(\omega)\). Even equatorial parity gives \(R_{\rm reg}'(q,0)=0\), while Herglotz injectivity and radial initial uniqueness give \(R_{\rm reg}(q,0)\ne0\). The outgoing scattered field for the true spheroid is also in this separated mode by the scalar radial ODE and exterior uniqueness.

Write \(P=1+\xi^2\), and let \(\mu(q,b)\) be the lowest ordinary Dirichlet eigenvalue on \([b,A]\) of

\[
 -(P R')'+\big(\lambda(q)-m^2/P-q\xi^2\big)R.
\]

It is strictly positive at \(q=0\) since \(\lambda(0)=m(m+1)\). It decreases strictly to \(-\infty\) as \(q\to\infty\), by a compactly supported test away from zero and \(\lambda(q)\le\lambda(0)\). Its \(q\)-derivative is strictly negative by the eigenvalue derivative formula. The endpoint derivative in \(b\) is \(P(b)|R'(b)|^2/\int_b^A|R|^2>0\). Both formulas also apply at \(b=0\), an ordinary nonsingular radial endpoint. Thus \(\mu(q(b),b)=0\) gives a strictly increasing analytic frequency \(k(b)=\sqrt{q(b)}/f\), starting at \(k(0)>0\).

At each such frequency all radial solutions vanishing at \(A\) are proportional to the shell eigenfunction and hence vanish at \(b\). The total radial wave is nonzero since its regular incident wave has nonzero incoming radiation. Therefore at \(b>0\) the inner soft spheroid and the fixed outer one have identical columns for this illumination. The two physical quadratures of their field are independent by azimuthal rotation. At \(b=0\), \(R_{\rm reg}(q(0),A)\ne0\): otherwise it too would be proportional to the shell radial solution, contradicting \(R_{\rm reg}(q(0),0)\ne0\). The true column thus stays **nonzero** down to the collapse. Experiment 2 applies verbatim with this smoothly varying incident field and proves that the limit screen gives the true column at \(k(0)\).

**What worked.** Positive distance from the true analytic wall, strictly nested rivals, a nonzero limiting column, two independent real phases, joint local analytic dependence and a positive-capacity limiting core all coexist. The illumination here is an analytic family of Herglotz densities. These countertests distinguish the special input still available in the original problem.

## Experiment 5. Uniform Sobolev bounds at a sequence do not interpolate an interior germ

This local Helmholtz countertest works even with a fixed analytic soft wall and uniform bounds of every fixed Sobolev order on the extended region. Let \(s=\log(a/r)\) measure inward depth at the circle \(r=a\). For \(m\ge1\) let \(Z_m(k,s)\) solve

\[
 Z_m''-m^2 Z_m=-k^2a^2e^{-2s}Z_m,\qquad Z_m(0)=0,\quad Z_m'(0)=m .
\]

Then \(Z_m e^{im\theta}\) solves the Helmholtz equation with analytic dependence on \(k\). On compact real \(s\) intervals it satisfies \(Z_m=\sinh(ms)+O(m^{-1}e^{m|s|})\), uniformly on compact complex frequency sets. This follows from the variation-of-constants integral with kernel \(\sinh(m(s-t))/m\) and Grönwall. On a complex \(s\)-segment the same estimate with absolute size \(e^{m|\mathrm{Re}\,s|}\) follows by integrating on the straight segment from zero, on which the real part is monotone. Derivatives on compact subsets obey bounds with the corresponding polynomial factors, by the ODE or Cauchy estimates.

Fix \(k_*>0,\ s_0>0\), and \(k_j=k_*+\exp(-j^4)\). On \(|s|<s_0\) set

\[
 W=Z_1(k,s)e^{i\theta}+
 \sum_{m=2}^\infty e^{-m s_0}(k-k_*)
 \prod_{j\le\lfloor\sqrt m\rfloor}(k-k_j)\,
 Z_m(k,s)e^{im\theta}.
\]

This is locally jointly analytic in \(k,s,\theta\) on the open collar, and it satisfies the common soft condition at \(s=0\). At \(k_*\) only the background mode remains. At \(k_j\) the sum is a polynomial in \(e^{i\theta}\) of degree less than \(j^2\). On every fixed compact annulus of positive radii the tail is bounded by \(\exp(-j^4+O(j^2))\), even in any fixed Sobolev norm or on a fixed compact complex thickening. Indeed the coefficient includes the factor \(\exp(-j^4)\), the other parameter factors have absolute value at most one, and the mode growth costs at most \(\exp(Cj^2)\). The fields thus extend through any fixed deeper annulus with uniform bounds along the sequence. For every fixed real \(k\notin\{k_*,k_j\}\), the product in the \(m\)-th term has absolute \(m\)-th root tending to one. On each full circle \(s>s_0\) its Fourier coefficients would grow at the exponential rate \(e^{m(s-s_0)}\), by radial ODE uniqueness. Therefore the continuation through the entire deeper annulus does not even exist in distributions.

**What failed.** Bounds at accumulating frequencies allow analytic continuation of the limit field on a common interior corridor. They give no neighborhood in frequency on which the fields continue jointly through that corridor. The example is a local exact Helmholtz family with a prescribed zero boundary, with no common traveling incident wave or radiation assumption attached.

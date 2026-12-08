# A positive volume barrier tests nested pairs with arbitrary walls

Let \(K\subsetneq H\) be compact regular closed sound-soft solids with connected exteriors in dimension \(n\ge2\). Fix \(k>0\) and one physical plane with direction \(d\). Write \(p_K=(S_K-I)\delta_d\) in free-identity scattering normalization with probability angular measure. If the outer solid \(H\) is Lipschitz, set \(V=H^\circ\setminus K\) and, in the physical exterior of \(K\), add the repulsive potential \(t1_V\), \(0\le t<\infty\). Write \(S_t\) for its scattering matrix and use operator norm in
\[
  B_t=iS_t^*\partial_tS_t,\qquad
  T(K,H)=\int_0^\infty\|B_t\|\,dt .
\]
Then
\[
                p_K=p_H\quad\Longrightarrow\quad T(K,H)>2\pi.             \tag{1}
\]
The inner solid may have arbitrary walls, and the two walls may touch or have different topology. For an arbitrary regular closed outer solid take any decreasing smooth outer exhaustion \(H_j\) with \(H\subset H_j^\circ\), connected exteriors and intersection \(H\). Then
\[
                p_K=p_H\quad\Longrightarrow\quad
                    \liminf_{j\to\infty}T(K,H_j)>2\pi.                  \tag{2}
\]
In particular, one exhaustion with lower limit at most \(2\pi\) separates the pair at the prescribed incidence. The costs are uniformly bounded above along a fixed exhaustion. A version using just the auxiliary plane columns is \(\liminf_j E_j\ge2\pi\), with \(E_j\) defined below. These tests use forward problems on the candidate geometry.

## The fixed-volume calculation

Write \(F_th=U_{t,h}|_V\) for the total from incoming Herglotz density \(h\), with the same notation for a plane atom. If \(G\) is the outgoing native Dirichlet resolvent of \(-\Delta-k^2\) compressed to \(L^2(V)\), then
\[
 F_t=(I+tG)^{-1}F_0,\qquad B_t=c_k F_t^*F_t .
\]
The compressed resolvent is compact by the local variational estimate, zero extension and Rellich compactness. The first formula is the resolvent identity. Uniqueness at finite \(t\) follows by outgoing flux, Rellich's lemma and local unique continuation with bounded potential in the connected exterior. Differentiation gives outgoing source \(-1_VU_{t,h}\) for the potential equation. Green's identity gives the second formula by polarization. In dimension \(n\), write \(\sigma=|S^{n-1}|\). The outgoing stationary-phase coefficient for a smooth probability-measure Herglotz wave has modulus \((2\pi/k)^{(n-1)/2}/\sigma\) times the density at the observation direction, before the radial decay. Green's boundary flux contributes \(2ik\sigma\) times the squared normalization. Thus \(c_k=\sigma k^{n-2}/[2(2\pi)^{n-1}]\), giving \(1/2\) in the plane and \(k/(2\pi)\) in space. The smooth Herglotz correction decays as \(r^{-(n-1)/2}\) in every dimension considered. [Herglotz asymptotics](https://discovery.ucl.ac.uk/id/eprint/1405897/1/1308.1489v1.pdf#page=3) These identities extend to the atom by smooth angular approximation. [Positive material interpolation](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md) · [Variational Dirichlet scattering](312-rough-recovery.md) · [Local unique continuation for bounded lower order coefficients](https://link.springer.com/article/10.1007/s44007-026-00218-9)

At \(t\to\infty\) the plane column converges uniformly in observation angle to \(p_H\). Here is the variational justification allowing rough \(K\). Work inside one smooth enclosing ball using the exact outgoing exterior Dirichlet-to-Neumann map and the incident right-hand side. The real part of the truncated form obeys a Gårding inequality controlling the local \(H^1\) norm and \(t\|U\|_{L^2(V)}^2\) up to a fixed compact \(L^2\) term. This follows from the outgoing map's negative principal symbol and the compact trace into \(L^2\) on the enclosing sphere. If the solutions were unbounded, normalize in \(H^1\). Every weak subsequential limit vanishes almost everywhere on \(H^\circ\) by the penalty and the zero extension on \(K\). For Lipschitz \(H\) it consequently has zero Dirichlet trace there. Testing with exterior Dirichlet functions of \(H\) gives the homogeneous outgoing problem in its connected exterior, hence zero. Compactness and the Gårding inequality contradict unit norm. For bounded solutions the same argument with the original right-hand side identifies every weak limit as the scattering solution for \(H\). Compact convergence in a fixed free collar and interior elliptic estimates there yield convergence of the outer Cauchy traces and hence uniform convergence of the far field. In particular this limit holds even at shell Dirichlet eigenvalues. [Earlier strong coupling argument](../../Schiffer_Ansh/scratchpad/variants/geometry/nested-one-wave-finite-jet-and-phase.md#7-positive-barrier-interpolation-for-general-nested-soft-solids)

Let \(g=\delta_d\), \(p_t=(S_t-I)g\),
\[
 a_t=c_k\|F_tg\|^2=-\Im\{\dot p_t(d)+\langle p_t,\dot p_t\rangle\},\qquad
 w=B_tg,\qquad m=\|B_t\|.
\]
The first argument of the inner product is conjugate-linear. The open set \(V\) contains a ball. Thus \(a_t>0\) by continuation and \(m>0\). In fact
\[
                      \|\dot p_t\|^2=\|w\|^2<m a_t .                   \tag{3}
\]
The kernel of \(B_t\) is smooth in angles, so \(w\) is a smooth density. The incidence \(g-w/m\) is a traveling plane plus a smooth Herglotz wave. The latter and the scattered correction decay at infinity, hence its total cannot vanish on \(V\). Consequently
\[
 0< c_k\|F_t(g-w/m)\|^2
   =a_t-2\|w\|^2/m+\langle w,B_tw\rangle/m^2
   \le a_t-\|w\|^2/m .
\]
Unitarity gives the norm identity in (3).

In fact \(T(K,H)<\infty\). Apply the endpoint convergence proof to incident-direction derivatives of each fixed finite order. Their incident loads range over a compact family as the direction varies. The variational bounds and subsequence uniqueness give uniform convergence on this family, and the free-collar representation gives convergence in each fixed mixed angular derivative. Thus \(S_t\to S_H\) in trace-class distance, by harmonic expansion of the smooth kernels. At finite times \(B_t=c_kF_t^*F_t\) is positive trace class. The Fredholm determinant of \(S_0^*S_t\) is \(\exp(-i\int_0^t\operatorname{tr}B_s\,ds)\) and converges to a unit-modulus limit. Since the integrated trace is continuous and nondecreasing, it must stay bounded. It dominates the integrated operator norm. This also proves fixed-stage finiteness for each smooth approximant in (2). [Positive barrier determinant argument](../../Schiffer_Ansh/scratchpad/variants/geometry/nested-one-wave-finite-jet-and-phase.md#7-positive-barrier-interpolation-for-general-nested-soft-solids)

On a truncated interval define \(A_b=\int_0^b a_t\,dt\) and \(L_b=\int_0^b\|\dot p_t\|\,dt\). Then \(L_b^2\le A_b T(K,H)\). Uniform boundedness of the convergent column and its evaluation gives \(A_b\le C+C L_b\) by integrating the formula for \(a_t\). Thus the infinite-interval limits \(A>0,L\) are finite, as is \(E=\int_0^\infty\|\dot p_t\|^2/a_t\,dt<T(K,H)\) by (3). For a collision the closed column's signed action is \(A=-\Im\int\langle p,dp\rangle\). The closed-curve Fourier inequality in normalized arclength gives \(2\pi A\le L^2\le AE\), proving (1). For arbitrary endpoints put \(q=p_H-p_K\). The open-curve estimate also passes to the limit and yields
\[
 \|q\|_\infty\ \ge\frac{A(1-E/(2\pi))_+}
                   {1+\|p_K\|_2+\sqrt{AE/3}}.                          \tag{4}
\]
Only (3) uses the nondecaying incoming atom to make the operator-bound comparison strict. The curve inequality itself allows equality for a circle. [Proof of the open-curve and closed-curve inequalities](327-nested-column.md)

## Rough outer walls

Smooth exhaustions as in (2) exist. Inside the connected exterior exhaust by nested connected relatively compact smooth domains reaching a fixed free annulus around the solid, taking regular neighborhoods of successively larger compact sets and paths to the annulus. Adjoin the unbounded region outside that annulus at each step. Equivalently, take decreasing smooth outer neighborhoods of \(H\) and fill all bounded complementary components. Any exterior point has a path to infinity clearing \(H\) by a positive distance, so the filled neighborhoods still decrease to \(H\). The exterior Dirichlet spaces increase, and their union is dense in the limiting Dirichlet space since each compact smooth exterior test occurs eventually. On the common enclosing sphere use cutoffs through the free collar to allow the same arbitrary outer traces. The Gårding compactness and uniqueness argument above now applies to these increasing spaces, with no volume penalty, giving \(p_{H_j}\to p_H\) uniformly. This uses the variational zero condition on the entire rough outer solid.

Here strictness survives exhaustion. Fix a bounded window \(W\subset E_K\) containing all the added sets up to null sets, for example the intersection of \(E_K\) with a large ball. Let \(M_j\) be multiplication by \(1_{H_j^\circ\setminus K}\) there. Then \(M_j\to M=1_{H\setminus K}\) strongly. Write \(Fh=U_{K,h}|_W\). This is a compact angular-density-to-volume map, since its angle-dependent \(L^2(W)\) kernel is smooth. In particular
\[
 B_{0,j}=c_k F^*M_j F\longrightarrow B_*=c_k F^*M F
\]
in operator norm. Also \(a_{0,j}\to a_*=c_k\|M Fg\|^2>0\) and \(B_{0,j}g\to B_*g\) in \(L^2\) by strong convergence on \(Fg\). The nonempty open set \(H^\circ\setminus K\) gives the same atom argument as (3), hence \(\|B_*\|-\|B_*g\|^2/a_*>0\).

On the common window the total restricted field is \((I+tG_W M_j)^{-1}F\), where \(G_W\) is the native outgoing volume resolvent on \(W\). Neumann expansion bounds its difference from \(F\) by \(O(t)\) both in operator norm and on the single vector \(Fg\), uniformly in \(j\). Thus there exist \(b,c,\epsilon>0\) such that for all sufficiently large \(j\) and every \(0\le t\le\epsilon\),
\[
 a_{t,j}\ge b,\qquad
 \|B_{t,j}\|-\|B_{t,j}g\|^2/a_{t,j}\ge c .
\]
Consequently \(A_j\ge b\epsilon\) and \(E_j\le T(K,H_j)-c\epsilon\). Estimate (4) and endpoint convergence give \(\liminf E_j\ge2\pi\) at a collision, since \(A_j\) is bounded below and \(x/(C+\sqrt{xE/3})\) increases with \(x>0\). If the lower limit of the costs were at most \(2\pi\), a subsequence would have \(E_j\le2\pi-c\epsilon/2\). In (4) the right-hand side is then bounded below uniformly by a positive constant. This contradicts \(p_{H_j}\to p_H=p_K\), proving (2).

The upper bound uniform in \(j\) follows from one comparison at finite penalty. Work with the three potentials \(0,sM_j,sM_1\) in the native exterior, \(s>0\). Their convex hull consists of nonnegative bounded potentials. The relative scattering determinant is continuous everywhere on this triangle by the fixed-domain resolvent and angular smoothing. Its clockwise phase therefore has a continuous lift from the zero vertex. The phase increase from \(sM_j\) to \(sM_1\) is nonnegative, since the potential increment is positive and its generator has the same volume formula. Thus the positive trace integrated along \([0,sM_j]\) is at most its counterpart along \([0,sM_1]\). Letting \(s\to\infty\) dominates every \(T(K,H_j)\) by the finite integrated trace for the first smooth stage.

## Strict one-column test from three finite contrasts

Use the fixed measurable mask \(M=1_{H\setminus K}\), even when \(H\) is rough. Choose any three finite nonnegative contrasts for this mask and compute their physical columns. If the maximal distance of the three from any complex affine line has infimum \(w>0\) over such lines, a collision requires
\[
        \liminf_j A_j(E_j-2\pi)\ \ge 2\pi^2w^2,
        \qquad \liminf_j E_j>2\pi.                                      \tag{5}
\]
The width is positive exactly when the two differences of the three columns are complex-linearly independent. This uses a single incident direction and finite-contrast tests, with no need to identify the infinite-contrast limit for the fixed rough mask.

For the proof, the physical fields on the common truncated ball are uniformly bounded in \(H^1\) for all \(j,t\). Otherwise normalize an unbounded sequence in \(H^1\), with incident loads tending to zero. For a fixed stage the bounded- and infinite-contrast cases were handled above. If \(j\to\infty\) and the contrasts stay bounded, take a convergent subsequence. Strong convergence of the masks and compactness in \(L^2\) yield the limiting homogeneous real bounded-potential problem, hence zero. If \(t\to\infty\), the nonnegative penalty forces the weak limit to vanish almost everywhere on **all** of \(H\), since \(H\subset H_j^\circ\). The imaginary part of the truncated variational equation gives vanishing outgoing flux in the limit. More precisely the loads tend to zero on the bounded normalized traces; the outgoing radiation map from the enclosing trace to its far field is compact, and its squared norm times \(k\) is the imaginary part of the exterior Dirichlet-to-Neumann pairing. The limiting outgoing exterior field therefore vanishes outside the enclosing ball. Compact tests in \(E_H\) give the homogeneous Helmholtz equation there, and connectedness extends zero throughout \(E_H\). The weak limit is now zero almost everywhere on the whole ball without using any trace assertion on the rough boundary. The uniform Gårding inequality and compactness in \(L^2\) contradict the normalization. The far-field representations give a uniform bound on \(\|p_{t,j}\|_\infty\). Along with the uniform upper bound for \(T(K,H_j)\), the earlier inequality \(A_j\le C+C\sqrt{A_j T(K,H_j)}\) now bounds \(A_j\) uniformly.

At each fixed finite contrast the column on \(M_j\) converges to the column on \(M\). This follows from the compact-window resolvent identity, since \(G_W M_j\to G_W M\) in norm by compactness of \(G_W\) and strong convergence of the selfadjoint multipliers. The added source \(tM_jU_{t,j}\) converges in \(L^2(W)\), giving the claimed far-field convergence. The three sampled widths therefore tend to \(w\).

Under a collision \(q_j=p_{H_j}-p_K\to0\) uniformly. Parametrize each barrier column by normalized accumulated work \(s\in[0,1]\). Put \(v_j=p_j-p_K-sq_j\), a closed curve. Then \(\int\|v_j'\|^2=A_jE_j-\|q_j\|^2\). Expansion of the action as in the open-curve estimate gives \(-\Im\int\langle v_j,v_j'\rangle=A_j+o(1)\), since \(q_j\to0\) and the derivative norms are uniformly bounded. The Fourier identity in the companion note bounds \(\int\|v_j'\|^2+2\pi\Im\int\langle v_j,v_j'\rangle\) below by \(2\pi^2\) times the square of the sampled width of \(v_j\). Subtracting \(sq_j\) changes each selected column by at most \(\|q_j\|\) up to a common translation. Passing to the lower limit gives (5); boundedness of \(A_j\) gives strictness. Whether the three finite contrasts can always be chosen with positive width remains open here. [Temporal Fourier width estimate](327-nested-column.md#the-closed-column-and-the-equality-case)

This test estimates the **operator norm** integrated along a fixed spatial penalty and detects a strict threshold from the angular atom. Relative phase counts for smooth separated walls instead bound its integrated trace using whole-operator spectral flow. Neither a universal upper bound on the new cost nor a direct calculation of it from one measured endpoint is available here. [Relative phase counts](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md)

# A uniform one-plane-wave far-field bound through the second Dirichlet threshold of a containing ball

Let $n\ge2$, $k>0$, and $R>0$ be fixed. Let $K$ range over all admissible compact sound-soft solids in an arbitrary radius-$R$ ball, with connected exterior; the number of smooth components and their mutual separations are unrestricted. If
\[
 k^2<\lambda_2(B_R),
\]
there is a finite constant depending only on $n,k,R$ which bounds the absolute far amplitude at every observation and incident direction. It also bounds, with the corresponding fixed normalization, the signed conormal measurement for every angular receiver with total variation at most one. There is no regularity constant for the unknown geometry in the bound. The ordinary bound for $k^2<\lambda_1(B_R)$ that used positivity of the regular interior Dirichlet energy stops earlier. In three dimensions the present condition is $kR<j_{3/2,1}\simeq4.493409$, including $kR=\pi$ exactly. This proof establishes finiteness without a sharp numerical value.

## 1. An exact rank-one separation

Center the candidate at the origin and fix $b>R$ close enough to $R$ that $\kappa=\lambda_2(B_b)-k^2>0$. Write $G=B_b\setminus K$ and $\Gamma=\partial B_b$. The truncated fluid $G$ is connected: each point can reach the free outer annulus within its connected physical exterior, and that entire annulus is available for paths. Let $H_K$ be the Dirichlet Laplacian on $G$. Its first real eigenfunction $e>0$ is normalized in $L^2(G)$ and has eigenvalue $\lambda$. The variational principle gives
\[
 0<\lambda\le\Lambda,\qquad
 \lambda_2(G)\ge k^2+\kappa ,
\]
where $\Lambda$ can be taken to be the Rayleigh quotient of a fixed nonzero smooth test supported on the common free annulus. Write $q=\partial_\nu e$ on the reporting sphere, with $\nu$ pointing outward. $q<0$ there by Hopf, irrespective of the candidate's walls.

Set $Q(u,v)=\int_G(\nabla u\cdot\nabla\bar v-k^2u\bar v)$, with inner products linear in the first entry. For a trace $f\in H^{1/2}(\Gamma)$ let $w_f$ have zero trace on $K$, trace $f$ on $\Gamma$, $\langle w_f,e\rangle=0$, and $Q(w_f,v)=0$ on $H^1_0(G)\cap e^\perp$. Existence, uniqueness and a uniform $H^1$ estimate follow by lifting $f$ using a fixed outer collar and subtracting its $e$ component, then solving on the orthogonal zero-trace subspace. On that subspace $Q$ controls the full Dirichlet energy with factor at least $\kappa/(k^2+\kappa)$, and $\|e\|_{H^1}^2=1+\lambda\le1+\Lambda$. The real-selfadjoint regularized DtN form $L$ is defined by
\[
 \langle Lf,h\rangle=Q(w_f,w_h).
\]
It has a uniform $H^{1/2}\to H^{-1/2}$ bound, even when $\lambda=k^2$.

The constrained lift also satisfies a uniform low-order estimate $\|w_f\|_{L^2(G)}\le C\|f\|_{L^2(\Gamma)}$. For any $z\in L^2(G)$ take $x=(H_K|_{e^\perp}-k^2)^{-1}(z-\langle z,e\rangle e)$. Its $H^1$ norm is uniformly bounded by $C\|z\|_2$. The fixed outer collar, its spherical homogeneous Dirichlet wall and the $L^2$ equation then give $\|\partial_\nu x\|_{L^2(\Gamma)}\le C\|z\|_2$ by local boundary $H^2$ regularity. Green's identity and $Q(w_f,x)=0$ imply $\langle w_f,z\rangle=-\int_\Gamma f\,\overline{\partial_\nu x}$. Only outer collar regularity enters this bound. In particular $\langle Lf,f\rangle\ge-C\|f\|_{L^2(\Gamma)}^2$.

For the true total field of $K$ in $G$ one has the exact representation $u=w_f+\alpha e$, $\alpha=\langle u,e\rangle$, where $f=u|_\Gamma$. Let $T$ be the known outgoing exterior DtN of the reporting sphere, with the same normal convention; set $g=(\partial_\nu-T)I$ for the prescribed incident plane. Testing by $w_h$ and $e$ gives the coupled equations
\[
 (L-T)f+\alpha q=g,\qquad
 \langle f,q\rangle+(\lambda-k^2)\alpha=0.                 \tag{1}
\]
In the first equation $Q(e,w_h)=\langle q,h\rangle$, as $w_h\perp e$. In the second $Q(w_f,e)=\langle f,q\rangle$ and the PDE tests against the zero-boundary $e$. Thus (1) is valid at the exact pole as well as off it.

## 2. Uniform response after removing the ground mode

Let $S=(T-T^*)/(2i)$. Its nonnegative quadratic form vanishes only at $f=0$, by the outgoing flux and Rellich. On the fixed smooth sphere $-\Re T$ has positive elliptic principal symbol of order one, giving a fixed Gårding estimate. In particular
\[
 \langle(L-\Re T)f,f\rangle
      \ge\beta_0\|f\|_{H^{1/2}}^2-C_0\|f\|_2^2
\]
with constants independent of $K$. For some uniform finite $c\ge0$ the left side plus $c\langle Sf,f\rangle$ is at least $\beta\|f\|_{H^{1/2}}^2$ with $\beta>0$. Otherwise along $c=j$ there are unit traces violating the latter with $\beta=\beta_0/2$. Their radiation forms tend to zero by Gårding. A weakly convergent subsequence tends strongly in $L^2$, and its weak limit is zero by positivity and injectivity of $S$. This contradicts Gårding. Rotating the complex form of $C=L-T$ by $1+ic$ now gives uniform coercivity. In particular $P=C^{-1}:H^{-1/2}\to H^{1/2}$ exists and is uniformly bounded, as is $C$ in the inverse direction.

The family of real normalized ground conormals
\[
 p=q/\|q\|_{L^1(\Gamma)}
\]
has compact closure in $H^{-1/2}(\Gamma)$ and is bounded away from zero there. Here the sign of the first eigenfunction is essential. Its spherical mean satisfies the regular radial Helmholtz ODE in the fixed free annulus, with value zero on $\Gamma$ and outward derivative $-|\Gamma|^{-1}$ after normalization of $e$ by $\|q\|_1$. Uniform continuous dependence in $0\le\lambda\le\Lambda$ bounds this spherical mean on any fixed closed outer ring. Since $e$ is positive, this also bounds its full $L^1$ mass on that ring. Local boundary regularity then bounds all derivatives on a smaller closed outer ring. For example the fixed-domain $L^1$-to-sup estimate follows by zero Dirichlet extension of the positive eigenfunction across $\Gamma$ as a scalar subsolution, and elementary local elliptic iteration, followed by homogeneous-wall estimates. Consequently all normalized outer conormals are even precompact in $C^m(\Gamma)$ for each fixed $m$. They have integral $-1$, so none of the limits is zero.

For $v=Pp$ the number $J=\langle v,p\rangle$ obeys
\[
 \Im J=\langle Sv,v\rangle\ge\eta>0                       \tag{2}
\]
with a uniform $\eta$. Indeed $\langle p,v\rangle=\langle (L-T)v,v\rangle$ has imaginary part $-\langle Sv,v\rangle$. If $\langle Sv_j,v_j\rangle\to0$, boundedness of $P$ and compactness of the $p_j$ allow a weakly convergent subsequence with $v_j\rightharpoonup0$. Uniform rotated coercivity gives $\beta\|v_j\|_{H^{1/2}}^2\le\Re((1+ic)\langle p_j,v_j\rangle)\to0$. Uniform boundedness of $C$ would force $p_j=C_jv_j\to0$ in the dual, contradicting its normalized integral.

## 3. The plane input and the physical conclusion

Write $m=\|q\|_1>0$ and $a=m\alpha$. From (1)
\[
 f=Pg-aPp,\qquad
 \left[\frac{\lambda-k^2}{m^2}-\langle Pp,p\rangle\right]a
                      =-\langle Pg,p\rangle .
\]
The first term in brackets is real and (2) gives a uniform positive lower bound on the absolute value of its imaginary part. Therefore $|a|+\|f\|_{H^{1/2}(\Gamma)}\le C\|g\|_{H^{-1/2}(\Gamma)}$. This bound deliberately concerns $m\alpha$, so the internal standing-wave coefficient $\alpha$ can be large if the obstacle almost encloses a resonant pocket.

Plane illumination creates a uniformly bounded $g$ on the fixed sphere by smoothness and compactness of the direction variable. Point evaluation of the outgoing amplitude from spherical trace $f-I|_\Gamma$ is bounded uniformly on the observation sphere, for example by its Green representation on $\Gamma$ with the smooth test planes and bounded $T$. This does not treat a plane as an $L^2$ angular incident density. Arbitrary angular measures of variation at most one consequently inherit the same signed beam bound. Translations of $K$ and rotations change the angular phase or directions without affecting the uniform pointwise bound; changing the guard center requires no prior knowledge of the material's location.

**What worked.** The potentially narrow first resonance contributes a single positive ground-state conormal. Its normalized directions remain compact on a fixed free reporting collar even when its unnormalized coupling becomes arbitrarily small. Its outgoing radiation can therefore control the physically relevant product of the coupling and the large interior coefficient. **Limit.** When several independent near-resonant interior modes must be retained, a sign-changing linear combination of their outer conormals can have much weaker normalized radiation. The argument gives no finite bound above the second Dirichlet threshold without control of the whole normalized conormal span.


## 4. Any finite number of interaction-coupled one-mode chambers

Fix pairwise disjoint closed balls $B_{R_i}(c_i)$, $i=1,\ldots,N$, and suppose $k^2<\lambda_2(B_{R_i})$ in every ball. There is a finite uniform one-wave angular bound for **all** admissible $K\subset\bigcup_i B_{R_i}(c_i)$ even when the combined number of potential lower modes is arbitrarily large. There is no small-interaction hypothesis. Constants here may depend on the entire fixed guard arrangement. The same bound holds on its rigid motions, since incidence directions are unrestricted and translations change only angular phases.

Take slightly enlarged disjoint reporting balls such that the individual second gaps and fixed free collars remain. Each $G_i=B_{b_i}(c_i)\setminus K$ is connected: every fluid point needs to reach its reporting component's free outer collar on any path to infinity. Symbols $e_i,q_i,\lambda_i$ now refer to the individual grounds, boundary conormals extended by zero to the other reporting pieces, and eigenvalues. Use the constrained interior lift and DtN on each reporting ball as before. Their block-diagonal operator $L$ has the same type of Gårding lower bound. The actual exterior DtN $T$ is the *coupled* outgoing operator on the union of the fixed spheres. Its positive-order principal symbol for $-\Re T$ and the trivial kernel of its radiation form follow from local ellipticity and connectedness of the joint exterior. Thus $P=(L-T)^{-1}$ is uniformly bounded by the previous argument.

Put $p_i=q_i/\|q_i\|_1$. The full complex family $\sum_i\xi_i p_i$, $\sum_i|\xi_i|^2=1$, is precompact in the dual trace space and bounded away from zero: its integral on reporting sphere $i$ is $-\xi_i$. The contradiction argument in (2) applies uniformly to this family of loads. Hence the imaginary Hermitian part of the finite matrix with entries $\langle Pp_j,p_i\rangle$ is bounded below by $\eta I$ for some uniform $\eta>0$. Equations (1) now eliminate the exterior trace into a matrix equation for $\alpha_i\|q_i\|_1$. Its matrix is the real diagonal $\mathrm{diag}((\lambda_i-k^2)/\|q_i\|_1^2)$ minus the above matrix with strictly positive imaginary part. Cauchy–Schwarz against each coefficient vector gives a uniform inverse bound $1/\eta$ regardless of the number of exact or nearly exact resonances. This proves the assertion by the fixed-surface far representation.

The proof also accommodates fixed smooth one-component reporting guards instead of balls if each has connected exterior, connected reporting collar and the specified second gap. On their common free collars the normalized compactness of a positive first conormal follows from boundary Harnack for positive Dirichlet solutions with spectral parameter in $[0,\Lambda]$: normalize the ground at one fixed point in that collar, use the interior Harnack chain on its inner edge and the local boundary comparison to the inward distance, then fixed-wall regularity on a smaller collar. Normal derivatives are uniformly bounded above there and bounded below on a fixed small patch by the Hopf barrier. Normalization by the boundary integral therefore has the same compactness property. One may also retain the spherical proof for a union of reporting balls whenever no general-boundary Harnack estimates are desired.

**What worked.** Disjoint supports prevent cancellation of normalized ground loads across different guards, even though their exterior radiations interact. **Limit.** In a single chamber with two poorly coupled internal modes, the analogous normalized span can lose this compactness. In $n\ge3$ the [sharp threshold construction](sharp-second-threshold-superdirectivity.md) gives actual smooth configurations where the signed bound diverges at the second ball threshold.

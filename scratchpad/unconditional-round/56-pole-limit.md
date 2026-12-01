# Power at two distances on a remote source ray

Fix \(k>0\) and an incident direction \(d\) in dimension \(n\ge2\). For a smooth sound-soft candidate \(D\), let \(G_D\) be its total outgoing Green function and set
\[
 P_D(y)=\int_{S^{n-1}} |G_D^\infty(\omega,y)|^2\,d\omega
        =k^{-1}\operatorname{Im}G_D(y,y).
\]
The imaginary part on the diagonal is regular and includes the same free term for every candidate. At a collision the single plane column determines \(G_D^\infty(-d,y)\) for every pole in the joint exterior, by mixed reciprocity. This is one sample of the integrand defining the power. [Flux identity and mixed reciprocity](05-reciprocity.md)

**A corrected converse using the power.** For any two distinct candidates there are a finite integer \(\ell\ge0\) and a nonzero complex polynomial \(c_\ell(a)\) on the transverse space \(d^\perp\) with the following property. Put \(y_R=-Rd+a\), \(s=\pi/(4k)\). At every fixed offset with \(c_\ell(a)\ne0\),
\[
 \max_{h\in\{0,s\}} |P_1(y_{R+h})-P_2(y_{R+h})|
                  \asymp_a R^{-(n-1)-\ell}\qquad(R\to\infty).       \tag{1}
\]
If the original traveling plane returns, then \(\ell\ge2\). In particular **one fixed transverse offset and two fixed axial offsets distinguish the entire finite list of a calibrated plane datum at every sufficiently large range**, using two additional scalar full-power readings. The allowed transverse offsets include the complement of a proper real algebraic set, so one can choose them in any nonempty transverse open patch. The constants, the exceptional set and the range threshold can depend on the candidates. A remote source in the original experiment is not needed to *calculate* these distinctions for a list of proposed walls.

The earlier one-receding-pole bound uses the whole angular difference or a selected receiver and its order is controlled by the chamber multiplicity. Here the observable involves one source at a time and only its integrated power. The returned plane removes two coefficients from the *diagonal* because source and receiver both go to infinity. [One-receding-pole estimate](38-probes.md) · [Earlier fixed-offset obstruction](../../Schiffer_Ansh/scratchpad/green-claim.md)

## The two missing diagonal coefficients

For incident solutions \(I,J\) regular on a fixed enclosing ball define the symmetric complex bilinear form
\[
 B_D(I,J)=-\int_{\partial D} J\,q_D[I]\,dS,
 \qquad q_D[I]=\partial_{\nu_D}U_D[I].
\]
Symmetry follows by the interior Green identity for \(I,J\) and the symmetry of the outgoing exterior Dirichlet-to-Neumann form on their boundary traces. Equivalently it follows from outgoing Green reciprocity. Both the form and the native pressure are bounded in, for instance, the \(C^2\) incident norm on the ball. For \(\phi_y(x)=\Phi_k^+(x-y)\), the single-layer representation of the scattered field gives
\[
 H(y):=(G_1-G_2)(y,y)=B(\phi_y,\phi_y),\qquad B=B_1-B_2.           \tag{2}
\]
The common free singularity cancels. If the plane \(p=e^{ikd\cdot x}\) returns then \(B(p,J)=0\) for all such \(J\). Indeed the wall charge paired with \(J\) may be moved onto one enclosing sphere by Green's identity, where the two total Cauchy data agree.

Put \(q=(n-1)/2\) and write \(\gamma\) for the free far constant. On this ball
\[
 \gamma^{-1}R^q e^{-ikR}\phi_{y_R}(x)
   \sim p(x)+\sum_{j\ge1}R^{-j}I_{j,a}(x).
\]
At each fixed order \(I_{j,a}(x)\) is \(p(x)\) times a polynomial in \(x,a\). This follows by expansion of the squared distance and the radial Hankel factor, with uniform derivatives on the ball. The first term, modulo a multiple of \(p\), is
\[
 I_{1,a}=p\left[-q\,d\cdot x+\tfrac{ik}{2}|x_\perp|^2
                              -ik a\cdot x_\perp\right]\pmod{\mathbb C p},
 \qquad x_\perp=x-(d\cdot x)d .
\]
Thus \(R^{2q}e^{-2ikR}H(y_R)\sim\sum c_j(a)R^{-j}\), with polynomial coefficients. At a plane match \(c_0=c_1=0\), and
\[
                        c_2(a)=\gamma^2 B(I_{1,a},I_{1,a}).          \tag{3}
\]
It is a polynomial of degree at most two in \(a\). Even when the chamber has exactly the two independent physical quadratures and the full far-pattern difference for each first curvature correction is nonzero, (3) pairs that correction against itself in a **relative bilinear form**. It is not the positive squared norm of its relative far pattern. The known plane gives the pairings \(B(p,J)\).

## Why an infinite-order ambiguity cannot persist at generic offset

In odd dimension the normalized free radial factor is an exponential times a finite inverse-power polynomial, so the expansions in \(1/R\) in (2) converge near zero. In every dimension the two-sided comparison needed here holds by Watson's uniqueness theorem. The following estimates justify that step in even dimensions as well.

Write \(r=|Rd+x-a|\) on the positive ray. For large complex \(R\), continue it as \(R\sqrt{1+2d\cdot x/R+(x-a)\cdot(x-a)/R^2}\), with the square root near one. Apart from a constant, the normalized free kernel is
\[
 (R/r)^q e^{ik(r-R)}
 \int_0^\infty e^{-u}u^\beta
           \left(1+\frac{iu}{2kr}\right)^\beta du,\qquad
                \beta=(n-3)/2>-1 .
\]
This is the decaying modified-Bessel integral continued from argument \(-ikr>0\), or equivalently the outgoing Hankel integral. The Gamma normalization is constant here. Use the sector \(-3\pi/8\le\arg R\le7\pi/8\), of opening \(5\pi/4\). The argument of \(iu/r\) stays a positive angle from the negative real ray there, uniformly for bounded \(x,a\) once \(|R|\) is large. [Modified-Bessel integral](https://dlmf.nist.gov/10.32.E8) · [Hankel connection](https://dlmf.nist.gov/10.27.E8)

For \(w=iu/(2kr)\), Taylor's integral remainder for \((1+w)^\beta\) after degree \(N-1\) is bounded by \(C A^N |w|^N(1+|w|)^{\max(\beta,0)}\). Indeed \(|1+vw|\ge c(1+v|w|)\) for \(0\le v\le1\) on this sector and the binomial coefficients grow at most exponentially. Integration against \(e^{-u}u^\beta\) gives \(C A_1^N N! |r|^{-N}\), enlarging \(A_1\) for fixed polynomial factors. This is a strong Gevrey-one expansion. The analytic prefactor and \(1/r=R^{-1}(1+O(R^{-1}))\) preserve these remainder bounds in \(1/R\). Explicitly, the analytic factor multiplying the \(j\)-th power has norm at most \(C^j\) on a fixed disk in \(1/R\), so Cauchy's estimate bounds its remaining Taylor tail by a geometric constant times \(|R|^{-(N-j)}\). Summing through \(j=N-1\) preserves \(C A_2^N N!\). The estimates also hold for the fixed incident spatial derivatives, by Cauchy estimates on a small complex neighborhood of the ball. Bounded bilinear products preserve the bounds: expand the first factor through order \(N-1\), and for each of its \(j\)-th coefficients expand the second only through order \(N-j-1\), using \(j!(N-j)!\le N!\). This proves the required expansion of (2) on the same sector.

For each \(a\), if all \(c_j(a)\) vanish, the demodulated diagonal is zero on the remote ray. Indeed optimizing \(C A^N N! |R|^{-N}\) in \(N\) gives exponential decay uniformly on a sector wider than \(\pi\), where Watson uniqueness applies. If all the coefficient polynomials vanished identically, \(H\) would therefore vanish on an open remote cylinder (the estimates are uniform for bounded \(a\)). Analyticity propagates the equal powers throughout the unbounded common exterior. At an exposed wall point in the other obstacle's free exterior the native power tends to zero; the other's remains strictly positive because a point-source total with zero far field cannot retain its pole. Such a point exists for distinct obstacles with connected exteriors, by taking a first contact on an exterior path. This contradiction gives a first nonzero polynomial \(c_\ell\). [Watson uniqueness for Gevrey expansions](https://arxiv.org/abs/math/0508425) · [Strict power and the exposed-wall argument](05-reciprocity.md)

For \(c_\ell(a)\ne0\), the real readings \(k(P_1-P_2)\) at \(R,R+s\) are \(R^{-2q-\ell}\) times the imaginary and real parts of \(e^{2ikR}c_\ell(a)\), up to errors \(O_a(R^{-1})\) inside the factor. The axial displacement gives \(e^{2iks}=i\). The larger absolute component is at least \(|c_\ell(a)|/\sqrt2\). This proves (1). Taking the product of the finitely many nonzero offset polynomials, or their squared moduli, proves the simultaneous list claim. The proof does not bound \(\ell\) by the chamber multiplicity.

## An exceptional ray on two ordinary walls with independent chamber phases

In every \(n\ge3\) there are smooth connected sound-soft solids exchanged by a reflection \(M\) in a hyperplane, with connected joint and individual exteriors, which have a nonzero coincident column for a smooth Herglotz wave. Its two quadratures are independent on every native fluid open set and on each private discrepancy chamber. The two Green functions agree exactly for **every** source and receiver in the mirror hyperplane in their common exterior, including the regular diagonal and its power. Thus all longitudinal offsets on any ray in that plane are blind, even if all coherent source and receiver combinations there are used. For each prescribed traveling direction parallel to the mirror, the two physical far coefficients also agree at every observation direction parallel to the mirror, while their full columns are different. This last assertion separates the actual single-plane experiment from the additional smooth-density coincidence.

Here is the modification producing the reflection. Use \(x=(\rho\sigma,z)\), \(\sigma\in S^{n-2}\), \(Y=\sigma_1+i\sigma_2\), \(r=|x|\), and parabolic coordinates \(\xi=r+z,\ \eta=r-z\). Reflection \(z\mapsto-z\) interchanges them. There is a symmetric meridian zero grid for the free Helmholtz equation with amplitude \(Q_0=f(\xi)f(\eta)\), where
\[
 f(t)=t^{-(n-3)/4}J_{(n-1)/4}(kt/2).
\]
Indeed the Laplacian in these coordinates is \(4/(\xi+\eta)\) times the sum of \(\xi\partial_\xi^2+\frac{n-1}{2}\partial_\xi\) and its \(\eta\) counterpart, plus \((\xi\eta)^{-1}\Delta_\sigma\). Since \(-\Delta_\sigma Y=(n-2)Y\), the separated equation is \(t f''+\frac{n-1}{2}f'+[k^2t/4-(n-2)/(4t)]f=0\). The full \(YQ_0\) is entire. In fact \(f(t)=t^{1/2}g(t^2)\) for an entire \(g\), \(\sqrt{\xi\eta}\,Y=x_1+ix_2\), and \(g((r+z)^2)g((r-z)^2)\) is even and entire in \(r\), hence entire in \(r^2\) and \(z\).

Use four consecutive positive simple zeros in each coordinate labeled \(0,1,2,3\), staying away from the rotation axis. Choose the two rectangles \([0,2]\times[1,3]\) and \([1,3]\times[0,2]\), where the labels stand for zero locations. They are mirror images, with transverse crossings at \((1,1)\) and \((2,2)\). In the overlap cell put a radiating \(Y\)-weighted orbit source at \(\xi=\eta\), fixed by the reflection. Write its outgoing potential \(w=YW\) with scalar meridian amplitude \(W\). Its far field is nonzero by its logarithmic orbit singularity. Its imaginary-kernel part \(Y\Im W\) is entire Herglotz with smooth density. Both scalar parts are reflection even.

One may first approximate \(YQ_0\) on the whole compact grid by a finite regular spherical-wave expansion, preserving the first jets at all sixteen vertices. Indeed the regular spherical expansions converge with derivatives on compact balls for an entire Helmholtz solution. Restore the finite jet errors with a fixed linear right inverse from the meridian interpolation theorem, then average across the mirror. The space of finite spherical waves in the \(Y\) sector with real meridian coefficients is preserved by reflection. This makes the base incident wave smooth-density Herglotz while leaving the symmetric grid diagram unchanged by sufficiently small \(C^2\) perturbation. At a vertex the zero value and first derivatives are exact and its Hessian remains an indefinite saddle. [Regular grid interpolation, orbit source and wall surgery](31-crossing.md)

Apply the corner construction of that proof with a reflection-even meridian perturbation \(H+c\Re W\), \(c=\pm1\) chosen to keep the sign in the overlap near the source. The prescribed values at the eight corners are equal on mirror pairs, as their selected turns are reflected turns of the same signed saddle. All other vertices retain zero value and all first derivatives are canceled. Thus averaging the interpolant \(H\) with its mirror keeps all conditions. Persistence of the regular edges and the saddle pairings gives two closed real-analytic meridian tracks, exchanged by the reflection. Revolving their filled interiors gives the desired solids. The source stays inside both. The true total is \(Y[Q_{\rm base}+\epsilon(H+c\Re W)]\), with scattered part \(\epsilon c w\) and regular incident part \(Y(Q_{\rm base}+\epsilon H)-i\epsilon cY\Im W\). The scalar total amplitude is real, proving the claimed independence from the two angular components. Reflection covariance of the physical Dirichlet Green functions proves all the mirror-plane identities.

For \(d\) parallel to the mirror, the traveling plane is fixed by reflection. Its two totals and far fields are reflections of one another. If their full columns agreed, applying the transverse rotations in \(O(n-1)\) would give infinitely many distinct returning plane directions from the orbit of \(d\). Restriction of those totals to either bounded private chamber is injective on every finite span: a zero restriction propagates in the connected native exterior and forces its entire incident sum to be outgoing. Distinct point masses are independent. The finite chamber multiplicity rules this out. The mirror hyperplane nevertheless contains the whole chosen ray and its fixed longitudinal translates.

For the calibrated Schiffer problem a plane match gives the vanishing of the terms of orders zero and one in the diagonal expansion, together with the entire reciprocal row at receiver \(-d\). To reach (1) experimentally requires integrated point-source powers, which the known row does not supply. An argument recovering those two additional real readings on a nonexceptional ray would suffice for a fixed candidate list. The mirror examples concern a full smooth Herglotz coincidence and partial data at a genuine traveling plane. They leave the prescribed full-column case open.

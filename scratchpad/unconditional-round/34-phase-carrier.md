# The phase of one traveling-wave total fixes its bounded Helmholtz amplitude

Let \(U=e^{ikd\cdot x}+w\) be a physical total field, with \(w\) outgoing, on a connected exterior domain containing the complement of a ball in \(\mathbb R^n\), \(n\ge2\). Let \(T\) be any other complex Helmholtz solution there at the same \(k\), bounded near infinity. Its incident wave and radiation condition need not be supplied. Then

\[
  \Im(T\overline U)=0\text{ on a nonempty open set}
                 \quad\Longrightarrow\quad T=cU\text{ throughout},\quad c\in\mathbb R.     \tag{1}
\]

The equality of phases is modulo \(\pi\), so the local amplitude factor can have either sign. This gives a test on a buried Dirichlet doublet that requires only its pointwise phase ratio to extend. A second consequence is that two physical single-plane candidates with parallel **unoriented currents** on an open patch of their common exterior reaching infinity have the same incident direction and the same complete complex far field. The patches in these statements can be arbitrarily small.

## Transport toward infinity

The product in (1) is real analytic, so its imaginary part vanishes throughout the connected comparison domain. At sufficiently large radius \(1/2<|U|<2\). There \(a=T/U\) is a bounded real function. Substituting \(T=aU\) into Helmholtz and multiplying by \(\overline U\) gives

\[
 \operatorname{div}(|U|^2\nabla a)=0,\qquad J_U\cdot\nabla a=0,
                 \qquad J_U=\Im(\overline U\nabla U).
\]

The outgoing exterior layer expansion gives \(w,\nabla w=O(|x|^{-(n-1)/2})\) uniformly, hence \(J_U=kd+o(1)\). Choose \(R\) so \(J_U\cdot d>k/2\) in the half-space \(d\cdot x>R\). Its forward current curves exist for all time because the vector field is smooth and bounded there and they move strictly into the half-space. Parametrize each by its axial position \(s=d\cdot x\). The transverse velocity \(P_{d^\perp}J_U/(d\cdot J_U)\) tends uniformly to zero as \(s\to\infty\). Thus for any two starting points in this half-space their trajectories at the same axial position satisfy \(|x_1(s)-x_2(s)|=o(s)\), by integration of this velocity.

The coefficient \(|U|^2\) is uniformly elliptic on the ball of radius \(s/2\) centered at \(x_1(s)\), for large \(s\). The interior Hölder estimate for real divergence-form equations gives fixed \(C,\alpha>0\) with

\[
 |a(x_1(s))-a(x_2(s))|
       \le C\|a\|_\infty\bigl(|x_1(s)-x_2(s)|/s\bigr)^\alpha=o(1).
\]

Each value is constant on its own trajectory. Thus the two initial values agree and \(a\) is constant on the entire downstream half-space. Unique continuation proves (1). The proof only needs upper and positive lower bounds for \(|U|\) near infinity and convergence of \(J_U\) to a nonzero constant vector there. It also applies to two opposite incident atoms of unequal magnitudes plus a smooth angular correction. For leading terms \(A e^{ikd\cdot x}+B e^{-ikd\cdot x}\), the amplitude is bounded below by \(\big||A|-|B|\big|\) and the current is exactly \(k(|A|^2-|B|^2)d\). [Moser's interior regularity theorem](https://doi.org/10.1002/cpa.3160130308)

## A test for a buried or detached resonant component

Take a proposed smaller obstacle \(K\) and a bounded discrepancy chamber \(C\) in its connected native exterior \(E_K\). In a strict nesting this can be the intervening shell. For an added detached solid it can be its entire material interior, where the smaller candidate has ordinary fluid. At a single-plane match the two physical quadratures span a real two-plane \(L\) in the Dirichlet eigenspace of \(C\) at \(k^2\). Their independence follows from continuation to the plane at infinity. [Chamber reduction](common-sphere-test.md)

Choose a real basis \(p,q\) of a proposed \(L\). Consider all real pairs \((T_1,T_2)\) of Helmholtz solutions on \(E_K\), bounded near infinity, satisfying

\[
                  p T_2-q T_1=0
\]

on one open chamber ball. There is no condition on their traces at either wall, and the multiplier relating the two pairs in the chamber is unknown. **For the physical two-plane this space has real dimension exactly one.** Its generator is the bounded native continuation of \((p,q)\) itself. Indeed write \((p,q)^t=M(\Re U,\Im U)^t\) with a constant invertible real matrix \(M\). Applying \(M^{-1}\) to \((T_1,T_2)^t\) gives the scalar alignment in (1). Conversely the native pair supplies the one-dimensional space.

Consequently a second independent bounded realization of the same ratio excludes that two-plane. Even one nonzero realization whose two components both decay uniformly at infinity excludes it, since \(|M(\Re U,\Im U)^t|\) stays bounded below there. One nonzero realization by two entire bounded Helmholtz fields likewise excludes it for a nonempty \(K\). It would extend \(U\) entirely, so its entire outgoing correction would vanish and the plane would have zero trace on \(\partial K\). At a double eigenvalue these criteria reject the fixed pair outright. At larger multiplicity one must exclude every eligible two-plane. An actual scattering pair determines a particular critical realization with the same phase ratio all the way to infinity. The singularity-type tests of the earlier note imposed an entire scalar quadrature or a separate entire standing-wave zero wall. [Standing-wave and continuation test](25-native-continuation.md)

## Unoriented current lines determine an entire physical column

Let \(U_i=e^{ikd_i\cdot x}+w_i\) be single-plane totals of nonempty sound-soft obstacles, with unit incoming amplitudes. Suppose \(J_{U_1}\wedge J_{U_2}=0\) on any open patch of the unbounded common exterior. The wedge vanishes throughout that component by real analyticity. At infinity \(J_{U_i}\to k d_i\), so \(d_2=\eta d_1\) with \(\eta=\pm1\). Write \(d=d_1\) and use the far real phases

\[
 \theta_i(x)=kd_i\cdot x+\Im\log(1+e^{-ikd_i\cdot x}w_i(x)).
\]

Their gradients are parallel and \(\partial_d\theta_1>k/2\) outside a large ball. Write \(x=y+td\), \(y\perp d\), and fix a transverse unit vector \(v\). On the transverse half-space \(y\cdot v>R\), for every \(|h|<1\) the equation \(\theta_1(y+t d)=h\) has a unique smooth solution \(t=t(y,h)\). Existence follows by the uniformly bounded difference \(\theta_1-kt=o(1)\) and strict monotonicity. The level graph is connected and \(\theta_2\) is constant along it. Along any transverse ray in this graph escaping to infinity, \(t(y,h)\to h/k\) and \(\theta_2\to\eta h\). Thus \(\theta_2=\eta\theta_1\) on an open far region.

Apply (1) to \(T=U_2\) if \(\eta=1\), and to \(T=\overline{U_2}\) if \(\eta=-1\). Near infinity the incident coefficients identify the real factor as one. In the second case \(w_1=\overline{w_2}\) would satisfy both radiation conditions, forcing both to vanish. A plane never vanishes on a nonempty soft wall. This leaves only \(d_2=d_1\) and \(U_2=U_1\) on the unbounded common exterior. In particular, at known \(k,d\) the current *line field* on an open common patch has the same finite family of physical generators as the full complex far field, even though neither the speed nor the orientation of the current was recorded. This assertion for comparing candidates requires the patch to belong to the common exterior reaching infinity. It does not identify fields from unrelated bounded overlap components. [Finite-list theorem](../../finite_list_short.tex)

There is also a formula for the actual column from the current direction on remote rays. Normalize \(w(r\omega)=r^{-b}e^{ikr}(f(\omega)+O(1/r))\), \(b=(n-1)/2\). Let \(L=J_U/(d\cdot J_U)\), determined by the unoriented line wherever the denominator is nonzero. It is nonzero near infinity. For \(s_\omega=\omega-(\omega\cdot d)d\ne0\), put \(\lambda=k(1-\omega\cdot d)>0\). Expansion of the two incident–scattered cross terms gives

\[
 J_U(r\omega)=kd+k(\omega+d)r^{-b}\Re(f(\omega)e^{i\lambda r})
                   +O(r^{-b-1}+r^{-2b}).
\]

After division and averaging the beat frequency one obtains

\[
 f(\omega)=\lim_{R\to\infty}\frac2R\int_R^{2R}
     r^b\frac{(L(r\omega)-d)\cdot s_\omega}{|s_\omega|^2}
                         e^{-i\lambda r}\,dr .                            \tag{2}
\]

The conjugate exponential averages to zero. Angular continuity recovers the two omitted directions. In particular where \(f(\omega)\ne0\) the transverse tilt \((L(r\omega)-d)\cdot s_\omega\) takes both strict signs arbitrarily far out. This gives a further **fixed-pair doublet exclusion**. If the current direction of the chamber basis \(J_{p,q}=p\nabla q-q\nabla p\) agrees on an open chamber ball with the line of a nonzero real polynomial vector field \(P(x)\), the two-plane cannot be physical. At a match \(J_U\wedge P=0\) extends to infinity by analyticity. On an open dense set of rays \(P(r\omega)\) is not identically zero. There, after its finitely many zeros, its direction approaches the incident direction line and \(L=P/(d\cdot P)\). Its scalar tilt is rational in \(r\), and so is either zero or eventually of fixed sign. The nonempty soft wall gives a nonzero analytic \(f\), nonvanishing on an open set, contradicting the sign test there. A rational vector field on the starting ball is covered by clearing denominators. The same reasoning permits any analytic continuation of the chamber current direction shown to have an eventually one-signed transverse tilt on an open cone. It tests the direction of one current computed from the chamber eigenspace, without requiring an entire Helmholtz realization of either eigenfunction.

In fact **each individual quotient \((J_U\cdot e)/(J_U\cdot d)\) for \(0\ne e\perp d\) is transcendental over \(\mathbb R(x_1,\ldots,x_n)\)** on every open fluid patch where it is defined. Write this quotient as \(g\). The expansion above makes it take alternating strict signs arbitrarily far out on each ray with \(e\cdot\omega\ne0\), \(\omega\ne\pm d\) and \(f(\omega)\ne0\), and hence have infinitely many zeros there. In particular \(g\) cannot vanish identically on any open patch. Suppose a nonzero polynomial \(P(x,t)\) satisfies \(P(x,g)=0\) locally. Divide out the highest power of \(t\) that divides \(P\). The new identity still holds on an open subset and \(P(x,0)\) is a nonzero polynomial. Clear powers of \(J_U\cdot d\) and continue the real analytic identity through the connected native exterior. Along an open family of rays with the preceding strict signs every zero of \(g\) now forces \(P(r\omega,0)=0\). Thus \(P(r\omega,0)\) vanishes identically in \(r\) for an open set of directions, contradicting \(P(x,0)\ne0\). Accordingly just **one algebraic transverse quotient** of the chamber current on one interior ball excludes a fixed pair at a doublet. If \(J_{p,q}\cdot d\) vanishes on the whole ball instead, that itself contradicts the nonzero physical downstream limit.

For example, take a concentric annulus whose eigenspace at \(k^2\) is exactly the first angular doublet, achievable at any prescribed \(k\) by choosing a small radius ratio and dilating. Its real basis is \(R(r)\cos\theta,R(r)\sin\theta\). On a ball where \(R\ne0\), its current is \(R(r)^2(-x_2,x_1)/r^2\), and the transverse quotient is a ratio of linear polynomials for every \(d\). Thus the single quotient excludes the two physical disks at their exact double eigenvalue, even though they have an exactly matching smooth incident wave with two independent native quadratures. [Construction of the first annular doublet](19-tail-range.md)

## A fourth-order version on a planar Dirichlet arc

For this local statement take an analytic common zero arc of \(U,T\) and analytic Helmholtz germs on its fluid side extending through the arc. The outer wall of a strict smooth planar nesting is analytic on a physical match because it lies in the smaller obstacle's regular fluid. With signed normal distance \(r\) to the arc and arclength \(s\), assume

\[
                        \Im(T\overline U)=o(r^4)
\]

on all the normal rays through an open arc. Then \(T=cU\) locally and on every common connected continuation, provided the two real quadratures of \(U\) are independent. Here the boundedness of \(T\) at infinity is unnecessary.

On a smaller arc take \(q=\partial_rU|_{r=0}\ne0\). Such arcs exist by Cauchy uniqueness. The coefficient of \(r^2\) in the product gives \(\partial_rT=hq\) with \(h\) real. Normal coordinates give the expansion of any Dirichlet germ \(W\) as

\[
 W=rq_W+r^2 A q_W+r^3(B q_W-\partial_s^2q_W/6)+O(r^4),
\]

where \(A,B\) are real geometry and frequency functions common to both fields. Indeed the tangential Laplacian of the vanishing trace is zero in the equation at \(r=0\). Differentiating once in \(r\) gives the tangential arclength Laplacian of the conormal, with the remaining terms real multiples of that conormal. The cubic product coefficient is real automatically. The quartic imaginary coefficient equals

\[
                -\tfrac13 h'(s)\Im(q'(s)\overline{q(s)}).
\]

The conormal phase cannot be constant on any open subarc. Otherwise a nonzero real quadrature would have both zero Dirichlet and Neumann data there, contrary to independence. On the nonvanishing conormal arc its phase derivative is therefore nonzero on a dense open set. Hence \(h'=0\), and the zero Cauchy data of \(T-cU\) complete the proof. Order four is sharp for local germs. On an arc where the conormal phase derivative is nonzero, prescribe \(T=0\) and \(\partial_rT=h(s)q(s)\) with a nonconstant real analytic \(h\) of nonzero derivative. Analytic Cauchy existence gives all lower imaginary coefficients zero and the quartic coefficient nonzero. In higher dimensions the corresponding quartic coefficient contains \(\nabla_\Gamma h\cdot\nabla_\Gamma\arg q\), which permits variation in independent tangential directions.

## Two genuine nested walls with two different bounded realizations

In dimension \(n\ge4\) choose two consecutive positive zeros \(a,b\) of \(Y_{2+(n-2)/2}(kr)\), in radial distance, and put \(R(r)=r^{-(n-2)/2}Y_{2+(n-2)/2}(kr)\). The two degree-two spherical harmonics

\[
            P(\omega)=(\omega_1+i\omega_2)\omega_3,\qquad
            Q(\omega)=(\omega_1+i\omega_2)\omega_4
\]

are restrictions of homogeneous harmonic polynomials. On the exterior of the smaller ball define \(T_P=R(r)P(\hat x)\) and \(T_Q=R(r)Q(\hat x)\). Both vanish on the two whole spheres and both have independent real quadratures on every open subset. Their incoming fields have smooth densities and both have nonzero scattered fields. Indeed write \(Y_\nu=iJ_\nu-iH_\nu^{(1)}\) in the radial factor to obtain an entire regular incident mode and a nonzero outgoing mode in each case. For each of these two illuminations the full far field agrees between the two balls. [Bessel zeros and recurrence](https://dlmf.nist.gov/10.21)

Everywhere in the native fluid \(\Im(T_P\overline{T_Q})=0\). Their real multiplier where both are nonzero is \(\omega_4/\omega_3\), so they are linearly independent as bounded Helmholtz solutions even with both Dirichlet walls imposed. This fails the one-dimensional phase-ratio test above for the real two-plane spanned by the quadratures of \(T_P\). It demonstrates the role of a single traveling-wave asymptotic on a strictly nested physical pair.

At a general buried one-plane match the common zero walls alone do not give a second bounded realization of the phase ratio, or the fourth-order boundary alignment of a proposed independent field. The arguments above leave that implication open.

# Four-dimensional bodies with a finite Laurent meridian

Use coordinates $(x,y)\in\mathbb R\times\mathbb R^3$. Suppose the planar Jordan solid $K$ is symmetric about the real axis and its exterior map
$$
             f(w)=a w+a_0+\sum_{j=1}^m b_j w^{-j},\qquad a>0,
$$
is regular and injective on the closed unit exterior, including infinity. Its coefficients are real by reflection and uniqueness of the normalization. Put
$$
                   D=\{(x,y):x+i|y|\in K\}.
$$
At intersections with the real axis the rim is perpendicular to the axis by regularity and symmetry, with a local even analytic graph for $x$. Thus the resulting boundary is analytic there as well. The exterior is connected by symmetry and planar path connectedness.

**Theorem.** For every $k>0$ and every pair of distinct prescribed directions $d_1,d_2$ on the unit sphere in $\mathbb R^4$,
$$
    u^\infty_D(\hat x,d_j,k)=u^\infty_{D'}(\hat x,d_j,k)
       \quad\text{for all }\hat x,\quad j=1,2
                     \quad\Longrightarrow\quad D'=D
$$
for every admissible sound-soft competitor with connected exterior. No symmetry of $D'$ is assumed. For instance one can take $f(w)=w+\epsilon/w^m$ for any $m\ge2$ and real $0<|\epsilon|<1/m$. The derivative is nonzero on the closed exterior and the negative-power term has Lipschitz constant at most $m|\epsilon|$ there by factoring a difference of powers.

A direction with nonzero transverse component suffices alone by [the nonaxial theorem](../scratchpad/soft-rotational-obstacles-all-rivals.md). We prove the assertion for the two axial directions. The reduction below uses [the four-dimensional array argument](four-dimensional-axial-arrays.md), [the Laurent proof](two-prescribed-waves-for-every-finite-laurent-exterior.md) and [the higher order density estimate](a-density-bound-for-a-higher-order-center.md). We give the changes in the proofs, in particular at the angular integral where the simple pole argument alone would be insufficient.

## 1. Two planar fields and the axis

As in Section 1 of the four-dimensional array argument, every transverse rotation of $D'$ has the same first far field. The orbit is connected and finite by the sound-soft finite list theorem, so $D'$ is rotationally invariant. Take meridian sections with signed transverse variable $r$. These are $C^2$ with connected exterior. A boundary point on the axis has axial normal and thus an axis segment cannot be a wall. For each axial total field $U_\pm$ the function $2irU_\pm(x,r e)$ for a fixed unit $e\in\mathbb R^3$ satisfies the planar Helmholtz equation, is odd in $r$, and has an outgoing scattered part in the plane. Indeed the radial term $2\partial_r/r$ disappears on multiplication by $r$, and the four-dimensional scattered field decays as the distance to the power $-3/2$ with the differentiated outgoing expansion. The odd solution extends across the fluid axis by smoothness. The fields of the two solids coincide in the unbounded common exterior by Rellich's lemma.

Translate $x$ to put $f(1)$ at zero and remove the corresponding constant incident phases. Write $X=x+ir,\ Y=x-ir$ after this translation. Call the two resulting planar total fields $V_+,V_-$. With $\alpha=ik/2$ and $p=k^2/4$ their incident terms are
$$
                       (X-Y)e^{\pm\alpha(X+Y)}.                         \tag{1}
$$
The equation in independent complex variables is $V_{XY}=-pV$. We also continue the physical conjugates. In particular
$$
                              W=V_++\overline{V_-}                       \tag{2}
$$
on the physical slice has zero incident term. It is nonzero as a solution. Otherwise the scattered field for $V_+$ would satisfy both radiation conditions, hence vanish, contrary to (1) on the rim away from the axis.

Use $t=e^{-z},\ u=e^{-v},\ X=f(e^z)-f(1),\ Y=f(e^{-v})-f(1)$ as in the Laurent proof. We may assume $b_m\ne0$, $m\ge1$, since the disk gives a ball. The centered continuation and the simultaneous period $(2\pi i,2\pi i)$ apply unchanged. The continuation uses the analytic wall identity, the mixed equation and exterior traces. The linear factor in (1) preserves analyticity and the growth estimates on compact paths. If the solids differ, Section 1 of the Laurent proof supplies a real common zero arc with $\Re z\ne0$ and $v=-\bar z$. It can be taken away from the axis since the meridian competitor cannot contain an axis segment in its boundary. In the inner-contact case this applies in a regular local chart of the continued map. Take the same normalized complex curve over the two thrice punctured parameter spheres as there. In particular $X-Y$ is **not identically zero** on it.

We explain the change at the two direct exterior ends, where $t$ approaches zero and $u$ infinity. In the region $|X|,|Y|$ large, use the exterior layer. The reflected source point interchanges its two complex coordinates and the density changes sign by the oddness of $V_\pm$ and the incident terms. On any determination the kernel uses
$$
                      (X-\zeta)(Y-\bar\zeta)
$$
with the same extra logarithmic turn for every bounded source point $\zeta$. Indeed, take the logarithms as $\log X+\log Y+\log(1-\zeta/X)+\log(1-\bar\zeta/Y)$ with the last two on their small branches. In these exterior charts all accesses are generated by turns, since only zero and infinity are deleted for actual continuation. The layer is zero at $X=Y$ for every turn, by pairing the two sources. This also holds for the incoming conjugate layer. Consequently one can divide the field by $X-Y$ here. The quotient vanishes on our curve, including at its isolated intersections with $X=Y$, by continuation along the curve.

In particular if $XY>0$ and $|X/Y|$ stays in a compact subinterval of $(0,\infty)$, the scattered contribution to this quotient is bounded by
$$
                         C(1+|z-v|)|XY|^{-1/4}.                          \tag{3}
$$
For $|X-Y|\ge1$ this follows from the layer estimate of Section 2 of the Laurent proof. For $|X-Y|<1$, vary $X$ in a disk of radius two about $Y$. The square root of the kernel argument on the initial branch remains within bounded distance of a large positive real number up to sign. The same Hankel estimates hold there for the undivided layer, with the same linear cost in turns. Use the maximum principle on the divided layer. This proves (3). The two divided incident terms have reciprocal moduli.

When one coordinate greatly exceeds the other in modulus, $|X-Y|$ is at least a fixed fraction of the larger modulus. The signed growth argument of the Laurent proof then applies directly to (1). These two facts give both angular tests of Section 2 there and exclude common singular mass at the two direct ends by Section 3 there. In the latter argument the unbounded ratio case uses signed growth, and in the bounded ratio case the selected point has $XY>0$ and $|z-v|=O(R)$ at logarithmic height $R$. Thus (3) tends to zero.

## 2. The two ends over the parameter zero

We show that the measure of a horizontal lift over $t=0$ has density at most one relative to that of a vertical lift over $u=0$ on common singular mass. Use the notation of the higher order density estimate, so $q$ is the ratio relative to the **physical** vertical measure, which is $m$ times the parameter measure. We need $q\le1/m$.

The trace bounds (2) of that estimate at these ends hold with $X e^{\alpha X}$ as horizontal incident trace, and vertical log growth exponent $\rho=(m+1)/(2m)$. The same applies with $-\alpha$. The horizontal scattered trace has the usual square root bound by the outgoing representation. The ordered primitives for the vertical trace follow paths of lengths $O(1+n+|Y|^{1/m})$ and $O(1+n+|Y|)$ with $n$ compact turns. The polynomial factor in the input changes the positive logarithm by at most $O(\log(2+n+|Y|))$ on these paths, absorbed in the original bounds. These estimates hold also for $m=1$, then with $\rho=1$. At $q>1$ the fixed disk rotation of Section 2 there gives a signed real exponent of size at least $c|X|$ while $|Y|=o(|X|)$. The factor $X-Y$ is comparable to $X$ in modulus and the subtracted remainder costs $o(|X|)$ in positive logarithm. This proves the desired inequality already for $m=1$.

Suppose $m\ge2$. In the angular amplitude of Sections 3–4 of that proof the new incident contribution is
$$
           \int_0^\infty e^{-\zeta X'}\,d(X'e^{\alpha X'})
                            =\frac{\zeta}{(\zeta-\alpha)^2} .              \tag{4}
$$
Initially use a ray of convergence and then continue. Equivalently differentiate the horizontal trace contribution for $e^{aX'}-1$ in $a$ at $a=\alpha$. This is a formula for the chosen trace and requires no measured derivative with respect to incidence. The same differentiation gives the finite contour formula (8) of [the opposite-wave argument](opposite-waves-for-rational-exteriors.md) with (4) in place of its simple pole.

For $1/m<q<1$ the proof of Section 3 of the higher order density estimate works with
$$
             \mathcal B(y)=(e^y-\alpha)^2\mathcal A(y)
$$
entire and equal to $\alpha$ when $e^y=\alpha$. The growth bound (6) there is unchanged after increasing constants, since the additional factor contributes at most $O(1+|\Re y|)$ in positive logarithm. The additional logarithmic derivative away from the poles is bounded on the boxes $\Re y\ge c_0R-O(1)$, as is its derivative. The constants in the angular estimate (5) there absorb polynomial factors, and its exponent and the displacement margins are unchanged. Thus the moving saddle and the weighted area contradiction apply.

For $q=1$ the same change in $\mathcal B$ works in the side circle selection of Section 4 there. For a bounded limiting ratio the chosen sign keeps the pole a fixed distance from the angular interval. For an unbounded ratio the denominator is bounded away from zero. The Jensen count and the lower bounds use the same nonzero value of $\mathcal B$ at the center of the Jensen disk. The extra factor in passing back to the amplitude costs $O(1+|\Re y|)$ in log modulus and bounded logarithmic derivative there. This gives the two consecutive fixed determinations of (5) of the opposite-wave argument.

We verify the final comparison at these determinations. Write $T=2\sqrt{-pXY}\to+\infty$ with the chosen sign, $s=T/(2X)\to s_0\ne0$ and $\delta=\log(s/s_0)\to0$ on the chosen lift. The amplitude for $W$ is entire in the logarithmic variable by cancellation at the horizontal end and the sublinear growth exponent $\rho<1$ at the vertical end. Call it $D_n$ as in (6) of the opposite-wave argument. Suppose $D_n$ is nonzero.

* For an admissible sign $a=\pm\alpha$ with $P_a=1-(a/s_0+s_0/a)/2\notin\{0,2\}$ and $[0,P_a]$ avoiding 2, use the comparison in Section 2 there. Under $v'=1-\cos\theta$ the angular integral for (4) has a double pole at $P_a(\delta)=1-(a/s+s/a)/2$. Exactly one inverse angle contributes, with nonzero derivative, so its double coefficient including the integration weight is nonzero. In the difference of the two auxiliary contours the residue of the weighted integrand is
$$
                 e^{-T P_a(\delta)}\big(C_1(\delta)-T C_2(\delta)\big),
                 \qquad C_2(0)\ne0 .
$$
Here the auxiliary $T$ runs on the test ray of that comparison. The coefficients are holomorphic near zero. Thus the residue has the same log modulus $-|P_a||T|+O(\sqrt{|T|}+\log|T|)$ there. The paired amplitude for $W$ has no pole on this segment. All local implicit-root and contour estimates of [the two-integral comparison](different-poles-of-the-two-angular-integrals.md) preceding the residue use holomorphy on fixed tubes avoiding the pole, which still holds. This gives the same contradiction.
* The sign and contour choices 1–3 of the opposite-wave argument are unchanged. In choice 4, $a/s_0>1$ real, shrinking the contour in (4) contributes the residue $(X+pY/a^2)e^{aX-pY/a}=(X-Y)e^{a(X+Y)}$. Here $Y/X=(s/a)^2$ stays away from one and the real exponent exceeds $(1+c)T$. This cannot be canceled by the remaining circle and the two sublinear traces.
* At $s_0=a$, the opposite sign is regular at the saddle and its amplitude is nontrivial by its pole elsewhere. Its exponentially small integral implies $\sqrt T\,\delta\to b\in\mathbb R$ along a subsequence by the Hermite calculation (10) there. In the contour formula for (4) use $\zeta=s\exp(A/\sqrt T+i\theta)$ with $A>|b|+2$. Divide its contribution by $e^T\sqrt T$ and set $l=\sqrt T\,\theta$. The limit is
$$
      \frac1{2\pi a}\int_{\mathbb R}
         \frac{e^{(A+il)^2/2}}{(A+b+il)^2}\,dl
       =\frac1{a\sqrt{2\pi}}\int_0^\infty t e^{-bt-t^2/2}\,dt\ne0.        \tag{5}
$$
Indeed $\zeta/[T(\zeta-a)^2]$ is uniformly bounded on the contour by the radial gap and tends to $1/[a(A+b+il)^2]$. The normalized exponential is bounded by $Ce^{-c l^2}$ by the cosine inequality. The last identity uses the Laplace integral of the squared reciprocal followed by the Gaussian Fourier integral. The remaining sublinear traces contribute only $O(e^T/\sqrt T)$ before normalization, a contradiction.

Thus both consecutive $D_n$ vanish identically. Section 3 of the opposite-wave argument forces $W=0$: the two shifts give periodicity of the two logarithmic transforms, and the two contour integrals can be taken to infinity and zero respectively. The tail estimates (13) there survive $e^{C t^\rho}$ in place of $e^{C\sqrt t}$ since $\rho<1$. This contradicts (2) and finishes the density comparison. Exchanging the two coordinates gives the corresponding inequality at infinity, since $f$ is real and the field is odd under this exchange.

## 3. The two levels are impossible

We now have all the inputs to Sections 2–5 of the Laurent proof. In particular its estimate (8) holds with the polynomial trace factor by the bounds in Section 2 above. In the reverse region of (7) there, $|Y|=o(|X|)$ as $h$ grows after the constant is chosen large, so the factor $X-Y$ does not weaken the comparison. The signed sum estimate, transfer of singular measures and Hardy space argument use no other field properties. They force $l=z-v$ constant on the normalized curve. Its real value on the original arc yields two distinct circular zero levels for $V_+$.

Shift the smaller logarithmic radius to $s=0$, rescaling the map as in the Laurent proof. Call the other endpoint $L>0$ and retain the coefficient names for the rescaled Laurent map. The continued total field $V$ is periodic in $\theta$ for $w=e^{s+i\theta}$ and satisfies
$$
     (\partial_s^2+\partial_\theta^2+k^2|w f'(w)|^2)V=0,\qquad
     V(0,\theta)=V(L,\theta)=0,\qquad |V(s,\theta)|\le C e^s\quad(s\ge0).
$$
The bound follows from the physical incident term outside a compact cylinder and continuity on the cylinder. We address this growth explicitly.

For $m\ge2$ apply [the Fourier commutator proof](../scratchpad2/finite-level-commutator.md) to a nonzero real quadrature. In its exterior barrier comparison only, replace $w_n$ by $e^{-(s-L)}w_n$ for $s\ge L$. This bounds the new unknowns uniformly, preserves the zero at $L$ and leaves the derivative there unchanged. The left operator becomes $-(\partial_s+1)^2+n^2$. On the barrier of that proof the new relative error after division by $n^2$ is $-2\psi'/n-1/n^2$, uniformly $o(1)$. At a positive maximum of the modulus defect its first derivative vanishes, so the first derivative term adds nothing and the diagonal loses just one. Thus the uniform defect contraction still holds. For the derivative estimate on $[L,L+1/n]$ return to the original equation, since the extra factor is at most $e^{1/n}$. This gives exactly (2) of that proof. Its compact interval estimates and commutator are unaltered and give a contradiction.

For $m=1$ the coefficient separates as
$$
     |w f'(w)|^2=a^2 e^{2s}+b_1^2e^{-2s}-2ab_1\cos(2\theta).
$$
Expand in eigenfunctions of the periodic self-adjoint operator $-\partial_\theta^2+2k^2ab_1\cos(2\theta)$. Any eigenvalue above $\max_{[0,L]}k^2(a^2 e^{2s}+b_1^2e^{-2s})$ gives zero radial coefficient by integration by parts with the two zero traces, hence zero for all $s$ by ODE uniqueness. Only a fixed finite-dimensional angular space remains. But $e^{-s}V(s,\cdot)$ tends weakly to zero in $L^2$ as $s\to\infty$ and has norm bounded away from zero. Indeed its incident part is a constant phase times
$$
        2i(a-b_1 e^{-2s})\sin\theta\,
                        e^{ik(a e^s+b_1 e^{-s})\cos\theta}.
$$
Use the Riemann–Lebesgue lemma after the change of variable $\cos\theta$ on the two half-circles. The outgoing contribution after scaling tends uniformly to zero. This is impossible in a fixed finite-dimensional space. The theorem follows.

**What worked.** The axis factor cancels in the two exterior estimates after reflection of the sources. At the other pair of ends it produces a second-order pole whose Gaussian integral is still nonzero. The exterior Fourier comparison permits the linear growth of the new incident field.

**What needed correction.** A lower bound for the two undivided incident terms would fail on the axis. A bounded-field hypothesis on the full half-cylinder would also fail. The reduction uses three transverse dimensions and does not give the axial theorem for ordinary three-dimensional solids. [Checks](check_axial_laurent.py) cover the radial equation, pole, Gaussian identity, shifted barrier and angular coefficient.

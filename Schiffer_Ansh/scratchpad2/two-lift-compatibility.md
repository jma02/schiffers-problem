# Every algebraic arc of a one-wave rival of a Laurent obstacle lies on a conformal circle level

For a planar sound-soft obstacle with a regular univalent finite Laurent exterior map of negative degree at least two, every matching semialgebraic rival is a single regular circle level of that same map, for every prescribed wave. No optional oval may carry even one algebraic arc. Sections 1–4 and 6 establish the needed restrictions at infinity on the measured regular wave. Sections 5, 7 and 8 turn them into the obstacle result.

Fix a planar sound-soft obstacle and one incident traveling plane with positive frequency. Denote its full complex far-field column by \(F\), and write \(Z=x_1+ix_2,\ W=x_1-ix_2\) as independent complex characteristics. Consider the entire wave
\[
 P(x)=\int_{S^1} F(\omega)e^{ik\omega\cdot x}\,d\omega .
\]
If \(P\) vanishes on a germ of a complex curve on which **both** \(Z\) and \(W\) have poles in a local uniformizer, then those pole orders are **equal**. At an equal-order end, put \(\xi_0=\lim\sqrt{Z/W}\). The complex angular continuation of \(F\) vanishes at **both** \(\xi_0,-\xi_0\), with \(\xi=e^{i\theta}\) as angular coordinate. In particular neither can be the incidence direction.

The result needs only a nonzero compact-source Bessel potential
\[
 P(Z,W)=\int J_0\big(k\sqrt{(Z-y)(W-\bar y)}\big)\,d\mu(y),
 \tag{1}
\]
up to a fixed nonzero factor, where \(\mu\) is a finite complex measure of compact support in the plane. The measured wave has this form by the Dirichlet far-field representation with the physical conormal as density. Its nonvanishing follows from Rellich, nonvanishing of the incident wave on the wall, and injectivity of the Herglotz transform. The forward amplitude is nonzero by the optical theorem. The angular conclusion for (1) uses the angular Fourier transform of \(\mu\) at frequency \(k\).

## 1. From a regular zero to two radiating zeros

Use a double cover of the local parameter if necessary. Thus \(R=k\sqrt{ZW}\) and \(\xi=k Z/R\) are meromorphic, with \(R\) having a pole. Put \(R_y=R\sqrt{(1-y/Z)(1-\bar y/W)}\), using the branch close to one. The compact-source outgoing and incoming layers obtained by replacing \(J_0\) in (1) by \(H_0^{(1)}\) and \(H_0^{(2)}\) are single valued on this punctured parameter disk. Indeed every \(R_y\) has the same winding on each loop. The logarithmic jumps of the layers are therefore multiples of (1), zero by hypothesis. The two layers are negatives of one another.

On the right half-plane in \(R\), take the corresponding near-right determinations of \(R_y\). By the fixed-order Hankel asymptotic the outgoing and incoming layers are bounded respectively by
\[
 C|R|^{-1/2}\exp\big(\mp\Im R + C(|\xi|+|\xi|^{-1})\big).
\]
Here \(|R_y-R|=O(|\xi|+|\xi|^{-1})\). On the other half-plane use \((-R,-\xi)\), since a common half-turn of the arguments again changes each layer by a multiple of (1). The logarithm of the outgoing modulus is bounded above by \(-|\Im R|+o(|R|)\) uniformly, since both coordinates tend to infinity. Its mean on a parameter circle of radius \(\rho\) is at most \(-c\rho^{-b}\) for small \(\rho\), with \(b>0\) the pole order of \(R\). For a nonzero holomorphic function on a punctured disk the mean log modulus is convex in \(\log\rho\), so has an affine lower bound there by a supporting line at a fixed interior radius. This contradiction proves that **both layers vanish identically**. [Hankel logarithm](https://dlmf.nist.gov/10.8.E2) · [Large arguments](https://dlmf.nist.gov/10.17)

At equal pole orders one can let \(R\) tend to positive real infinity on a chosen inverse branch. Then
\[
 R_y=R-\tfrac k2(y/\xi+\bar y\xi)+O(|R|^{-1}).
\]
Taking the two leading Hankel amplitudes gives the two asserted angular zeros.

## 2. An angular expansion at an unequal end

After interchanging the characteristic coordinates and reflecting the sources if necessary, assume \(\xi\to\infty\). Choose a local coordinate \(t\) vanishing at the end with \(\xi=t^{-a}\), \(a\ge1\), so \(R\) has pole order \(b>a\). The outgoing and incoming expansions with **the same** coefficients are
\[
 \sum_{n\in\mathbb Z} c_n \xi^n H_{|n|}^{(1,2)}(R),
 \qquad c_n=\int J_{|n|}(k|y|)e^{-in\arg y}\,d\mu(y),
 \qquad |c_n|\le C B^{|n|}/|n|!.
 \tag{2}
\]
At the origin the integrand is interpreted by continuity. This is [Graf's addition formula](https://dlmf.nist.gov/10.23.E7) first on the physical exterior and then by holomorphic continuation. For the latter, the convergence estimates below apply whenever \(\max(|\xi|,|\xi|^{-1})/|R|\) is sufficiently small and \(\Re R\ge0\), a region accessible by first changing \(R\) at fixed unit angular coordinate and then varying \(\xi\). These estimates also allow local continuation at the edges of the half-plane by the fixed-order asymptotic. The coefficients cannot all be zero, by the regular Bessel addition formula in (1).

Normalize the outgoing multiplier by
\[
 h_j(z)=\sqrt{\pi z/2}\,e^{-i(z-\pi j/2-\pi/4)}H_j^{(1)}(z),\quad j\ge0 .
\]
Its incoming counterpart is \(h_j^\#(z)=\overline{h_j(\bar z)}\). For \(\Re z\ge0\), \(|z|\) large, the fixed orders 0 and 1 are uniformly bounded. The [three-term recurrence](https://dlmf.nist.gov/10.6) gives
\[
 h_{j+1}=h_{j-1}+2ijh_j/z,\qquad
 |h_j(z)|\le C(1+2j/|z|)^j ,
 \tag{3}
\]
and the conjugate estimate holds for the incoming multiplier. Put \(d_n=(-i)^{|n|}c_n\). On \(\Re R\ge0\) the zero equation is \(\sum d_n \xi^n h_{|n|}(R)=0\). On \(\Re R\le0\) use the incoming expansion at \((-R,-\xi)\), giving \(\sum d_n\xi^n h_{|n|}^\#(-R)=0\). In particular the factors \(d_n\) match in these two equations.

## 3. Analytic multipliers with controlled consecutive ratios

On \(|t|=\rho\) let \(r=\rho^{-a}\) and \(N=\lceil A r\rceil\) for a sufficiently large constant \(A\). On the wider annulus \(\rho/2\le |t|\le2\rho\), write \(M=\min |R(t)|\). Then \(N/M\to0\). We construct nonvanishing holomorphic multipliers \(E_j(z)\) for \(|z|\ge M,\ 0\le j\le N\), with the following uniform properties as \(\rho\to0\):
\[
 \begin{split}
 |E_j|+|E_j^{-1}|&\le e^{o(N)},\qquad
 E_{j+1}/E_j=1+o(1)\quad(j<N),\\
 h_j(z)&=E_j(z)+O(e^{-2N})\quad(\Re z\ge0),\\
 h_j^\#(-z)&=E_j(z)+O(e^{-2N})\quad(\Re z\le0).
 \end{split} \tag{4}
\]
The bound on ratios is important. In this regime \(j^2/|z|\) need not be small, so replacing every \(h_j\) by 1 is unjustified.

The normalized Bessel equation is \(h''+2ih'=(j^2-1/4)z^{-2}h\). For the formal logarithmic derivative \(g=\sum_{\ell\ge2}g_\ell z^{-\ell}\), comparison in \(g'+2ig+g^2=(j^2-1/4)z^{-2}\) gives
\[
 2ig_2=j^2-1/4,\qquad
 2ig_\ell=(\ell-1)g_{\ell-1}
       -\sum_{u+v=\ell,\ u,v\ge2}g_u g_v\quad(\ell\ge3).
\]
Take \(L=8N\). For an absolute \(C_0\) sufficiently large and \(D=C_0(N+L+1)\), these equations give \(|g_\ell|\le .01 D^\ell/\ell^2\) for \(2\le\ell\le L+1\). Indeed the linear part in units of this upper bound costs at most \(2(L+1)/D\) and the quadratic part at most \(.005\cdot8\sum_{v\ge1} v^{-2}\), splitting the convolution at the midpoint. Set
\[
 E_j(z)=\exp\left(-\sum_{\ell=2}^{L+1}
                 g_\ell z^{1-\ell}/(\ell-1)\right).
\]
On \(|z|\ge M/2\) the logarithm is \(O(D^2/M)=o(N)\) and its derivative \(O(D^2/M^2)=o(1)\). The expansion of \(E_j\) through order \(L\) is the unique formal solution of the normalized Bessel equation with constant coefficient one. The formal identities
\[
 E_{j+1}=E_{j-1}+2ijE_j/z,\qquad
 E_{j+1}=E_j+i(j+1/2)E_j/z-i E'_j
\]
therefore hold through order \(L\) (the first for \(j\ge1\)). These follow also by the fixed-order Hankel expansions and derivative identities at each integer order. Cauchy's estimate in \(1/z\) on \(|z|=M/2\) bounds both remainders on \(|z|\ge M\) by \(O(2^{-L}e^{o(N)})\). The second identity proves the ratio claim. Conjugating and negating the argument leaves \(E_j\) invariant in the sense \(E_j^\#(-z)=E_j(z)\), by the recurrence for \(g_\ell\).

For clarity, the initial errors in orders \(0,1\) have exponential accuracy even on the imaginary axis. The formal polynomial through order \(L\) there has coefficients \(a_0=1\),
\[
 2i(\ell+1)a_{\ell+1}
      =(\ell(\ell+1)-j^2+1/4)a_\ell .
\]
Thus \(|a_L|\le C^L L!\) for \(j=0,1\). Its residual in the normalized equation has modulus at most \(C^{L+1}(L+1)!|z|^{-L-2}\). For the error tending to zero along \(z+s,\ s\to+\infty\), invert \(\partial_s^2+2i\partial_s\) with the terminal Volterra kernel \((e^{2iu}-1)/(2i)\), \(u\ge0\), of modulus at most 1. This follows by integration or direct differentiation, since the error and its derivative tend to zero by the fixed-order Hankel expansion. The potential has integrated norm \(O(1/|z|)\) on the ray, by \(|z+s|^2\ge |z|^2+s^2\). The residual has integral bounded by \(C^{L+2}(L+1)!|z|^{-L-1}\), which is \(O(e^{-5N})\) as \(N/M\to0\). Absorbing the potential and adding the Cauchy remainder proves the initial estimates. Recurrence (3) propagates the errors and the exponentially small recurrence defects up to \(N\) with at most a factor \(O(N)\exp(O(N^2/M))=e^{o(N)}\). This proves (4).

## 4. Extraction through the varying radial multipliers

By (2) and (3), the sum of all normalized terms of orders \(j>N\) on \(|t|=\rho\) is bounded by
\[
 2C \sum_{j>N}\left[e B r(1/j+2/M)\right]^j=O(e^{-N})
\]
for fixed sufficiently large \(A\). The sum of absolute values of \(d_n \xi^n\) for the remaining terms is at most \(2C e^{Br}\). By increasing \(A\) once more, (4) and the two zero equations therefore give
\[
 \sup_{|t|=\rho}\left|\sum_{|n|\le N}d_n t^{-an} E_{|n|}(R(t))\right|
       =O(e^{-N}).
 \tag{5}
\]
Let \(m\) maximize \(|d_m|r^m\) among these indices. Divide by \(t^{-am} E_{|m|}(R(t))\) and take the constant Laurent coefficient on this circle. Multiplying the result by \(r^m\), the right side has modulus \(O(e^{-N+o(N)})\). The diagonal term has modulus \(|d_m|r^m\).

For the term at \(n\ne m\), take the same constant coefficient on the circle \(|t|=2\rho\) when \(n>m\), or \(\rho/2\) when \(n<m\). This is allowed since each term with the substitute multipliers is holomorphic on the whole annulus. One can replace \(E_{|n|}/E_{|m|}\) there by \(E_{|n|}/E_{|m|}-1\), because the constant coefficient of \(t^{-a(n-m)}\) is zero. Consecutive ratios in (4) thus bound its contribution after scaling by
\[
 |d_m|r^m\,2^{-a|n-m|}
      \left(e^{\epsilon_\rho |n-m|}-1\right),
 \qquad\epsilon_\rho\to0 .
\]
The two geometric sums cost \(o(1)|d_m|r^m\) in total. Consequently \(\max_{|m|\le N}|d_m|r^m=O(e^{-N+o(N)})\), impossible for any fixed nonzero coefficient. This proves the unequal-pole exclusion. Neither a uniformly small phase \(n^2/R\) nor an angular asymptotic restricted to a bounded set of complex angles suffices for this argument.

## 5. Consequences for the one measured wave on a Laurent obstacle

Let \(f(w)=a w+b_0+\sum_{\ell=1}^p b_\ell w^{-\ell}\), \(a b_p\ne0,\ p\ge2\), be a regular univalent exterior chart. On the normalized component of the algebraic lift \(Z=f(w), W=f^\#(v)\) of a proposed algebraic rival arc, start with the actual branch \(v=\bar w\) of a physical matching wall. Here \(f^\#\) denotes coefficient conjugation. The [logarithmic period test](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/algebraic-rivals-are-laurent-levels.md) gives either a constant product \(wv\) (a circle level) or \(P=0\) on the whole complex curve by continuation. Indeed a nonconstant meromorphic product has a zero or pole, winding around which changes the native trace by a nonzero multiple of \(P\). Both determinations are zero.

In the second case, at **every** pole of \(w\), the function \(v\) must have a **zero**, and its order must be exactly the pole order of \(w\) divided by \(p\). The same assertion holds with \(w,v\) interchanged. To see this, if \(v\) had finite nonzero limit, the [outer-characteristic estimate](../scratchpad/annular-double.md) bounds the native scattered wave by \(\exp(O(\sqrt{|Z|}))\) along a fixed parameter ray, while the incident exponential grows like \(\exp(c|Z|)\) on an appropriate ray. If both \(w,v\) had poles, the two characteristic coordinates would be on their native outer branches near infinity. The compact-source outgoing layer is zero there by §1. The native scattered field is that layer up to the constant normalization and possible periods, themselves zero on this curve. More explicitly, at two sufficiently large outer arguments the physical log-cover germ is obtained by continuing through the product of the two large exterior annuli, starting on the real exterior. Changes of logarithm determination there only add the measured Bessel period. A zero scattered trace cannot cancel the nonvanishing incident exponential. Thus \(v\) has a zero. As the pole order of \(f^\#(v)\) is then \(p\) times that order, §§1–4 give the claim.

In particular every pole of either lifted coordinate has order divisible by \(p\). At every such pole the finite nonzero limiting angular coordinate must be a common zero of \(F(\xi)\) and \(F(-\xi)\). These tests hold for an algebraic arc on **any** component, including an optional oval that need not itself generate the column. If no common complex angular zero exists, every such arc must instead be a circle level. An optional oval lying in the regular exterior of the principal component cannot be such a level when the principal component itself is a level. Indeed the inverse of that exterior parametrizes the whole oval regularly. A single level arc forces constant modulus on the oval by local analyticity of its physical zero branch, so the lifted oval would be a full circle. In the univalent principal exterior its filled physical interior would then contain the principal component, contrary to disjointness. [Principal and optional components](essential-cycles-and-optional-ovals.md)

## 6. The balanced branch has simple physical poles on its normalization

Here is a second restriction on the regular potential (1). On the normalization of an irreducible algebraic curve carrying a zero germ of \(P\), **every simultaneous pole of \(Z,W\) is simple in both coordinates**. This refers to the physical curve before the inverse lifts are adjoined.

By §§1–4 the orders are equal, so \(\xi\) is holomorphic and nonzero at this end. Put \(u=1/R\), \(x=\log(\xi/\xi_0)\) with the local logarithm zero at the end. As a function of \(u\), \(x\) has a convergent Puiseux expansion with zero constant term. By §1 both radiating layers vanish. Take \(R\) positive real tending to infinity along the branch, and divide each layer by its fixed order-zero leading Hankel factor. With \(D=\partial_x\), the two resulting zero identities have asymptotic expansions to arbitrary order
\[
 0\sim\sum_{j\ge0}u^j A_j^\pm(D) B_\pm(x),\qquad
 B_\pm(x)=\sum_{n\in\mathbb Z}c_n(\mp i)^{|n|}\xi_0^n e^{nx}.
 \tag{6}
\]
Here \(A_0^\pm=1\) and \(A_j^\pm\) is an even polynomial of degree \(2j\) with leading coefficient \((\pm i/2)^j/j!\). Indeed the fixed-order Hankel expansion of each summand in (2) gives exactly these polynomials by the coefficient recurrence in §3. For justification beyond fixed modes, first expand the compact-source order-zero kernels on any fixed closed annulus in \(\xi\). There \(R_y-R\) has a convergent expansion in \(1/R\) with bounded coefficients at each order, uniformly over the sources, and the fixed-order Hankel remainders are uniform. Each coefficient is holomorphic in \(\xi\) on the open annulus. Its individual Laurent coefficients are obtained by integrating the uniform expansion around the circle. By (2) these are precisely the fixed-mode coefficients just computed. This proves (6) with uniform remainders on a neighborhood of \(x=0\). Neither \(B_\pm\) is identically zero.

Consequently substituting the Puiseux series \(x(u)\) into (6) gives two formal series equal to zero coefficient by coefficient. Each \(B_\pm\) vanishes at zero, of some finite order \(m_\pm\ge1\). Write \(s=\sqrt{u}\). For either sign set \(m=m_\pm\). The lowest possible total degree in \(s,x\) is \(m\), with homogeneous polynomial at \(x=sX\) equal to the leading Taylor coefficient of \(B_\pm\) times \(s^m\) times
\[
 Q_m^\pm(X)=m!\sum_{j=0}^{\lfloor m/2\rfloor}
       \frac{(\pm i/2)^j X^{m-2j}}{j!(m-2j)!}.
\]
For either sign these are scaled probabilists' Hermite polynomials, with roots equal to \(\sqrt{\mp i}\) times real simple roots. This follows directly from the Hermite generating function and orthogonality for the positive Gaussian weight. [Generating function](https://dlmf.nist.gov/18.12) · [Zeros of orthogonal polynomials](https://dlmf.nist.gov/18.2.vi)

If \(x\) had order less than one in \(s\), its first nonzero power in \(B_\pm\) would be the unique term of lowest order after substitution. If it had order exactly one, its nonzero leading coefficient would be a common root of the two polynomials. This is impossible since their root lines are perpendicular, even for different \(m_+,m_-\). Hence \(x/s\to0\), including the case \(x\equiv0\). The root at zero is necessarily simple for each sign. Substitute \(x=sX\) and divide the positive-sign series by \(s^{m_+}\). The formal implicit function theorem gives a unique \(X(s)\) with constant term zero in ordinary integral powers of \(s\). This uniqueness extends to Puiseux solutions tending to zero, since the divided difference from the formal root has nonzero constant term. The original expansion uses only \(s^2\) and \(x\), so \(-X(-s)\) is the same solution. Therefore \(x=sX(s)\) has only integral powers of \(u\).

Both \(Z=\xi_0 e^x/(ku)\) and \(W=e^{-x}/(k\xi_0u)\) now have integral Laurent series in \(u\). If \(u\) had zero order \(h>1\) on the physical normalization, in a local coordinate \(u=t^h\) both physical functions would be invariant under \(t\mapsto e^{2\pi i/h}t\). This contradicts generic injectivity of the normalization map to the physical curve. Thus \(h=1\).

## 7. The missing pair of inverse roots forces a straight line

We prove that the second, period-zero alternative of §5 **cannot occur on any physical algebraic rival arc**, including an optional oval. Suppose it occurs, and let \(C\) be the compact normalization of the physical irreducible curve. Delete a finite set including the poles and the inverse branch values pulled back to \(C\), choosing the deleted set invariant under the real involution. At an ordinary seed let \(T,V\) denote the two sets of \(p+1\) roots of \(f(w)=Z,\ f^\#(v)=W\), respectively. Let \(\mathcal O\subset T\times V\) be the orbit of the physical pair under continuation along loops on this punctured \(C\). Its projections have equal cardinality. Indeed the real arc gives the involution exchanging and conjugating \(Z,W\), fixing the seed and exchanging and conjugating the two coordinates of the physical pair back to that same pair. It therefore interchanges the two projection sets up to conjugation.

On the compact normalization of the chosen orbit cover the nonconstant function \(w\) has a pole somewhere. Over the corresponding point of \(C\), §5 forces simultaneous physical poles. By §6 they are simple on \(C\). Transport the orbit to a nearby ordinary point. A circuit on \(C\) about this end acts on each fiber by fixing the outer root and cycling the \(p\) inner roots, because \(f,f^\#\) have poles of orders \(1,p\). The orbit contains the outer \(w\) paired with one inner \(v\), so contains its pairings with **every** inner \(v\). The projection to \(V\) has size at least \(p\), hence so does the projection to \(T\). But this latter set includes the fixed outer root and is invariant under the \(p\)-cycle. As \(p\ge2\), the two projections are both full.

It follows that **every** physical pole of either coordinate is simultaneous, since at such a pole its outer inverse root is available in the orbit and §5 applies to that pair. Also, at the first end the outer \(w\) has valence exactly \(p\) in the orbit, since the outer-outer pairing is forbidden. The group action on each projection is transitive, being the projection of a single orbit. Therefore every row has valence \(p\), and every column does too by transitivity and counting. The complement of \(\mathcal O\) in the product is the graph of a bijection preserved by monodromy.

On the connected compact normalized cover obtained by adjoining just \(w\) to \(C\), let \(v_*(w)\) be this uniquely omitted partner. It is a single-valued meromorphic function there. In detail, the omitted graph projects bijectively to the \(w\)-cover away from finitely many points, so its compact normalization has degree one over that cover. At every physical pole the omitted pair is outer-outer or inner-inner, since the outer-outer pair is omitted and the graph is bijective. Hence the divisors of \(w\) and \(v_*\) agree. At an outer pair both pole orders equal the pulled-back common order of \(Z,W\). At an inner pair both zero orders equal that order divided by \(p\). No other zeros or poles are possible. Compactness gives \(v_*=c w\) for a nonzero constant \(c\).

In particular \(f^\#(c w)=W\) holds for **all** roots \(w\) over a generic physical point of \(C\). The rational function \(f^\#(c w)\) is thus constant on the full generic fibers of \(f\), and equals \(L(f(w))\) for a rational function \(L\). For example average it over those \(p+1\) roots. Symmetry makes the average rational in \(Z\), and all summands equal the average. Equal degrees force \(L\) to be Möbius, and the pole at infinity forces \(L(Z)=\alpha Z+\beta\). The identity \(\bar Z=\alpha Z+\beta\) along a nonconstant physical arc forces \(|\alpha|=1\) and gives a straight line.

This last line is impossible directly. Comparison at infinity gives \(|c|=1\). The physical reflection \(S(Z)=\overline{\alpha Z+\beta}\) in the line preserves the true wall since \(S(f(w))=f(\bar c\bar w)\) for \(|w|=1\). The entire wave \(P\) vanishes on the line, so \(P\circ S=-P\) by reflection and uniqueness of Cauchy data. For \(Sx=Mx+b\) the Herglotz density of \(P\circ S\) is \(e^{ik(M\omega)\cdot b} F(M\omega)\), exactly the outgoing far field of the reflected scattered wave. Injectivity of the Herglotz transform and Rellich thus make the scattered wave odd under \(S\) in the true exterior. The incident wave plus its reflection must then have zero trace on the whole true wall. For \(Md=d\) the two incident waves coincide because \(b\) is normal to the mirror. Otherwise their sum has zeros only on parallel lines. Neither possibility permits a compact Jordan wall. This contradiction proves the stated exclusion.

## 8. Consequences at the prescribed direction and frequency

Every open real algebraic arc on a matching \(C^2\) rival lies on a circle level of the true Laurent map, with the actual inverse branch from infinity on that arc. This conclusion has no genericity condition on the coefficients, the direction or the frequency.

* No optional component can have even one algebraic arc. The principal inverse is univalent throughout its exterior, where the optional oval and its filled interior lie. Its lifted boundary is an analytic curve by the real nodal-branch argument. A level arc makes the modulus constant throughout that curve, so the lifted oval is a full circle. But the lifted oval is contractible in \(\mathbb C^*\) by the inverse on its filled interior.
* Every matching \(C^2\) semialgebraic competitor is **one regular univalent circle level**, even if it was initially allowed any number of components. Its principal boundary consists of finitely many algebraic arcs and points. The inverse from infinity extends continuously and injectively to the boundary. The modulus of this inverse is constant on each arc by §7, hence constant on the connected wall by continuity. Its lift is a full circle and the map is injective there. The same argument works for a connected analytic wall containing one algebraic arc, since the physical polynomial identity propagates around that wall.

For regularity of a full such level \(|w|=r\), the inverse maps the exterior onto \(|w|>r\) by the Jordan property and its native behavior at infinity. At a boundary critical point of local degree \(\nu\), the exterior in \(w\) has opening \(\pi\), whereas the inverse of the physical \(C^2\) exterior occupies a single sector of opening \(\pi/\nu\) in a local power coordinate. Thus \(\nu=1\). [Inverse boundary and principal component argument](essential-cycles-and-optional-ovals.md)

**Scope.** For a prescribed plane wave the only remaining ambiguity among all semialgebraic rivals is a distinct zero circle of the same conformal chart. The present proof does not exclude such a second circle or an arbitrary nonalgebraic rival. The unequal-order and simple-pole theorems for the period apply to all nonzero compact-source potentials (1), without an obstacle assumption.



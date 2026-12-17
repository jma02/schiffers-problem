# One prescribed wave for every finite Laurent exterior

**Theorem.** Let $K$ be a bounded planar Jordan solid with exterior parametrized regularly and one-to-one on $|w|\ge1$ including infinity by
$$
                   f(w)=a w+a_0+\sum_{j=1}^m b_j w^{-j},\qquad a\ne0 .
$$
Consider either of the following true obstacles.

* In two dimensions take $D=K$.
* In four dimensions, when $K$ is symmetric about the real axis take
$$
                 D=\{(x,y)\in\mathbb R\times\mathbb R^3:x+i|y|\in K\}.
$$

For every $k>0$ and **every one prescribed** unit direction $d$,
$$
                 u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                    \quad\text{for all }\hat x\quad\Longrightarrow\quad D'=D
$$
for any bounded admissible $C^2$ sound-soft competitor with connected exterior. In particular the four-dimensional assertion includes either axial direction by itself. No symmetry is required of the competitor.

For example $f(w)=w+\epsilon w^{-m}$ works for every integer $m\ge1$ and every real $|\epsilon|<1/m$. The divided difference of the perturbation has modulus at most $m|\epsilon|$ on the closed unit exterior. One can freely replace it by a finite sum with $\sum_j j|b_j|<|a|$, taking real coefficients and $a>0$ in the symmetric example. Such coefficient bounds are not needed in the theorem.

The [planar Laurent proof](two-prescribed-waves-for-every-finite-laurent-exterior.md) and [four-dimensional proof](four-dimensional-bodies-with-a-laurent-meridian.md) use two prescribed directions. We replace their only need for the second measured field. The proof also strengthens the [higher order density bound](a-density-bound-for-a-higher-order-center.md) to one wave on the specified lifts even with additional poles.

## 1. The pole comparison with two signs of one field

For the plane use the field and its physical conjugate. In four dimensions a direction with nonzero transverse component already suffices by the [nonaxial theorem](../scratchpad/soft-rotational-obstacles-all-rivals.md). For axial incidence use the reduction in Section 1 of the four-dimensional proof. Every rotation of a matching competitor in the transverse variables gives the same one pattern. This connected orbit is finite by the sound-soft finite list theorem, so the competitor is rotationally invariant. Let $r$ denote signed transverse distance in a meridian plane. The rescaled field $V=2ir U$ solves the planar Helmholtz equation by the radial Laplacian in three transverse dimensions and is odd in $r$. It has a planar outgoing remainder by the four-dimensional far expansion. In this case take $V$ and **minus** its physical conjugate. These both vanish on the matching meridian arc. The second remainder is incoming, which suffices throughout.

Take $X=x+ir$, $Y=x-ir$ after translation by a boundary base point on the axis in four dimensions, or the two analogous complex coordinates and a rim base point in the plane. Remove the constant phases. With $\lambda=k^2/4$ the equation in independent coordinates is $G_{XY}=-\lambda G$. Our two incident terms have the form
$$
      e^{\pm(\alpha X+\beta Y)}
    \quad\text{or}\quad
      (X-Y)e^{\pm\alpha(X+Y)},\qquad
     \alpha\beta=-\lambda .
$$
In the plane $\alpha=ik\bar d/2$, $\beta=ikd/2$. In the axial case $\alpha=\beta=\pm ik/2$ with initial sign chosen according to incidence. The two horizontal traces at $Y=0$ therefore have respective incident parts $e^{\pm\alpha X}$ or $X e^{\pm\alpha X}$. In the comparison below their Laplace transforms of the derivatives contribute
$$
                \frac{a'}{\zeta-a'}\quad\text{or}\quad
                \frac{\zeta}{(\zeta-a')^2},\qquad a'=\pm\alpha .         \tag{1}
$$
In particular the two signs have **equal pole order**, either one or two. We explain a needed extension of the [lemma for equal projections](two-poles-with-the-same-angular-projection.md).

**Lemma.** The conclusion of that lemma holds if the two polar parts at the first common projection have the same order $l\ge1$, with holomorphic coefficients in the displacement and nonzero top coefficients at zero.

**Proof.** Keep the notation of that proof. Its hypothesis near $[0,L]$ is changed by allowing sums of principal parts through order $l$. The pole locations satisfy $p_1(0)=p_2(0)=p\in(0,2)$ and $p_1'(0)\ne p_2'(0)$. In the two angular integrals after setting $v=1-\cos\theta$, the weight $v^{-1/2}$ is regular and nonzero at $p$. Include that weight in the principal parts. The difference of the two finite paths above and below the segment has, in place of (4) there, jump terms
$$
                   J_i=t^{l-1/2} e^{-t p_i(y)} b_i(y,1/t),
                        \qquad b_i(0,0)\ne0 ,                            \tag{2}
$$
where each $b_i$ is a polynomial of degree at most $l-1$ in its last variable with holomorphic coefficients in $y$. This follows by taking the residue of each pole power against $e^{-tv}$. The outer arc and its first derivative still have a fixed exponential gap.

The polynomial approximations to the two path integrals and the simple implicit root estimates (3) in that proof are unchanged, since the two paths avoid the poles. Thus the two near roots $y^\pm$ satisfy
$$
          y^- -y^+\sim
              J_i(t,y^+)/\partial_y F_i^+(t,y^+),\qquad i=1,2 .
$$
In their ratio the common prefactor $t^{l-1/2}$ cancels. As before a nonzero leading term $z_* t^{-1/2}$ of $y^+$ would give exponential growth or decay of that ratio relative to every power on a suitable ray, since $p_1'(0)\ne p_2'(0)$. Hence $z_*=0$, $y^\pm=O(1/t)$ and the two saddle amplitudes have the same order of vanishing $n$. With $r=J_2/J_1$ the all-orders agreement of $\partial_y F_2^\pm/\partial_y F_1^\pm$ at the respective roots with $r$ follows by the same Taylor estimate. The bound $J_i'=O(|t J_i|)$ is unchanged.

In passing from this agreement to the exponential estimate (6) there, the only change in the expression evaluated at the truncated root $z_N(\tau)$ is
$$
         \frac{b_2(\tau z_N(\tau),\tau^2)}{b_1(\tau z_N(\tau),\tau^2)},
                         \qquad \tau=t^{-1/2},
$$
in place of a quotient depending only on the first argument. It is holomorphic and uniformly bounded, together with its first derivative in the first argument, on the same small disks since $b_1(0,0)\ne0$. Thus the loss of at most one power of $\tau$ in the exponential factor, the Taylor bound of order at least $2N-n-1$, and the sector maximum principle all give (6) unchanged. Finally $\partial_y r/r=t(p_1'-p_2')+O(1)$. Hence the two evaluations (8) and (9) of that proof give opposite leading terms of size comparable to $t|y^- -y^+|$ on the positive ray. This proves the lemma. $\square$

## 2. The density bound for one wave

Use the setting of the higher order density bound. The two parameters tending to zero have physical coordinates $X=f(1/t)-f(1)$ and $Y=f^\#(u)-f^\#(1)$, where $f^\#(u)=\overline{f(\bar u)}$. Suppose the first lift has the horizontal incident trace of Section 1 plus a remainder bounded by $\exp(C(1+|\arg X|)^j+C\sqrt{|X|})$, and the second has total vertical trace bounded by
$$
                  \exp(C(1+|\arg Y|)^j+C|Y|^\rho),
                     \qquad \rho=(m+1)/(2m),\quad m\ge2 .                \tag{3}
$$
These are the estimates for a direct horizontal lift and any fixed second lift in Section 1 of the density proof. They also hold in the axial problem by Section 2 of the four-dimensional proof, since multiplication by the linear factor changes the log cost by only a logarithm along the paths there. In the finite Laurent problem every lift is allowed by the simultaneous period and the absence of other actual punctures.

Let $\mu,\nu_0$ be the two parameter height measures as in that proof. We claim on their common singular part that
$$
                        q=\frac{d\mu}{d(m\nu_0)}\le\frac1m .             \tag{4}
$$
The comparison for $q>1$ uses only a rotation making one signed incident term grow. In the axial case $|X-Y|\asymp|X|$ there. For $1/m<q<1$ the moving saddle proof of Section 3 of the density bound uses just the nonzero incident pole of one sign, with the double pole change in Section 2 of the four-dimensional proof. In detail the entire regularized amplitude in log coordinate $v$ is $(e^v-a')^l\mathcal A(v)$ with value $a'\ne0$ at $e^v=a'$ by (1), for $l=1,2$. The exponential growth exponent $\rho/(1-\rho)$ in (6) of the density proof is unchanged. This gives the same area contradiction. These arguments use no incident cancellation between two measured solutions.

For $q=1$ use Section 4 of the density proof up to its sequence on a fixed determination. The selection of a circle uses just one favorable sign from the two conjugate choices and the same nonzero regularized value. On one such determination we obtain
$$
          T=2\sqrt{-\lambda XY}\to+\infty,\qquad s=T/(2X)\to s_*\ne0
$$
with converging lifted log ratio. There is no need for a second determination. On fixed compact ratio neighborhoods the two remainder contributions to the angular amplitudes are holomorphic on the log plane. This follows by rotating the Laplace rays using the strictly sublinear exponent in (3). Exponential errors on the regular saddle arcs are unchanged since $T^\rho=o(T)$.

For $l=1$ apply exactly [Section 2 of the one-wave pole comparison](one-wave-and-a-meromorphic-schwarz-function.md) starting at its equation (3), using $T/2$ in its notation. That argument requires only (1), holomorphic remainders and the regular angular estimates with an exponential gap. We detail the changes for $l=2$.

* With $h=\alpha/s_*$ the two projected locations are $1\mp(h+1/h)/2$. If $|h|<1$, both poles are inside their respective inversion circles. At $|h|=1$, $h\ne\pm1$, bulge the contours outwards at the separated angles. For distinct projected values the earlier single pole contradiction uses a segment to the first pole, missing the other and $2$. A double pole contributes a nonzero linear polynomial in the large variable times the same exponential, as in (2). This cannot change an exponential gap. If $h=\pm i$ both projections equal one, and the lemma in Section 1 applies with $l=2$. The derivatives of the two projections with respect to $\log(s/s_*)$ are opposite and nonzero.
* If $|h|>1$ and $h$ is real, one signed residue dominates. For nonreal $h$ start with the sign whose real ratio is nonpositive. The regular amplitude is nontrivial by (1). Its isolated zero at the limiting ratio allows the same small cylinder and tilted ray as in the one-wave pole comparison. For the other sign in strict excess the residue is $(X-Y)e^{a'(X+Y)}$ by (1). Since $Y/X=(s/a')^2$ and $|h|>1$, the prefactor is bounded below by $c|X|$ and the excess contradicts vanishing. In strict deficit both angular estimates apply, and we use the distinct projected poles as above.
* At $h=\pm1$ the opposite pole is at a regular angle and its amplitude is nontrivial. Its scaled Hermite estimate gives a real subsequential limit $b$ of $\sqrt{T}\log(s/s_*)$. For the sign with pole on the saddle, the shifted contour calculation (5) of the four-dimensional proof gives for the limit after division by $e^T\sqrt T$ the nonzero value
$$
                   \frac1{a'\sqrt{2\pi}}
                            \int_0^\infty t e^{-bt-t^2/2}\,dt .
$$
The regular remainders are $O(e^T/\sqrt T)$ by the angular estimates. This last case is impossible too.

This proves (4) for one measured field. In particular the original planar higher order density bound remains true for that field alone, including when other poles are present and the specified horizontal lift is direct. The proof also works in its more general version with $2\rho-1$ on the right and $1/2<\rho<1$.

## 3. Finishing the two geometries

For the plane with $m\le1$ use the [ellipse and disk result](../scratchpad/soft-ellipse-all-k.md). For a four-dimensional ball use the [all-dimensional ellipsoid proof](../scratchpad/soft-confocal-ellipsoid-all-k.md). Take $m$ to be the actual order at zero in the remaining cases. In four dimensions $m=1$ needs only $q\le1$, which follows from the $q>1$ comparison with at most exponential vertical growth as in Section 2 of the four-dimensional proof.

For clarity we list the inputs to Sections 1–5 of the planar Laurent proof. Use $t=e^{-z},u=e^{-v}$ and $\ell=z-v$. A distinct match gives an off-rim arc by exterior agreement or continuation to the first inner contact. In the axial case the competitor's meridian has no interval of the axis as a boundary component, so one takes an arc off the axis, as in Section 1 of the four-dimensional proof. The simultaneous period $(2\pi i,2\pi i)$ holds for both signs by single-valuedness on the physical section. The added puncture in the two parameter spheres does not change either continuation.

At the two ordinary exterior ends $t=0,u=\infty$, the angular estimates in Section 2 of the Laurent proof require only one wave with its two signs. In the axial case, at comparable moduli and $XY>0$ one divides by $X-Y$. The odd scattered layer vanishes at $X=Y$ on every exterior determination by pairing reflected sources with the same turn in the Hankel kernel. The divided layer is bounded by $C(1+|\ell|)|XY|^{-1/4}$ as in (3) of the four-dimensional proof, for the conjugate incoming layer as well. Division is valid on the continued zero curve by the original off-axis arc. Thus the signed incident terms after division have reciprocal moduli and give the same exclusion. At very unequal moduli $|X-Y|$ is already comparable to the larger modulus. The remaining growth estimate (8) of the Laurent proof is unchanged apart from harmless polynomial factors.

The only further field input in Section 3 of the Laurent proof is domination of the first parameter height measure on the common singular part with each second lift at zero, with **coefficient one**. This is (4) after conversion from physical to parameter heights. Thus the transfer of singular measures, the signed sum inequality (9) there and its reflection apply without alteration. They give $\ell\in H^{1/2}$ on the parameter disk. Finite boundary limits of $\ell$ and the simultaneous period force $\ell$ constant as in Section 5 there. Hence the physical field has two different circular zero levels in the Laurent parameter.

For $m\ge2$ the [Fourier commutator](../scratchpad2/finite-level-commutator.md) excludes these levels. In four dimensions apply the linear growth modification in Section 3 of the four-dimensional proof to the single rescaled field. For $m=1$ there the separated angular expansion would put the field at every radius in a fixed finite-dimensional angular space. After scaling by inverse radius the incident trace tends weakly to zero but has norm bounded away from zero, whereas the scattered trace tends uniformly to zero. This gives the same contradiction. All of these final steps concern a single field. The theorem follows.

**What worked.** At the only collision of the two signed projections in Section 2 the two factors of the large variable from a double pole cancel in the jump ratio. The derivative mismatch in the simple pole proof is unchanged. Thus one can use the incoming conjugate instead of requiring another outgoing measurement.

**Limitation.** For additional nonzero poles the density statement still requires the horizontal trace estimate on the specified determination. The periodicity and the final two-level argument are specific to the finite Laurent parametrization. [Checks](check_laurent_single.py) test the common jump factor, the collision derivatives and the shifted contour integrals.

# A density bound at a higher order center pole

Let $f$ be a rational exterior parametrization of a planar sound-soft Jordan obstacle, regular and one-to-one on the closed unit exterior in the sphere, with a simple pole at infinity. Allow **any pole order $m\ge2$ at zero**. Other poles can be present. Put
$$
                 X=f(1/t)-f(1),\qquad Y=f^\#(u)-f^\#(1),\qquad
                 f^\#(u)=\overline{f(\bar u)}.
$$
At $t=u=0$ the horizontal coordinate has a simple pole and the vertical coordinate has order $m$. On the true boundary the parameter equation is $t=u$. Consider the joint complex zero curve from an off-rim real zero arc for two distinct prescribed incident directions and their physical conjugates. The directions may be opposite.

Delete from the parameter sphere the poles of both maps, adding a regular point off the initial arc if needed to have at least three punctures. On the product of the two disk covers take the closed irreducible curve through the germ, normalize and pass to its universal disk. Use the [centered continuation](../scratchpad2/rational-centered-continuation.md), which gives the fields on the product. For each chosen lift of a puncture the harmonic height is the real part of its right half-plane coordinate, normalized to be minus the log modulus of the parameter at the puncture up to a bounded term. Compose with the corresponding projection on the curve and take its positive representing measure.

**Theorem.** Take a direct horizontal lift of $t=0$, reached through the unit interior from the rim, and **any** fixed lift of $u=0$. Call the two parameter height measures $\mu,\nu_0$ respectively. On the common part of their singular components we have
$$
                            \frac{d\mu}{d\nu_0}\le1 .                      \tag{1}
$$
In terms of the **physical** height for $Y$ the bound is $d\mu/d(m\nu_0)\le 1/m$. Ratios on a common part are ratios of densities with respect to the sum, where both are positive. Singular here means singular with respect to arc length. If the only poles of $f$ are at zero and infinity the theorem applies to every pair of lifts over zero. There is a corresponding statement at infinity with the roles exchanged.

This is an obstruction to an off-rim curve, conditional on common mass at the indicated lifts. The endpoint $1/m$ is the ratio on the original boundary. We prove the estimate without assuming the projections inner or the zero curve globally a graph.

## 1. A trace estimate and the more general comparison

Write $p=k^2/4$ and normalize each incident wave at the base point. It becomes $e^{\alpha X+\beta Y}$ with $\alpha=ik\bar d/2$, $\beta=ikd/2$, where the direction is a unit complex number. The conjugate has the two signs reversed. The characteristic traces $F(X)$ and $G(Y)$ on the two axes, on the indicated determinations, satisfy
$$
 \begin{aligned}
 \log^+|F(X)-e^{\alpha X}| &\le C(1+|\arg X|)^j+C\sqrt{|X|},\\
 \log^+|G(Y)| &\le C(1+|\arg Y|)^j+C |Y|^\rho,\qquad
                          \rho=\frac{m+1}{2m}.                            \tag{2}
 \end{aligned}
$$
Angles are lifted angles. The estimates include fixed compact accesses and the additional turns at the cutoff circles with polynomial cost in positive logarithm. After enlarging cutoffs they hold for derivatives of the indicated differences as well.

The first estimate follows from the exterior layer representation and the logarithmic periods of its kernel, on the determination reached in the physical exterior. When there are no other poles, all horizontal paths to zero differ from this one by turns and loops about any artificially deleted regular points. The fields continue through those regular points, so such loops do not change the traces.

For the second estimate use the ordered primitive proof of [the covering test](../scratchpad2/one-sided-rational-covering-test.md) and the decomposition (1) of the centered continuation. A fixed change from a direct vertical access contributes an entire small vertical term and a diagonal solution with small entire horizontal trace. For the latter term and the direct approach, the two integration lengths including $n$ cutoff turns are at most
$$
               C(1+n+|Y|^{1/m}),\qquad C(1+n+|Y|).
$$
Indeed the inverse parameter of $Y$ has order $-1/m$ at infinity and the first variable on the diagonal has a simple pole in that parameter. Use the compact turns before the terminal ray. The horizontal paths in the ordered primitives may follow the diagonal and return, so the direct horizontal input costs $O(1+n+|Y|^{1/m})$ in positive logarithm on these paths by the exterior representation. The small entire input satisfies the same bound. The factorials in the ordered integrals give an extra log cost bounded by a constant times the square root of the product of the two lengths. This is $O((1+n)^{m+1}+|Y|^\rho)$, for example by Young's inequality on $\sqrt{(1+n)|Y|}$. The same bounds hold for the compact portions of the integration and for the trace recovered by a first derivative and integration. This proves (2). The decomposition may be fixed before taking the extra turns.

In fact the comparison below only requires (2) with any $1/2<\rho<1$, including the polynomial angle costs. If $\nu$ is the physical height measure of the second coordinate, the conclusion is
$$
                                q=\frac{d\mu}{d\nu}\le 2\rho-1              \tag{3}
$$
on the common singular part. We retain the two simple logarithmic charts in the sense that, for the global half-plane coordinates $Z,V$ with real parts given by $\mu,\nu$, we have on their deep parts
$$
 z=\log X=Z+c_1+O(e^{-\delta\Re Z}),\qquad
 v=\log Y=V+c_2+O(e^{-\delta\Re V})                                       \tag{4}
$$
for some $\delta>0$, with the same estimates on the derivatives of the errors. In our case take $V=mV_0$ at the second end and $\delta=1/m$. The logs invert on full lifted right half-planes by the inverse parameter at a pole, regardless of $m$.

## 2. The selection of scales

We use the [all-scale comparison](affine-comparison-on-every-scale.md) and the area estimate (3) in [the growth-rate proof](gap-in-paired-growth-rates.md). We specify a slight extension, since radial limits need not be zero for both height functions. At a differentiation point of a common singular part with finite positive ratio $q$, moving the disk center toward the point gives
$$
           |\mu-q\nu|(\partial\mathbb D)\le\eta M,\qquad M=\nu(\partial\mathbb D)
$$
in the new disk, for any prescribed $\eta>0$. In addition the masses of both absolutely continuous parts are at most $\eta M$ by the same Poisson-kernel differentiation, since their densities relative to $\nu$ are zero there. For a statement on a set of positive common singular mass one can impose all these differentiation properties. We use only such points.

The following are the changes to the cited proofs.

* In the band estimate (6) of the all-scale proof, the positive Green potential of the bump in the right half-plane is bounded by $C_\epsilon S\Re w$ at scale $S$. To see this scale to $S=1$. It is bounded on the half-plane by local integrability of the logarithm and decay at infinity. Near the imaginary axis its derivative is bounded since the bump is supported away from that axis. Thus the limiting boundary mean subtracted from the central value costs at most $C_\epsilon S\eta M$ by radial limits. The potential itself is bounded at fixed $S$, so dominated convergence applies. Choosing $\eta$ small retains the required positive lower bound. The rest of the proof uses the positive harmonic estimates and the impossibility of simultaneous interior limits of the two disk projections. The latter follows from closedness of the analytic curve, properness of its normalization over compact sets and the covering argument there.
* In (5) of the growth-rate proof the concave test function $\Phi$ is bounded by a constant times the real argument, and bounded for each fixed scale. For $H=\Re((Z+V)/2)$ its limiting boundary contribution is therefore $O_q(\eta M)$ before multiplication by the scale. The periodic cutoff term is bounded and supported at heights at least $R$, so its boundary mean is $O_q(\eta M/R)$. The lower bound (3) there still follows for sufficiently small $\eta$. The variation inequality there with $c=(1-q)/(1+q)$ follows from the one above by rescaling by a fixed factor.

In particular at the usual centers the real parts of $z_c,v_c$ are $qR+o(R),R+o(R)$, with both imaginary parts $o(R)$. On any fixed disk of displacements in $v$ one has choices of points with $z-z_c=q(v-v_c)+o(1)$ outside sets with both axis projections of length $o(1)$ on a smaller disk. One may use a modified projection as in (3) of the all-scale proof.

If $q>1$, choose such a bounded displacement to make the real part of a signed $\alpha X$ at least $|\alpha X|/2$. Since $|Y|=o(|X|)$ the logarithm of the scattered part costs at most
$$
              C(1+R)^j+C(\sqrt{|X|}+|Y|+\sqrt{|XY|})=o(|X|)
$$
by the characteristic formula after subtracting the full plane. This is impossible. The same comparison gives a lower bound on $|Y/X|$ at the centers for $q=1$.

## 3. The open interval $2\rho-1<q<1$

Set
$$
       d_\rho=\frac{\rho}{1-\rho},\qquad c=\frac{1-q}{1+q}.
$$
Precisely in the proposed interval $0<c<1/d_\rho$. Assume there is a set of positive common singular measure there. Choose a differentiation value $q$ on it and constants
$$
                c<a<1/d_\rho,\qquad d_\rho a<b<1 .
$$
We apply the [moving saddle proof](equal-densities-at-two-growing-coordinates.md) with a larger exponent for the growth of the angular amplitude. We give the estimates showing why the construction still works.

Write $h=(Z+V)/2$, $x=(V-Z)/2$, and
$$
   T=e^{h_1}=2\sqrt{-pXY},\quad s=e^{x_1}=T/(2X),\qquad
   h_1=h+\gamma_1+E_1,\quad x_1=w+E_2,\quad w=x+\gamma_2 .
$$
The constants come from (4), and $E_1,E_2$ and their first derivatives in $h,w$ cost $O(e^{-\delta' R})$ for some $\delta'>0$ on the enlarged boxes of that proof. Indeed the real parts in (4) are at least $(1-a)R-O(1)$ there. By Section 2, for a fixed sufficiently small $\epsilon>0$, the portion
$$
 \begin{gathered}
 R\le\Re h\le(1+\epsilon)R,\qquad
 \operatorname{dist}(\Im(h+\gamma_1),2\pi\mathbb Z)<1/30,\\
 c_0R\le\Re w\le aR,\qquad |\Im h|+|\Im w|\le 5R^2
 \end{gathered}
$$
has weighted area $\int G_{\mathbb D}|w'|^2\,dA$ at least a positive constant times $R$ for large $R$, where $G_{\mathbb D}(\xi)=\log(1/|\xi|)/(2\pi)$ and $c_0>0$. Fix one phase index and one imaginary box of width $2\pi$ for $w$. The number of such choices is polynomial in $R$.

On an enlarged phase box $K=|T|\ge c_1 e^R$ with $|\arg T|<1/10$ in the small determination. At a zero the angular integral (4) of the moving saddle proof must be $O(e^{-c_2 K})$. In detail the amplitude at $\log s$ is the anchor value plus the Laplace integrals of the trace differentials against $e^{-sX'}$ and $e^{pY'/s}$ on the corresponding paths to infinity. The horizontal incident trace contributes $\alpha/(s-\alpha)$. Rotation of the terminal rays continues the remaining integrals on the logarithmic plane. In the angular representation of the characteristic kernel take the circle at $s$ and a small fixed arc about it. Outside the arc the real exponent drops by a fixed fraction of $K$ as in (9) of the growth-rate proof. The log costs besides this kernel are bounded by
$$
             C(1+R)^{j'}+C\big(|s|+K/|s|+(K|s|)^\rho\big)=o(K) .          \tag{5}
$$
Indeed $|s|\le C e^{aR}$ and $\rho(1+a)<1$. On the small arc both ray integrals can be extended to infinity with exponential loss by the same estimates, since a factor $t\ge1$ in the endpoint scales gives an extra decay $e^{-c_3 Kt}$ against costs growing at most linearly in $t$. The compact path bounds use $O(R^2)$ cutoff turns. This proves the required angular integral estimate, with a fixed amplitude on each box as in that proof.

If $\mathcal A(y)$ denotes that amplitude in its logarithmic argument, then $\mathcal B(y)=(e^y-\alpha)\mathcal A(y)$ is entire and equals $\alpha$ at every logarithm of $\alpha$. Now
$$
  \log^+|\mathcal B(y)|\le
       C(1+R+|\Im y|)^{j'}+ C e^{d_\rho|\Re y|}.                          \tag{6}
$$
The only new cost comes from the vertical integral. With $\sigma=e^{\Re y}$, along a decaying ray one uses
$$
       C t^\rho-c_4t/\sigma\le C'\sigma^{d_\rho}-c_4t/(2\sigma)
$$
by maximization. The horizontal remainder costs $O(1+\sigma^{-1})$ in positive logarithm and the compact accesses add at most $O(\sigma+\sigma^{-1})$ and polynomial terms. This proves (6) also on the disks of radius $aR+O(1)$ about the nearest logarithms of $\alpha$.

Here is the use of (6) in the remainder of the moving saddle proof. Keep the **physical** boxes of width in real part up to $aR$ and use $D=e^{bR}$. Jensen now bounds the zero count by $C R^j e^{d_\rho aR}$ on the disks of Section 2 there. The complement of its good set $E$ has ordinary area at most $C R^{j'}e^{-(b-d_\rho a)R}$ by integrating the truncated reciprocal squares. All the zero-free logarithmic derivative bounds $C R^j e^{d_\rho aR}$ are absorbed by $D$. Thus estimates (5) there for $P=\mathcal A'/\mathcal A$ hold verbatim on $E$. In particular the denominator $e^y-\alpha$ is separated from zero on the boxes, where $\Re y\ge c_0R-O(1)$.

The displacement equation (6) there uses $D/K\le C e^{-(1-b)R}$ and the chart errors in (4). Its holomorphic solution $F_h(y)$ moves $y$ by an amount exponentially small in $R$, with the same bound on its $h$ derivative and on the Lipschitz seminorm of the displacement on $E$. At $w=F_h(y)$ translating the angular contour to the critical point gives modulus at least $\exp(-C(D+D^2/K))$ up to a factor tending to one by the Gaussian calculation there, contrary to the angular estimate. This is a pointwise exclusion on the parameter disk. The difference of the logarithmic potentials with targets $y$ and $F_h(y)$ in Section 3 there gives a bound $C(1+R)e^{-\kappa R}$ on the weighted area over $E$ in each box, for some $\kappa>0$. The other targets cost at most their ordinary area times $O(\log(2+R))$ by the same Jensen estimate for preimages. The number of boxes is polynomial, contradicting the lower bound. This excludes the entire open interval.

## 4. Equal physical heights

It remains to exclude $q=1$. At the centers from Section 2, $x_1=o(R)$ and $\Re x_1$ is bounded below. Use the modified projection $h_1$ to obtain two points at imaginary parts $\pi n,\pi(n+1)$ with bounded offsets as in Section 1 of [the opposite-wave proof](opposite-waves-for-rational-exteriors.md). In a fixed neighborhood of either point use the corresponding signs of $T,s$ so that $T$ is near positive real and $sX=-pY/s=T/2$.

We check the uniform estimates that allow the phase indices to be fixed before passing to infinity. Choose a subsequence with the initial $s$ tending to a nonzero finite limit or to infinity, and use a small fixed disk about the initial $x_1$ while $\Re h_1$ increases. Sections 2–3 of [the ordinary pole proof](every-ordinary-pole-requires-a-finite-coordinate.md) construct a side circle in this disk free of zeros. Its angular estimate uses one sign with $\Re(\alpha/s)\le0$ in the finite limit, or any sign in the infinite case. For the infinite case (5) still holds because $|s|=e^{o(R)}$ is fixed up to bounded factors while $K$ increases from at least $c e^R$. For the finite case the incident pole is handled by the same contour bulge. The remaining terminal cost is $O((1+R)^{j'}+\sqrt K+K^\rho)=o(K)$ uniformly. The bound on the disk of (6) of that proof is now $\exp(o(R))$ in **positive logarithm** by (6) here, since its radius is $\max(0,\Re x_1)+O(1)=o(R)$. This suffices for its estimates $e^{3\epsilon R}$ on that logarithm with $\epsilon=1/100$. Thus the same side circle exists. The inverse charts in (4) and closedness of the curve give the proper projection in the cylinder exactly as there.

This supplies two **fixed consecutive** indices, with a sequence for each along which $T\to+\infty$ and $x_1$ tends to a finite complex value, retaining those logarithmic determinations. For nonparallel directions the even index contradicts [the distinct incident pole comparison](different-poles-of-the-two-angular-integrals.md). For opposites use Sections 2–3 of the opposite-wave proof. We record why the change from a square root to $\rho$ in (2) does not affect either contradiction. At fixed limiting $s\ne0$ the remainder traces are subexponential, so the angular Laplace amplitudes continue over every fixed compact set in the log plane and the tails cost exponentially little at the saddle scale. The incident terms and their residues are unchanged. For opposites the nontrivial difference of the outgoing field and the conjugate of the opposite field has no incident term. The comparison gives two identically vanishing amplitudes on consecutive determinations. The last tail estimate (13) there uses integrals with decay $e^{-c |\zeta|t}$ or $e^{-c t/|\zeta|}$ on rays from a fixed endpoint. The additional factor $e^{C t^\rho}$ gives the same $O(1/|\zeta|)$ or $O(|\zeta|)$ estimate at the respective ends, by rescaling the integral. Thus the two vanishing amplitudes again force the difference to vanish, impossible by the radiation condition and the nonzero incident data on the boundary.

This finishes (3) and proves (1).

**What worked.** The vertical growth changes the count of amplitude zeros from an exponential of $aR$ to an exponential of $d_\rho aR$. The displacement is still negligible precisely below the complementary threshold. [Checks](check_center_density.py) verify the scale margins, the pole-order conversion and the optimization in (6).

**Scope.** No lower bound on shared mass is asserted. At the threshold $q=1/m$ the two large costs in (5) need not be separated. For rational maps with additional nonzero poles the horizontal access in this result must be a direct one or separately satisfy (2).

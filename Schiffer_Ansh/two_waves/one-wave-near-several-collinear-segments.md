# One wave near several collinear segments

Use planar sound-soft solids with $C^2$ boundary and connected exterior, and the full complex far field. Scale lengths by $k$ so that $k=1$.

**Theorem 1.** For every $R<\infty$ and positive integer $m$ there exists $\delta>0$ with the following property. Let $D\subset\overline B_R$ have at most $m$ connected components and lie within distance $\delta$ of a straight line. Then **every one prescribed incident plane wave** identifies $D$ against every admissible competitor.

The line is arbitrary. No bound on the size or number of components of the competitor is imposed. Gaps between components may shrink to zero or be many wavelengths long. In particular the conclusion for two prescribed waves requires no minimum angle.

Here is a version allowing arbitrarily many components. Use logarithmic capacity $c$ as defined in the [single segment capacity proof](one-wave-near-a-segment-by-capacity.md).

**Theorem 2.** For each $R,m$ as above there is $\delta>0$ such that the conclusion of Theorem 1 holds for $D\subset\overline B_R$ if some union $I\subset\overline B_R$ of at most $m$ collinear closed segments satisfies
$$
 c(D\cap\{x:\operatorname{dist}(x,I)\ge\delta\})\le\delta,\qquad
                         c(D)\ge c(I)-\delta .                         \tag{1}
$$
Points are allowed as degenerate segments. The capacity in the second inequality is that of the whole obstacle.

The main assertion about limiting fields is as follows.

**Theorem 3.** Let $I$ be any finite union of disjoint nondegenerate closed intervals on the real axis. Suppose $U\in H^1_{\rm loc}(\mathbb R^2)$ solves $(\Delta+1)U=0$ off $I$, has zero trace on $I$ and equals a plane wave plus an outgoing field near infinity. Then the zeros of $U$ off $I$ are locally finite.

We give the proof of Theorem 3 first. For one interval use [Theorem 2 here](one-wave-near-any-segment.md). For several intervals we use estimates from the [double of the exterior](two-prescribed-waves-on-the-double-of-the-exterior.md) and the [contact argument](two-waves-for-all-rational-exteriors-with-simple-center.md). The theorem on the double itself does not apply. Here the coordinate on the reflected copy is exactly the same meromorphic function, there is no third puncture, and we have only one wave. We specify the local comparisons in detail because the singularities of the two signs can coincide.

## 1. Continuing the field

Let the number of intervals be $r\ge2$. Translate the origin to a point in the interior of one interval, adjusting the constant incident phase. Form the compact surface $\Sigma$ from two copies of the sphere cut along $I$, joining opposite banks of each cut. Its projection $A$ to the plane coordinate has two simple poles, $P$ on the front and $Q$ on the back. At each endpoint $a$ use a local coordinate with $A=a+z^2$ or $A=a-z^2$. The genus is $g=r-1$ by the degree two formula with $2r$ simple branch points. Write $\tau$ for conjugation followed by switching sheets. It fixes the joined rims pointwise and
$$
             A(\tau t)=\overline{A(t)},\qquad \tau P=Q .
$$

On $E=\Sigma\setminus\{P,Q\}$ extend $U$ from the front by $V(\tau t)=-V(t)$. In a local holomorphic parameter the result solves
$$
                     V_{t\bar t}=-\lambda |A'(t)|^2 V,
                             \qquad \lambda=1/4 .
$$
Indeed use odd reflection across a real diameter as in [Section 1 of the segment proof](two-nonparallel-waves-near-any-segment.md). The pullback has finite Dirichlet energy at the endpoints by conformal invariance. The squared-value integral there costs at most a weight $C/|x-a|$ against $|U|^2$, integrable by local Sobolev embedding in every finite exponent. The coefficient is even across the diameter. Testing with the difference of a test and its reflection gives the weak equation across the diameter, and elliptic regularity gives smoothness.

Use the universal disk of $E$, with the lift of $\tau$ fixing the chosen point over the origin. Suppress covering maps in formulas. For $X=A(t),Y=A(u)$ put
$$
 J(b)=\sum_{j\ge0}\frac{(-\lambda b)^j}{(j!)^2},\qquad
 K=J\big((X-A(\zeta))(Y-\overline{A(\zeta)})\big).
$$
On the product of disks define
$$
 G(t,u)=V(\tau u)+\int_{\tau u}^t
                  (V_\zeta K\,d\zeta+V K_{\bar\zeta}\,d\bar\zeta).
                                                                    \tag{2}
$$
The integrand is closed since $V,K$ solve the same equation in $\zeta$. At both endpoints $K=1$, with $K_{\bar\zeta}=0$ at the upper one. Thus the antiholomorphic endpoint derivatives vanish or cancel, as in (4) of the segment proof. On $u=\tau t$ this holomorphic function gives $V(t)$. By holomorphic uniqueness on that real section,
$$
              G_{tu}=-\lambda A'(t)A'(u)G,\qquad G(u,t)=-G(t,u).
$$
Do the same for the physical conjugate, writing $G_+,G_-$ for the two results.

Here and below $d$ is the complex unit direction. Write
$$
              a_0=i/2,\qquad \alpha=a_0\bar d,\qquad \beta=a_0 d,
                    \qquad P_\pm=e^{\pm(\alpha X+\beta Y)} .
$$
The horizontal trace of $G_\pm$ at $t=P$ with $u$ at the base point is $e^{\pm\alpha X}$ plus a small term. The vertical trace at $u=Q$ is $e^{\pm\beta Y}$ plus a small term. These are the ordinary exterior traces. At $u=P$ the vertical trace is instead
$$
                           -e^{\pm\alpha Y}+\text{small}.                \tag{3}
$$
Here small means bounded by $C\exp(C(1+\ell+\sqrt L))$ at physical modulus $L$ in bounded final angular windows, where $\ell$ counts the length of compact access paths, including turns made at cutoff circles.

To justify the estimates, on the ordinary determinations start at a physical point beyond a circle enclosing the slits and use the exterior Green representation there. With one coordinate fixed, the kernels and their source derivatives have the stated growth by the entire Bessel series and its logarithmic companion for the outgoing or incoming kernel. Moving the fixed coordinate back to the base along a fixed path preserves the small estimate for the remainder after subtracting $P_\pm$, by the rectangular characteristic formula. Indeed the two coordinate lengths on the final rays are $O(1+L)$ and $O(1)$ and the compact history has bounded data, as in [Section 1 of the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md). For changes of path (2) just adds integrals of the same form on closed curves downstairs. They can be taken in a compact part with total length $O(1+\ell)$, by using the cutoff circles. Since $V$ is single valued there, these changes are entire in $X,Y$ and small in either variable with the other bounded. Equation (3) now follows by antisymmetry. At a fixed horizontal anchor $X_0$ the leading term in (3) becomes $-e^{\pm(\beta X_0+\alpha Y)}$, by subtracting this exact solution before transport. The corresponding horizontal leading term at $Y_0$ is $P_\pm(X,Y_0)$.

Suppose there is an analytic zero arc off $I$. Take the irreducible complex curve through a short lift of it in the common zeros of $G_+,G_-$. Normalize it and use a universal disk based on the real arc. Indeed the physical arc has nonconstant projections and complexifies locally, and a nonconstant bounded projection forces the universal cover to be a disk. The normalization is proper over compact subsets of the product of the two covering disks. Denote the projections from the parameter disk by $\xi,\eta$ and their values in $E$ by $t,u$. Lifting the real symmetry and choosing the real diameter gives
$$
                  u(\bar\zeta)=\tau t(\zeta),\qquad t(0)\ne u(0).         \tag{4}
$$

## 2. Estimates when both ends are over $P$

Throughout Sections 2–4, common zeros are points on the continued curve just constructed. The projection argument needs a curve, so the conclusions are not asserted for isolated intersections in the product. Use local logarithms on the two lifted ends. Put
$$
 T^2=-\lambda XY,\qquad s=T/X,\qquad S=s/a_0,\qquad S^2=Y/X,\qquad
 q=\bar d,\qquad p(w)=1-(w+1/w)/2 .
$$
We record the precise integral estimates used here. In each signed field the two singularities in units of $a_0$ are
$$
                          \{q,\bar q\},\quad \{-q,-\bar q\},              \tag{5}
$$
respectively. When the two entries in one set agree they give a single simple pole with twice the residue.

For details use the two separate Laplace inversions in [Section 1 of the fixed lift proof](fixed-lifts-with-shared-poles.md), with the untranslated phase of [(4)–(5) here](large-residue-at-zero.md). The local input is particularly simple. At fixed terminal anchors $X_0,Y_0$ let $\mathcal F,\mathcal G$ be the Laplace transforms of the horizontal and vertical trace derivatives in the increments from these anchors. With signed exponents $a=\pm\alpha,b=\pm\beta$ their pole terms are
$$
      \frac{a e^{aX_0+bY_0}}{w-a},\qquad
                      \frac{-a e^{bX_0+aY_0}}{v-a}.
$$
The remainders continue holomorphically on the logarithmic planes by rotation of the terminal rays, using the small bounds of Section 1. Their logarithmic upper bounds on fixed compact continuations are $O(1+\ell)$. If $G_0$ is the value at the anchors, the angular amplitude is
$$
 D(w)=e^{-wX_0+\lambda Y_0/w}
           \big(G_0+\mathcal F(w)+\mathcal G(-\lambda/w)\big).
$$
Thus $D(w)\,dw/w$ has residues $1,1$ at $a,b$ since $ab=-\lambda$. There is **no logarithmic remainder at either pole**. This is the benefit of exact reflection in (3).

In a small sector of $|\arg T|<\pi/2$, when the saddle is regular and any swept pole has a fixed exponential gap below $2\Re T$, the zero equation gives
$$
 \sqrt{T/\pi}\int_{-\theta_0}^{\theta_0}
       e^{-2T(1-\cos\theta)}D(se^{i\theta})\,d\theta
                      =O\big(e^{C(1+\ell)-\epsilon |T|}\big).             \tag{6}
$$
Here and in using (6) the contours must permit a fixed neighborhood of the saddle. The horizontal and vertical inversion circles use ratios $h=\pm q/S$ and $j=\pm q S$, respectively. A pole strictly inside its circle stays inside. At a separated angle near the unit radius one can leave a small outward bulge there. A swept pole with strict excess over $2\Re T$ dominates if the other ratio has modulus less than one and $\ell=o(|T|)$. These are precisely the deformations of the cited inversions, with phases $(h+1/h)T,(j+1/j)T$. In particular both poles of any set missing a limiting unit $S_0$ allow (6) on a whole neighborhood of $S_0$ for $T$ near the positive ray. Whenever the variables have very unequal sizes the signed exponential in the larger coordinate dominates if its real exponent is at least a fixed positive fraction of that modulus and $\ell$ is of smaller order. Indeed subtract its full plane solution, leaving the trace on the larger side small and the other at most exponential. Rectangular integration bounds the log modulus of the remainder by
$$
 C(1+\ell+\sqrt{|X|}+\sqrt{|Y|}+\sqrt{|XY|}+\min(|X|,|Y|)).
$$

We recall three consequences of (6) and the cited integral proofs.

* On a fixed determination at a limit $S_*$, the projected poles are $p(v/S_*)$ for $v$ in the signed set. The only additional possible branch value away from zero is $2$. If a nonzero projection different from $2$ has a single spectral point of one amplitude over it, and the segment to it misses all other poles of that amplitude, all poles of a second nonzero amplitude and $2$, the two instances of (6) are impossible. This is the single pole argument of [Section 3 here](large-residue-at-zero.md) from the [finite integral comparison](different-poles-of-the-two-angular-integrals.md). It works on a fixed ray in the sector. The change of variable is $v'=1-\cos\theta$, and the common small displacement is $y=\log(S/S_*)$. A single pole of residue two at a single spectral point is allowed. If instead both amplitudes have a single pole over the same first $p_0\in(0,2)$, from reciprocal distinct inverse values, on the positive ray use the [two poles lemma](two-poles-with-the-same-angular-projection.md). The derivatives of their locations $p(v e^{-y}/S_*)$ are opposite and nonzero. Subtracting their polar parts leaves holomorphic functions as required by that lemma, even for a vertical pole.
* On a sequence with initial $|T|=K\to\infty$, $\ell=K^{o(1)}$, one field giving (6) on a fixed ratio disk suffices to find circles in the log ratio free of common zeros over $|T|>K/2$ in a small sector. Radii can be chosen in any sufficiently small fixed interval of positive length, **or in** $[K^{-1/20},2K^{-1/20}]$ about the center of a regular disk. Indeed the amplitude continues to a pole with fixed nonzero residue. After clearing the pole the chain of disks, Jensen and Harnack estimates of [Section 2 of the fixed lift proof](fixed-lifts-with-shared-poles.md) give $K^{o(1)}$ zeros on smaller disks and the same bound on the logarithmic derivative of the remaining factor, with log modulus bounded below by $-K^{o(1)}$. Exclude radii within $K^{-1/10}$ of the distances of the zeros. This costs $K^{-1/10+o(1)}$ in total. On a remaining circle $|D(s)|\ge e^{-K^{1/4}}$ and $|D(se^{i\theta})/D(s)-1|\le e^{K^{1/4}|\theta|}-1$ for small $\theta$, by factoring out the zeros. Gaussian scaling makes the left side of (6) divided by $D(s)$ tend to one uniformly. The same argument on finitely many overlapping patches permits a different field on each patch.
* Fix one such $K$. In a disk, or an annulus between two such circles, containing the initial point, the normalized common curve projects properly to the sector in $T$ by exclusion of the sides. Over a compact part of the sector the two lifted coordinates stay compact, and we use the normalization before taking its universal cover. The projection is onto by properness and openness. A constant projection would give a compact component with nonconstant holomorphic ratio. Thus on these **fixed** determinations there are zeros arbitrarily far on any ray in the sector. With one field regular throughout the closed disk as in (6), the limiting ratios belong to the finite zero set of its amplitude there by Gaussian scaling. We may choose a slightly tilted ray avoiding a finite list of equalities $\Re(cT)=0$ for nonzero constants $c$ at those candidates.

We give two details for **normal incidence**, $q=\pm i$. Both sets in (5) then consist of $i,-i$. Since $\beta=-\alpha$, the function
$$
                      Z=G_+-G_--(P_+-P_-)
$$
has two small traces at the pair $P,P$ by (3). Write $C(S)=q(1/S-S)$, so $P_\pm=e^{\pm T C(S)}$. The amplitude of $Z$ is holomorphic on the log plane. At common zeros
$$
                    Z=e^{-T C(S)}-e^{T C(S)} .                           \tag{7}
$$
If its amplitude vanishes identically on the chosen determination, then $Z=O(e^{-2\Re T})$ on smaller closed sectors and compact ratio disks by [the second integral, (1)](the-second-integral-when-the-angular-amplitude-vanishes.md), also true for $Z=0$. The formula is applicable from the common base point in (2), with compact accesses and small traces. Thus (7) is impossible on a ray with strict exponential growth of one of the two planes. If the amplitude is nonzero, $Z$ has upper bound $O(e^{2\Re T})$ on fixed accesses by the small-trace saddle formula. A strict excess of one plane is again impossible. In strict deficit of both planes, (7) gives (6) for $Z$ with no projected poles. Consequently, whenever $S_*\ne\pm1,\pm i$, we may choose a ray avoiding equality of the two real plane exponents and equality with $2\Re T$ at the finite candidates. Then we either have a contradiction already or a regular comparison against any accessible isolated pole. Here $C=0$ only at $\pm1$, and $C=\pm2$ only at $\pm i$.

The second detail concerns a fixed determination with $T\to+\infty$, $S\to S_0=\pm i$. There are no such common zeros. Set $y=\log(S/S_0)$. If $\Re y\ge0$ take the sign with horizontal pole at $S_0$ in (5), otherwise take the sign with vertical point there. In its own inversion the approaching pole has ratio $e^{-b/\sqrt{2T}}$ with $b=\sqrt{2T}\,y$ or $-\sqrt{2T}\,y$, so $\Re b\ge0$. The other pole stays opposite. For bounded $b$ pass to a limit. The outward shift by $1/\sqrt{2T}$ in log radius gives the nonzero constant factor times
$$
 \frac1{2\pi}\int_\mathbb R\frac{e^{(1+ix)^2/2}}{1+b+ix}\,dx
             =\frac1{\sqrt{2\pi}}\int_0^\infty e^{-bt-t^2/2}\,dt          \tag{8}
$$
for the limit of the field divided by $e^{2T}$, just as in [(4) of the equal modulus proof](equal-residue-at-zero.md). A shift of one suffices since $\Re b\ge0$. The real part of the last integral is positive. For $\Re b=0$ use the Fourier transform of the Gaussian, and for $\Re b>0$ use its convolution with the strictly positive Fourier transform of $e^{-(\Re b)|t|}$.

If $|b|\to\infty$, multiply the divided field by $b$. The same shifted integral tends to a nonzero constant factor times $1/\sqrt{2\pi}$. Indeed in the scaled variable $x=\sqrt{2T}\theta$ the singular factor after this multiplication is $b/(1+b+ix)$ times a bounded analytic factor tending to a nonzero constant, by factoring the exponential difference at zero. The quotient is bounded by $1+|1+ix|$ and tends to one pointwise. The shifted Gaussian bound is $C e^{-c x^2}$. All regular terms cost $O(|b|/\sqrt T)=o(1)$ and the far arcs have a strict gap. These estimates are on fixed accesses, so both cases contradict vanishing.

## 3. Two local conclusions

We first verify the omitted angle condition [(7) here](fixed-lifts-with-shared-poles.md). There are a sufficiently large $A_*$ and sufficiently small $\epsilon_*>0$ such that for each fixed $B_*>A_*$ no sequence of common zeros has $|X|\to\infty$,
$$
 \begin{gathered}
 A_*\le \log|Y|-\log|X|\le B_*,\qquad
                         \log(2+\ell)=o(\log|X|),\\
 |\arg T|<\epsilon_*,\qquad
         \operatorname{dist}(\arg(\alpha Y),\pi/2+\pi\mathbb Z)<\epsilon_* .
 \end{gathered}                                                         \tag{9}
$$
Either choice of the square root is allowed. Pass to limiting phases and ratio. Then $|h|\ll1$, $|j|\gg1$ and $j$ is nearly imaginary in angle. Choose the sign with nonpositive limiting $\Re(\pm\alpha Y/|T|)$. Its vertical exponent is strictly below $2\Re T$ by a linear margin, so (6) holds in a small product neighborhood in ratio and angle. Use Section 2 to fix a circle, then a determination and a ray avoiding equality at the finitely many candidates for the other vertical exponent. For normal incidence avoid also the equalities specified after (7).

For $q\ne\pm i$, excess for the other vertical exponent is impossible by its swept residue, so both signs give (6). Distinct spectral points have distinct projections since equality for different $v_1,v_2$ would imply $v_1 v_2=S_*^2$, impossible in modulus. The two sets are disjoint. The vertical projection is nonreal. Follow the segment to it, stopping at the first projected pole of either sign on the segment. The opposite set is regular there, contradicting the single pole comparison. This includes $q=\pm1$, with residue two. For $q=\pm i$ use (7) with the field already giving (6). Its two projected points are distinct, and we can again stop at the first point on the segment to the vertical projection. This proves (9). Translating either anchor as in the fixed lift proof changes the limiting ratios and angles by zero, so one can shrink the angle and enlarge the fixed ratio bounds there.

**Contact estimate.** At common zeros with $T=K\to+\infty$, $\ell=K^{o(1)}$ and $|S|\to1$, we have
$$
                     \min(|S-1|,|S+1|)=O(K^{-1/20}).                    \tag{10}
$$
Pass to a limit $S_0$ of modulus one. Choose a small disk in $\log(S/S_0)$. We first show how to fix a determination and why the limiting ratio $S_*$ of actual zeros far out on the positive ray in this disk must be $S_0=\pm1$.

For a set missing $S_0$ use its field to choose the side circle from Section 2. Such a set exists except when $q=\pm i$ and $S_0=\pm i$. In this exception take a small fixed closed annulus $r_0\le|\log(S/S_0)|\le 2r_0$. On $|S|\ge1$ take the field with horizontal point $S_0$, and on $|S|\le1$ the one with vertical point $S_0$. In the appropriate inversion that ratio is inside the circle, or on it at a separated angle. The other point stays near the opposite angle. Thus each half-annulus admits finitely many patches for (6), with fixed margins on a sufficiently small sector around positive $T$. The circle selection for patches applies. In all cases fix a large initial point, use proper projection and take a sequence on the positive ray with limiting ratio $S_*$ in the disk.

1. Suppose $q=\pm i$. The limit $S_*=\pm i$ is impossible by (8) and its unbounded version. At every other $S_*$ in the disk one field is regular for (6) locally. This follows by the preceding choice on the two halves when near $\pm i$, and otherwise by separation from both points. If $S_*\ne\pm1$, take a smaller disk about $S_*$ avoiding all four exceptional values. By the same circle and projection argument starting on the fixed positive sequence, choose a slightly tilted ray as in (7). At its limit the two projected poles are distinct, since their product before projection is one. At least one has modulus less than two, since this holds with a strict margin near any initial unit $S_0$ for the pair $i,-i$. Take a segment to a nearest pole and use (7) for the regular comparison. This contradiction forces $S_*=\pm1$, hence $S_0=S_*$ by the choice of the initial disk.

2. Suppose $q\ne\pm i$. The two sets are disjoint. Shrink the original neighborhood so that any equality of projections of different points, or any projection equal to $0$ or $2$, forces $S_*=S_0$. The list of possible ratios is finite.

   If both sets miss $S_0$, both fields give (6). If $S_*\ne S_0$, take a nearest projection, which has modulus less than two by continuity from the unit ratio, and compare against the other field. Thus $S_*=S_0$. If $S_0\ne\pm1$, distinct elements of the same set cannot have equal projections. A smallest projection belongs to $(0,2)$. When only one set has it, use the single pole comparison. When both have it, use the two poles lemma of Section 2 on this positive sequence. This is exactly where the absence of a logarithmic remainder for a reflected pole is needed.

   If one set contains $S_0$, the other gives (6). Suppose first $S_*\ne S_0$. Use a smaller disk about $S_*$ missing $S_0$ and a slightly tilted ray as above. At the finitely many candidate limits avoid equality of the exponent of the pole near the saddle with $2\Re T$, possible since its projection is nonzero. For the field initially omitted, a pole strictly inside its own circle causes no difficulty, and a pole on the circle now has nonzero angular separation. A swept pole with excess contradicts vanishing, and one with deficit has separated angle since positive real ratio greater than one gives excess. The other pole is separated in angle and permits a bulge, or, for a singleton, the two ratios are reciprocal and at most one is swept. Thus (6) holds for both fields. The projection nearest zero is isolated and belongs to the omitted set, giving the single pole contradiction. This proves $S_*=S_0$.

   If this $S_0$ is different from $\pm1$, just one pole of the omitted field occurs at the saddle. For the retained field the Hermite estimate of [Section 2 of the equal modulus proof](equal-residue-at-zero.md) gives a real subsequential limit of $\sqrt{2T}\log(S/S_0)$ on the positive sequence. Use the shifted integral (8) for the omitted field with the shift replaced by a number larger than the absolute limit plus two. The last integral in (8) is strictly positive for either real sign of that limit. The separated pole contributes only a regular saddle term and exponentially smaller terms. This contradiction finishes the proof that $S_*=S_0=\pm1$.

At $S_0=\pm1$ a field missing that point always exists. Choose both an outer circle as before and a circle of radius in $[K^{-1/20},2K^{-1/20}]$ by Section 2, centered in the log ratio at $S_0$. If the original point lies between the two, proper projection in the annulus gives a positive sequence with limit different from $S_0$, since for this determination the inner radius is fixed and positive. We just excluded it. The original point must be inside the inner circle. This proves (10) by subsequences. We used the **full** normalized curve for these projections, regardless of how the initial points were chosen.

## 4. From the local estimates to an inequality on the disk

We give the details of the reduction to the estimates on the parameter disk, in particular where two punctures suffice. Use the notation of [Section 2 of the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md). At $a=P,Q$ take $z_a=1/A$ in the respective chart, and $h_a=(\log(\epsilon/|z_a|))^+$ there and zero elsewhere, with disjoint supports. The difference $h_P-h_Q$ is harmonic up to a bounded summand on $E$. Indeed smooth the cutoffs and subtract a smooth solution of the Poisson equation on $\Sigma$ for the remaining Laplacian, which has integral zero by cancellation of the fluxes. In particular the increments of circular means above their central values differ by $O(1)$ for these two heights on any disk mapped into $E$.

Write $D_i=\log(1/(1-|v_i|^2))$ for $v_1=\xi,v_2=\eta$. Use the harmonic length bounds $P_i$ and the Poisson integrals $P_i^{[2]}$ of their squared boundary densities from [Section 2 of the paired cusp proof](paired-cusps-of-a-common-zero-curve.md). Set
$$
 \begin{split}
 E_0&=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2),\\
 \mathcal E&=1+P_1^{[2]}(\xi)+P_2^{[2]}(\eta)
       +\log^2(3+D_1+D_2+\textstyle\sum_{a=P,Q}(h_a(t)+h_a(u))).
 \end{split}
$$
Thus $\log(2+\ell)\le C E_0$. The distance estimate in Section 2 of the double proof uses a compact surface with punctures and applies here since $g\ge1$. On a disk centered at $x$, with brackets denoting circular means, it gives
$$
 \langle D_i\rangle\le D_i(x)+C(1+\langle h_a\rangle+
                                      \textstyle\sum_b\log(2+h_b(x)))
$$
for either puncture of that projection. A fixed lift of an end has positive harmonic height given by its scaled Poisson kernel, agreeing with $h_a+O(1)$ in the corresponding deep horoball.

Here are the consequences used below, with the inputs to the earlier proofs specified.

* The projections are inner by [Section 1 of the one-wave proof](one-wave-inner-projections.md), which uses the displayed distance estimate and the two signed ordinary traces at one end while the other projection is compact. Thus the measures of the individual lifted heights are singular. On original circles centered at zero, by (4), the height differences, and Jensen for the squared logarithm,
$$
 M=\langle h_P(t)\rangle\to\infty,\quad
 \langle h_a(t)\rangle,\langle h_a(u)\rangle=M+O(1),\qquad
                          \langle\mathcal E\rangle=o(M).                 \tag{11}
$$
Indeed the distance means diverge by innerness, and the squared-density terms are harmonic.
* Let $H$ be the height for a fixed lift of $t=P$. Its measure is absolutely continuous relative to the sum of the measures for the lifts of $u=P$. Apply [Sections 3–4 of the fixed lift proof](fixed-lifts-with-shared-poles.md) using (9), the unequal-size bound of Section 2 and the estimate for $\ell$. For the first distance on a component where $H$ is large use the other puncture $Q$. For the second distance the argument there bounds the mean height at $P$, hence at both punctures by the bounded difference of increments. The summed truncated heights in its Section 4 have just two ends with weight one, since (3) has at most exponential growth. This first gives absolute continuity relative to all second lifts. For a lift at $u=Q$ the two traces are ordinary and subtracting $P_\pm$ leaves both small. Hence [Section 4 of the all-scale comparison](affine-comparison-on-every-scale.md) excludes this pair. In that test $XY$ can be taken positive real with comparable moduli and $o(\log|X|)$ previous turns. The remainders are then $o(1)$ by the oscillatory estimate there, whereas one signed plane has modulus at least one.

Fix a component $\Omega$ of $H>A_1$ with $A_1$ a sufficiently large uniform cutoff. It is simply connected by the minimum principle. Put $v=h_P(u)$ there. As in [(4) of the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md), $h_Q(u)$ has a least harmonic majorant $T_Q$ on $\Omega$ with
$$
                      T_Q\le h_Q(u)+(H-v)^++C\mathcal E .                \tag{12}
$$
In fact on a conformal disk onto $\Omega$ centered at $x$, Section 1 of the [contact argument](two-waves-for-all-rational-exteriors-with-simple-center.md) gives
$$
              \langle v\rangle\le \max(H(x),v(x))+C(1+\langle E_0^2\rangle)
$$
by retaining the central value in the subharmonic inequality of Section 3 of the fixed lift proof. The distance estimates with $Q$ for the first and $P$ for the second bound the distance means in terms of the central distances, the central logarithmic terms and $\langle v\rangle$. Jensen for the squared logarithm and absorption of its sublinear growth give $\sup\langle E_0^2\rangle\le C\mathcal E(x)$. The increments of $h_Q(u)$ and $v$ differ by $O(1)$, proving (12). The constants are uniform in lift, component and center.

We need the following implication with $w=21/20$. Let $L$ be nonnegative superharmonic on $\Omega$, continuous allowing isolated logarithmic infinities. If $L\ge l H-O(1)$ along the comparisons below, then
$$
                               L\ge l(H-A_1) \quad\text{on }\Omega .       \tag{13}
$$
It suffices to have that lower bound when $H\to\infty$ and
$$
 |z_P(t)|,\ |z_P(u)|\asymp e^{-H},\qquad
                      |z_P(t)-z_P(u)|\le C e^{-wH}.                     \tag{14}
$$

Here are the selection details for this implication. By Section 1 of the contact argument, on the conformal disk $H-A_1$ has singular measure still absolutely continuous relative to the sum for the fixed second lifts at $P$. The interior boundary argument uses the bounded distance means above. Absolute continuity persists by decomposing the original measure into summands bounded by multiples of individual second measures, restricting their Poisson integrals and taking singular parts. If (13) fails, the greatest harmonic minorant of $L$ has measure with density $d_0<l$ at a differentiation point of that singular measure where some second height has positive finite relative density $q_0$. Use [(5)–(8) of the contact argument](two-waves-for-all-rational-exteriors-with-simple-center.md). They apply to this $L$ since the Green potential of its difference from the minorant is precisely the nonnegative potential used in the selection, with isolated infinities allowed. They give comparison points with $L\le d_0 H+o(H)$, on the two fixed lifts. The logarithmic increments of $Y$ are $q_0$ times those of $X$ up to $o(1)$ on fixed disks with missed coordinate projections of length $o(1)$. The lifted arguments are $o(H)$, since the half-plane charts agree with the physical logarithms up to constants and exponentially small errors.

As in Section 3 there, $q_0=1$ and the modulus ratio stays bounded above and away from zero. Otherwise a bounded rotation in a sufficiently large fixed disk makes the larger signed exponent grow at a fixed positive rate, contrary to the unequal-size bound. One can choose $T=K$ positive real with $\log K=H+O(1)$ by using the small missed real projection for $\log T$. At a limiting ratio the moduli of $h,j$ in Section 2 must both equal one. Indeed they are reciprocal. If one is larger, the corresponding $h+1/h$ or $j+1/j$ lies outside $[-2,2]$, and a simultaneous rotation available in that same comparison gives a single dominant swept residue, as in [Section 1 here](large-residue-at-zero.md). The lifts are fixed and previous turns cost $o(H)$, so (10) applies. Since $Y/X=S^2$, it gives exactly (14). This contradicts $d_0<l$, proving (13). Reflection supplies the assertion over $u=Q$ with the variables exchanged. We may add the reflected error to $\mathcal E$ throughout, preserving (11).

## 5. Using just the two poles

Take integers $N=1000(g+1)$, $n=N-2g$. For $t$ near $P$ take the vector $F_t(u)$ of a holomorphically varying basis of the functions in $\mathcal L(NQ)$ vanishing to order at least $n$ at $t$. Here $\mathcal L(NQ)$ means meromorphic functions on $\Sigma$ with pole divisor bounded by $NQ$. As in [(6) of the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md), Riemann–Roch gives
$$
 \|F_t(u)\|\asymp e^{N h_Q(u)}
       \begin{cases}|z_P(t)-z_P(u)|^n & u\text{ near }P,\\
                    1 & u\text{ away from }P.
       \end{cases}                                                       \tag{15}
$$
The residual degree is $2g$, and requiring one extra zero anywhere drops the dimension by one. A fixed invertible minor gives the local basis, and compactness gives both bounds after removing the diagonal factor or clearing the pole. Take the $t$ chart strictly smaller than the $u$ chart in the first case.

Apply (13) to $L=C+N T_Q-\log\|F_t(u)\|$, with $l=wn$ by (14)–(15). It is nonnegative superharmonic by (15), and (4) excludes identical vanishing. Using (12) gives
$$
         \log\|F_t(u)\|\le N h_Q(u)+N(H-v)^+-wnH+C\mathcal E .             \tag{16}
$$
When $H>v+C_1$ for large $C_1$, the lower bound in (15) gives $(wn-N)H+(N-n)v\le C\mathcal E$. Since $wn>N$, in all cases
$$
                        (h_P(t)-h_P(u))^+\le C\mathcal E .                \tag{17}
$$
Outside the deep lifts this only uses that $h_P(t)$ is bounded. By (11) the absolute difference has mean $o(M)$. Reflection gives the same conclusion at $Q$.

Use the space $\mathcal L(NP)\otimes\mathcal L(NQ)$ of dimension $(N-g+1)^2$ for functions $F(t,u)$. Put $b=101N/100$. At $(P,P)$ impose on
$$
                      z_P(t)^N F(t,u)
$$
the vanishing of every coefficient with exponents $i,j\ge0$ and $i+w j<b$ in the coordinates $z_P(t),z_P(u)-z_P(t)$. At $(Q,Q)$ impose the same conditions on $z_Q(u)^N F(t,u)$ using $z_Q(u),z_Q(t)-z_Q(u)$. The two counts together are at most $(b+1+w)^2/w$ by covering the lattice points with unit squares in the enlarged triangles. This is less than $(N-g+1)^2$. Take a nonzero $F$ satisfying both sets of conditions.

If $F(t,u)$ is not identically zero on the parameter disk, apply (13) on $\Omega$ with
$$
                     L=C+N(H+T_Q)-\log|F(t,u)| .
$$
The global pole bound makes this nonnegative. At (14) the Taylor conditions after clearing the pole give $l=b$. By (12) and (17) this yields
$$
       \log|F(t,u)|\le N(h_P(t)+h_Q(u))-b h_P(t)+C\mathcal E .
$$
There is also the estimate subtracting $b h_Q(u)$ by reflection, applying the argument to the reflected function with the variables exchanged. Each estimate extends away from the corresponding deep lifts by the crude pole bound. The mean of $\min(h_P(t),h_Q(u))$ is $o(M)$ by (17) and the disjoint supports of $h_P(u),h_Q(u)$. Taking the better bound gives
$$
                \langle\log|F(t,u)|\rangle\le(2N-2b)M+o(M)\to-\infty,
$$
contradicting Jensen's inequality. This proves the identical vanishing.

For completeness use the compact curve argument of [Section 4 of the double proof](two-prescribed-waves-on-the-double-of-the-exterior.md). Normalize the compact irreducible component of the zero divisor through the arc. Its two maps $t,u$ to $\Sigma$ have equal degrees by reflection of the arc. Removing their fibers over $P,Q$ gives a punctured curve covered by our parameter disk. Indeed pull back the product of covering disks to this punctured normalization. Its connected sheet through the germ stays in the common zeros by continuation, and conversely the identical vanishing just proved puts the continued germ on this sheet after separation of branches. At a point over $t=P$ of order $a$, a radius to its lifted cusp has $H=aH_C+O(1)$, $\mathcal E=o(H_C)$, where $H_C$ is the cusp height tending to infinity. This is estimate (9) there. Local power series bound all heights by $O(1+H_C)$, Schwarz–Pick bounds distances logarithmically and the squared-density Poisson integrals are $o(H_C)$ on these radii by integrability.

Now (17) forces $u=P$ with order at least $a$, hence with exactly that order and no additional preimages by equality of degrees. Reflection gives identical fibers with orders at $Q$. At $P$, $H-v=O(1)$ and (15)–(16) give
$$
                         |z_P(t)-z_P(u)|\le e^{-wH+o(H)} .
$$
Since $w>1$, the leading coefficients agree. Take the harmonic function on $E$ equal to $h_P-h_Q$ up to a bounded summand from Section 4. Its values at $t,u$ differ by a harmonic function on the compact normalization, removable at both fibers by equality of orders. The constant is zero by the leading coefficients. Near $P$ the harmonic function on $E$ equals $-\log|z|$ for a simple local coordinate $z$, by absorbing the harmonic remainder. Thus $z(t)/z(u)$ has constant modulus one and limit one. This forces $t=u$ identically, contrary to (4).

Finally the zeros of a nontrivial real component of $U$ near any zero lie on finitely many real analytic arcs. Divide its polar expansion by the leading radial power and apply the implicit function theorem at the simple angular zeros of its leading harmonic polynomial. Accumulation of zeros of $U$ on any arc forces a whole common arc by analyticity. This proves Theorem 3.

## 6. Passage to positive thickness

We prove Theorem 2. Suppose there are distinct matches $D_j,H_j$ satisfying (1) for $D_j,I_j$ with tolerances tending to zero. Pass to a subsequence and rigid motions in a fixed enlarged ball so the segments are horizontal on the real axis, their endpoints converge and the directions converge. Adjust the constant phases. The limiting union consists of intervals $I$ after merging touching or overlapping segments, and possibly isolated points. Call the full compact limit $K$. Let $E_j$ be the exceptional compact set in (1).

The energy and cutoff argument of [Sections 1–2 of the capacity proof](one-wave-near-a-segment-by-capacity.md) applies verbatim off $K$. Indeed $c(E_j)\to0$ gives functions $0\le h_j\le1$ equal to one almost everywhere on $E_j$ and tending to zero in $H^1$ on the fixed ball. Then $(1-h_j)\varphi$ is an admissible test eventually for every smooth test supported off $K$. Also $|D_j|\to0$. The zero-extended total fields $U_j$ are uniformly bounded in local $H^1$. Otherwise normalization and the imaginary flux identity force zero outgoing limit outside the ball, and thus zero almost everywhere by the tests, connected complement and zero area of $K$. Strong $L^2$ convergence and the real energy identity then contradict normalization. Consequently the fields converge along a subsequence weakly in local $H^1$, strongly in local $L^2$ and almost everywhere to a field $U$ with the limiting incident wave and outgoing remainder. Representation gives the uniform far bound $O(|x|^{-1/2})$ for the scattered parts. The limit solves Helmholtz off $I$, since isolated points are removable by logarithmic cutoffs. If $I$ is empty we have the incident wave alone.

We verify zero trace when $I=\bigcup_{\nu=1}^r[a_\nu,b_\nu]$ has positive length, the intervals listed from left to right with positive gaps. The following elementary equilibrium calculation replaces (3) of the capacity proof. Write
$$
        B(z)=\prod_\nu (z-a_\nu)(z-b_\nu),\qquad
                       \sqrt{B(z)}\sim z^r \quad (z\to\infty)
$$
with cuts along $I$. Choose the monic polynomial $p_0$ of degree $r-1$ with
$$
            \int_{b_\nu}^{a_{\nu+1}}\frac{p_0(x)}{\sqrt{B(x)}}\,dx=0
                                    \qquad(1\le\nu<r).
$$
The linear system is invertible since a nonzero real polynomial of degree at most $r-2$ satisfying the homogeneous conditions would have a root in every gap. For the same reason $p_0$ has one simple root in each gap. Thus
$$
            d\mu_I(x)=\frac{|p_0(x)|}{\pi\sqrt{|B(x)|}}\,dx
                       \quad (x\in I)
$$
is positive and has Cauchy transform $\int(z-x)^{-1}d\mu_I(x)=p_0(z)/\sqrt{B(z)}$. Indeed deform the Cauchy contour to the cuts. The upper boundary value is $-i |p_0|/\sqrt{|B|}$ since the signs alternate in both factors, and endpoint circles contribute zero. The leading coefficient at infinity gives total mass one. The logarithmic potential is continuous, by the inverse square root endpoint bounds. It is constant on each interval since the Cauchy transform has purely imaginary upper value there, as follows by integrating just above any interior subinterval and taking the limit. The gap integrals show that all constants agree. The mass-zero energy inequality (2) in the capacity proof now gives minimality, with common potential $-\log c(I)$.

We have $\liminf c(I_j)\ge c(I)$. Indeed restrict $\mu_I$ to compact subintervals exhausting $I$ except the finitely many limiting endpoints of the original segments. Each such finite collection away from these endpoints is eventually covered by $I_j$. Normalize the restrictions and use convergence of their energies by integrability. It follows from (1) that there are probabilities $\mu_j$ on $D_j$ of logarithmic energy at most $-\log c(I)+o(1)$. They give mass tending to zero to $E_j$ since the kernel is bounded below on the fixed ball and the energy on $E_j\times E_j$ is at least $\mu_j(E_j)^2\log(1/c(E_j))$ when the mass is positive. Every weak subsequential limit is supported on $K$ and has finite energy by lower semicontinuity, hence gives no mass to isolated points. By continuity of the potential of $\mu_I$ the mutual energies therefore tend to $-\log c(I)$. Thus the energy of $\mu_j-\mu_I$ tends to zero. Inequality (5) of the capacity proof, obtained by testing the mass-zero inequality with a cutoff times $|U_j|$, gives $\int|U_j|\,d\mu_I\to0$. The density is bounded below on every compact interior subinterval. Weak trace convergence gives zero trace on $I$.

By Theorem 3 the zeros off $I$ are locally finite. To recall the final contradiction in [Section 5 of the segment proof](two-nonparallel-waves-near-any-segment.md), the $H_j$ are bounded by the uniform far estimate at exposed farthest points. If $H_j\subset D_j$, a disagreement component inside $D_j$ carries a nonzero Dirichlet solution at eigenvalue one, impossible by Faber–Krahn since $|D_j|\to0$. Otherwise take a component $\Omega_j$ of the exterior of $D_j$ minus the closure of the unbounded common exterior containing an interior point of $H_j$ outside $D_j$. By Rellich uniqueness and the boundary conditions $U_j$ vanishes on its boundary. Truncation of real and imaginary parts away from zero gives $\mathbf1_{\Omega_j}U_j\in H^1_0(\Omega_j)$, nonzero by continuation. Faber–Krahn bounds $|\Omega_j|$ below. These extended restrictions are bounded in $H^1$ in a fixed ball and have a nonzero strong $L^2$ limit $W$ along a subsequence, since $U_j\to U$ strongly there and $U\ne0$ almost everywhere. But $W/U$ is locally $H^1$ off $I$ and the isolated zeros and takes only the values zero and one almost everywhere. It is constant by differentiating its square on this connected open set, and is zero far away. This is impossible.

For Theorem 1 project $D$ orthogonally onto the line. The image is a union of at most $m$ intervals, in a fixed enlarged ball for thickness at most one. Logarithmic capacity cannot increase under projection. Indeed every probability on the projected set lifts to $D$ by taking the lowest point in each fiber. This choice is Borel since the sublevel sets of the minimum height are compact by projection. Pushing a lifted probability forward cannot decrease its logarithmic energy. Thus (1) holds with $I$ this image and empty exceptional set if the strip half-width is less than the tolerance in Theorem 2. This proves both assertions.

**What worked.** Reflection gives two genuinely meromorphic pole terms in the angular integral. At normal incidence subtracting the known planes gives a regular comparison, and choosing the sign on the appropriate side of the saddle gives (8). A shrinking inner circle yields an exponent strictly larger than one in (14). Splitting the permitted poles between the two variables then gives enough coefficients for the global argument.

**Limitations.** A comparison that counts only distinct projected poles fails for the coincident cases. The proof uses collinearity in (3) and finitely many limiting intervals to obtain a compact surface of finite genus. It gives no explicit thickness or conclusion for an arbitrary collection of limiting gaps without a condition such as (1). The [checks](check_several_segments.py) test algebra and estimates in the proof, not the continuation or compactness arguments.

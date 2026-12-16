# A fixed pair of lifted ends with one wave and a simple pole at zero

Assume the planar rational exterior hypotheses of the [simple pole theorem](simple-pole-at-zero.md), including $0<|b_1|<|a|$, with at least one additional nonzero pole. Only **one incident direction** is assumed here. Use the notation of that proof,
$$
 X=A(t),\quad Y=B(u),\quad \alpha=ik\bar d/2,\quad\beta=ikd/2,
 \quad\lambda=k^2/4,\quad c=a/\bar b_1,\quad
             \sigma=c\alpha,\quad \gamma=\beta/c .
$$
The physical conjugate supplies the sign change of all four exponents. The original diagonal near the pair $t=u=0$ is $X=cY+\delta(1/Y)$ with $|c|>1$.

**Proposition.** On the parameter disk of a reached off-rim common zero arc of this field and its physical conjugate, the height measure of every specified lift of $t=0$ shares nonzero measure with that of some fixed lift over
$$
                      u=0\quad\text{or}\quad u=\bar p_j.                    \tag{1}
$$
In the first alternative the all-scale comparison has slope one almost everywhere on the common part, and its centers satisfy $X/Y\to c$. In particular the statement can be used when two incident directions are opposite.

The main problem is to bound the means of a height on the second projection while the first projection stays at $t=0$. For two nonparallel waves this followed from an exponential lower bound in every direction. Here we obtain the bound using an omitted interval of angles. We give the analytic estimates first.

## 1. A representation near the two original poles

Use (3) of the [simple pole proof](simple-pole-at-zero.md), so $t,u$ approach zero with prescribed lifts. Set $x=X-X_0$, $y=Y-Y_0$ for fixed sufficiently large anchors on the respective terminal rays, using bounded angular adjustments. These anchors can be fixed near any limiting pair of rays. Use
$$
      T^2=-\lambda xy,\qquad s=T/x,\qquad
      h=\alpha/s,\quad j=\sigma y/T=-\sigma s/\lambda,\quad |hj|=|c| .
$$
We describe the field for $|x|,|y|$ comparable. Denote by $\ell$ the combined compact access length, including turns taken at cutoff circles. After fixing bounded terminal angle windows, all estimates for changes of determination below have a factor at most $C\exp(C\ell)$.

At the translated axes put $F(x)=U(X_0+x,Y_0)$, $G(y)=U(X_0,Y_0+y)$, $U_0=F(0)=G(0)$. Let
$$
    \mathcal F(w)=\int_0^\infty e^{-w p}F'(p)\,dp,\qquad
    \mathcal G(v)=\int_0^\infty e^{-v p}G'(p)\,dp                            \tag{2}
$$
initially along the two chosen rays with large positive decay. The following facts apply on the continued paths.

* $\mathcal F$ is holomorphic on the logarithmic plane except at $w=\alpha$, with simple pole of residue $\alpha e^{\alpha X_0+\beta Y_0}$. This follows from the [small trace estimate](equal-pole-small-traces.md) after subtraction of the incident trace.
* $\mathcal G$ continues along all paths off $0,\sigma$. At $\sigma$ it has a simple pole term with nonzero coefficient and a remainder $O(1+|\log|v-\sigma||)$ on bounded turns there. This is (7) of the simple pole proof after transport to $X_0$, multiplication by $v$ and subtraction of $U_0$. At these anchors the residue is
$$
            -\sigma e^{(\alpha-\gamma)\delta(0)+\gamma X_0+\sigma Y_0}.
$$
The sign-reversed formulas use the same anchors. For either transform the contribution of the trace changes is holomorphic on the entire logarithmic plane and bounded by $C\exp(C\ell)$ on fixed compact continuations. Indeed a change at either end is small by the small trace estimate. Rotate the terminal integration ray after a bounded connecting path on the lift. These bounds also follow for derivatives on smaller compact sets. The direct determinations in the fixed angular windows do not depend on the earlier turns, which are included in the changes.

The characteristic formula is $U_0 J(xy)$ plus two convolutions with the derivatives in (2), where $J(z)=\sum_{m\ge0}(-\lambda z)^m/(m!)^2$. The horizontal convolution is
$$
       \frac{1}{2\pi i}\int e^{w x-\lambda y/w}\mathcal F(w)\,\frac{dw}{w}, \tag{3}
$$
and the vertical one has $x,y$ exchanged and $\mathcal G$ in place of $\mathcal F$. This follows by Laplace inversion along the initial rays, since the transform of $J(p y)$ is $e^{-\lambda y/w}/w$. Inversion is absolute on the initial lines at infinity since the derivative transforms are $O(1/|w|)$ there by integration by parts, also on slightly tilted tails by rotating the rays through small angles.

Here are details to specify the saddle estimates we will use. Assume $|\arg T|<\pi/2$ with a fixed positive margin. In (3) take the circular arc at radius $|s|$ and join its ends to infinity along two rays tilted slightly into $\Re(w x)<0$ relative to the central $x$ direction. The orientation on the arc is counterclockwise. Choose the tails away from the pole angle. Use the corresponding radius $|-\lambda/s|$ in the vertical formula. These contours follow by deforming the initial lines, first with the target on its central ray, then continuing in a small angular neighborhood. The large connecting arcs disappear by the tilted decay and the extra denominator. Slit radially from either crossed singularity to the arc, as in Section 2 of the simple pole proof. Detours about a simple pole term contribute its residue. The vertical logarithmic remainder is integrable on both sides down to the singularity.

Near $w=s$ the variable is $w=s e^{i\theta}$. The vertical arc uses $v=(-\lambda/s)e^{-i\theta}$ and gives the same orientation after changing limits. Both phases are $2T\cos\theta$. Denote the local amplitude as a function of the log ratio $z=\log s$ by
$$
                 D(z)=U_0+\mathcal F(e^z)+\mathcal G(-\lambda e^{-z}) .      \tag{4}
$$
It uses the continuations reached on the arcs. For a fixed small $\theta_0>0$, the saddle contribution is
$$
              \frac1{2\pi}\int_{-\theta_0}^{\theta_0}
                              e^{2T\cos\theta} D(z+i\theta)\,d\theta .     \tag{5}
$$
The rest of the arcs has a strict exponential gap from $2\Re T$. On each tail the real exponent has the form $A r+B/r$ for $r\ge1$ with $A$ strictly negative of order $|T|$. It is bounded above by the maximum of zero and the value at the arc end. On a radial slit the same maximum principle with the two endpoints and zero applies, by convexity for $B\ge0$ and monotonicity or negativity otherwise. Thus (5) has error bounded by $C\exp(C\ell+2\Re T-\epsilon |T|)$ if every swept singularity has exponent strictly below $2\Re T$ by a fixed linear margin and all slits are angularly separated from the saddle. The singularity exponents are
$$
                   (h+1/h)T,\qquad (j+1/j)T .                            \tag{6}
$$
The horizontal pole is not swept if $|h|<1$. For $|j|>1$, if the second real exponent is strictly above $2\Re T$ by a linear margin, its residue dominates provided $|h|<1$ and $\ell=o(|T|)$. The slit has a strict endpoint maximum with positive derivative in its radial direction there, so the log remainder costs a relative $O(\log|T|/|T|)$ as in the simple pole proof. All assertions are local in the limiting phases and ratio, with fixed strict margins. If both traces are small, (5) with the exponential error holds on every closed subsector of the right half-plane for $T$, since there are no nonzero singularities. The determinations in (4) then continue as the terminal angles rotate in that half-plane, by deforming inside the overlapping sectors. In particular they are unchanged near the saddle for fixed $s$ while the argument of $T$ varies there.

## 2. An omitted angle at a large fixed ratio

There exist a sufficiently large constant $A_*$ and a small $\epsilon_*>0$ with the following property. For any fixed $B_*>A_*$ there is no sequence of common zeros at the two original poles with
$$
 \begin{gathered}
   A_*\le \log|Y|-\log|X|\le B_*,\qquad \log(2+\ell)=o(\log|X|),\\
   \operatorname{dist}(\arg(\sigma Y),\pi/2+\pi\mathbb Z)<\epsilon_*,
    \qquad |\arg\sqrt{-\lambda XY}|<\epsilon_*                            \tag{7}
 \end{gathered}
$$
and $|X|\to\infty$. The root in (7) may be chosen with either sign.

Suppose otherwise and take a subsequence with fixed limiting phases and ratio. Use the anchors of Section 1. The changes to the angles and log ratio from translation are $o(1)$. Write $K$ for the initial $|T|$ of a member of the sequence. Then $\ell=K^{o(1)}$. Choose $A_*$ large enough that $|h|$ is small, $|j|$ is large, and
$$
       \min_{\pm}|1\pm(j+1/j)/2|>
            \max_{\pm}|1\pm(h+1/h)/2|>2                                  \tag{8}
$$
with strict margins, also for nearby ratios. This is possible since $|j|=|c|/|h|$ and $|c|>1$. We can require **both** moduli on the right to exceed two. The vertical slit is away from the saddle for both signs by the two angle restrictions, taking $\epsilon_*$ small. Select a sign with $\Re(\sigma y)\le0$ in the limit after division by $K$. The vertical exponent in (6) is strictly below $2\Re T$ by a linear margin since $|1/j|$ is small. Thus (5) applies with the exponential error in a small product of a disk in $z$ about the initial value and a strip in $\log T$ about the initial phase, extending to arbitrarily large real part. We use $|T|>K/2$ throughout. The disk and angular widths can be fixed on the subsequence.

**Fixing a determination.** We explain the slight change to the [side-circle argument, Sections 2–3](every-ordinary-pole-requires-a-finite-coordinate.md). The amplitude now has a second singularity at $e^z=\gamma$, with $|\gamma|<|\alpha|$. On the covering of $|e^z|>|\gamma|$ the function
$$
                          (e^z-\alpha)D(z)
$$
is holomorphic, and at every logarithm of $\alpha$ it has the same nonzero value $\alpha e^{\alpha X_0+\beta Y_0}$. Use bounded arguments for $s$ putting earlier turns in the trace accesses. On fixed compact subsets of this half-plane the log upper bound for the modulus is $O(1+\ell)$ by (2). The vertical determination is continued from the saddle, so all continuations to such compact sets use fixed paths avoiding the vertical singularity. After passing to our limiting windows, only the small changes depend on the previous histories.

One can take a disk centered at a log of $\alpha$ and of radius less than the distance to the vertical singularity as a starting disk, then a finite chain of overlapping disks in the half-plane to the target. Equivalently map this half-plane to a unit disk with the chosen log of $\alpha$ at its center and work on fixed concentric compact subdisks containing the target with margins. Jensen and the Blaschke and Harnack estimates of the cited argument bound the number of zeros on the target neighborhood and the log modulus and first logarithmic derivative of the nonvanishing factor by $K^{o(1)}$, also in the original coordinate. More explicitly, factor out the zeros on an intermediate disk using Blaschke factors and apply Harnack to the positive deficit of the remaining log modulus from its upper bound. Its central deficit is at most that upper bound minus the log of the known central modulus. Möbius denominators and derivatives on the smaller disk are uniformly controlled.

Choose a circle about the initial $z$ with radius between two fixed sufficiently small positive constants, at least $K^{-1/10}$ from these zeros. Their excluded radial intervals have total length $o(1)$. On the circle $|D|\ge\exp(-K^{1/4})$ and for small real $\theta$
$$
              |D(z+i\theta)/D(z)-1|\le\exp(K^{1/4}|\theta|)-1 .
$$
Indeed the individual numerator ratios have error $O(K^{1/10}|\theta|)$, and the remaining log derivative bound is $K^{o(1)}$. The saddle integral after division by $e^{2T}D(z)/\sqrt{4\pi T}$ tends uniformly to one by scaling $\theta$ by $\sqrt{|T|}$, using $\Re T\ge c_0 |T|$. Thus the side circle contains no zero over the strip. The exponential error in (5) is smaller than the leading term.

Fix one such large $K$ with this circle. The curve through the chosen point inside the cylinder projects properly onto the strip by the compactness of normalization over compact sets and exclusion of the side. A nonconstant proper holomorphic projection is onto, and a constant projection would give a compact component carrying the nonconstant ratio coordinate. Thus we have zeros over arbitrarily large $|T|$ on every ray in the angular window, all on the fixed determinations. Every limit $s_0$ of their ratios is a zero of the selected amplitude by (5) and Gaussian scaling. There are only finitely many such values in the closed disk, since that amplitude has a nonzero pole on continuation.

**The two signs.** Choose a ray in the window avoiding
$$
                  \Re((\pm(j+1/j)-2)e^{i\arg T})=0
$$
for each of the finitely many limiting ratios. These are finitely many excluded angles since $|j|>1$. Pass to a limiting ratio on the selected ray. If the other sign has a strict excess then its vertical residue dominates, impossible. Otherwise (5) applies to both signs with an exponential error. Each amplitude has a simple horizontal pole and a possible vertical singularity off the saddle.

Apply the [comparison of two angular integrals, Sections 2–4](different-poles-of-the-two-angular-integrals.md) with large parameter $2T$. We detail the singularities needed there. Under $v=1-\cos\theta$ the two values of the exponential angular variable are reciprocal roots. A horizontal pole projects to $p_\pm=1\mp(h+1/h)/2$ at the limiting ratio. A vertical singularity projects to $1\mp(j+1/j)/2$ since the ratio $\gamma/s$ is $1/j$. Thus by (8) the latter are beyond **both** horizontal distances. If $h$ is nonreal the two horizontal values are nonreal and distinct, and the segment from zero to either one misses the other and $2$ (their sum is two). If $h$ is real, choose the negative horizontal value, since $|h|<1$. Its segment misses the other value and $2$. Use rays on the two sides of the negative axis with opposite lifted arguments for the large parameter, as justified after (9) of the [opposite-direction proof](opposite-waves-for-rational-exteriors.md).

The estimates (6)–(7) of the angular comparison apply along our fixed complex ray because $\Re T$ is a fixed positive fraction of $|T|$. The two short segments bypassing the selected horizontal value can be taken just longer than its modulus and shorter than every vertical distance. On their swept region all vertical terms therefore continue holomorphically, including for small perturbations of the limiting ratio. Only one inverse angular branch meets the selected horizontal pole, with nonzero residue by (2). The exponential comparison (8) there on the two auxiliary segments and the resulting residue contradiction apply verbatim. This proves (7).

## 3. Bounding the mean of the other height

Use the parameter disk and notation of the [one-wave fixed lift proof](one-wave-paired-lifts.md). Innerness follows from the [one-wave innerness proof](one-wave-inner-projections.md), since with one projection compact that proof needs only the incident trace plus a small term at the opposite ordinary exterior end. The small trace proposition gives this. In particular the lifted height measures are singular. On a component where the specified height $H$ at $t=0$ is sufficiently large, use its conformal disk coordinate. Set
$$
  h_0=\log|X|=H+O(1),\qquad v=\log|Y|\quad\text{in the }u=0\text{ chart}.
$$
The symbol $h_0$ here is a height, distinct from the complex ratio $h$ in Section 1. The subharmonic function $E$ of Section 1 of the fixed lift proof is at least one and satisfies $\log(2+\ell)\le C E$. We recall $E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2)$, where $\xi,\eta$ are the two projections to covering disks, $D_i$ are the logarithms of the reciprocals of one minus their squared moduli, and the positive harmonic $P_i$ have square-integrable boundary densities. These path estimates use only the finite puncture set.

Take $L=10^7$. There are fixed $A\ge A_*$ and $C_0$ sufficiently large with the following two properties in the chart.
* When $v\ge C_0 E$, $v-h_0\ge A$, the angle of $\sigma Y$ lies within $\epsilon_*/2$ of $\pi/2$ modulo $\pi$. Otherwise take a sequence with both constants increasing. Then $|X|=o(|Y|)$, $\ell=o(|Y|)$ and one of the two signed vertical residues dominates by the unequal-size estimate at the end of Section 2 of the simple pole proof.
* When also $v-h_0\le A+2L$, one value of $\arg X$ modulo $2\pi$ is omitted, locally fixed by the choice between the two angle intervals of $\sigma Y$. Indeed for the central angle of $Y$ in that interval take the ray of $X$ making $-\lambda XY$ positive real. At that ray the actual angle of the suitable square root is within $\epsilon_*$ of zero. Increasing $C_0$ with $A,L$ now fixed gives the omission by (7), since otherwise $\log(2+\ell)=o(h_0)$ and $h_0\to\infty$ on a sequence.

Write $\theta$ for the angular deviation in the first assertion, and where the second applies unwrap $\arg X$ to an angle $\varphi$ centered opposite the omitted ray. We have $|\theta|\le1$, $|\varphi|\le\pi$ on their respective regions. Their gradients are the harmonic conjugate gradients of $v,h_0$. We give details of the estimate since $\varphi$ need not be close to zero.

On each parameter circle of radius less than one let $B$ be the harmonic extension of the boundary values of $C_0 E$ to its interior. Put $M=\max(h_0,B)$, $s=v-A-M$ and define
$$
\begin{aligned}
 \chi(s)&=\sin^2(\pi s/L)\quad(0<s<L),\qquad \chi=0\text{ elsewhere},\\
 \Phi''(s)&=\chi(s)/L^2,\qquad \Phi(0)=\Phi'(0)=0,\\
 r(y)&=0\ (y\le-L),\qquad r(y)=\sin^2(\pi(y+L)/(2L))\ (-L<y<0),
                              \qquad r(y)=1\ (y\ge0),\\
 f_0&=10^6+\theta^2+r(h_0-B)\varphi^2,\qquad F=\chi(s) f_0-\Phi(s).
\end{aligned}
$$
Use angular terms only where their multipliers are positive and set $F=0$ off the chart. This is valid since $B\ge C_0 E$ and $\chi r>0$ implies $A<v-h_0<A+2L$. The chart cutoff has a margin by increasing $C_0$.

We claim $F+M+B^2$ is subharmonic. On each side of the interface $h_0=B$ write $a_0=|\nabla v|$, $b_0=|\nabla h_0|$, $d_0=|\nabla B|$, $N=a_0+\sqrt r\, b_0+d_0$. Thus $|\nabla s|\le N$. For $0<s<L$,
$$
 \begin{gathered}
  10^6\le f_0\le10^6+12,\qquad |\nabla f_0|\le10N,\\
  \Delta f_0\ge 2(a_0^2+r b_0^2)-10^{-4} N^2 .
 \end{gathered}
$$
Indeed $|r'|\le4\sqrt r/L$, $r''\ge-10r/L^2$ and $\nabla h_0\cdot\nabla\varphi=0$. The remaining mixed term costs at most $16\pi\sqrt r\,b_0 d_0/L$. In
$$
        \Delta F=\chi\Delta f_0+2\chi'\nabla s\cdot\nabla f_0+
                           (\chi'' f_0-\chi/L^2)|\nabla s|^2
$$
we have $|\chi'|\le7\sqrt\chi/L$ and $\chi''=2\pi^2(1-2\chi)/L^2$. For $\chi\le1/4$ the last coefficient is at least $8\cdot10^6/L^2$. Completing the square thus loses less than $0.001\chi N^2$. For $\chi\ge1/4$ the combined loss is at most $(280/L+8.1\cdot10^7/L^2)\chi N^2$. Therefore $\Delta F\ge2\chi(a_0^2+r b_0^2)-0.01\chi N^2\ge-d_0^2$. Off the transition the function is affine in $s$ or zero. At the interface the coefficient of the positive measure $\Delta M$ in $F+M$ is $1-\chi'f_0+\Phi'>0$, since $\pi(10^6+12)/L<1$. The other cutoffs have continuous first derivatives. This proves the claim, including the interface by the normal derivative jump as in Section 2 of the fixed lift proof.

Since $\Phi$ is affine of positive slope for $s\ge L$, taking means gives
$$
             \langle\log^+(1/|u|)\rangle
                                  \le C+C\langle E^2\rangle .
$$
Here $v$ differs by a bounded constant from the end height, $M\le h_0+B$, $h_0$ is positive harmonic, and the central value of $F$ is bounded below independently of the circle. The last paragraph of Section 2 of the fixed lift proof now gives bounded means of $D_2$ and an absolutely continuous harmonic majorant for $E$ by the Poisson comparison at $u=0$. In particular all second puncture heights have bounded means.

## 4. Passage to the specified lifts

Apply Section 3 of the same fixed lift proof, weighting the sum of truncated heights at the additional punctures by their pole multiplicities as in [Section 1 here](rational-exteriors-with-multiple-poles.md). Include $u=0,\infty$ with unit weights. For the resulting sum $S$ the log bound for the remainder after subtracting the plane is
$$
            C(1+\ell+e^{h_0/2}+e^S+e^{(h_0+S)/2}),
$$
since the reflected trace at zero has at most exponential growth in $|Y|$. Thus where $H$ would exceed a sufficiently large multiple of the sum of one, the majorant of $E$ and the summed harmonic majorants of the truncated heights, $\arg(\alpha X)$ must be confined to a short interval modulo $\pi$. The bounded conjugate and boundary argument of (7) there applies unchanged. Consequently the chosen height measure is absolutely continuous with respect to the sum over all the other lifts. We do **not** invoke separation at $t=u=0$.

The [oscillatory comparison](affine-comparison-on-every-scale.md) at $u=\infty$ and the [finite-coordinate proposition](repeated-poles-at-finite-coordinates.md) at $u=1/p_j$ require just one wave and the trace estimates already verified. This leaves (1). At $u=0$ apply (1)–(3) of the all-scale comparison to the two simple charts $\log X,\log Y$. If the differentiation ratio differs from one, or the modulus ratio is unbounded in either direction along a subsequence of centers, take a bounded imaginary shift in the fixed disk to make the larger signed exponent grow at a fixed positive rate. Such shifts are available since the slope is positive and both missed projections tend to zero on any sufficiently large fixed disk. This contradicts the unequal-size estimates of the simple pole proof. For any limiting nonzero finite ratio the same comparisons with all simultaneous phase rotations in Section 3 there force $X/Y\to c$. This last step uses the two exponents in (6) of **one** field, since $|hj|>1$. It uses no second incident direction.

**What worked.** The two horizontal poles for the two signs are closer in the angular integral than either reflected singularity at a sufficiently large fixed ratio. This excludes a single angular interval. Widening the transition in the subharmonic estimate allows a bounded choice of angle in place of a small angle.

**Where this stops.** The conclusion at the original pair gives a limiting ratio. It still permits a constant displacement, and a one-wave match could in principle use the second alternative of (1).

[Checks](check_sharing_lifts.py) test the separation of the projected singularities, the angular cutoffs and the constants in the mean estimate.

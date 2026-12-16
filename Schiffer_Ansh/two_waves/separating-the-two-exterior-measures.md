# The measures of the two ordinary exterior poles are mutually singular

Assume the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md) for a planar sound-soft obstacle with regular univalent exterior map
$$
 f(w)=a w+b+\sum_{j=1}^N\frac{c_j}{w-p_j},
          \qquad ac_j\ne0,\quad 0<|p_j|<1
$$
with distinct poles. Fix two nonparallel directions at the measured wavenumber. Suppose there is a reached off-rim arc of common zeros. Use $\xi,\eta$ for the two disk projections on the universal disk of the normalized complex curve, and $t,u$ for their values in the punctured parameter spheres.

**Theorem.** For any fixed lift $a_0$ of $t=0$ and any fixed lift $b_\infty$ of $u=\infty$,
$$
                          \mu_{\xi,a_0}\perp\mu_{\eta,b_\infty}.             \tag{1}
$$
In particular the [paired cusp inequalities](paired-cusps-of-a-common-zero-curve.md) sharpen to
$$
 \mu_{\xi,a_0}\le\sum_{b'\in\mathcal C(J_*)}\mu_{\eta,b'},\qquad
 \mu_{\eta,b_\infty}\le\sum_{a'\in\mathcal C(J_*)}\mu_{\xi,a'},
 \qquad J_*=\{\bar p_j,1/p_j:1\le j\le N\}.                                \tag{2}
$$
Each of the two ordinary exterior ends must therefore share positive mass with a **fixed additional end**. This includes continuous singular mass and permits infinitely many branches.

The proof uses an oscillatory integral at points where the product of the two physical coordinates is positive real. A harmonic comparison on the parameter disk forces access to such points if there is common mass. We do not use an inverse branch on a sector.

## 1. An oscillatory estimate with winding

In the two specified lifted ends set
$$
 X=f(1/t)-f(1),\qquad Y=\overline{f(\bar u)-f(1)},\qquad
 z=\log X,\qquad v=\log Y,\qquad
 L=1+|\Im z|+|\Im v|.
$$
Logarithms are fixed on each lift. Write $\lambda=k^2/4$. Use the normalized signed incident waves $e^{\alpha X+\beta Y}$, $\alpha\beta=-\lambda$, as in the [rational arc proof](rational-exteriors-and-algebraic-arcs.md). Subtract the full plane from a total field. Its remainder $W$ has two small traces $F,G$ given by that proof's characteristic formula,
$$
 W=W(0,0)J(XY)+\int_0^X J((X-p)Y)\,dF(p)
                     +\int_0^Y J(X(Y-q))\,dG(q),
 \qquad J(w)=\sum_{j\ge0}\frac{(-\lambda w)^j}{(j!)^2}.                     \tag{3}
$$
The traces are holomorphic on the lifted exteriors after fixed compact accesses. On the terminal rays and on bounded angular adjustments of them,
$$
      |F(p)|+|F'(p)|\le C e^{C L+C\sqrt{|p|}},
$$
and likewise for $G$. On the compact prefixes including cutoff turns, the total variation of the traces is bounded by $C e^{C L}$. These are the compact history and Cauchy estimates used in (9) of the [unequal-rate proof](two-growing-coordinates-unequal-rates.md). A differential on an initial parametrized path in (3) is interpreted in its path coordinate.

**Oscillatory estimate.** If $XY>0$ is real, the ratio $|X/Y|$ is in a fixed compact subinterval of $(0,\infty)$ and $K=2\sqrt{\lambda XY}$ is large, then
$$
                         |W(X,Y)|\le C e^{C L} K^{-1/2}.                    \tag{4}
$$
The constant may depend on the two accesses and the ratio interval. There is no upper bound on $L$. In particular $X$ and $Y$ need not be complex conjugates.

We prove (4) for the horizontal integral. Put $s=iK/(2X)$ so that $sX=-\lambda Y/s=iK/2$ and $|s|$ is bounded above and below. Take $\zeta=s w$. By the power series for $J$ the integral equals
$$
     \frac1{2\pi i}\oint e^{iK(w+w^{-1})/2}
                   \left(\int_0^X e^{-\zeta p}\,dF(p)\right)\frac{dw}{w}.  \tag{5}
$$
Use a positively oriented polar contour $w=\rho e^{i\theta}$, with $\delta=\pi/6$ and large fixed $M>1$. Take $\rho=M$ on $[\delta,\pi-\delta]$, and $\rho=1/M$ on $[\pi+\delta,2\pi-\delta]$. Join these arcs over $[-\delta,\delta]$ and $[\pi-\delta,\pi+\delta]$ by linear interpolation of $\log\rho$ in the angle. The two relevant real exponents, before the finite trace integral and after including its exponential at $p=X$, are
$$
           -\tfrac K2(\rho-\rho^{-1})\sin\theta,\qquad
                            \tfrac K{2\rho}\sin\theta.                     \tag{6}
$$
On the lower arc both are at most $-c K$. On the straight terminal trace segment the exponent interpolates between them. On bounded prefixes only a bounded correction to the first is needed. The lower arc therefore costs $O(e^{C L-c'K})$. The constant term in (3) is estimated on this same contour without the trace integral. The first exponent is negative of size at least $cK$ on both constant-radius arcs and bounded above by $-cK\,\mathrm{dist}(\theta,\pi\mathbb Z)^2$ on both joining arcs. This gives its required Gaussian bound.

### The two joining arcs

Extend the inner integral past $X$ along
$$
                       p=X-i X e^{-i\theta}t,\qquad 0\le t<\infty.
$$
Here $|p|\ge c|X|(1+t)$ since $|\sin\theta|\le1/2$ on the joins, and $\zeta(p-X)=\rho Kt/2$. The infinite integral is bounded by $C e^{C L}$ uniformly for $1/M\le\rho\le M$. Indeed deform the terminal trace path to a ray in the direction $-i X e^{-i\theta}$ from the cutoff, on the determination reached by the displayed path. The added angular change is bounded and the ray has $\zeta p$ positive. Distant connecting segments tend to zero by exponential damping, and the remaining radial integral has the bound by the square-root estimate. The deformation can be made on the logarithmic exterior since the offset path stays outside the cutoff. The first exponent in (6) therefore gives $O(e^{C L}/\sqrt K)$ from the infinite integrals on the joins.

The subtracted tail, with its prefactor, is
$$
       - e^{iK/(2w)} T_X(\zeta),\qquad
        T_X(\zeta)=\int_X^\infty e^{-\zeta(p-X)} F'(p)\,dp.                 \tag{7}
$$
The tilted paths define a holomorphic function on each joining sector by rotation on overlapping decay directions. Move these tails only to radius $M$ with radial connectors where $\sin\theta=-1/2$. On the connectors the second exponent in (6) is at most $-K/(4M)$ while $T_X$ costs at most $C e^{C L+C\sqrt K}$ by the damping above. Their contribution is exponentially small apart from the winding factor.

### Cancellation on the enlarged circle

For $N_0=\lfloor K\rfloor$ put
$$
                   P_X(\zeta)=\sum_{j=0}^{N_0-1}
                                \frac{F^{(j+1)}(X)}{\zeta^{j+1}} .
$$
On the enlarged joins, $T_X=P_X+O(e^{C L-2K})$. On the **upper constant-radius arc** the finite inner integral of (5), multiplied by $e^{\zeta X}$, equals $-P_X+O(e^{C L-2K})$. Both assertions hold for sufficiently large fixed $M$.

Here are details of the signs and the truncation. On the joins use $p=X+\omega t$ with $\omega=-iX e^{-i\theta}$, so $\zeta\omega=MK/2$. On the upper arc integrate **backwards** from $X$ on the straight segment with $\omega=-X$, so $\Re(\zeta\omega)\ge MK/4$ and a minus sign is required. The earlier bounded path after multiplication by $e^{\zeta X}$ costs $C e^{C L-MK/4}$ up to a constant depending on $M$. On a fixed disk $|p-X|\le2d |X|$ with small $d>0$, the derivative is bounded by $C e^{C L+C\sqrt K}$. Expand $F'$ at $X$ to degree $N_0-1$ on $0\le t\le d$. The integrated remainder is bounded by
$$
       C e^{C L+C\sqrt K}|X|(2d)^{-N_0}
                   \frac{N_0!}{(MK/4)^{N_0+1}} .
$$
On $t\ge d$ the true derivative on the used part costs at most $C e^{C L+C\sqrt{K(1+t)}}$, and the polynomial is bounded by $C N_0 e^{C L+C\sqrt K}(1+t/(2d))^{N_0}$. Damping absorbs both with error $O(e^{C L-2K})$ for large $M$. Integrating each monomial to infinity gives $F^{(j+1)}(X)\zeta^{-j-1}$ before the orientation sign.

Consequently, on the entire arc $-\delta\le\theta\le\pi+\delta$ of radius $M$ the remaining integral uses the **same** differential
$$
                    -e^{iK/(2w)} P_X(sw)\frac{dw}{w}
$$
up to $O(e^{C L-cK})$, since multiplying the errors costs at most $e^{K/(2M)}$. This differential is holomorphic at infinity and has no singularities outside the circle. Its integral is minus the integral on the complementary arc. There the exponent is at most $-K/(4M)$, and $|P_X|\le C e^{C L+C\sqrt K}$ on the whole circle by Cauchy's estimate, $j!\le K^j$ and $|\zeta X|=MK/2$. This proves (4) for the horizontal integral. Exchange the two coordinates for the vertical one.

## 2. A forbidden real interval

For the fixed lifts let $Z,V$ be the half-plane coordinates of $\xi,\eta$ on the parameter disk, with real parts the heights $H_{a_0}(\xi)$ and $H_{b_\infty}(\eta)$ in the paired cusp theorem. On the region where both heights exceed a sufficiently large constant $A$, $z-Z$ and $v-V$ are bounded holomorphic functions by simplicity of the poles. Put
$$
       h=(z+v)/2,\qquad x=(v-z)/2,\qquad
       B=1+\log|1+Z|+\log|1+V|.
$$
The function $B$ is globally positive harmonic. Increasing $A$ ensures that $h$ is in the right half-plane. We will use
$$
                         |\Re x|\le C B .                                 \tag{8}
$$
Indeed when the coordinate sizes have ratio between fixed opposite bounds the assertion is immediate. If $|X|$ is much larger, choose one signed plane with $\Re(\alpha X)\ge c|X|$, uniformly by nonparallelism. Its exponent has real part at least $c|X|-C|Y|$. The remainder in (3) has log modulus at most
$$
     C(1+L+\sqrt{|X|}+\sqrt{|Y|}+\sqrt{|XY|})
$$
by using the trace bounds and the Bessel series on bounded prefixes and straight terminal segments. For large enough fixed size ratio the common zero requires $|X|\le C'(1+L)$. Exchanging the roles proves the other bound. Taking logarithms gives (8), since $L\le C(1+|Z|+|V|)$.

There is $\epsilon>0$ such that for all sufficiently large real $R$,
$$
                  h\in[R,2R]\quad\Longrightarrow\quad |x|\ge\epsilon R.     \tag{9}
$$
Here the interval lies on the real axis of the $h$ plane. Otherwise take $R\to\infty$ with $|x|=o(R)$. Then $XY=e^{2h}$ is positive real, $L=1+2|\Im x|=o(R)$, and both coordinate moduli are at least $e^{R-o(R)}$. The preceding size comparison forces $|X/Y|$ to stay in a fixed compact subinterval of $(0,\infty)$. Thus (4) gives $|W|\le C e^{o(R)-R/2}$ for every signed field. For either incident direction the two signed planes have reciprocal moduli. At least one has modulus at least one, a contradiction.

## 3. Removing a common singular measure

We show that on the whole region $\Re Z>A,\ \Re V>A$ one has
$$
                              \Re h\le C B .                                \tag{10}
$$
The constant is independent of the component. Each component is simply connected by the minimum principle applied to both heights inside any Jordan curve. Map a disk conformally onto one component and use the same letters for the compositions.

First $B$ has bounded circular means of its square, since $\log|1+Z|$ is the real part of a holomorphic logarithm with imaginary part bounded by $\pi/2$. The mean squares of the centered real and imaginary parts of a holomorphic function coincide on every concentric circle by the power series. Apply this also to $V$, and then to $x$ using (8). It follows that $x$ has bounded circular means of $|x|^2$. In particular $|x|^2$ has a positive harmonic majorant $M_x$ on this disk, by taking a limit of Poisson extensions from increasing circles. Its size may depend on the component.

Almost every radial limit of the conformal map lies on the interior boundary of the component in the original parameter disk. To check this, $\xi$ on the component stays in one lifted horodisk, so the composed projection has interior radial limits almost everywhere by the distance estimate in Section 2 of the paired cusp proof. The conformal map itself has radial limits almost everywhere. Among limits on the original unit circle, a null set of target points is reached only on a null set of radii, by testing with the Poisson integrals of indicators of arbitrarily short open covers. Thus almost every such limit is an angular-limit point of the original inner $\xi$ with unimodular value. Lindelöf's theorem for bounded holomorphic functions makes that value agree with the limit along the path, a contradiction. An interior limit in the component itself is impossible by conformality. Hence almost everywhere at the radial boundary at least one height equals $A$. By (8) and boundedness of the coordinate corrections,
$$
                        \Re h\le C_0 B
$$
at these limits with a uniform constant $C_0$.

For the interior comparison define on the right half-plane
$$
            f_R(w)=\int_R^{2R}\log\left|\frac{w+t}{w-t}\right|\,dt.
$$
It is positive, continuous, harmonic off the slit $[R,2R]$, and satisfies
$$
     f_R(w)\le C_1\min(R,\Re w),\qquad
              f_R(w)\longrightarrow 2\log(2)\Re w\quad (R\to\infty).         \tag{11}
$$
For the upper bound scale by $R$. The integrated logarithmic singularity is uniformly bounded near the unit slit, and away from it use $\log|(w+t)/(w-t)|=\tfrac12\log(1+4t\Re w/|w-t|^2)$. The limit follows by expanding at fixed $w$ for large $t$.

On the preimage of the slit, (9) gives $f_R(h)\le C_2 M_x/R$. Therefore
$$
                \left(f_R(h)-C_0 C_1 B-C_2 M_x/R\right)^+
$$
is subharmonic on the entire component disk. It is the positive part of a harmonic function off the slit preimage, with zero extension there by continuity and the submean inequality. It is bounded by $C_1 R$ and has radial upper limit zero almost everywhere by the boundary comparison. Thus it vanishes by the disk maximum principle, or by taking Poisson bounds on circles tending to one. Letting $R\to\infty$ at each fixed point proves (10) with no remaining dependence on $M_x$.

On the original disk we have consequently
$$
                         \min(\Re Z,\Re V)\le C_3 B ,
$$
also outside the region since then the minimum is at most $A$. The same mean-square argument on the original disk shows that $B$ has an absolutely continuous representing measure. A common positive part of $\mu_{\xi,a_0}$ and $\mu_{\eta,b_\infty}$ would have Poisson integral at most this minimum, hence would be absolutely continuous by positivity of the representing measure of the difference. Both measures are singular. This proves (1), and the separate-lift splitting in the paired cusp theorem gives (2).

**What worked.** At positive real $XY$ the two joining arcs give Gaussian decay and the two endpoint expansions cancel after closing the contour at infinity. The interval potential then tests for common singular mass without any bound on the number of sheets. The error involving the other logarithm disappears pointwise as the interval moves to infinity.

**Where this stops.** At an additional pole only one trace carries an incident plane, or the corresponding physical coordinate stays finite. In either case subtracting a full plane need not leave two small traces with two comparable large coordinates. The proof does not exclude these remaining pairings.

[Checks](check_exterior_measure_separation.py) verify the contour signs and cancellation, the interval potential, and the size of the oscillatory term in an exact mode.

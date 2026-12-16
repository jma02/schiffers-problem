# One wave forces inner projections and separates the two lifts of the same ordinary end

Use a planar sound-soft obstacle with exterior map
$$
       f(z)=az+b+\sum_{j=1}^N c_j/(z-p_j),\qquad
             a c_j\ne0,\quad 0<|p_j|<1,
$$
regular and injective on the closed exterior, with distinct poles and $N\ge1$. Take **one** incident direction $d$ at $k>0$. Suppose a reached regular analytic zero arc of the total field lies off the original rim. Take the complex curve of the field and its physical conjugate through this arc as in [the original reflected end proof](one-wave-original-reflected-end.md). On a universal disk of its normalization, let $\xi,\eta$ be the two projections to the covering disks and $t,u$ their values in the punctured sphere. The punctures are $0,\infty,\bar p_j,1/p_j$. Use
$$
 X=A(t)=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)}.
$$
As in [Section 1 of the paired cusp proof](paired-cusps-of-a-common-zero-curve.md), the harmonic height at a specified lifted end is the positive harmonic function on the covering disk given by $\log(1/|q|)$ in the standard cusp coordinate $q$ and continued as a multiple of the Poisson kernel. Write $\mu_{\xi,a},\mu_{\eta,b}$ for the measures representing the heights after composition with the projections.

**Theorem.** Both projections are inner. In particular every one of these measures is nonzero and singular. For any lifts $a,b$ over the same ordinary puncture, we have
$$
              \mu_{\xi,a}\perp\mu_{\eta,b}
              \quad\text{if both are over }0\text{ or both over }\infty.   \tag{1}
$$
More generally, at any two specified lifts over any punctures that have a nonzero common part of the measures, one can simultaneously avoid prescribed sufficiently short intervals of logarithmic phase in each projection at arbitrarily large heights with polynomially bounded turns. The precise assertion is in Section 2.

The two signed incident exponents are $\pm(\alpha X+\beta Y)$ where $\alpha=ik\bar d/2$ and $\beta=ikd/2$. A real arc of zeros gives both equations by taking the physical conjugate. A single direction gives no uniform positive lower bound on $|\Re(\alpha X)|/|X|$. We deal with the missing angles in two different ways.

## 1. Innerness despite the missing angles

On **any** disk mapping holomorphically to the parameter disk on which $\xi$ stays in a fixed compact subdisk, we claim the circular means of $D_2=\log(1/(1-|\eta|^2))$ are bounded. Write $D_1=\log(1/(1-|\xi|^2))$. Use the path estimate of [Section 2 of the paired cusp proof](paired-cusps-of-a-common-zero-curve.md), which is independent of the wave count. The two compact prefix lengths have sum $L$ satisfying
$$
  \log(2+L)\le C E,\qquad E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2).
$$
The positive harmonic $P_i$ on the covering disks have boundary densities with exponential tails. Thus the means of the squares of their compositions are bounded by taking the Poisson integrals of the squared densities and using Jensen's inequality. Also $E$ is subharmonic since $|\nabla D_i|^2\le\Delta D_i$. With $h_\infty(u)=\log^+|u|$ the Poisson comparison (3) in that proof gives
$$
                        \langle D_2\rangle\le C'+C\langle h_\infty(u)\rangle. \tag{2}
$$
All constants may depend on the chosen disk and its compact bound.

Near $u=\infty$ write $h=\log|Y|$ and take a local argument of $\beta Y$. Since the first projection stays compact, the horizontal access can have uniformly bounded length, and the scattered field has $\log^+$ modulus at most $C(1+L+\sqrt{|Y|})$ by the exterior trace estimate and the integrated characteristic formula. At the common zero it follows that $|\Re(\beta Y)|\le C(1+L+\sqrt{|Y|})$. Thus for a sufficiently large constant $C_0$, wherever $h>C_0 E$, the argument differs from $\pi/2$ modulo $\pi$ by less than $1/8$. Denote this signed difference by $\theta$. Locally $h,\theta$ are harmonic conjugates there. Increase $C_0$ to keep this test strictly inside the chosen chart.

Fix a parameter circle of radius $\rho<1$ and let $B$ be the harmonic extension of $C_0 E$ from this circle to its interior. Thus $B\ge C_0 E$. In the region $s=h-B>0$ of the chart put
$$
        \chi(s)=(1-e^{-s})^2,\qquad
        \Phi(0)=\Phi'(0)=0,\qquad
        \Phi''(s)=\tfrac18\chi(s)e^{-s},\qquad
        F=\chi(s)\theta^2-\Phi(s).
$$
Set $F=0$ elsewhere. We claim that $F+10B^2$ is subharmonic. In the positive region $|\nabla\theta|=|\nabla h|$, $\nabla\theta\cdot\nabla h=0$, and
$$
 \Delta F=2\chi|\nabla h|^2-4\theta\chi'\nabla\theta\cdot\nabla B
              +(\theta^2\chi''-\Phi'')|\nabla h-\nabla B|^2 .               \tag{3}
$$
Now $|\chi'|\le2\sqrt{\chi}$ and $\chi''\ge-\chi$ (use $5e^{-2s}-4e^{-s}+1>0$). Hence the magnitude of the mixed term is at most $\tfrac12\chi|\nabla h|^2+\tfrac12|\nabla B|^2$. The last coefficient is at least $-9\chi/64$. This proves $\Delta F\ge-2|\nabla B|^2$. The extension is valid distributionally since both cutoff functions vanish to first order at zero. Equivalently the cutoffs extended by zero have locally Lipschitz first derivatives and the same computation holds almost everywhere. The angular branch is unambiguous near every point used.

Since $\Phi'(s)\to1/24$, $F\le C-s/24$ on this region, with a bounded additive constant by exponential convergence. The central value of $F$ is bounded below uniformly in $\rho$ since $B\ge0$. Applying the submean inequality at the center gives
$$
 \begin{aligned}
       \langle h_\infty(u)\rangle_\rho
         &\le C+C\langle B+B^2\rangle_\rho\\
         &\le C'+C\langle\log^2(2+D_2)\rangle_\rho .
 \end{aligned}
$$
Here we used $h_\infty(u)=h+O(1)$ near the end and boundedness elsewhere. Since $\log^2(2+x)\le C_\epsilon+\epsilon x$ for every $\epsilon>0$, (2) gives the claimed uniform bound. Exchange coordinates, using $t=0$ and $\alpha X$, to obtain the reversed assertion.

This is precisely the compact-subdisk estimate needed in [Section 3 of the paired cusp proof](paired-cusps-of-a-common-zero-curve.md). For clarity, if one projection has interior radial limits on a set of positive length, there is a positive-length subset with uniform confinement in truncated angular regions to $|v|<r_0<1$ by Schwarz–Pick. Its indicator has Poisson integral bounded by $1-\delta$ on $|v|=r_0$ in the parameter disk for some $\delta>0$, since there a centered arc of length comparable to the distance to the unit circle misses that subset. On the compact remainder use the strict maximum principle. Here $v$ denotes that projection. In the full-measure case uniform confinement already implies the projection stays in a compact subdisk by the Poisson formula. Otherwise choose a point inside the preimage of $|v|<r_0$ where the Poisson integral exceeds $1-\delta$, and take a disk covering the component through it. The compact-subdisk estimate gives interior radial limits of both projections almost everywhere on this disk. Properness of normalization and local lifting imply that the covering map to the parameter disk has interior radial limits there, necessarily on $|v|=r_0$. This contradicts the mean value property of the pulled-back bounded Poisson integral. In the full-measure case interior radial limits for both on the original disk contradict properness directly. Both projections are therefore inner. Singularity and positivity of the height measures follow as in that proof.

## 2. Simultaneous choice of two phases

At any specified pair of lifts with measures $\mu,\nu$, let $Z,V$ be holomorphic right half-plane coordinates with real parts the corresponding heights. Suppose the measures have a nonzero common part. For any fixed finite lists of phases modulo $2\pi$ in the two coordinates we can find a constant $\delta>0$ and points for arbitrarily large $R$ such that
$$
 \delta R\le\Re Z,\Re V\le 4R,\qquad
      |\Im Z|+|\Im V|\le 2R^2,                                              \tag{4}
$$
and each imaginary part has circular distance at least $\delta$ from every phase on its own list.

Here are details using the Green estimates of [Section 1 of the growth-rate proof](gap-in-paired-growth-rates.md), which concern only two singular measures. Write
$$
 h=(Z+V)/2,\quad x=(V-Z)/2,\quad H=\Re h,\qquad
             \sigma=(\nu+\mu)/2,\quad \tau=(\nu-\mu)/2 .
$$
Choose a differentiation point with $c=d\tau/d\sigma\in(-1,1)$. After moving the origin, the mass of $|\tau-c\sigma|$ is at most $\eta_0 M$, where $M=H(0)>0$ and $\eta_0$ can be arbitrarily small. The coordinates are composed with the disk automorphism, preserving the phase convention. Write $G=\log(1/|\zeta|)/(2\pi)$ for the disk Green weight.

On $R\le H\le2R$, (5) in the cited proof gives $\int G|h'|^2\,dA\ge c_0 RM$ with absolute $c_0>0$, using any one fixed nonzero smooth cutoff between one and two. Set $\kappa=(1-|c|)/4$. The error estimates there for $|\tau-c\sigma|$ and (6) allow us to delete
$$
          |\Re x-cH|>\kappa R \quad\text{or}\quad
                        |x'-c h'|>\kappa |h'|
$$
at cost at most $C RM(\sqrt{\eta_0}/\kappa+\eta_0/\kappa^2)$. Fix $\eta_0$ sufficiently small. On the remainder **both** coordinates $W=Z,V$ satisfy
$$
         3\kappa R\le\Re W\le 4R,\qquad |W'|\ge3\kappa|h'|.
$$
The estimates include $c=0$ since no lower bound on $|x'|$ is used. The half-plane Jensen estimate of the same proof deletes $|\Im W|>R^2$ for each coordinate at cost $O_\kappa(M)$ in the original weighted area.

To remove the phase intervals for either coordinate, take a smooth periodic function $\chi$ between zero and one which equals one on the forbidden intervals and has mean at most $C\delta$, with $C$ depending on the number of phases. Take a fixed smooth cutoff $\psi$ equal to one on $[3\kappa,4]$ supported in $[\kappa,5]$. The periodic calculation following (5) of that proof now gives
$$
 \int G\psi(\Re W/R)\chi(\Im W)|W'|^2\,dA
                   \le C_\kappa\delta RM+O_{\kappa,\delta}(M/R).
$$
Indeed the unmodulated integral is $O(R\Re W(0))$ and the zero-mean part uses a bounded periodic second primitive multiplied by the height cutoff. The term with the second derivative of the height cutoff costs $O_{\kappa,\delta}(M/R)$. On the retained set $|h'|^2\le |W'|^2/(9\kappa^2)$. Taking $\delta$ sufficiently small and then $R$ large leaves positive weighted area after both deletions. This proves (4).

For $t,u\to0$ the two logarithms $\log A(t),\log A(u)$ equal $Z,V$ plus fixed constants and errors tending to zero, respectively, on the chosen lifts. Exclude the two phases in each coordinate where the corresponding limiting signed real part divided by its modulus vanishes. By (4) both $|\Re(\alpha X)|/|X|$ and $|\Re(\alpha T)|/|T|$, with $T=A(u)$, then have fixed positive lower bounds, whereas the compact path lengths cost only $O(1+R^2)$ because each turn can be moved to the cutoff circle. The larger modulus is at least a fixed multiple of $e^{\delta R}$. This contradicts [the original reflected end theorem](one-wave-original-reflected-end.md) on an off-rim arc. The proof at infinity uses $\beta B(t),\beta B(u)$ instead. This proves (1).

**What worked.** When one projection stays compact, the forbidden large values of the other are confined to narrow angular strips. The correction in (3) bounds the mean height in those strips. Once both projections are inner, the weighted area argument avoids the bad phases for two coordinates at once, even when the measures have no point masses.

**Where this stops.** Innerness does not imply that a particular height measure for one projection must overlap a height measure for the other. For a single direction we still need to justify any such splitting and address other pairings. The two nonparallel waves used in the [arbitrary pole count theorem](any-number-of-nonzero-simple-poles.md) already give stronger initial growth estimates.

[Checks](check_phase_strip.py) verify the signs and constants in the subharmonic correction, its linear asymptote and the derivative margins for the simultaneous phase selection.

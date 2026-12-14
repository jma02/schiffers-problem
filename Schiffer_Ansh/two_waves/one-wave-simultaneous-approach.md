# What a single plane wave forces at the reflected infinities of a disk array

Let $D$ be the union of $n\ge2$ pairwise disjoint closed disks in the plane. Fix $k>0$ and **one** prescribed $d\in S^1$. Consider a real analytic zero arc of the total sound-soft field, including on a determination reached by continuing along a physical path. Complexify the arc and continue both the field and its physical conjugate from there. If the two opposite directions $d,-d$ both vanish on the arc, we may include both and their conjugates.

Here is a necessary condition on this continued common zero curve. It addresses a difficulty at opposite incidence in the [two-wave proof for all disk arrays](every-finite-disk-array.md). One wave gives a real growth comparison only. The missing imaginary part can be recovered **to leading order** by a complex second moment. This does not bound the absolute error in the two complex phases.

Use the surface and paths of Sections 1–3 of that proof. Thus $Y^o$ consists of two copies of the exterior, the second conjugated, with corresponding circles joined, and has punctures $p_z,p_w$. Each projected variable $x_i$ on a parameter disk unfolds near its puncture to a large coordinate $T_i$ in one of the two exterior planes. The actual coordinate is obtained by a reduced list of inversions applied to $T_i$. Define

$$
          A_z=ik\bar d/2,\qquad A_w=ikd/2,\qquad
          Z_i=A_e T_i\quad\text{at the end }p_e .
$$

The parameter disk is the universal cover of the normalized irreducible common zero curve in the product of the two disk covers. Choose the origin above an ordinary point of the arc. On each projection we may also use the finite cover of $Y^o$ formed by indexing each half modulo $m$, shifting by one across the first seam from the first half to the second, and preserving the index across every other seam. Each original tile has index zero in its projection. We allow $m=1$.

**Theorem.** Fix either projection, any puncture on its degree $m$ cover and any open angular interval in its unfolded coordinate. There exist points of the continued common zero curve approaching that puncture in that interval with the following properties, where $R$ is the maximum of the two unfolded moduli.

1. Both reduced list lengths tend to infinity. The access paths can be chosen with $M=2+\ell+N=R^{o(1)}$, where $\ell$ is the total length of the compact prefixes in the unfolded charts and $N$ the total number of seam crossings.
2. Both projections approach punctures, $|T_i|/R\to1$, and
$$
             (Z_1-Z_2)/R\longrightarrow0 .
 \tag{1}
$$
3. We can arrange $|\Re Z_i|\ge cR$ with $c>0$ on this sequence. Each chosen point sufficiently far along lies on a continued joint zero graph on a sector going to infinity with fixed determinations, on which
$$
             Z_2=Z_1+C_*+O(1/|Z_1|).
 \tag{2}
$$
The constants may depend on the point, with $|\Re C_*|=O(1)$ and $|C_*|=o(R)$ along the sequence. Both estimates use $R$ at the chosen point.

The puncture prescription refers to a finite cover, not to a particular fixed reflected tile. In fact the argument gives vanishing weight to every fixed finite set of tiles. We impose no statistical condition on $d$, the disks or the wave number.

## 1. Taking means before either coordinate exceeds a level

Take the notation $h_z,h_w,D_i,D_*,\mathcal A,P_0$ of [Section 3](every-finite-disk-array.md). Thus $h_e=\log |T|$ sufficiently near $p_e$, smoothly cut off to zero outside a fixed end chart. Write $h=h_z+h_w$ and $H=\log R$. For large $H$ take the component about zero of

$$
    |\zeta|<r_H,\qquad h(x_1)<H,\qquad h(x_2)<H
 \tag{3}
$$

in the parameter disk. Write brackets for harmonic measure at zero on its boundary, of mass one. We can use regular levels for the individual height cuts and transverse radii. Alternatively exhaust the component by smooth subdomains for the integral identities below. The boundary pieces of the cuts are regular analytic arcs at regular levels, and the exterior cone from any one active inequality gives regularity for the Dirichlet problem, also at contacts.

We choose $r_H$ close enough to one that the portion on $|\zeta|=r_H$ has harmonic measure $o(1)$. Here and below it suffices to take $H\to\infty$ through common regular levels. To justify the choice, the Poisson calculation of [Section 3](every-finite-disk-array.md) is unchanged for these means because all the harmonic differences retain their value at zero. In particular for each specified puncture $a$ in the degree $m$ cover and its individual height $h_a$,

$$
      \langle h_a(x_i)\rangle
          =\frac{2\pi}{m\mathcal A}\langle D_i\rangle+O_m(\log(2+H)),
        \qquad \langle D_*\rangle=O(1+H).
 \tag{4}
$$

Here $x_i$ denotes also its lift to the finite cover. The log-log error has the stated bound because all heights are bounded by $H$. The second estimate follows by taking $m=1$. These bounds hold for every cutoff radius close enough to one.

On almost every radius of the parameter disk $D_*$ tends to infinity, as proved there by bounded holomorphy and local properness of the normalization. For fixed $H$ choose $r_H$ so that the angular measure where $D_*(r_H e^{i\theta})<H^2$ is at most $1/H$ after normalization. Harmonic measure on the outer circle is bounded by normalized angular measure there by comparison with the full disk of radius $r_H$. On the rest of that circle (4) bounds its mass by $O(1/H)$. This proves the choice.

The path estimate $\log M\le C+C\log(2+D_*)+P_0$ from that section has a harmonic last term. Thus the mean of its right hand side is $O(\log(2+H))$. In particular we may discard a set of mass $o(1)$ to obtain $M\le\exp(\sqrt H)$. Also, for any fixed finite set of tiles in either projection the portion in those tiles at height at least $H/2$ has mass $o(1)$. Indeed each tile maps to a single half of each finite cover. Use (4) for its puncture, divide by $H/2$, first let $H$ tend to infinity and then $m$ tend to infinity. There are finitely many reduced lists of any bounded length.

## 2. Comparing the complex phases

Extend $Z_i$ smoothly by cutoff to be zero away from the end charts. We claim

$$
       \left\langle |Z_1-Z_2|^2/R^2\right\rangle\longrightarrow0 .
 \tag{5}
$$

First, for any fixed $\delta>0$, remove the negligible parts of the boundary in Section 1. One of the two projected moduli is now $R$, and at least that actual coordinate is bounded since we excluded the original tile at height $H$. If the maximum of $|\Re Z_1|,|\Re Z_2|$ is less than $\delta R$, their real parts differ by at most $2\delta R$. Otherwise choose the sign of the field giving the larger absolute real part as positive growth. The single-field ray estimates of [Section 2](every-finite-disk-array.md) give a term of size at least $c_\delta e^{\max_i|\Re Z_i|}$ in the zero identity, up to relative error tending to zero. The other rate for this same sign has to be at least $\delta R/2$. In detail, the upper bound for its contribution has logarithm at most

$$
        C_\epsilon M^{C_\epsilon}+C\sqrt R+
                    \max(\epsilon R,\Re(\pm Z_j)).
$$

Take $\epsilon<\delta/4$ and use $M\le\exp(\sqrt H)$, so the first two terms are $o(R)$. A compact endpoint has only the history bound. Once both rates are large, both moduli are comparable to $R$, and the two leading coefficients and their inverses are uniformly bounded. Equality implies $|\Re(Z_1-Z_2)|=O_\delta(1)$. All rates are bounded by $C R$ on the whole boundary, so letting $\delta$ decrease gives

$$
            \langle(\Re(Z_1-Z_2))^2\rangle=o(R^2).
 \tag{6}
$$

The step from real to complex uses a second estimate,

$$
             \left|\langle(Z_1-Z_2)^2\rangle\right|
                              =O(R(1+H)^2).
 \tag{7}
$$

To see this, use the Euclidean Laplacian in the parameter disk. Let $\lambda_i$ denote the pulled-back hyperbolic length density of the $i$th projection, so $\Delta D_i=\lambda_i^2$. Off a compact transition region the phase function on $Y^o$ is holomorphic. In its end chart the hyperbolic norm of its differential is $O(R(1+H))$ on (3) by the cusp metric. Thus on (3),

$$
 |\partial Z_i|\le C R(1+H)\lambda_i,\qquad
 |\bar\partial Z_i|\le C\lambda_i,\qquad
 |\Delta Z_i|\le C\lambda_i^2 .
$$

These follow by holomorphic composition, since the antiholomorphic derivative and the Laplacian on the target are supported in the fixed compact part. Put $V=Z_1-Z_2$. Then $\Delta(V^2)=2V\Delta V+8\partial V\,\bar\partial V$, giving

$$
         |\Delta(V^2)|\le C R(1+H)\Delta D_* .
$$

Apply the subharmonic mean inequality to $C R(1+H)D_*$ plus and minus the real and imaginary parts of $V^2$, and use (4). This proves (7). Combining (6) and (7) via $|V|^2=2(\Re V)^2-\Re(V^2)$ proves (5).

## 3. The angles and the zero graphs

Except on a set of harmonic measure tending to zero, the larger modulus is $R$. Since $|A_z|=|A_w|=k/2$, (5) implies that for each $\epsilon>0$ both moduli exceed $(1-\epsilon)R$ outside a set of mass tending to zero. In particular $\langle h(x_i)\rangle/H\to1$. By summing (4) first on the base and then using it on the finite cover, the mean of each individual height divided by $H$ tends to $1/(2m)$. This is also the limiting mass of its end chart, because on those charts the heights divided by $H$ differ from one by a quantity tending to zero in mean, and the complementary compact part has vanishing mass.

In fact in each such chart the angle of $T_i$ is uniformly distributed in the limit with respect to these boundary integrals. For an integer $j\ge1$ take $T_i^j$ cut off smoothly to zero outside the chosen chart. Its Laplacian is bounded by $C_{m,j}\Delta D_i$ as it vanishes off the compact transition region. The same mean inequality bounds its complex mean by $O_{m,j}(1+H)$. Divide by $R^j$ and use $|T_i|/R\to1$ off sets of vanishing mass. All nonconstant Fourier coefficients of the restricted angular measure tend to zero. Trigonometric approximation proves the assertion, including convergence on any interval because the limiting angular measure has no atoms.

Choose a smaller interval inside the one prescribed on which the real growth in absolute value is bounded below by a positive fraction of the modulus. The limiting mass there is positive. By (5) and Section 1 we can select points there with (1), with $M\le\exp(\sqrt H)$ and with both lists tending to infinity, taking successively larger fixed lower bounds for the two lengths. In (1) both phases have the same signed growth up to $o(R)$. Use that growing sign at each point. The Rouché argument of [Section 2 of the disk proof](every-finite-disk-array.md) gives the graph (2) through that point. More explicitly the equation has the form

$$
   a_1 e^{\sigma Z_1}(1+O(1/R))+
   a_2 e^{\sigma Z_2}(1+O(1/R))=0,\qquad \sigma\in\{1,-1\}.
$$

The coefficients and inverses are bounded. Choose $C_*$ with $e^{\sigma C_*}=-a_1/a_2$ within $O(1/R)$ of $Z_2-Z_1$. In a fixed small tube about $Z_2=Z_1+C_*$, continue $\sigma Z_1$ in a narrow sector extending rightward from the initial point. Both rates stay a fixed fraction of the increasing size, and the same relative estimates apply. The scalar zero is simple and unique there by comparison on a small circle with $1-e^{\sigma(Z_2-Z_1-C_*)}$. The other zero identities continue on the graph by the identity theorem. This proves the result.

## What remains at opposite incidence

The normalized matching in (5) gives access to growing sectors without using two independent real forms. It does not imply the absolute bound on the shift used to construct the compact analytic curve for nonparallel incidence. The leading model $e^{Z_1}-e^{Z_2}=0$ permits all shifts $2\pi i j$. Its negative-exponent version permits precisely the same shifts. Taking $j$ of order $\sqrt R$ illustrates how (1) can hold while the shift diverges. Also the two directions $d,-d$ give identical ratios $\beta/\alpha=d^2$ in the coefficient comparison of the disk proof. These are failures of those two deductions, not examples of scattering obstacles. The full field identities along the graphs could impose further constraints.

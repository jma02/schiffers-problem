# Two nonparallel waves when the residue exceeds the leading coefficient

Let the exterior conformal parametrization of the planar sound-soft Jordan solid $D$ be
$$
 f(w)=a w+b_0+\frac{b_1}{w}
        +\sum_{j=1}^N\sum_{l=1}^{m_j}\frac{c_{j,l}}{(w-p_j)^l},
 \qquad 0<|a|<|b_1|,\qquad 0<|p_j|<1 .                                     \tag{1}
$$
Assume regularity and injectivity on the closed exterior in the sphere, $p_j$ distinct and $c_{j,m_j}\ne0$. The residue $b_1$ can be large through cancellation with poles very near zero. For example $w+2/w-2/(w-\epsilon)$ has these properties for sufficiently small positive $\epsilon$, by a divided difference bound on $-2\epsilon/(w(w-\epsilon))$.

**Theorem.** At any fixed $k>0$, two prescribed nonparallel incident directions determine $D$ among all bounded sound-soft solids with $C^2$ boundary and connected exterior. In particular if $D'$ is such a solid and
$$
          u_D^\infty(\hat x,d_i)=u_{D'}^\infty(\hat x,d_i)
              \qquad (\hat x\in S^1,\ i=1,2),\qquad d_1\ne\pm d_2 ,
$$
then $D'=D$.

In the [smaller-residue theorem](simple-pole-at-zero.md) one can find phases at which the incident and reflected exponentials appear above the remaining integral. Under (1) the two poles producing these exponentials may both be inside the respective circles of integration, with neither residue appearing in the deformation. We recover their contributions by comparing two finite integration paths. There are two issues when the projected singularities coincide. First, both contributions then occur in the *same* comparison. Second, the comparison initially gives only an asymptotic relation. We use two consecutive choices of the square root to prove an exact identity.

## 1. Reaching the two simple poles

Use
$$
\begin{aligned}
 X=A(t)&=f(1/t)-f(1),\qquad Y=B(u)=\overline{f(\bar u)-f(1)},\\
 c&=a/\bar b_1,\qquad \alpha=ik\bar d/2,\quad\beta=ikd/2,
                 \quad \lambda=k^2/4,\quad \sigma=c\alpha,\quad\gamma=\beta/c .
\end{aligned}
$$
The four signed fields use the two incident directions and their physical conjugates. Normalize the incident phase at the base point. By (1), $0<|c|<1$ and $|\alpha|<|\gamma|$. The original diagonal near $t=u=0$ is
$$
      X=P(Y)=cY+\Delta(Y),\qquad
      \Delta(Y)=\delta_0+d_mY^{-m}+O(Y^{-m-1}),\qquad d_m\ne0,\quad m\ge1 .    \tag{2}
$$
There is at least one nonzero pole since otherwise $f'$ vanishes on the exterior. Thus $\Delta$ cannot be constant, by the different additional pole sets of $A,B$.

Suppose $D'\ne D$. Use the off-rim zero curve and fixed lifts of Section 1 of the [smaller-residue theorem](simple-pole-at-zero.md). Here are the dependencies on the size of $c$. The [small trace proposition](equal-pole-small-traces.md) works for every nonzero $c$. At $t=0$ horizontally and $u=\infty$ vertically, subtracting the incident term leaves a trace of size $\exp(C(1+\ell+\sqrt R))$ at physical modulus $R$ with compact access length $\ell$. At $u=0$ vertically the trace is at most exponential, and changes of determination there are small in the same sense. All additional ends are unchanged. Hence the estimates (2) in Section 1 of the smaller-residue proof using nonparallelism are unchanged. The fixed pair, exclusion of the opposite ordinary exterior end, [exclusion at a finite coordinate](repeated-poles-at-finite-coordinates.md), and [two growing coordinates with just one incident trace](rational-exteriors-with-multiple-poles.md) use no size inequality on $c$. Thus fixed lifts at $t=u=0$ share nonzero singular measure.

At these lifts set
$$
    T^2=-\lambda XY,\qquad s=T/X,\qquad h=\alpha/s,\qquad
                     j=-\sigma s/\lambda,\qquad |hj|=|c|<1 .              \tag{3}
$$
The unequal-size estimates of Section 2 of the smaller-residue theorem are valid for every nonzero $c$, since they use a sufficiently small fixed radius of inversion when the vertical coordinate dominates. Thus the [all-scale comparison](affine-comparison-on-every-scale.md) has slope one, and the centers have $|Y/X|$ bounded above and below by positive constants. Indeed otherwise a signed horizontal or vertical exponent with real part at least a fixed positive multiple of the larger modulus dominates by nonparallelism. Pass to a limiting ratio. The log disk of radius $80$ in the all-scale comparison supplies every bounded simultaneous rotation needed below up to $o(1)$, with the limiting ratio unchanged. Compact turns cost $O(\log|T|)$.

Both limiting moduli $|h|,|j|$ must be at most one. Otherwise just one exceeds one by (3), the other is strictly less than one, and choosing a phase with
$$
                 \Re((q+1/q)T)>2|\Re T|+\epsilon |T|
$$
for the larger $q=h$ or $j$ gives a single dominant residue by the contour estimates of Section 2 of the smaller-residue theorem. Such a phase exists because $q+1/q\notin[-2,2]$. This use of the residue argument does not assume $|hj|>1$.

## 2. Two fixed determinations of the square root

Choose $z=\log X$, $v=\log Y$ on the given lifts and put
$$
             H=(z+v+\log\lambda+i\pi)/2,\qquad
             x=(v-z+\log\lambda+i\pi)/2 .
$$
In the comparison disk $H-H_c=v-v_c+o(1)$ and $x=x_c+o(1)$. Choose points of the curve with $\Im H=\pi n,\pi(n+1)$ on a common vertical line within real displacement one from $H_c$, with both indices within bounded imaginary displacement of $H_c$ in these units. This is possible by the missed-projection estimate for $H$ in (3) of the all-scale comparison. At index $l$ take $T=(-1)^l e^H$, $s=(-1)^l e^x$. Initially $T$ is positive. We will keep one sufficiently large pair fixed.

We give the required estimates for fixing a determination. Work near one of the initial points, writing $K$ for its initial $T$. The compact prefix lengths are $O(\log K)$. Use $T$ in a thin strip in logarithmic coordinates with $|T|>K/2$ and $s$ in a sufficiently small fixed disk about its initial value. Lifted turns are retained. Use the [two inversion integrals, Section 1](fixed-lifts-with-shared-poles.md), with fixed terminal anchors $X_0,Y_0$ near the chosen rays. These integral identities and residue formulas there hold for any nonzero $c$. We use the **untranslated** coordinates of (3) in the phase. Equivalently multiply the amplitude in (4) there by $\exp(-q X_0+\lambda Y_0/q)$ in spectral variable $q$. Write the resulting amplitude as a function of $q$,
$$
   D(q)= e^{-q X_0+\lambda Y_0/q}
       \big[U_0+\mathcal F(q)+\mathcal G(-\lambda/q)\big].                  \tag{4}
$$
The transforms in (2) of that proof are of derivatives on the translated axes. In particular the differential $D(q)dq/q$ has a pole with residue one at $q=\alpha$. At $q=\gamma$ it has pole residue $e^{(\alpha-\gamma)\delta_0}$ and a remainder bounded by a constant times $1+|\log|q-\gamma||$ on bounded turns. The positive sign in this residue includes the minus sign from $d(-\lambda/q)/(-\lambda/q)=-dq/q$. There are no other nonzero singularities. These claims hold after continuation along any fixed access avoiding the two singularities, by the equal-order Laplace equation as used in (7) of the smaller-residue proof.

For each signed field exclude it temporarily from the comparison if $h=1$ or $j=1$ in the limit. At most one of the four fields is excluded, since at most one modulus can equal one. For all the other fields, the zero equations give
$$
     I(T,s)=\sqrt{T/\pi}\int_{-\theta_0}^{\theta_0}
               e^{-2T(1-\cos\theta)}D(s e^{i\theta})\,d\theta
                               = O\big(\exp(C(1+\ell)-\epsilon |T|)\big)   \tag{5}
$$
with fixed $\epsilon,\theta_0>0$ in the strip and disk, after shrinking them. Indeed when both moduli are strictly below one, neither inversion sweeps a singularity on moving to the saddle radius. Use radii $|s|,|\lambda/s|$ in the horizontal and vertical integrals. When one limiting modulus equals one, the corresponding singularity is at a fixed angle away from the saddle. Leave a small outward bulge of the corresponding circle there to keep it enclosed, avoiding a slit altogether. At the limiting positive phase the real exponent on the unperturbed circle has a strict linear gap from $2T$ outside the saddle arc. This persists on the bulge and for small changes of phase and ratio. The tilted tails can be chosen off the singularities as in Section 1 of the fixed pair proof. This proves (5), including translations, whose extra factors are bounded on the compact circular contours and absorbed by the decay on the tails. For an amplitude without a zero equation the difference between $I$ and $\sqrt{4\pi T}e^{-2T}U(X,Y)$ has the same bound.

Fix one admissible signed field for each strip. We recall the [side-circle argument](fixed-lifts-with-shared-poles.md), Section 2. The only change is that the horizontal pole, where the residue of (4) is known, is now **inside** the modulus of the vertical singularity. Work from the saddle germ on a fixed chain of compact disks in the logarithmic plane avoiding the vertical singularities and all horizontal ones except the desired endpoint. Remove the horizontal pole by multiplying by $q-\alpha$. One can take the chain inside a fixed bounded simply connected domain containing the target disk and a logarithm of $\alpha$, avoiding the other singularities. Indeed start with a simple polygonal path in the log plane avoiding the discrete excluded set, and take a sufficiently thin neighborhood and small end disks. The sign choices above give a fixed margin at the starting germ. On a compact subdomain the resulting function has log upper bound $O(1+\ell)$ by the small changes of determination and the bounded direct accesses in (4). Its value at the removed pole is the same nonzero constant on each continuation. These bounds can be used uniformly after passage to the limiting angles, absorbing all previous turns into the changes, as in the fixed pair argument.

Map that domain to a disk centered at the removed pole. Jensen, factorization and Harnack as in Section 2 there bound the number of zeros on a neighborhood of the candidate ratio disk and the log derivative of the remaining factor by $K^{o(1)}$. Consequently the same circle selection gives a fixed-radius circle in the log ratio (radius in any prescribed sufficiently small fixed interval away from zero), possibly depending on the initial point, on which $|D|\ge e^{-K^{1/4}}$ and the angular ratio differs from one by at most $\exp(K^{1/4}|\theta|)-1$ near zero. Thus $I/D\to1$ uniformly on that circle as $K$ grows, so (5) excludes all zeros on the side. Here $D$ in the ratio denotes $D(s)$.

Take the two circles about the **same** value $x_c$ of the log ratio coordinate, using the same construction in that coordinate. The initial points are inside since $x=x_c+o(1)$. Fix a sufficiently large pair. Proper projection in each cylinder, by compactness over compact subsets of the product of covering disks and absence of side zeros, gives a sequence on the positive ray $T\to\infty$ in each strip with $x$ converging in the closed circle. From now on the two chosen indices, lifts and determinations are fixed. The circles may be taken arbitrarily small at the outset. We next determine their possible limiting ratios. Proximity to the initial limiting ratio alone would not give equality.

## 3. Comparing singularities of two finite integrals

For either sequence let $s_*$ denote its nonzero finite limiting $s$. Write $y=\log(s/s_*)$, tending to zero. All angular amplitudes previously selected are regular at the saddle and have finite order there, since each has a nonzero horizontal pole on continuation. Use the variable $p=1-\cos\theta$ and combine the two halves of (5). This is precisely (4)–(5) of the [comparison of two angular integrals](different-poles-of-the-two-angular-integrals.md) with large parameter $2T$. The two projected singularities for one signed field at $y=0$ are
$$
             p(h)=1-(h+1/h)/2,\qquad p(j)=1-(j+1/j)/2,                    \tag{6}
$$
where $h,j$ are now evaluated at $s_*$. The inverse angular values have product one. For small $y$ the arguments of $p$ in (6) are $h e^{-y}$ and $j e^y$. The other possible branch value is $2$. We recall exactly how the comparison will be used.

* Along the physical sequence, (5) gives a common formal root for the admissible amplitudes in the variable $\tau=(2T)^{-1/2}$,
$$
                      y=z_*\tau+O(\tau^2) .                               \tag{7}
$$
Pass to a subsequence for the common simple Hermite root $z_*$ as in (6)–(7) of the comparison. The assertion means all finite orders agree. Indeed the normalized polynomial approximations with $N$ terms there have simple implicit roots approximating the same sequence to order $2N-O(1)$. Their Taylor coefficients therefore stabilize and agree to every fixed order as $N$ increases. The same argument applies to any finite number of amplitudes.
* Take a segment from zero to a projected singularity $p_0\ne0,2$, missing $2$ and every other distinct projected singularity of two chosen fields. Suppose the second field is regular there. Use two straight segments slightly longer than $|p_0|$ on either side as in Section 4 of that comparison. At $T$ on a ray near $\arg T=-\arg p_0$, take $y=y(T)$ to be the actual root of the second finite integral on the first segment with the asymptotic series (7). For some $\epsilon>0$ the difference of the first field's two finite integrals, evaluated at this same $y$, has modulus
$$
                       O(e^{-2\Re(Tp_0)-\epsilon|T|}).                      \tag{8}
$$
Indeed the exponential root estimate (8) of the comparison applies on the two regular segments. The second integrals differ only by their outer arc, whose rate has the required strict gap. The derivative losses in using the simple scaled roots are polynomial. This is exactly the proof of (10) there. It persists on a small angular interval of test rays by the strict margins. For negative real $p_0$ use the two lifts around angle $\pi$ and a common opposite lift for $T$ as in the [negative ray argument](opposite-waves-for-rational-exteriors.md). The physical sequence is used only for the common formal series.
* If just one inverse branch meets a single pole at $p_0$, closing the two paths contradicts (8). The simple residue is nonzero. A possible logarithmic term from the vertical transform cannot cancel it. In detail, use the perturbed singularity $p_0(y)$, join it to the outer boundary by a short outward slit in the direction of $p_0$ and integrate on both banks. After the residue is removed, the bound is $C(1+|\log t|)$ at distance $t$ along the slit, uniformly for $y$ small. Thus the slit costs only $O((1+\log|T|)/|T|)$ relative to the pole exponential. The outer arc costs exponentially less. The displacement of the pole is $O(|T|^{-1/2})$ and cannot absorb the fixed gap in (8).

We now show the limiting ratio at the comparison centers is exactly the original one. If it is not, then $h\ne j$, since $j/h=cY/X$. The two projections of a given field are distinct since equality would require $h=j$ or $hj=1$. At the initial limiting ratio choose a projected value of smallest modulus among the admissible fields. It is nonzero. If both groups of arguments $h,j$ have modulus strictly below one, none of their images belongs to $[0,2]$, since the inverse roots on that interval have modulus one. A real value greater than two cannot be the closest, since the opposite sign gives $2-p$ of smaller modulus. The map $q\mapsto p(q)$ is injective inside the punctured unit disk by the reciprocal-root equation. Thus among the four fields a value occurs in at most two, and a second field missing the chosen value exists.

If one group is on the unit circle, at least three fields remain admissible, with distinct arguments on that circle. At least one has projection in $(0,2)$, so a closest value has modulus less than two. Interior arguments cannot have the same projection as unit arguments. A value on the unit circle is projected with multiplicity at most two, and the interior group has distinct images. Again there is a second admissible field missing the value. In all cases the segment to the chosen value avoids $2$ and all other distinct projections, by minimality. For the chosen two fields this strict separation persists in a sufficiently small neighborhood, since the two projections of the first field are distinct and neither projection of the second hits the endpoint. Choose the side circles inside this neighborhood. The last part of the comparison at their actual limiting ratio now gives a contradiction.

It follows that the initial ratios have $X/Y\to c$. In particular both limiting moduli in (3) are $\sqrt{|c|}<1$. Take the two fixed circles in this strict range with all four fields admissible. The same closest-value argument, this time applied directly to the limiting ratios of the sequences in the fixed circles, gives
$$
                  s_*^2=-\lambda/c,\qquad h=j                              \tag{9}
$$
on both sequences. Their limiting $x$ values agree, since they belong to a common sufficiently small disk and $e^{2x}=-\lambda/c$ there. The two limiting $s_*$ values are negatives of one another.

## 4. What the coincident projections imply

Work on one of these sequences. Choose a direction with $h=\alpha/s_*$ nonreal, possible by nonparallelism. Its two signs have nonreal projected values $p_0=p(h)$ and $2-p_0$, with opposite imaginary parts. Thus for either sign the straight segment to its projected value avoids $2$ and the other sign's singularities. Use the other sign as the second field in (8). For the first field we now have two perturbed singularities
$$
                    p(h e^{-y}),\qquad p(h e^y).
$$
They lie on distinct inverse branches of the change of variable at $p_0$, since $h\ne1/h$. This is important even if the two projected points agree exactly.

We describe the difference of the two finite paths in (8) in the original spectral variable $q$. The two halves of the saddle integral lift in opposite orientations, since one angular path goes from its endpoint to the saddle and the other from the saddle to its endpoint. At $y=0$ one lifted piece surrounds $\alpha$, the other $\gamma$. The inverse angular coordinate is regular at both points. Up to a common orientation, removing the normalization $\sqrt{4\pi T}e^{-2T}$, the difference equals the following solution plus an error exponentially smaller than $e^{2T(1-p_0)}$ in modulus:
$$
 \begin{aligned}
 \mathcal J(X,Y)&=e^{\alpha X+\beta Y}
          -e^{(\alpha-\gamma)\delta_0+\gamma X+\sigma Y}
          +\mathcal R(X,Y).                                               \tag{10}
 \end{aligned}
$$
Here $\mathcal R$ is the contribution from the two banks of a **fixed** short slit at $\gamma$ after removing the pole in the differential (4).

For precision, use the spectral exponent
$$
        qX-\lambda Y/q=2T(1-p(q/s)).
$$
In the $p$ plane at $s=s_*$ take a short segment from $p_0$ radially outward in the direction of $p_0$. Choose its inverse at $\gamma$ for the slit, with the bank values continued from the two bounding paths, and keep this slit in $q$ fixed for small $y$. Use on each bank the integrand $e^{qX-\lambda Y/q}D(q)dq/(2\pi i q)$ after the simple pole differential has been removed, with the signs induced by the paths. The terminal parts beyond the slit can be joined inside a region with $\Re(Tp)>\Re(Tp_0)+\epsilon'|T|$ for some $\epsilon'>0$. Indeed at $y=0$ the outer arc and the radial portion beyond the short slit lie there by the strict angle and length margins of (8). The inverse branches are regular on neighborhoods of these short portions, and the margins persist for small $y$. Equivalently first lift the narrow comparison wedge with its two inverse branches away from the vertex, then make the two small detours separately. On either lifted piece the integrand has just its own singularity. The small circle integrals give the two residues of (4) with opposite orientations, and the logarithmic remainder on a shrinking circle contributes zero. This proves (10) and its error statement, with the same determinations on the fixed slit as $s$ varies. All terms of (10) solve the mixed equation, by the fixed-contour representation. On the small sector of test rays in (8), for $y=o(1)$,
$$
       |(\partial_X-\gamma)^l\mathcal R(X,Y)|
             \le C_l |e^{\gamma X+\sigma Y}|
                        \frac{1+\log|T|}{|T|^{l+1}}\qquad(l\ge0).           \tag{11}
$$
Indeed the real exponent decreases along the slit at speed at least $c_*|T|$ by its choice and continuity. The extra factor $(q-\gamma)^l$ vanishes to order $l$, giving the bound by integration. In particular (8) yields
$$
         |\mathcal J(X,Y)|\le C
             \exp\big(2\Re(T(1-p_0))-\epsilon' |T|\big),\qquad
              X=T/s,\quad Y=-sT/\lambda                                   \tag{12}
$$
at the auxiliary root, after decreasing the gap. We use the analogous construction for the other sign on its own test rays.

The two residue exponents at the root have difference
$$
    (\alpha-\gamma)(X-cY-\delta_0)
          =(\alpha-\gamma)\big(T(e^{-y}-e^y)/s_*-\delta_0\big).
$$
If $z_*\ne0$ in (7), its real part would have absolute size at least a positive multiple of $\sqrt{|T|}$ on some test ray, by varying the angle slightly. One residue would dominate, contradicting (11)–(12). Hence $z_*=0$, and $y=O(1/T)$. The difference $X-P(Y)$ has a full formal expansion in powers of $T^{-1/2}$ with constant term $C$ satisfying
$$
                     (\alpha-\gamma)C\in2\pi i\mathbb Z .                  \tag{13}
$$
This follows from (10)–(12) and (7). The coefficients are common to both signs with the same square root convention, since each auxiliary root has the same formal series at zero in $(2T)^{-1/2}$. They may equally be written in powers of $Y^{-1/2}$ with consistent lifts, using $Y=-s_* T e^y/\lambda$. The formal change is invertible because its linear coefficient in the reciprocal square root is nonzero.

We next compare (12) with its value on the exact diagonal. We give the required elementary integration fact separately.

**Finite integration lemma.** Suppose $B(p,\xi)$ is holomorphic on a neighborhood of a straight segment $[0,P_0]$ times a disk about zero. If
$$
                  \int_0^{P_0} e^{-2Tp} B(p,1/T)\frac{dp}{\sqrt p}
$$
has zero formal expansion from the initial endpoint, then on closed subsectors with $\Re(TP_0)>0$ it is $O(e^{-2\Re(TP_0)})$ up to polynomial factors. The expansion uses the consistent square root on the segment. To prove this write $B=\sum B_l(p)\xi^l$ and let $\mathcal I$ denote integration from zero along the segment. The sum
$$
             \sum_{l\ge0}2^l\mathcal I^l\big(B_l(p)/\sqrt p\big)
$$
converges normally off the vertex, and after multiplication by $\sqrt p$ is holomorphic there as well. Indeed the integrated powers are bounded by $C R^l |p|^{l-1/2}/\Gamma(l+1/2)$ on the segment for fixed constants. Integration by parts turns the original integral into the integral of this sum plus endpoint terms at $P_0$ with the stated bound. For detail, replacing $T^{-1}g$ by $2\mathcal I g$ under the integral adds an endpoint term of modulus $2 e^{-2\Re(TP_0)}|(\mathcal I g)(P_0)|$. On iteration the absolute endpoint series is bounded by the same exponential times
$$
              C\sum_{l\ge1}\sum_{r=1}^l
                C_0^l |T|^{r-l}(2|P_0|)^r/\Gamma(r+1/2)
$$
with a fixed constant absorbed for $|P_0|^{-1/2}$. This is uniformly bounded for large $|T|$. The zero formal expansion says every Taylor coefficient of the summed function times $\sqrt p$ vanishes, since each coefficient is multiplied by a nonzero gamma moment. Analytic continuation makes the sum zero on the segment. This proves the lemma.

For matching diagonal determinations the angular amplitude differs from (4) at most by a function holomorphic on the log plane. Indeed the changes of the two traces are small, so their transforms continue by rotating rays. Use the same anchors, moving earlier turns to cutoff circles. Such a difference gives no contribution at either local singularity in (10), even on the continued banks, since the small loops there have zero winding around the spectral origin. The graph $X=P(Y)$ gives a convergent germ $y_{\rm d}(1/T)$ vanishing at zero, by ordinary inversion of $T^2=-\lambda P(Y)Y$ with the chosen sign. The matching field vanishes exactly on this graph. Both pole moduli are strictly inside their respective saddle radii, so (5) gives zero formal expansion on the graph at the initial endpoint. The amplitude after substitution is holomorphic in $1/T$ on each of the two finite segments bypassing $p_0$. Apply the finite integration lemma separately on each segment. Their endpoint gaps prove (12) also for the exact diagonal. In particular the same solution $\mathcal J$ satisfies that estimate on both graphs. For the exact diagonal this estimate holds throughout a small angular sector, since the margins were strict.

Put $b=X-P(Y)$ and $E=\alpha P(Y)+\beta Y$. On the test sector the function
$$
           r(b,Y)=e^{-\gamma b-E}
                       \big(e^{\alpha X+\beta Y}-\mathcal J(X,Y)\big)
$$
has $r(0,Y)=1+O(e^{-d|Y|})$ by the diagonal estimate, and $\partial_b^l r=O_l(|Y|^{-l-1}\log |Y|)$ for $l\ge1$ by (11). These are exactly the two inputs to (5)–(8) in the [displacement calculation](opposites-at-zero.md). The derivation uses the mixed equation and $D_0=\alpha-\gamma\ne0$ and needs no ordering of the pole moduli once these estimates are available. The zero of the field in that calculation can have an exponentially small normalized error, as in (12). Thus the auxiliary root satisfies
$$
 b=C-\frac{\gamma C}{cD_0}\Delta'
       +\left(\frac{\gamma^2 C^2}{2c^2D_0^2}
                 +\frac{\alpha\gamma C}{c^2D_0^3}\right)\Delta''
                       +o(|Y|^{-m-2}) .                                   \tag{14}
$$
The other sign has the same formal series but reverses the last coefficient. Since $d_m\ne0$, we obtain $C=0$.

Now $b=o(1)$ on the auxiliary root. The normalized function $e^{-E}\mathcal J(P(Y)+b,Y)$ tends, with its first derivative, to $e^{\alpha b}-e^{\gamma b}$ uniformly on small fixed $b$ disks by (10)–(11). Its value at $b=0$ and at the auxiliary root for the same $Y$ is exponentially small. In using the diagonal estimate the corresponding large parameter changes by $o(1)$, so stays in its test sector. The nonzero derivative at zero gives $b=O(e^{-d'|Y|})$ for some $d'>0$. Thus the full formal root (7) agrees with the convergent diagonal series $y_{\rm d}(1/T)$ to all orders. This holds on both fixed positive sequences of Section 2. We can use the **same original direction** for each sequence since replacing $s_*$ by $-s_*$ preserves nonreality of $\alpha/s_*$.

## 5. From all orders to an exact identity

Fix the corresponding signed field on the actual lifts of the proposed curve. Write $Q=(-1)^n e^H$ on those lifts. On the diagonal $Q^2=-\lambda P(Y)Y$ we use the analytic inverse at infinity chosen for the first sequence. Along the positive $Q$ ray the local parameter is $T=Q$. After a positive half-turn the local parameter at the next sequence is $T=-Q$. To check the lifts, the log ratio $x$ has the same limiting value in the two circles, and on the diagonal its correction is $O(1/Q)$ by (2). The sum log $H$ gains $i\pi$ on the half-turn. Thus the two individual logs $z=H-x$ and $v=H+x-\log\lambda-i\pi$ are on exactly the two determinations selected in Section 2. There is no independent choice of a turn at the second end.

On **each** real ray of $Q$ the field restricted to the diagonal on these possibly nonmatching determinations satisfies
$$
                          |U(P(Y),Y)|\le C e^{-d |Q|}                       \tag{15}
$$
for some $d>0$. Here is the additional argument needed beyond equality of formal expansions. By Sections 3–4 the normalized angular integral on the actual determinations has zero formal expansion at $y=y_{\rm d}(1/T)$. This follows by substituting the common formal root into (5) to arbitrary order. In both inversions take the circular arc in spectral angles from $-\pi/2-\epsilon$ to $\pi/2+\epsilon$ for the respective integration variable relative to its saddle, with a sufficiently small fixed $\epsilon>0$. Their endpoints lie on rays of strict decay. The complete anchor circle may be reduced to this same arc with an exponentially small error in the **unnormalized** field. No pole is swept, since both pole radii are strictly smaller. On the tails the real exponent at the leading scale is $-T\sin\epsilon\,(r+1/r)$ for radial factor $r\ge1$. Fixed translations add at most $O(r+1/r)$. Hence the tails are exponentially small without normalization, including when the ratio differs from its limit by $O(1/T)$.

Combining the two halves of this longer arc gives a finite integral on $0\le p\le1+\sin\epsilon$ with the same initial formal expansion and with the amplitude holomorphic in $1/T$ on the segment. In fact the angular variable avoids both poles on the entire circle and the second branch point $2$ is beyond the endpoint. The finite integration lemma bounds this integral by a polynomial times $\exp(-2T(1+\sin\epsilon))$. Restoring the factor $e^{2T}$ leaves exponential decay. This proves (15).

For $0\le\arg Q\le\pi$ the diagonal restriction is holomorphic in a lifted neighborhood for large $|Q|$ and satisfies
$$
               |U(P(Y),Y)|\le C\exp(2|\Re Q|+C\sqrt{|Q|}).
$$
Indeed the matching solution is zero and the difference has two small traces, as in (6) of the smaller-residue theorem. In particular it has square root growth on the positive imaginary ray. Multiply by $\exp(-C'\sqrt{-iQ})$ with $C'$ sufficiently large. The product is bounded on the three boundary rays of the two upper quadrants. It is bounded inside them by the maximum principle with growth of order at most one. Explicitly, in each quadrant centered at angle $\theta$ multiply also by $\exp(-\epsilon(e^{-i\theta}Q)^{3/2})$ and let $\epsilon$ decrease to zero. Therefore it is bounded on a translated upper half-plane, and in fact on the upper half-plane outside a fixed disk. It vanishes identically by (15). To apply the boundary log argument directly on the real tails, the map $Q\mapsto Q+R_0^2/Q$ takes $\Im Q>0$, $|Q|>R_0$ conformally onto the upper half-plane for large fixed $R_0$. A nonzero bounded holomorphic function would have integrable negative log after scaling against harmonic measure on the real line by Jensen and Fatou. The exponential decay on the real tails of (15) contradicts this, since the map has derivative tending to one there.

Finally take the first sequence of actual zeros. At each of its sufficiently large $T$ the same field now vanishes also at the exact diagonal log ratio. These two roots must coincide. By (5) and the scaled Hermite calculation in [Section 2 of the comparison](different-poles-of-the-two-angular-integrals.md), the actual field times $\sqrt{4\pi T}e^{-2T}$, divided by $\tau^{n_0}$ with $n_0$ the finite angular amplitude order, converges for $y=\tau z'$ locally uniformly in $z'$ to a nonzero multiple of the Hermite polynomial of order $n_0$. Both candidate roots have $z'\to0$. This is a simple root of the limiting polynomial by (7) and the simple-root calculation there. Rouché gives exactly one root near it, counted with multiplicity. Thus the field has a regular zero graph there, necessarily the diagonal, since it vanishes identically on that graph. The proposed curve lies on it locally. The two simple parameter charts now give $t=u$, and continuation back to the off-rim physical arc contradicts $u=1/\bar t$ there.

This proves the theorem. Combining it with the smaller-residue and [nonzero-pole](rational-exteriors-with-multiple-poles.md) theorems, two prescribed nonparallel directions suffice for a rational exterior with at most a simple pole at zero whenever the residue there has modulus different from the leading coefficient's modulus.

**What worked.** The two coincident projected singularities can be compared as two separate pieces of the original spectral contour. Their contributions solve the mixed equation, so the displacement calculation still applies when the physical inversion crosses neither pole. Integrating the convergent diagonal correction on a longer arc gives actual exponential decay, and the consecutive choices of square root put that decay on both edges of one half-plane.

**Where this stops.** The argument uses the four signed exponents in selecting separate projected singularities, and uses a nonreal ratio at the original pair. It does not prove the opposite-direction case of (1). A residue of equal modulus or a higher-order pole at zero also requires another argument.

[Checks](check_large_residue.py) test the separation of the projected singularities, the orientations at collision, the integration lemma and the half-turn coordinates.

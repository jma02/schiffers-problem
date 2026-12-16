# Finding a nearly linear relation on all the required scales

Use the hypotheses of [the one-wave lift theorem](one-wave-paired-lifts.md). In particular we have a reached off-rim common zero arc for a single incident direction and its physical conjugate, in the planar rational setting with nonzero simple poles. On the universal parameter disk take any two fixed lifts whose harmonic height measures $\mu,\nu$ have nonzero common part. Write $Z,V$ for their holomorphic half-plane coordinates, so that $\Re Z,\Re V$ are the Poisson integrals of $\mu,\nu$. Both measures are singular by [one-wave innerness](one-wave-inner-projections.md). All relations below concern this single curve.

**Theorem.** Let $q>0$ be a finite differentiation value of $\mu$ relative to $\nu$ on the common part. More explicitly, at the chosen point of infinite density of $\nu$ relative to arc length we require $|\mu-q\nu|(I)/\nu(I)\to0$ on centered arcs $I$ shrinking to it. Such points exist by differentiation of measures. There are centers on the parameter disk, with subscript $c$ denoting their values, for which
$$
    R=\Re V_c\to\infty,\qquad V_c=R+o(R),\qquad Z_c=qR+o(R).               \tag{1}
$$
Fix $0<\gamma<1$. Uniformly for $1\le d\le(1-\gamma)R$, consider the component through the center of
$$
          |V-V_c|<d,\qquad |Z-Z_c-q(V-V_c)|<\delta_R d,                   \tag{2}
$$
where one may choose $\delta_R\to0$ along these centers. In any fixed smaller disk $|V-V_c|\le(1-\theta)d$, $0<\theta<1$, the points missed by the component have projections onto **each** coordinate axis of lengths $o(d)$. These estimates also hold for the image by a holomorphic coordinate $p$ satisfying
$$
       |p-p_c-(V-V_c)|=o(d)                                                 \tag{3}
$$
uniformly on (2), in the smaller disk about $p_c$. In (3) assume $p$ extends to a neighborhood of the closure inside the parameter disk, as is the case for the physical logarithms used below.

This gives actual points on the measured zero curve, with no assumption on ramification or the number of branches. In particular, for a sequence of overlapping rectangles of decreasing sizes, lines can be selected in their overlaps as in [the proof for any number of simple poles](any-number-of-nonzero-simple-poles.md). It is essential that the center be the same for all scales.

## 1. Choosing the height band and controlling the imaginary parts

Write $G(\zeta)=\log(1/|\zeta|)/(2\pi)$ on the disk. We use ordinary area $dA$ and the Euclidean Laplacian. Given arbitrarily small $\eta>0$, a disk automorphism moving the origin toward the differentiation point gives
$$
          |\mu-q\nu|(\partial\mathbb D)\le\eta M,\qquad
                    M=\nu(\partial\mathbb D)=\Re V(0)>0                    \tag{4}
$$
in the new coordinates. This follows by integrating the centered arc bounds against the decreasing Poisson kernel as in [the growth-rate proof](gap-in-paired-growth-rates.md). Compose $Z,V$ with this automorphism, retaining their imaginary constants. Set $W=Z-qV$. Up to a fixed imaginary constant, $W=W_+-W_-$ where the real parts of $W_\pm$ are the Poisson integrals of the positive and negative parts in (4), and we take their imaginary parts zero at the new origin. Their real parts are each bounded by $\Re Z+q\Re V$. We use repeatedly
$$
            \int_{U\le L} G|\nabla U|^2\,dA\le L U(0)                    \tag{5}
$$
for positive harmonic $U$. Apply the Green formula to the concave function of $U$ with value zero at zero and derivative $(1-U/L)^+$.

Fix $0<\epsilon<1/10$ and take $S$ large after fixing the origin. In the band
$$
              S<\Re V<2S,\qquad |\Im V|<\epsilon S                        \tag{6}
$$
the integral of $G|V'|^2$ is at least $c_\epsilon S M$ for some $c_\epsilon>0$. To see this, for any smooth nonnegative bump $\psi$ in the corresponding rectangle of scale one, apply Green's formula to the composition with $V$ of
$$
             U(w)=\frac1{2\pi}\int_{\Re v>0}
                       \log\left|\frac{w+\bar v}{w-v}\right|\psi(v/S)\,dA(v).
$$
This bounded function for fixed $S$ has $-\Delta U=\psi(w/S)$ and vanishes continuously on the imaginary axis and at infinity. Since $\Re V$ has singular measure, $U(V)$ tends radially to zero almost everywhere. Thus $\int G\psi(V/S)|V'|^2\,dA=U(V(0))$. On the support of the bump the logarithm at $V(0)$ is bounded below by a constant times $M/S$ for large $S$, by squaring its argument and using the difference $4M\Re v$ of the squared moduli. Take a nonzero bump bounded by one.

We can retain at least half this lower bound while imposing $|W|\le\epsilon S$. We give the argument because control of the **lifted** angles, including earlier turns, will matter. Take a smooth real function $f$ between zero and one on the plane, zero on $|w|\le\epsilon/8$ and one on $|w|\ge\epsilon/4$. Put $F=f(W_+/S)$ or $f(W_-/S)$. By (4)–(5),
$$
         \int G(|\nabla F|^2+|\Delta F|)\,dA\le C_\epsilon\eta M/S .
$$
Indeed derivatives of $f$ vanish outside the indicated annulus, and the maps are holomorphic. Let $\Phi$ be a nonnegative bounded concave function on the positive half-line with $\Phi(0)=0$ and derivative $\int_s^\infty\psi_0(t/S)\,dt/S$ at $s$, with a smooth nonnegative $\psi_0$ supported in $(1/2,3)$ and equal to one on $[1,2]$. It has size $O(S)$ and bounded derivative. Apply the Green formula to $F\Phi(\Re V)$, whose central value is zero for large $S$. Nonnegativity of the boundary means, (5) for $V$ in the sense $U=\Re V$ and Cauchy–Schwarz give
$$
     S^{-1}\int_{S<\Re V<2S}G F |V'|^2\,dA\le C_\epsilon M(\eta+\sqrt\eta).
$$
The mixed derivative term uses only $\Re V\le3S$. These inequalities can first be applied on smaller disks with their own Green weights and then passed to the limit. Deleting both exceptional sets leaves $|W|\le\epsilon S$ since the remaining imaginary constant is fixed as $S\to\infty$. Choose $\eta$ small enough depending on $\epsilon$.

## 2. A maximal estimate using a family of Dirichlet problems

We record a deterministic estimate on the disk. Let $a,f\ge0$ be smooth locally with $\int G f\,dA<\infty$. For $\ell>0$ let $P_\ell$ be the increasing exhaustion limit of the zero boundary solutions on concentric disks of radii tending to one of
$$
                    -\Delta P_\ell+\ell^{-2}aP_\ell=f .                  \tag{7}
$$
The solutions are nonnegative and increasing by comparison. They are locally bounded by the Green potential of $f$, finite and locally bounded by the assumption at zero and local smoothness. For example outside a larger concentric disk the kernel at points of a given compact subdisk is bounded by a constant times $G$ by Harnack. Interior elliptic estimates give classical solutions in the limit.

For any countable set of $\ell$ and any $\lambda>0$,
$$
        \int_{\{\exists\ell:\ P_\ell>\lambda\ell^2\}} G a\,dA
                    \le \lambda^{-1}\int G f\,dA .                        \tag{8}
$$
First take a finite set on one smaller disk. The maximum $U$ of zero and the functions $P_\ell-\lambda\ell^2$ vanishes near the boundary. Wherever a positive term wins, its Laplacian is at least $\lambda a-f$. Hence distributionally $\Delta U\ge\lambda a\,{\bf1}_{U>0}-f$. For detail, on the open positive set subtract a local solution of $\Delta g=\lambda a-f$ before taking the maximum locally over the indices positive at the point. On the whole disk subtract a local solution of $\Delta g=-f$ to obtain $\Delta U\ge-f$, including the zero set. These two measure inequalities give the assertion. Green's formula gives $\int G_{\rm small}\Delta U=-U(0)\le0$ using that disk's Green weight, also by smoothing the compactly supported maximum. Increasing the disks and the finite index sets proves (8) by monotone convergence. No factor counting the scales occurs.

Take $a=|V'|^2$ and $f=|W'|^2$ times a smooth cutoff equal to one on $\Re Z+q\Re V\le C_q S$ and zero on $\Re Z+q\Re V\ge 2C_q S$, where $C_q=100(1+q)$. By (4)–(5) applied to the two positive parts,
$$
                         \int G f\,dA\le C'_q\eta SM .
$$
Use (8) on all positive dyadic scales $\ell=2^j$, $j\in\mathbb Z$, with $\lambda=\epsilon^6$. Taking $\eta$ sufficiently small in advance, we find a center in (6) with $|W_c|\le\epsilon S$ and
$$
                         P_\ell(c)\le\epsilon^6\ell^2
                                   \quad\text{for every such }\ell .        \tag{9}
$$
Letting $\epsilon\downarrow0$ and taking successively larger $S$ proves (1). In these coordinates the symbol $c$ in (9) denotes the point, not a value of a projection.

## 3. From the maximal bound to lines in the image

Take $\delta_R=\epsilon$ in (2). Throughout this component,
$$
          \Re V\ge\gamma R,\qquad
          \Re Z\ge q\gamma R-o(R),\qquad \Re Z+q\Re V\le C_q S .
$$
Thus $f=|W'|^2$. Given $d$, choose a dyadic $\ell$ between $d/\epsilon$ and $2d/\epsilon$. On the component put
$$
  J=\frac{|W-W_c|^2+4P_\ell}{\epsilon^2 d^2},\qquad
  B=\min(1,J)+\frac{d^2-|V-V_c|^2}{4\ell^2}.
$$
Then $B$ is nonnegative superharmonic. Indeed $\Delta |W-W_c|^2=4|W'|^2$, so (7) gives $\Delta J\le aJ/\ell^2$. On the region $J<1$ the second term contributes $-a/\ell^2$ and the truncation at one contributes no positive interface term. Formally the same inequality follows by approximating the minimum by smooth concave increasing functions with derivative at most one and zero beyond $1+o(1)$. On the side $|W-W_c|=\epsilon d$, $B\ge1$. At the center $B(c)\le 16\epsilon^2+\epsilon^2/4$ by (9).

Scale the image by $d$ about $V_c$. For a compact set $K$ in the closed disk of radius $1-\theta$ missed by the component, let $m$ be its real projection length. If $m>0$, use a probability measure on $K$ projecting to normalized length on that projection, for example by selecting the lowest point in each fiber. Its disk Green potential with kernel $\log|(1-\bar w z)/(z-w)|$ is at least $-\log(1-\theta)$ at zero and at most $1+\log(4/m)$ everywhere, by integration of $\log(2/|\Re z-\Re w|)$. It is harmonic outside $K$ and tends to zero at the outer circle. Pulled back by $(V-V_c)/d$, it is bounded by $(1+\log(4/m))B$ by the maximum principle, since this holds on the side and the potential tends to zero on the rest of the boundary.

For the boundary comparison, (2) defines a simply connected component by the maximum modulus principle applied inside Jordan curves. On a conformal disk onto it, the map into the original parameter disk has radial limits on the interior boundary almost everywhere. Indeed $Z,V$ stay in compact subsets of the half-planes for this fixed center and radius. The projections therefore have interior radial limits almost everywhere and properness and covering imply interior limits in the parameter disk, as in [the innerness proof](one-wave-inner-projections.md). Apply the submean inequality to the difference of the pulled-back potential and its proposed bound. This difference is bounded above and has radial upper limit at most zero almost everywhere. This justifies the comparison even if the component is not relatively compact in the parameter disk.

At the center we get $-\log(1-\theta)\le (1+\log(4/m))B(c)$, so $m=o(1)$ uniformly in $d$. Interchanging real and imaginary parts gives the second projection, and one can take $K$ to be the entire missed compact set since $V$ is open. Under (3), use a concentric outer disk of radius $(1-o(1))d$ in $p$ small enough that the boundary $|V-V_c|=d$ is excluded. Restrict to the component through the center over this disk. The same maximum principle proof applies, with the boundary now either the side or the new outer circle. For simple connectivity use the preceding component first and then the maximum modulus principle for $p-p_c$ inside it. This proves the theorem.

## 4. Consequence for one wave

We prove that in [the one-wave lift theorem](one-wave-paired-lifts.md) the alternatives for each fixed lift at $t=0$ reduce to
$$
                             u=\bar p_j.                                  \tag{10}
$$
The reflected conclusion at $u=\infty$ leaves only $t=1/p_j$. The absolute continuity assertion of that theorem holds with these reduced lists. The physical logarithms used below equal their corresponding half-plane coordinates plus fixed constants and holomorphic errors $O(e^{-\Re Z}),O(e^{-\Re V})$ respectively, by the regular simple pole or regular finite charts. We use $\alpha=ik\bar d/2,\ \beta=ikd/2$, with both signs available by conjugation.

**A finite physical coordinate.** Suppose a specified pair at $t=0$, $u=1/p_j$ shares nonzero measure. Use the coordinates of [the full-turn proof](any-number-of-nonzero-simple-poles.md),
$$
                z=\log X,\quad v=-\log(Y-y_0),\quad y_0=B(1/p_j).
$$
Here $X=A(t)=f(1/t)-f(1)$ and $Y=B(u)=\overline{f(\bar u)-f(1)}$. The exponent $q$ of (1) must be at most $1/2$. Indeed use (2)–(3) with $p=v$ and a fixed radius $100(1+1/q)$. Throughout (2),
$$
               z=z_c+q(v-v_c)+o(1).
$$
Thus some actual point has $|\Re(\alpha X)|\ge|\alpha X|/2$, since a bounded imaginary shift of $v$ can rotate the limiting phase to the maximum and the missed projections have length tending to zero. The compact prefix lengths are $O(1+R)$ by (1). At this point Section 1 of the full-turn proof bounds the logarithm of the scattered field by $C(1+R+e^{\Re z/2}+e^{\Re v/2})$. The growing sign and bounded $Y$ imply $\Re z\le\Re v/2+C$. Consequently $q\le1/2$ and in fact $H=\Re z_c\le R_1/2+C'$ with $R_1=\Re v_c=R+O(1)$.

Use $\gamma=q/4$ in (2). For $1\le d\le R_1-H$ the conclusion applies since $H=qR+o(R)$. In the $v$ disk, outside the missed sets of both projections, there are choices with
$$
                   |z-z_c-q(v-v_c)|\le o(1)d
$$
uniformly, by (2) and the chart errors. These are precisely the hypotheses used for the construction in Sections 4–5 of the full-turn proof, with slope $a_c=q$ and height $R_1$. To make the use of that argument explicit, choose the horizontal lines in (14) there avoiding the missed imaginary projections and vertical connectors avoiding the missed real projections of both adjacent rectangles. The smallest rectangle scale exceeds one. On the fixed last disk one can choose a vertical line at real displacement $o(1)$ and a horizontal segment leading to it at a fixed phase separation from the maximizing phase. This gives a continuous path in $v$ beginning at $\Re v=1.5H$, staying above $1.4H$, and ending in a vertical segment containing a full turn after a strict limiting maximum. The trace error including the initial compact prefixes is $\exp(o(e^H))$ since $|z_c|+|v_c|=O(R)$. The integral on the path is at most $O(R e^{-0.4H})$ times the maximal scattered trace, exactly as in (15) there. Only one incident exponent is used in this comparison. The ratio of the trace to its maximum in modulus tends to zero a fixed positive distance after the maximum. The one-turn inequality (4) there gives a contradiction. Thus this pairing is excluded.

**Two ordinary exterior poles.** Suppose instead a specified pair at $t=0,u=\infty$ shares nonzero measure. Put
$$
                       z=\log X,\qquad v=\log Y .
$$
We first show $q=1$. If $q>1$, use the fixed-radius argument just given to make $|\Re(\alpha X)|\ge|\alpha X|/2$. Then $|Y|=o(|X|)$. The true scattered field has both traces small at the two ordinary exterior poles. Its logarithm is bounded above by
$$
              C(1+R+\sqrt{|X|}+\sqrt{|Y|}+\sqrt{|XY|})
$$
by the characteristic formula. This contradicts the growing sign. If $q<1$, rotate $Y$ instead and interchange the roles. The same argument at $q=1$ shows that $|\Re(z_c-v_c)|$ stays bounded. Otherwise along a subsequence one coordinate dominates by a factor tending to infinity, still true after bounded shifts because $z-z_c=v-v_c+o(1)$ in the fixed disk.

Now take $p=(z+v)/2$. On a fixed disk of radius $40$ this satisfies (3) since $q=1$. By the estimate for the missed real projection we can choose a vertical line with real part arbitrarily close to $\Re p_c$ all of whose points in the half-radius disk occur. In particular choose $\Im p$ an integer multiple of $\pi$ there. Then $XY=e^{2p}$ is positive real, $|X/Y|$ stays in a compact subinterval of $(0,\infty)$, and the combined number of previous turns is $o(R)$ by (1), since both logarithms have changed by bounded amounts. The [oscillatory integral bound (4)](separating-the-two-exterior-measures.md) gives an upper bound for the modulus of the scattered field of each sign of
$$
                  C\exp(o(R))\,|XY|^{-1/4}=\exp(-R/2+o(R)).
$$
That bound is for a single field with two small traces. It uses no second direction. The two signed planes have reciprocal moduli, so at least one has modulus at least one, a contradiction.

This proves (10), including for a pair of prescribed opposite directions. In both comparisons it suffices that every point used on the chosen line have some preimage in the restricted component.

**What worked.** The Dirichlet equations in (7) turn one integrated squared derivative bound into a simultaneous estimate on all length scales. The truncation in $B$ keeps only the part where the error needs to be controlled. The conclusion concerns actual points on the curve, even if there is no inverse branch over any sector.

**Where this stops.** This argument starts at a common part of two measures. It gives approximate relations with specified slope and small missed projections. It gives neither a single holomorphic graph nor an asymptotic expansion of the curve.

[Checks](check_elliptic_maximum.py) test the maximal inequality and the truncated comparison on discrete Dirichlet problems, as well as the scale constants. The proof is the continuous argument above.

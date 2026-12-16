# Thin layers meeting each ray in an interval, with arbitrarily small gaps

In the plane use the [two central disk limits and the surrounding layer](a-finite-number-of-pieces-in-a-thin-layer.md), equation (1) there. Thus $k=1$, the two sound-soft solids are $K_n\cup A_n$ and $W_n\cup A_n$, the central solids tend by inclusions to concentric disks of radii $a<b$, and $A_n$ lies in $c-\epsilon_n\le |X|\le c+\epsilon_n$ with $c>b$ fixed and $\epsilon_n\downarrow0$. Use closed solids, $C^2$ boundaries and connected exteriors. Suppose that

* every ray meets $A_n$ either in the empty set or in one closed interval containing the point of radius $c$ on that ray, allowing a singleton,
* the number $m_n$ of components of $A_n$ satisfies
$$
                          \epsilon_n\log(2+m_n)\to0 .             \tag{1}
$$

**Theorem.** At the [annulus of orders 1 and 20](two-prescribed-annulus.md), any two fixed distinct incident directions, including opposites, distinguish the obstacles by their full complex far fields for all sufficiently large $n$. For general $a,b,c$, $N$ fixed directions distinct up to sign suffice when $2N\ge t+2$, with $t$ the dimension of the eigenspace at one in $a<|X|<b$ whose radial continuations vanish at $|X|=c$.

There are no lower bounds on individual widths, aspect ratios or gaps. In particular (1) allows $m_n$ of order $\exp(1/\sqrt{\epsilon_n})$. The ray assumption imposes a shape restriction. For example arbitrarily thin radial ellipses in the coordinates $x=c\theta,\ y=c\log(|X|/c)$ centered on $y=0$ satisfy it if their projections are disjoint. More generally, replace the point of radius $c$ in the first assumption by the point on a **common polar graph** $y=f_n(x)$, $|f_n|\le 2\epsilon_n$, with Lipschitz constant bounded independently of $n$. For the coordinate with reversed sign use $-f_n$. We verify this extension at the end of the proof. The result also holds in the scaled coordinates $kX$ for other prescribed wavenumbers.

The proof concerns the possible loss of signal going through the layer. A direct estimate across a narrow sector of width $w$ costs a factor $\exp(C\epsilon_n/w)$. The [finite interval proof](a-finite-number-of-pieces-in-a-thin-layer.md), referred to below as the interval proof, used $\epsilon_n^2/w\to0$. We will instead use widths with $\epsilon_n\log(1/w)\to0$. The main step is to estimate the horizontal distance required for a large negative part to grow still larger. The distance depends on how large the value already is relative to **both** normalizations of the field.

## 1. Growth of the negative part

As in the interval proof, let $s=2\epsilon_n$ and take either sign in $y=\pm c\log(|X|/c)$. Material lies in $|y|\le s$. We work on compact subintervals of a fixed interval where a real field $v_n$ has the following properties.

* It is uniformly bounded in a fixed neighborhood of the line, zero on the material and extended by zero there. In the fluid $\Delta v_n+V(y)v_n=0$ with $V(y)=\exp(\pm2y/c)$. On the upper side it tends on compact sets to a smooth solution up to the line with zero trace and strictly positive derivative into $y>0$.
* For $h=h_n>0$ tending to zero, $v_n/h$ converges on compact sets below the line. Near the line,
$$
                   |v_n|/h\le C|y|^{-P}\quad(y\le-6s).            \tag{2}
$$
We take $P\ge1$. As in the interval proof the measured real combinations have uniform doubling in physical fluid disks. This gives (2) and the clear path estimate below. We specify the estimates for the auxiliary tests separately.

Write $H=\log(1/h)$ and $u=(-v_n/h)_+$. The desired conclusion is that $u$ is uniformly bounded near the line on smaller intervals and tends to zero at points approaching the line. It suffices to argue by subsequences. If $sH\to0$, this is [(11) of the interval proof](a-finite-number-of-pieces-in-a-thin-layer.md) in the case where the direct bound by $C/h$ suffices and no pieces are required. Otherwise take
$$
                            H\ge\kappa/s
$$
for fixed $\kappa>0$. By (8) and (9) there, for a sufficiently large fixed $D\ge8$, on smaller intervals and for some $\gamma,\kappa_0>0$,
$$
 \begin{aligned}
        v_n(x,y)&\ge\gamma y &&(Ds\le y\le y_0),\\
         h u(x,y)&\le e^{-\kappa_0/s} &&(-16s\le y\le 2Ds).
 \end{aligned}                                                      \tag{3}
$$
Here $y_0$ is small and fixed. The second estimate compares with a cosine in $y/s$ times a sum of decaying exponentials from the lateral sides. These bounds do not use any component widths. Decrease $\kappa_0$ if needed.

Let
$$
              M(x)=\max_{-16s\le y\le 2Ds}u(x,y).
$$
Taking the maximum over the whole vertical interval is important. Set $j=\log M(x)$ when $M(x)>0$.

**Growth estimate.** There exist fixed $A,C_0$ such that whenever
$$
                 j\ge A\log(1/s),\qquad k_0=H-j\ge\kappa_0/s,
$$
there is a point $x'$ with
$$
   M(x')>1.01 M(x),\qquad
        |x'-x|\le \frac{C_0 s}{\min(j,k_0)}.                      \tag{4}
$$
The second hypothesis follows automatically from (3). This is a local assertion within compact subintervals, for all sufficiently large $n$.

**Proof.** Put $m=M(x)$, $R=B s/\min(j,k_0)$ for a sufficiently large fixed $B$ to be chosen. In particular $R=o(s)$. Suppose $M\le 1.01m$ on $|x'-x|\le 1100 R$. The same bound on $u$ holds just beyond the top and bottom edges by (2), (3) if $A>P+1$. We show that there is a point $z=(x',y')$ within distance $1000 R$ of the original maximizer such that
$$
              u(z)\ge0.97m,\qquad |y'|\ge4R,\qquad
                  \operatorname{dist}(z,A_n)>R .                 \tag{5}
$$
Here distance is in the local logarithmic coordinates.

If the maximizer has height of absolute value at least $4R$, use that point first. Otherwise average on a disk of radius $1000R$ at the maximizer. The proportion in $|y|<4R$ is at most $16/(1000\pi)$. Since $\Delta u\ge -Vu$ by convex truncation also across the material, the mean is at least $m-O(R^2)m$. This gives a point outside that band with value at least $0.97m$. In either case the point lies between $y=-6s$ and $y=Ds$ by (2), (3).

If there is material within $R$ of this point $z$, the interval assumption supplies a vertical segment $I$ of material of length $R$ inside the disk of radius $2R$ about $z$, by going towards the line. In the disk of radius $8R$ use
$$
          b(\zeta)=\frac1{10R}\int_I\log\frac{6R}{|\zeta-t|}\,dt .
$$
The integral uses length measure. The function is harmonic off $I$, continuous, at most zero on the disk circumference, and everywhere at most $(1+\log12)/10<1$ by centering the segment at the evaluation point for the upper bound. Also $b(z)\ge(\log3)/10>0.10$. Compare $u$ in the fluid with $1.01m(1-b)$ plus a nonnegative quadratic barrier of size $O(R^2)m$ for the bounded right hand side. The comparison holds on material since $u=0$ there. At $z$ it gives $u(z)\le 1.01m(0.90+o(1))$, impossible. This proves (5).

By the interval assumption the open disk of radius $R$ at $z$ stays clear on vertical translation **away** from the line. Indeed each of its vertical slices then moves away from the material on that ray. There are two cases.

For $y'<0$, chain disks up from $y=-8s$ along this vertical to $z$. By uniform doubling and (2),
$$
                      |v_n(z)|/h\le C s^{-P}\exp(C_1s/R).        \tag{6}
$$
One starts on a small disk at the lower end in $y<-6s$. A step of a small fixed fraction of $R$ costs a bounded number of doublings, since the logarithmic coordinates distort the relevant lengths by bounded factors. The number of steps is at most $C(1+s/R)$. For $y'>0$ we instead use the positive solution
$$
                    v_n+4hm\psi(y),\qquad
        \psi''+V\psi=0,\quad \psi(0)=1,\quad\psi'(0)=0 .
$$
It is positive throughout the vertical corridor to $y=3Ds/2$ because $1/2\le\psi\le2$ there and **all** the vertical maxima in that corridor are at most $1.01m$. At $z$ this solution is at most $8hm$, while at the upper end it is at least $\gamma Ds$. Harnack's inequality along disks gives
$$
                         \gamma Ds\le C hm\exp(C_2s/R).           \tag{7}
$$
For example in physical coordinates multiply a positive Helmholtz solution by $e^t$ in one extra coordinate and apply harmonic Harnack on balls. Both constants $C_1,C_2$ are independent of $B$.

Choose $B>4\max(C_1,C_2,1)$ and $A>4(P+2)$. In (6) the logarithm of the right side is at most $O(1)+P\log(1/s)+j/4$, contradicting (5). In (7) the logarithm on the right is at most $O(1)-3k_0/4$, impossible since $k_0\ge\kappa_0/s$. This proves (4) with $C_0=1100B$.

For an auxiliary solution the same proof works if it has (2), (6) for the indicated lower corridors and the other field assumptions. The upper argument uses only the equation, the assumed bound on vertical maxima and (3), without doubling for that solution.

## 2. Two ranges of sizes

For an iteration of (4) the successive $j$ increase by at least $\log(1.01)$. As long as
$$
                              \min(j,H-j)\le L ,
$$
the total distance spent at those steps is at most
$$
                          C s\big(1+\log(2+L)\big).                \tag{8}
$$
Indeed sum $1/j$ on the part $j\le H/2$ and $1/(H-j)$ on the rest. The arguments of each reciprocal are at least one and separated by at least $\log(1.01)$. The sum is bounded by two harmonic sums, even when some increments are much larger.

First suppose $s\log(2+H)\to0$. Then (8) applies to all the steps with $L=H$. Starting with $M(x)\ge s^{-A}$ on a smaller interval would force indefinite growth within a slightly larger interval, contradicting (3) for each fixed $n$. Thus $M\le s^{-A}$. The mean argument in Section 2 of the interval proof, using (2) and (3) outside the strip and $s\log(s^{-A})\to0$ inside, gives the desired uniform local bound on $u$ and convergence to zero at the line.

The remaining subsequences can be taken to have
$$
                   s\log(2+H)\ge\kappa_1>0.                      \tag{9}
$$
Thus even the logarithm $H$ of the loss can be exponentially large in $1/s$. We will need the following condition in each fixed nonempty open interval. There is a choice of components of projected widths $w_n$ whose projections stay in a compact subinterval there, with
$$
                   w_n\to0,\qquad s\log(1/w_n)\to0 .              \tag{10}
$$
We verify the condition or exclude the sequence directly in Section 3. Along (9) use **two** choices of such components in disjoint subintervals where the limiting derivative is positive, bracketing a given smaller interval.

Let $w$ be the smaller of their two widths, and set
$$
                             L=(1/s+1/w)^2 .
$$
Then $s\log(2+L)\to0$, $L=o(H)$ and $1+|\log s|+s/w=o(L)$. First we exclude $j\ge H-L$ on compact subintervals. For such starting values the increasing iteration stays in $H-j\le L$, so the distance in (8) is $o(1)$. This is impossible as before. We obtain
$$
                 (-v_n)_+\le e^{-L}\qquad(-16s\le y\le2Ds)       \tag{11}
$$
locally, in particular over the two chosen components.

Now use the two paths of Section 1 of the interval proof. The parameter arcs on the two sides of each component have lengths $l$ with
$$
                 \log^+(1/l)\le C_D(1+s/w)=o(L).
$$
This is the rectangle comparison (5) there. The estimate did not require (2) of that proof, only absence of other material over the projection interior, automatic here. The negative contribution to the Poisson integral on the upper path, divided by $1-|z|$ in the unit disk, is at most $C\max(1,l^{-2})e^{-L}=o(s)$ by (11). Thus the positive source value of size at least $\gamma Ds$ forces the same positive sign throughout the open upper path by the small Green estimate there. The lower path bound (7) there in its first form is
$$
                 |v_n|/h\le C s^{-P}\max(1,l^{-P'})
                              \le \exp(o(L)).                    \tag{12}
$$
The proof of this first inequality uses doubling and zero trace on the material arc and is independent of any relation between $s$ and $w$. For an auxiliary solution we will inherit the bound on this path.

Joining the paths within each component gives two crossings. Comparing $u$ between them with a positive cosine times a constant as in Section 2 of the interval proof gives
$$
                            M(x)\le\exp(o(L))
$$
between the projections. Indeed the lower boundary data are polynomial by (2), the upper data vanish by (3), and the crossings satisfy this bound by (12). Restrict to a slightly smaller interval strictly between the projections. Starting at $j\ge A\log(1/s)$ there, we can now iterate in the **lower** range $j\le L$ as long as we stay between the projections. The distance bound (8) keeps the iteration there, again a contradiction. This proves $M\le s^{-A}$ locally as in the first case. The same mean argument finishes the comparison.

Using two ranges in this order avoids summing (8) across the entire interval up to $H$ in (9). There is no imposed bound on $H$.

## 3. Obtaining the two widths and finishing the proof

Assume both patterns match along a sequence, or all $N$ patterns in the general statement. The projections of distinct components are disjoint since every material ray contains its point of radius $c$ and the radial section is connected. Each projection is a proper closed interval. A component covering the entire circle would disconnect the exterior, since it contains that circle and there is a clear annulus between the central solid and the layer. A subsequence with a component of width bounded below is impossible by [Section 4 of the proof at many scales](pieces-at-arbitrarily-many-scales.md). That argument requires only one such component free of other projections in its interior, and no width hypothesis on the rest. Thus the largest width tends to zero.

If there is a gap in the angular projections of length $g$ with $s\log^+(1/g)\to0$ along a subsequence, then **every** measured row used above with nonzero limiting fields at the source and after normalization at the receiving end satisfies
$$
                    H\le C\big(1+|\log \tilde g|+s/\tilde g\big),
               \qquad \tilde g=\min(g,s).                         \tag{13}
$$
For this estimate it is enough that the divided fields are bounded on compact sets at the receiving end. Indeed start on a fixed disk there and chain doublings to a fixed disk on the source side where the unscaled limiting field is nonzero. Use the central ray of the angular gap with step radii of order $\tilde g$ through $|y|\le2s$ and steps proportional to depth beyond it on either side. The fit in physical disks follows from the fixed local length distortion. The extra angular connections at fixed depth cost boundedly many doublings. The source supremum is bounded below while the starting supremum is at most $C h$. Taking logarithms proves (13), including if the gap moves with $n$. It implies $s\log(2+H)\to0$. The applications use the whole clear annuli on both sides for these chains. The auxiliary tests use the same measured scales, so (13) is not needed for the tests themselves.

For a measured scale satisfying (9) there can consequently be no such subsequence of gaps. The maximum angular gap then satisfies $g_{\max}\le\exp(-\kappa_2/s)$ eventually for some $\kappa_2>0$, since otherwise the nonnegative numbers $s\log^+(1/g_{\max})$ have a subsequence tending to zero. In particular an empty layer is impossible in this case. There are at most $m_n$ gaps on the circle, so (1) implies their total length tends to zero. In every fixed open interval choose a smaller closed interval of positive length. All but a vanishing length of it is covered by the component projections. At least one therefore has width at least a fixed positive constant divided by $m_n$. Since the maximum width tends to zero, its whole projection stays in a compact subinterval of the original interval. This proves (10) by (1).

We have thus proved the local sign conclusion at every point of strict derivative sign for the measured rows. We give the application, including why the reverse comparison used for opposite waves is legitimate.

* With directions distinct up to sign, use the two small rows of [Section 3 of the interval proof](a-finite-number-of-pieces-in-a-thin-layer.md). Each nontrivial real projection has a nonzero unscaled far exterior limit. After division by the larger gap norm, the two inner limits have finite trigonometric traces $p_1,p_2$, not both zero. At any given point, positivity of a real projection of the exterior derivative pair $G_1,G_2$ implies nonnegativity of the same projection of $p_1,p_2$ by the comparison. Thus $p_1G_2-p_2G_1=0$ identically, contradicting (13) there.
* With opposite directions at orders 1 and 20, a possible dependence of the four exterior limits is first excluded exactly as in [Section 4 of the interval proof](a-finite-number-of-pieces-in-a-thin-layer.md). Here the source is on the inner side. The relevant real combination divided by its diverging gap norm has a nonzero limiting mode on that side, and multiplying back gives the standing wave limit on the exterior side. Uniform doubling is available because that standing wave is nonzero. This verifies the hypothesis for (13) above even before establishing exterior independence. The resulting sign comparison contradicts the spacing of the standing wave zeros. After independence, all further measured rows have doubling after extraction and rescaling. The same two small rows as in that proof give the identity of projected traces. If one radial factor vanishes at $c$, that proof also uses its local reciprocity equation (15), pairing a small row with a real standing part having diverging gap norm. If both factors are nonzero the single direction argument already suffices.

For the last step, whenever the sector tests are needed we have first proved the full local bound $(-v_n/h)_+\le C$ on the measured solution on a larger sign interval. The auxiliary Dirichlet solution $T_n[\phi]$ with finite sine data at the source end satisfies, as in Section 4 there,
$$
                  |T_n[\phi]|\le C_\phi(v_n+C h\cos(C_2y)).
$$
Consequently $T_n[\phi]-qv_n$ satisfies (2), (6) along every clear lower corridor and (12) along the lower path for the same measured scale, with changed constants. These three estimates are needed only where the auxiliary sector is defined, and each interval used for the paths and growth estimates can be chosen compactly inside its angular sides. The source limit is the half-sector test solution minus the corresponding multiple of the measured limit, with zero trace at the line. On the receiving side the divided compact limits exist after extraction by the displayed bound and interior regularity. Thus the growth and sign proofs apply to the auxiliary solutions wherever their source derivative has strict sign, including when the sign choice is reversed. Both (9) and the choice of widths refer to the measured scale, so extraction for the tests adds no geometry hypothesis.

This supplies exactly the tests for [local reciprocity](reciprocal-transfer-on-a-sector.md). The distributional trace on the full moving receiving circle uses the power estimate from doubling up to distance from the moving clear edge, as in the interval proof. The reciprocal trace equation there and the [opposite-wave Fourier obstruction](opposite-wave-fourier-obstruction.md) finish the contradiction. This proves the theorem.

### Allowing a moving graph

For the variant in the statement let $L_0\ge1$ bound the Lipschitz constants of the graphs in logarithmic coordinates. In (5) replace $|y'|\ge4R$ by $|y'-f_n(x')|\ge4(1+L_0)R$. Average on a disk of radius $1000(1+L_0)R$, and use $1100(1+L_0)R$ as the horizontal distance in the proof of (4). The fraction in the excluded band has the same bound by integration on vertical lines. These radii are still $o(s)$. Every point in the disk of radius $R$ about the resulting $z$ is on the same side of the graph and has vertical distance from it at least $3R$. The segment for the logarithmic comparison therefore exists if there is any material in that disk. Otherwise the disk stays clear when translated vertically away from the graph. Use (6) below the graph and (7) above it, regardless of the sign of $y'$. The lower endpoint $-8s$ and upper endpoint $3Ds/2$ are still on the required sides. Thus (4) holds with a modified constant. The projections of distinct components are disjoint by connected radial sections. If a component covered all angles it would contain the whole polar graph and disconnect the exterior. All subsequent width and path arguments apply unchanged.

**Experiment.** With $H=\exp(1/s)$ and $w=\exp(-1/\sqrt{s})$, the single range in (8) gives $s\log H=1$. The two ranges each use $s\log L$, which at $s=10^{-2},10^{-4},10^{-6},10^{-8}$ was respectively $0.20009,0.02000,0.00200,0.00020$. The script works with logarithms to avoid overflow. These are tests of the scale estimates alone.

**What worked.** Translation of a clear disk away from the circle gives a lower-side doubling chain or an upper-side positive Harnack chain. Taking the vertical maximum keeps the whole latter chain positive after adding the small correction in (7). This yields the reciprocal logarithms in (4). When $H$ is too large for one summation, first bounding the negative part in the original scale makes the upper paths positive. The lower paths then give a much smaller range of logarithms for the divided field.

**What failed and what remains.** Summing through all levels in (9) can cost a fixed distance even though the layer shrinks. Two shorter sums avoid this. The proof still requires the interval geometry along each ray, and (1) or another reason for (10) in the very small transmission case. It uses the specified central disk limits. The [checks](check_radial_interval_growth.py) concern estimates in the argument and do not test full pattern equality.

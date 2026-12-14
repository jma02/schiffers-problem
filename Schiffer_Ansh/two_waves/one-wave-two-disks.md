# One prescribed wave for two planar disks

**Theorem.** Let $D$ be the union of two disjoint closed disks in the plane and let $D'$ be any bounded sound-soft solid with $C^2$ boundary and connected exterior. For any $k>0$ and any prescribed $d\in S^1$,
$$
 u_D^\infty(\hat x,d)=u_{D'}^\infty(\hat x,d)
           \quad\text{for every }\hat x\in S^1
      \quad\Longrightarrow\quad D'=D .
$$

Together with the results for [one disk](../scratchpad/soft-disk-angular-fibers.md) and [at least three disks](one-wave-three-or-more-disks.md), this gives the assertion for every nonempty finite union of pairwise disjoint closed planar disks. It includes every pair of prescribed directions, even opposite directions, for such a true obstacle. The competitor is unrestricted within the stated class.

For two disks the reflected regions form a doubly infinite chain. There is no branching and the limiting sets on its two sides are single points. The return estimate (6) of the proof for at least three disks is therefore unavailable. We replace it by smaller cuts in a growing number of tiles next to the original tile. Each cut takes away some of the harmonic measure that could return. The mass reaching the large cuts may tend to zero. A harmonic function on the chain will show that the product of this mass and the logarithm of the large radius still tends to infinity. This is the quantity needed in both applications of the mean inequality.

## 1. Preliminaries

Suppose there is a real analytic zero arc off the two original circles, on a determination reached along a physical path. We use [the doubled exterior](every-finite-disk-array.md), [the estimates with a single incident wave](one-wave-pairing-of-all-ends.md) and [the argument for three or more disks](one-wave-three-or-more-disks.md), abbreviated below as the preceding proof. We recall precisely which parts are required.

Rotate to $d=1$, put $A=ik/2$, and take the parameter disk of the normalized common zero curve of the complexified total field and its physical conjugate. The origin is over an ordinary point of the given real arc. The two projections $x_1,x_2$ lift to the reflected domains and project to the doubled exterior $Y^o$ with two punctures. Its compactification $Y$ has genus one. Write $T,S$ for unfolded exterior coordinates at the punctures and $Z_1=AT,Z_2=AS$, smoothly extended by cutoff to zero off the end charts. The actual coordinates are bounded on the nonoriginal tiles. The depth of a tile is the length of its reduced reflection list.

For the rest of this note $\langle\cdot\rangle$ denotes integration against a measure obtained from the parameter origin by finitely many Dirichlet means in relatively compact domains, possibly leaving some parts fixed at intermediate steps. Thus it preserves harmonic means and increases subharmonic means. All measures have total mass one. No random choice of direction, frequency or geometry is used.

Let $H\ge1$ be an upper bound for $\log^+|Z_i|$ on all intervening domains. Set
$$
       F=1+\langle\log^+|Z_1|+\log^+|Z_2|\rangle .
$$
Use $D_i,\lambda_i$ and the continuous path bound $M$ from Section 1 of the preceding proof. In particular $D_i$ is the logarithm of the reciprocal of $1-|\xi_i|^2$ for the disk-cover coordinate $\xi_i$, $\Delta D_i=\lambda_i^2$ and $M$ bounds two plus the compact path lengths and seam count before terminal rays. We will use
$$
   \langle D_1+D_2\rangle\le C F,\qquad
   \langle M^b\rangle\le C_b(1+H)^{3b}\quad(b\ge1).
 \tag{1}
$$
For the first, the Poisson function with hyperbolic Laplacian one in [Section 3 of the doubled-exterior proof](every-finite-disk-array.md) is bounded above by a constant times one plus the end height. Its lift differs from $D_i$ by a harmonic function. The second is the exponential majorant argument of [Section 3 of the single-wave estimates](one-wave-pairing-of-all-ends.md).

Let $J_i$ be the real harmonic index function on the integer cover from Section 2 of the preceding proof, pulled back by the projection. Crossing circle 1 from the first half to the second increases the index by one. Crossing circle 2 does not change it. The harmonic function differs from the index by $O(1)$. Here the reduced lists alternate, so on a tile of depth $l$ on either side of the original tile
$$
               J_i=\pm l/2+O(1)
 \tag{2}
$$
with a fixed sign on each side. We will use the following bounds:
$$
 \langle J_i^2\rangle\le C F,\qquad
 \mu\{ \text{depth of }x_i\le L,\ \log|Z_i|\ge H/2\}
       \le C(1+L)\sqrt F/H .
 \tag{3}
$$
Indeed the hyperbolic gradient of the harmonic index is bounded, so $\Delta J_i^2\le C\Delta D_i$. For the second bound sum the logarithmic heights smoothly cut off to the ends of the tiles of depth at most $L$. As in the proof of (5) there, their summed Laplacian in absolute value is bounded by $C\mathbf 1_{\{|J_i|\le C+L\}}|\nabla J_i|^2$. The transition annuli are chosen away from zeros of the harmonic differential. Compare with the Laplacian of a convex function of $J_i$ with second derivative at least $C$ on this interval, value and derivative zero at zero and slope bounded by $C'(1+L)$. The height mean is at most $C(1+L)\langle|J_i|\rangle+O(1)$, giving (3).

As in Section 1 of the preceding proof, let $\Phi$ be the difference of primitives of the meromorphic differential on $Y$ with principal parts $d(AT)$ in the corresponding unfolded coordinates and purely imaginary periods. Write $V=Z_1-Z_2$. Then
$$
                |\Re(\Phi-V)|\le C,\qquad |\Phi-V|\le C M.
 \tag{4}
$$
When at least one actual coordinate is bounded, put $r=\max(1,|Z_1|,|Z_2|)$. The ray comparison (5)–(6) of the single-wave estimates gives fixed $C,B$ such that for $0<\delta<1/10$,
$$
 r>C(M/\delta)^B,\quad \max_i|\Re Z_i|\ge\delta r
                      \quad\Longrightarrow\quad |\Re V|\le C.
 \tag{5}
$$
It suffices here that one actual coordinate is in a fixed bounded set, as in (3) of the preceding proof.

## 2. Two cut sizes

Choose $0<\tau<1/4$ with $2\tau B<1$, an integer $j_0$ with $\tau j_0>7$, and $K>4j_0$. Use the scales
$$
 \begin{gathered}
 H_s=H_{s-1}^8\quad(s\ge2),\qquad R_s=e^{H_s},\\
 h_s=(\log H_s)^2,\qquad P_s=e^{h_s},\qquad
 L_s=\lceil h_s^2\rceil .
 \end{gathered}
$$
Take $H_1$ sufficiently large. Note that $P_s$ exceeds any fixed power of $H_s$ eventually, whereas $h_s$ and $L_s$ grow only as powers of its logarithm.

A cut of size $U$ is the boundary
$$
                  |\Im Z_i|+K|\Re Z_i|=U .
 \tag{6}
$$
At step one use the main cuts of size $R_1$ for both projections. At step $s\ge2$ continue only from the retained points of the preceding step, described below, where the first projection has depth greater than $L_s+2$. Stop at the following boundaries.

* For the first projection in tiles of depths $1,\dots,L_s$, use the smaller cuts of size $P_s$.
* In all deeper tiles for that projection and everywhere for the second projection use the main cuts of size $R_s$.
* Cut at the first projection's return to an original rim.
* Use also a large circle in the parameter disk.

At each averaging point use harmonic measure on the component about that point inside these cuts and on the starting side of the return rim. All starting points are inside the new boundaries since the first projection is outside the region of smaller cuts, the main sizes increase, and the parameter circles are strictly increasing. As in Section 3 of the preceding proof we may choose $H_1$ avoiding critical preimages on edges at all levels. Seam preimages have exterior sectors also at critical points by the local power map. The regular relatively compact domains give measurable Dirichlet replacements, and the artificial circles may be chosen to have newly reached mass at most $R_s^{-5}$ by (1), radial divergence of $D_1+D_2$ and domination by the disk Poisson kernel with the previous starting points in a compact subdisk. At ties count the artificial circle first, then the return, then the smaller cuts. Denote the full measure after step $s$ by $\mu_s$. All mass outside the retained part $\nu_s$ stays fixed at subsequent steps.

**Return bound.** From the allowed starting points the mass on the return rim is at most
$$
                         C e^{-c h_s}.
 \tag{7}
$$
To see this, label consecutive seams on the chosen side by $B_0,B_1,\ldots$, where $B_0$ is the original rim, and the tile of depth $i$ is between $B_{i-1}$ and $B_i$. Consider the two consecutive tiles from $B_{i-1}$ to $B_{i+1}$ for $1\le i<L_s$. With both punctures filled these give a compact bordered annulus. After unfolding there are only finitely many such models. Use its Dirichlet Green function $G$ with logarithmic pole at the filled puncture of the first tile. It is zero at the two outer seams of this block and bounded below by $c_1>0$ on $B_i$. On the part left by the small cuts it is at most $h_s+C$ by the logarithmic singularity and (6). Thus
$$
                         1-\frac{G}{h_s+C}
$$
is harmonic and nonnegative there, one at the two ends and at most $1-c_1/(h_s+C)$ on $B_i$.

Pull this barrier back by the first projection. The function giving return mass is bounded by one. If it is bounded by $b$ from $B_{i-1}$ outward, comparison in the two-tile block gives the bound $b(1-c_1/(h_s+C))$ on $B_i$. On any additional cut inside the block the return data are zero. The improved bound extends farther outward by the maximum principle since any path to the original rim must cross $B_i$. This argument applies component by component on the cut parameter domain, or by comparison of harmonic measures at each intermediate seam. Iterating through $L_s-1$ seams proves (7). No estimate of this kind holds here merely from the limiting point of the infinite chain.

**Tip and length bounds.** On either cut size $U=R_s,P_s$, the newly reached part where the triggering coordinate satisfies $|\Re Z_i|<U^{1-\tau}$, or where $M>U^\tau$, has mass at most $C U^{-5}$ for sufficiently large $H_1$. For the first estimate use the nonnegative real part of
$$
                         \left(\frac{2U}{U+U^{-1}\pm i Z_i}\right)^{j_0}
$$
with sign chosen for the tip. Use it only in the ends with the indicated size, smoothly cutting it off to zero in their fixed transition annuli. In those ends the argument of the denominator has absolute value at most $1/K$, and at the tip the real part displayed is at least $c U^{\tau j_0}$. The absolute Laplacian of the test is bounded by $C\lambda_i^2$ in the transition region and zero elsewhere.

For main cuts this comparison is valid on every earlier domain. For the smaller cuts it must be applied **only at the current replacement**, since larger sizes in those tiles were allowed earlier. Use the test supported on the first projection's tiles of depths $1,\ldots,L_s$. It vanishes at all retained starting points. Its integral over the newly reached part is at most $C$ times the increase of the $D_1$ mean, by the mean inequality on each current domain. The increase is at most $C(1+H_s)$ by (1). This proves the asserted bound for both sizes. The length exception follows by (1) with sufficiently high fixed moment, since $H_s^b=P_s^{o(1)}$ for fixed $b$.

Call a newly reached main point regular here if it is outside these exceptions, and at the first step also exclude an empty list on the triggering coordinate. The extra first-step loss is $O(H_1^{-1/2})$ by (3). On a regular main point, at least one actual coordinate is bounded, since the first projection stays behind the original rim from step two onward. Apply (5) with $\delta=R_s^{-\tau}$. As $r$ is comparable to $R_s$, one gets
$$
     |\Re V|\le C,\qquad |\Re Z_i|\ge c R_s^{1-\tau}
                      \quad (i=1,2).
 \tag{8}
$$
Let $\alpha_s$ be the mass of these regular main points before selecting $\nu_s$. Retain as $\nu_s$ just those among them where the first depth exceeds $L_{s+1}+2$. Write $b_s=\|\nu_s\|$. We prove next that this continuation never runs out of mass at a finite step.

## 3. Retained mass and phase moments

The crucial first moment is
$$
                    I_s=\int |J_1|\,d\nu_s .
$$
From (3), (8) and the first-step exceptions, at step one all but $O(H_1^{-1/4})$ of the mass is on regular main points of first depth greater than $H_1^{1/4}$. This suffices for retention since $L_2+2=o(H_1^{1/4})$. By (2) and (3),
$$
            c H_1^{1/4}\le I_1\le C\sqrt{H_1}.
$$
On either side of the original rim, choose a sign of $J_1$ so that by (2) it is positive outside fixed bounded depth on that side. It is harmonic through the whole region used in the next replacement. For retained points this signed value is $|J_1|$. Thus the incoming moment $I_{s-1}$ equals $I_s$ plus the integral of the signed values on the newly stopped part. These values are bounded below by $-C$. At a return, a smaller cut or a regular main point stopped for depth they are bounded above by $C(1+L_{s+1})$. On exceptional main edges and artificial circles the absolute integral is $O(\sqrt{1+H_s}\, R_s^{-5/2})$ by Cauchy–Schwarz and (3). In particular
$$
 \begin{aligned}
     I_s&\le I_1+C+o(1),\\
     I_s&\ge I_{s-1}-C(1+L_{s+1})b_{s-1}
                      -C\sqrt{1+H_s}\,R_s^{-5/2}.
 \end{aligned}
 \tag{9}
$$
The first inequality uses that the permanently stopped masses at different steps sum to at most one. Either side may be used at different starting points.

By (3), the retained portion of first depth at most $H_s^{1/4}$ has mass $O(H_s^{-1/4})$. On the rest $|J_1|\ge c H_s^{1/4}$. Hence
$$
                 b_s\le C(1+\sqrt{H_1})H_s^{-1/4}.
$$
In the lower inequality of (9) use $b_1\le1$ at step two. The total cost from step two is $O(1+(\log H_1)^4)$, and the sum from steps $s\ge3$ tends to zero as $H_1\to\infty$ since $H_2=H_1^8$ and $L_{s+1}=O(1+(\log H_{s-1})^4)$. Thus fixing $H_1$ sufficiently large gives
$$
                                I_s\ge c_0>0
                  \qquad\text{at every step}.
 \tag{10}
$$

We next show
$$
                          \sup_s \int |\Phi|^2\,d\mu_s<\infty .
 \tag{11}
$$
All first-step costs can be absorbed into a constant depending on $H_1$. Regular main points have bounded $\Re\Phi$ by (4) and (8), and the exceptional main points and artificial circles at later steps have summable squared costs by their mass and $|\Re\Phi|\le 2R_s+C$.

On returns, and on the portion $r>2P_s$ of a smaller cut, one has $|V|\ge r/2$ whenever $r$ is sufficiently large. Indeed on a return the first projection is compact and on the smaller cut $|Z_1|\le P_s$. For arbitrarily small fixed $\delta_0>0$, (4)–(5) imply
$$
                |\Re\Phi|\le 4\delta_0|\Phi|+ C_{\delta_0}(1+M^B+M).
 \tag{12}
$$
Use (5) if the size and real-part thresholds hold. If the size threshold fails use its bound on $r$, and if the real-part threshold fails use $|\Re V|\le2\delta_0 r$. On returns, integration of the square of the last term of (12) costs a summable amount by (1), (7) and Cauchy–Schwarz. On the smaller cut where $r>2P_s$ and $M>P_s^\tau$, its cost is summable by (1) with sufficiently high moment. If $M\le P_s^\tau$ and $r>2P_s$, the size threshold for fixed $\delta_0$ holds, and $|\Phi|\ge r/3$ by (4) for large $s$. Hence on this part $|\Re\Phi|\le 6\delta_0|\Phi|+C$.

On the remaining smaller cut $r\le 2P_s$ the exceptional tips and lengths have summable cost by the $P_s^{-5}$ estimate. Else use (5) with $\delta=P_s^{-\tau}/2$ to obtain a bounded real difference. The bounded contributions on permanently stopped pieces count only once. Finally
$$
     \int|\Phi|^2\,d\mu_s
               =2\int(\Re\Phi)^2\,d\mu_s-\Re(\Phi(0)^2)
$$
since $\Phi^2$ is holomorphic. Summing the preceding bounds for the pieces of $\mu_s$, choose $\delta_0$ small enough to absorb the multiple of $\int|\Phi|^2$ on the right. This gives (11).

**Effective height.** Write $F_s$ for $F$ at $\mu_s$. On any part of this measure,
$$
 \log^+ |Z_2|\le \log^+ |Z_1|+\log(1+|V|),
 \qquad \int\log(1+|V|)\,d\mu_s=O(\log(2+H_s))
$$
by (1), (4), (11) and concavity. Thus even when the second endpoint is far beyond the first at a smaller cut, its integrated logarithmic height there is at most $h_s+O(\log(2+H_s))$. The first projection is compact on returns. All earlier stopped pieces have heights bounded by $H_{s-1}$. Using (8) and the exceptional mass bounds we obtain for $s\ge2$
$$
           F_s\le C(1+H_{s-1}+h_s+H_s\alpha_s).
 \tag{13}
$$
By (3), (10) and Cauchy–Schwarz,
$$
              c_0^2\le I_s^2\le C\alpha_s F_s .
$$
Since $H_{s-1}=H_s^{1/8}$, (13) implies
$$
       \alpha_s\ge c/\sqrt{H_s},\qquad F_s=O(H_s\alpha_s),
                \qquad H_s\alpha_s\longrightarrow\infty .
 \tag{14}
$$
In particular the integrated heights on the complement of the regular main part are $o(H_s\alpha_s)$ by the very bounds used in (13). We include **all** regular main points in this last comparison, even those just stopped for depth.

## 4. The two analytic equations

We detail the changes in Sections 4–6 of the preceding proof needed when $\alpha_s$ may shrink. In this section write $H=H_s$, $R=R_s$. On the regular main part omit points with either list empty, $M>H^5$, $|\Phi|>H$, or triggering $|\Re Z_i|<R/H^2$. The omitted mass is $o(\alpha_s)$ for the following reasons.

* For either list use (3), (8) and (14). The bound $C\sqrt{F_s}/H$ divided by $\alpha_s$ is $O((H\alpha_s)^{-1/2})$.
* The length and phase exceptions have mass $O(H^{-2})$ by (1) and (11).
* The tip function of Section 2 gives $O((1+H)H^{-2j_0})$ at this width on a main edge.

Call the remaining part good. On it
$$
     |T|,|S|\asymp R,\qquad |T-S|\le C H^5,\qquad
              |\Re Z_i|\ge R/(2H^2)
 \tag{15}
$$
by (4), (8) and the main edge geometry. Both real parts have the same sign. For the corresponding growing sign $\sigma$, the two terms in the zero identity, with negligible histories included in the errors, are
$$
   (-1)^l e^{\sigma A(T+u_1)}(1+O(H^C/R)),\qquad
   (-1)^{l'} e^{\sigma A(S+u'_1)}(1+O(H^C/R)).
 \tag{16}
$$
Here $u_1,u'_1$ are the target centers in the first steps of the nonempty lists in order of application from the large arguments. For the polynomial dependence on $H$ use [Section 2 of the single-wave estimates](one-wave-pairing-of-all-ends.md) with $\delta$ a small fixed multiple of $H^{-2}$. The leading transfer error is $O(1/(\gamma t))$ at radius $t\asymp R$ with $\gamma\asymp H^{-2}$. The terminal integral adds at most $C R/(\gamma t^2)$ times $\exp(C R/(\gamma t^2))$ in relative error. The history and initial-part bounds lose an exponential of a polynomial in $H$ and a square-root term times a polynomial in $H$, both negligible against the available growth after reserving a fixed fraction of $R/H^2$. These estimates justify (16) without fixing a growth angle in advance.

As in (11) of the preceding proof, (16) puts $e^{A(T-S)}$ within $O(H^C/R)$ of a fixed finite set $\mathcal B$ of nonzero numbers. We use the two mean inequalities in turn.

**An equation involving the exponential.** Take a large integer $L$ and form
$$
                   \mathcal Q=\sum_{j=0}^m Q_j e^{j\Phi}
$$
as in Section 4 of the preceding proof. Each coefficient has inverse character to its exponential factor, so the products are single-valued on $Y^o\times Y^o$. The allowed order of poles at each puncture in each variable is $L$. The characters are unitary and trivial around the punctures. Since $Y$ has genus one, Riemann–Roch gives at least $(m+1)(2L)^2$ independent coefficients before substitution. At a pair of punctures write $a=1/T$, $b=1/S$. In fixed local determinations $e^\Phi=e^{A(T-S)}b_*(a,b)$ with $b_*$ a holomorphic unit. Replace $e^{A(T-S)}$ by an independent variable $u$, clear the poles by $(ab)^L$ and require vanishing through total degrees less than $h=6L$ at each $(0,0,B_*)$, $B_*\in\mathcal B$. The four pairs cost at most $4|\mathcal B|\binom{h+2}{3}$ conditions. Thus $m$ can be chosen to give a nonzero coefficient vector.

On the good part,
$$
                 \log|\mathcal Q|\le(2L-h)H+O(\log H).
$$
On the rest the upper bound is
$$
           L(\log^+|Z_1|+\log^+|Z_2|)+m|\Re\Phi|+O(1).
$$
Its integral there is $o(H\alpha_s)$ by (11), (14), the integrated height estimate after (14) and the $o(\alpha_s)$ omissions. The upper limit of $\int\log|\mathcal Q|\,d\mu_s/(H\alpha_s)$ is at most $2L-h<0$. The mean inequality forces identical vanishing on the parameter disk. A possible zero of finite order at the origin can first be divided out since the averaging boundaries avoid a fixed neighborhood of the origin. Indeed the starting arc is off the original circles, and the smallest later cut sizes are already large.

**A finite set of shifts.** The same local continuation as in Section 5 of the preceding proof applies, with the following error at the initial point:
$$
               S=T+C_*+O(H^C/R).
 \tag{17}
$$
Choose the period from (16), so $e^{-A C_*}\in\mathcal B$. For clarity, in the small fixed tube about $S=T+C_*$ extend $\sigma A T$ rightward in a sector of fixed small aperture starting just behind the point. At forward distance $v$ both growth rates are at least $c(R/H^2+v)$ and both sizes are comparable to $R+v$. The compact path costs increase by bounded amounts as final rays rotate. Thus the preceding estimates hold with the same polynomial in the **initial** $H$ and denominator $R+v$. Rouché gives a simple graph through the point and the other identities continue on it. With the histories now fixed, the graph satisfies $S=T+C_*+O(1/T)$ on the sector at infinity.

Substitute $b=a/(1+a t)$ and $u=e^{-A t}$ into the cleared local polynomial. This gives a nonzero analytic germ at $(a,t)=(0,C_*)$, since otherwise a nonzero meromorphic polynomial would vanish on $e^{A(1/a-1/b)}$ on an open set. Fixing ordinary $b$ and comparing exponential orders at $a=0$ excludes that possibility. After removing any common power of $a$, preparation and normalization give a local parameter in which $a$ is a positive integer power and $t=S-T$ is holomorphic. Both signed zero equations persist on this branch. The third-order comparison (17)–(18) of the preceding proof now applies with the two first squared radii $a_1,a_2$ and source centers $c,c'$. It gives
$$
          a_1=a_2,\qquad P_1-P_2+2a_1(C_*+c-c')=0 .
$$
Here the $P_i$ are the second-order geometric coefficients there, unrelated to our smaller cut size. Their uniform bound follows by summing the geometrically decaying derivatives of successive disk inversions. The comparison uses both growing sectors on the same local branch and needs no convergence radius uniform in the lists. Hence $C_*$ belongs to a fixed finite set $\mathcal C$ by the phase relation, and by (17)
$$
                    b-a+C_*a^2=O(H^C/R^3)
 \tag{18}
$$
at the good points.

**The compact equation.** Put $N=|\mathcal C|\ge1$ and $y=b-a$. In the cleared germs of products of ordinary meromorphic functions on $Y$ with poles of order at most $L$ at each puncture, use the polynomial
$$
                  P=\prod_{C_*\in\mathcal C}(y+C_*a^2).
$$
By (17)–(18), $|y|\le C/R^2$ and $|P|\le C H^C/R^{2N+1}$. Exactly as in Section 6 there, divide the truncated Taylor polynomial successively by the monic $P$ in $y$, and kill coefficients of $a^i y^j P^l$ for $0\le j<N$ and $i+2j+(2N+1)l<h$. Choose $h=\lfloor(2+\eta)L\rfloor$ with $N(2+\eta)^2<2(2N+1)$ and $\eta>0$. The cost over four pairs is at most $2Nh^2/(2N+1)+O_N(h+1)<(2L)^2$ for large $L$. Thus a nonzero meromorphic combination $Q$ exists. On the good part its logarithm is bounded by $(2L-h)H+O(\log H)$, and elsewhere by $L(\log^+|Z_1|+\log^+|Z_2|)+O(1)$. The identical averaging argument forces its pullback to vanish. Clearing poles gives a compact analytic curve containing the projected arc on $Y\times Y$.

This contradicts Theorem 1 of [the single-wave estimates](one-wave-pairing-of-all-ends.md). We have excluded every such arc off the original circles. The last two paragraphs of Section 6 of the preceding proof now give the theorem. A competitor protruding outside $D$ would expose a forbidden arc by Rellich uniqueness. For an included competitor any contact with a circle forces that whole disk by continuation and connectedness of the exterior. A missed circle would leave the whole first reflected tile free, since any interior boundary there would supply another such arc. Bounded field derivatives near the freed center would give bounded traces along a finite reflected ray by the characteristic formula and Gronwall, contradicting the growing first reflection.

## What changed

The mass going to the next step was never assumed to have a fixed positive lower bound. The conserved signed index in (9)–(10) and the effective height estimate (13) give exactly the divergence needed for both mean inequalities. The smaller cuts are charged at their own height even if the opposite projection has much greater size. The [finite checks](check_two_disk_cuts.py) examine the scale inequalities and a solvable discrete version of the return bound. The proof uses the continuous Green barriers and analytic estimates independently of those checks.

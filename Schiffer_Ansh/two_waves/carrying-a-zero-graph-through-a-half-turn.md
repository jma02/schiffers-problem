# Carrying a zero graph through a half-turn by a slower growing solution

The following observation lets us use the two opposite directions of a *fixed* measurement in different sectors of complex space. It only requires a graph on the first sector. In particular no meromorphic extension of that graph through infinity is assumed.

**Proposition.** On the product of the logarithmic covers of $|T|>r_0$, $|S|>r_0$ let $F$ be holomorphic, not identically zero, and satisfy
$$
                           F_{TS}=q(T,S) F.                              \tag{1}
$$
Suppose on every bounded interval of the two lifted angles, for $R/8<|S|,|T|<8R$,
$$
               |q|\le C/R^2,\qquad \log^+|F|\le C R^p,\qquad 0<p<1,       \tag{2}
$$
where $q$ is holomorphic. Constants can depend on the angle intervals. A finite family of holomorphic functions on the same product, including $F$, vanishes on
$$
                T=g(S)=S+C_0+o(1)
$$
in a fixed open sector at infinity. We use fixed lifts with bounded argument difference. Assume that for every sufficiently large $R$ there is a holomorphic $g_R$ on $R/4<|S|<4R$ satisfying
$$
 \begin{split}
                 g_R(S)&=S+C_0+O(1/R),\\
                 |g_R(S)-g(S)|&\le e^{-aR}
 \end{split}                                                            \tag{3}
$$
where the first estimate holds throughout the annulus, the second on a fixed smaller sector for $R<|S|<2R$, and $a>0$ is fixed. In the second line use compatible lifts of the two graphs.

Fix a closed bounded interval of lifted angles containing an interior angle of the smaller sector. For each large $R$ there is $r\in[5R/4,7R/4]$ such that the original graph continues as a common zero graph on a neighborhood of the entire lifted arc $|S|=r$ in this interval. There it satisfies
$$
                         |T-g_R(S)|\le e^{-bR}                            \tag{4}
$$
for some $b>0$ independent of $R$. In particular expansions of these approximants can be tested against the opposite sign after a half-turn. If $g_R$ can always be taken to be one and the same holomorphic function $g_*$ near infinity with the first estimate of (3), then $g=g_*$ on the original sector.

## 1. A lower bound on a disk of relative size

We will use two elementary consequences of the growth assumption. An exponentially small bound $e^{-cR}$ for a holomorphic function on one fixed disk in the scaled variable $s=S/R$ propagates to any fixed compact connected portion of a larger scaled domain if its logarithmic upper bound is $o(R)$ on compact subsets there. The new positive constant can depend on the portion. This follows by a finite chain of three-circle inequalities on overlapping disks, keeping all radii fixed in the scaled variable. The same argument holds in a lifted annulus by using charts in the logarithm.

Next, let $f$ be a fixed nonzero holomorphic function for $|S|>r_0$ on the logarithmic cover with $\log^+|f|\le C |S|^p$ on every bounded interval of angles. Then on **each** fixed open disk in a lifted scaled annulus
$$
                        \sup_s\log|f(Rs)|\ge -o(R).                       \tag{5}
$$
Otherwise on a sequence it is at most $-cR$ for some $c>0$. By propagation take this bound, with a smaller $c$, to $|S|=R$ on $|\arg S-\theta_0|\le L$, with $L$ fixed large enough that $\nu=\pi/(2L)<1-p$. Fix $r_1>r_0$ and an interior point of radius greater than $r_1$ where $f$ is nonzero. Throughout the truncated sector $r_1<|S|<R$ the upper bound for $\log|f|$ is $C R^p$. From this constant subtract $cR$ times the harmonic function
$$
       \frac{|S|^\nu-r_1^{2\nu}|S|^{-\nu}}{R^\nu-r_1^{2\nu}R^{-\nu}}
                         \cos(\nu(\arg S-\theta_0)).
$$
The resulting harmonic majorant tends to minus infinity at the fixed point, impossible. This proves (5). The possibility of using large **finite** angular intervals matters in this argument.

## 2. A transverse derivative on the approximate graph

Continue the lift of $g_R$ using $g_R(S)/S=1+O(1/R)$. Put
$$
             e_R(S)=F(g_R(S),S),\qquad d_R(S)=F_T(g_R(S),S).
$$
On compact subannuli with any fixed bounded range of lifted angles both logarithmic upper bounds are $O(R^p)$ by (2) and Cauchy's estimate. On a scaled disk in the starting sector, (3) and the zero identity give $|e_R|\le e^{-aR/2}$. Propagate as in Section 1. On any specified compact portion of the lifted scaled annulus, allowing a neighborhood of the arc under consideration,
$$
                             |e_R|\le e^{-cR}.                            \tag{6}
$$

On every small fixed open disk in that scaled region we have
$$
                         \sup_s\log|d_R(Rs)|\ge-o(R).                     \tag{7}
$$
Indeed, if on a sequence both $e_R,d_R$ are exponentially small on a disk $B$ of radius $\delta R$ in the $S$ variable, shrink it as needed. On its closure $|g_R'-1|=O(R^{-2})$ by the first line of (3) and Cauchy's estimate. Integrate first in the second coordinate and then in the first, setting $V(x,y)=F(g_R(x),y)$ for $x,y\in B$. We obtain
$$
 V(x,y)=e_R(y)+\int_y^x g_R'(t)
         \left[d_R(t)+\int_t^y q(g_R(t),v)V(t,v)\,dv\right]\,dt .
$$
The paths are straight within $B$. The double integral has supremum norm at most $8C\delta^2\sup |V|$. Choose $\delta$ small enough and use a closed disk, so $\sup|V|$ is exponentially small. The image $g_R(B)$ contains the concentric disk of half radius by (3) and Rouché's theorem. On a still smaller disk $F(S,S)$ and $F_T(S,S)$ are therefore exponentially small, by Cauchy's estimate. The notation on the diagonal uses the same fixed difference of lift indices as $g_R$. These are fixed holomorphic functions satisfying the growth assumption of (5). At least one is nonzero, since the same integral identity with $g_R(t)=t$ gives local uniqueness for zero data on this diagonal. This contradiction proves (7).

## 3. A circle of simple zeros

We give the details of avoiding the zeros of $d_R$. On the compact scaled region $5/4\le |s|\le7/4$ over the chosen angle interval we can select a radius on which
$$
                         \inf\log |d_R(Rs)|\ge-o(R).                      \tag{8}
$$
Cover the region by finitely many small disks with tenfold dilations still in the domain of the estimates. If a covering disk has radius $l$, move its center by less than $l/4$ to a point satisfying the lower bound in (7). Normalize the function by dividing by $e^{C R^p}$ so its modulus is at most one on the disk of radius $8l$ about this center. By Jensen the number of zeros with multiplicity in radius $5l$ is $o(R)$. Factor by the disk Blaschke product of all zeros in radius $4l$ using that disk as the unit disk after rescaling. The quotient has modulus at most one and has no zeros there. By Harnack its log modulus is at least $-o(R)$ on radius $2l$. Each factor costs at most
$$
                       \log^+\frac{8l}{\big||s|-|s_j|\big|}
$$
in negative log modulus, where $s_j$ is its zero in the local plane. This follows from the formula for a disk factor and the reverse triangle inequality. Each displayed function has uniformly bounded integral over the radial interval. Summing the losses over the finite cover gives integral $o(R)$, so some radius works on the complete arc. This proves (8).

On that arc use the circle in the $T$ coordinate about $g_R(S)$ with radius $e^{-cR/2}$. By (6), (8) and the upper bound $e^{O(R^p)}$ for second derivatives, the linear term strictly dominates the sum of the constant and higher terms. Rouché gives a unique simple zero, varying holomorphically along the arc and a neighborhood. At the starting angle this is the original graph by (3), decreasing $c$ if needed. Every other function in the family vanishes on it by the identity theorem. This proves (4), with a smaller $b$ if necessary.

In the last assertion $e_R$ is the restriction of a fixed function, which vanishes identically by (5)–(6). Hence $g_*$ itself supplies the unique nearby root on the selected arc. Agreement with $g$ on a starting neighborhood implies identity. This completes the proof.

**What worked.** Only the one nonzero function $F$ needs the smaller growth bound. The mixed equation prevents an exponentially small value and derivative together on a whole disk. This permits passage through angles where neither of the original two plane waves dominates. [Checks](check_half_turn.py) test the integral identity, the radial loss and the growth restriction.

**Limit.** This does not give a graph through infinity just from a finite asymptotic expansion. Exponentially accurate approximations on part of an annulus, holomorphic and bounded after subtracting $S$ across the whole annulus, are used in (6).

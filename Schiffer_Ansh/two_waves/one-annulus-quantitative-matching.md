# Quantitative matching of two prescribed plane waves with one distant annulus

In the plane fix $k=1$ and distinct incident directions $d_1,d_2$.
Antipodes are allowed. For two sound-soft obstacles write
$F(\hat x,d)$ for the difference of their complex far fields at
observation direction $\hat x$ and incidence $d$.

**Theorem.** For any fixed finite set $E$ of receivers and every
sufficiently large integer $R$, there are two different obstacles
inside $B_{2R}$ for which
$$
\begin{aligned}
 F(\cdot,d_1)&=0,\\
 F(\hat x,d_2)&=0 \qquad(\hat x\in E),\\
 e^{-C\sqrt R\log R}\ \le\ \|F(\cdot,d_2)\|_\infty
     &\le e^{-c\sqrt R\log R}
\end{aligned}                                                    \tag{1}
$$
for some $C>c>0$ independent of $R$. Both have connected exteriors
and analytic boundaries. Each consists of a strictly convex central
component and the same $64R^2$ small disks, all centered between
radii $R$ and $2R-1$. The disks have total perimeter at most
$e^{-cR}$. The central components are strictly nested and converge
to disks of radii $a,b$ with $b-a>2\pi$. The real and imaginary
parts of the two total fields for the smaller configuration stay
uniformly independent in $L^2$ on each fixed closed subannulus
of $a<r<b$ of positive width.

**Growing sets of receivers.** For $0<\gamma<1/4$ one can take
$\lfloor R^\gamma\rfloor$ equally spaced receivers with a suitable
rotation, replacing $\sqrt R$ in both error bounds by
$R^{1/2-2\gamma}$. A more general condition on any prescribed set
of receivers is given below. For other fixed $k>0$ divide the
lengths by $k$ and multiply the errors by $k^{-1/2}$.

The [finite receiver construction](two-prescribed-finite-receivers.md)
allows any tolerance but uses groups placed successively farther
away. Here all disks occupy one annulus of controlled size. The
proof adjusts a growing number of angular orders simultaneously
while accounting for repeated scattering. This produces errors smaller than every inverse power of the
enclosing radius while the area difference stays bounded below. The lower bound in (1) concerns these constructed
pairs only.

## 1. Number of angular orders to be controlled

Let $d_1,\ldots,d_J$ be the distinct directions in
$\{d_1,d_2\}\cup(-E)$, keeping the first two labels. Put
$$
 \sigma=\min\big(\{1\}\cup
 \{|d_i\pm d_j|:1\le i,j\le J,\ d_i\pm d_j\ne0\}\big),
 \qquad
 M=\left\lfloor\frac{c_0\sqrt R}{J^2+J/\sqrt\sigma}\right\rfloor .
 \tag{2}
$$
Here $c_0>0$ is a sufficiently small absolute constant for the
fixed reference geometry. We will obtain
$$
 c_1\tau\le\|F(\cdot,d_2)\|_\infty\le C_1(1+J\sqrt M)\tau,
 \qquad \tau=M^{-M/8},
 \tag{3}
$$
whenever $M\to\infty$, together with both exact equalities in (1).
For the rotating grid of $N=\lfloor R^\gamma\rfloor$ receivers,
remove rotations putting a grid point within angular distance
$c'/N$ of either incidence or its negative. The total removed
length in one period $2\pi/N$ is at most $8c'/N$. The remaining
rotations give $\sigma\ge c''/N$ for all large $R$ since grid
points and their antipodes either coincide or have separation
at least $\pi/N$. Thus $M$ has the asserted power of $R$.
For fixed $E$, $M$ is comparable to $\sqrt R$.
In either case (3) gives the stated exponential bounds.

Write $H_m=H_m^{(1)}$ and
$$
 \phi_m(x)=J_{|m|}(|x|)e^{im\arg x},\qquad
 \psi_m(x)=H_{|m|}(|x|)e^{im\arg x},\qquad
 \kappa=\sqrt{2/\pi}\,e^{-i\pi/4}.
$$
For regular Helmholtz waves let $\Pi_M$ return the **coefficients**
of the $\phi_m$ for $|m|\le M$ and $\mathcal P_M$ return their
sum with those basis functions. Write $P_d(x)=e^{id\cdot x}$.

The key device is to vary the disk radii using controls
$z_j\in\mathbb C^{2M+1}$ with $\|z_j\|_2\le\sqrt M$. For targets
$f_j$ involving only fixed orders and with bounded coefficients,
and fixed outgoing waves $w_j$ of bounded size at the center,
the array $A$ will satisfy
$$
 \Pi_M\big(P_{d_j}+S_A(P_{d_j}+w_j)-f_j\big)
                  =z_j+e_j,\qquad \|e_j\|_2\le \tfrac12\sqrt M.
 \tag{4}
$$
Here $S_A$ is the outgoing solution with boundary data the negative
of its input on the disks. In the application $w_j$ will be the
known common outgoing corrections for the two reference circles,
or zero. Including them in (4) is important because the array's
return from the center could exceed the small tolerance in (1).
All maps will be continuous in the controls and any extra
parameters of the targets. The estimates are uniform over them.

## 2. Propagation between disks

Use $N_0=64R$ angles $\beta_l=2\pi l/N_0$, and centers
$y=r\omega_l$, $\omega_l=(\cos\beta_l,\sin\beta_l)$,
$r=R,\ldots,2R-1$. Their separation is at least $1/16$.
Put $h=1/256$. For families of regular local inputs $u_y$ use
the norm
$$
 \|u\|_{\mathcal H}^2=\sum_y\|u_y\|_{C(\overline B_h(y))}^2.
$$
For disk radius $t_y$ put $\eta_y=\pi/(2\log(1/t_y))$.
The [isolated disk estimate](two-prescribed-array.md) is
$$
 S_y u_y(x)=-i\eta_y u_y(y)H_0(|x-y|)+E_y(x),\qquad
 |E_y(x)|\le C\eta_y^2(1+|x-y|)^{-1/2}
                    \|u_y\|_{C(\overline B_h(y))}
 \tag{5}
$$
for $|x-y|\ge 2h$ and sufficiently small $t_y$. The fixed input
and output radii in that estimate may be replaced by $h,2h$.
Indeed for order zero use $-J_0(t_y)/H_0(t_y)=-i\eta_y+O(\eta_y^2)$.
For order $m\ge1$ the remaining radial multiplier from the input
circle to distance $s\ge2h$ is bounded by
$C(1+s)^{-1/2}(t_y^2/(2h^2))^m$. This follows from the small
argument series at $t_y,h$ and the large-order bound at $2h$,
with $\sqrt s|H_m(s)|$ decreasing for $m\ge1$ by Nicholson's
formula (substitute $v=s\sinh t$ in the integral, then use that
$\cosh(2mt)/\cosh t$ increases). Summing both signs gives (5).
All assertions about continuously varying positive radii follow
also from these convergent disk expansions.

For any coefficients $c_y$,
$$
 \left\|\left(\sum_{y\ne y'}c_yH_0(|\,\cdot-y|)
                  \big|_{\overline B_h(y')}\right)_{y'}\right\|_{\mathcal H}
             \le CR\|c\|_2 .                                      \tag{6}
$$
For a proof, truncate $H_0(|x|)$ to $|x|\le6R$. Its Fourier
transform is bounded by $CR$ uniformly. Indeed up to a constant
the multiplier at modulus $s$ is
$\int_0^{6R}rH_0(r)J_0(sr)\,dr$. For $s\ge1/2$ use the
fixed-order bounds $O(r^{-1/2})$ on both factors for $r\ge2$.
For $s<1/2$ the radial equations express $(1-s^2)$ times the
integral as the boundary difference of
$r(H_0(r)\partial_r J_0(sr)-H_0'(r)J_0(sr))$. This is bounded
by $C(1+\sqrt R)$, including the limit at zero.

Replace the sources by translates of one smooth radial bump
supported on $B_h$ and normalized to integrate to one against
$J_0(|x|)$. Their weighted sum has $L^2$ norm at most $C\|c\|_2$.
Outside each bump its untruncated response is exactly the point
response by the circular mean identity. On the disjoint $B_{2h}(y')$
the truncation has no effect. Plancherel gives the bound $CR\|c\|_2$
in $L^2$ on their union. Removing each self response there costs
at most $C\|c\|_2$. The interior estimate from $L^2(B_{2h})$ to
$C(\overline B_h)$ for homogeneous solutions gives (6).

We will have
$$
 \|\eta\|_\infty\le C JM/R^{3/2},\qquad
 \|\eta\|_2\le C J\sqrt{M/R}.                                     \tag{7}
$$
Let $\mathcal B$ send each family of inputs to the summed disk
responses on all other input balls. By (5), (6) and the row and
column sum bounds $CR^{3/2}$ for $(1+|y-y'|)^{-1/2}$,
$$
 \|\mathcal B\|\le C(R\|\eta\|_\infty+
                     R^{3/2}\|\eta\|_\infty^2)<1/2
$$
by choosing $c_0$ small in (2). The row estimate follows by
packing uniformly separated points in shells of width one.
For any incident field $P_d+w$ with $w=O(R^{-1/2})$ on these
balls, the actual local inputs solve
$u=P_d+w+\mathcal B u$ and satisfy
$$
 \|u\|_{\mathcal H}\le CR,\qquad
 \|u-P_d\|_{\mathcal H}\le C J\sqrt{MR}.                           \tag{8}
$$
Indeed $\|\mathcal B P_d\|\le C(R+R^{3/2}\|\eta\|_\infty)\|\eta\|_2$
and $\|w\|_{\mathcal H}\le C\sqrt R$. Summing the isolated solutions
with these inputs solves the exterior problem by the boundary
conditions and uniqueness. For an input bounded by $CR^{-1/2}$
alone, $\|u\|_{\mathcal H}\le C\sqrt R$.

## 3. Setting the coefficients on one annulus

We give the details of (4). Throughout, sums and integrals in angle
use normalized measure or normalized counting measure unless
specified otherwise. Define trigonometric polynomials
$b_j(\beta)=\sum_{|m|\le M} b_{jm}e^{im\beta}$ by
$$
 -i\kappa(-i)^{|m|} b_{jm}=(\Pi_M(f_j-P_{d_j}))_m+z_{jm}.
$$
Then $\|b_j\|_2\le C\sqrt M$, $\|b_j\|_\infty\le CM$.
Let $K_s$ denote the Fejér kernel with coefficients
$(1-|m|/s)_+$. The kernel $2K_{2M}-K_M$ reproduces all the
$b_j$ by convolution. Consequently the real polynomial
$$
 G=1+2(2K_{2M}+K_M)*\sum_j|b_j|
$$
dominates $1+2\sum_j|b_j|$, has degree at most $2M$ and satisfies
$\|G\|_2\le CJ\sqrt M$, $\|G\|_\infty\le CJM$.
Choose positive disk strengths by
$$
 \eta_y=\frac{\sqrt r}{R N_0}
 \left(G(\beta_l)+2\Re\sum_{i=1}^J b_i(\beta_l)
                          e^{-ir(1+d_i\cdot\omega_l)}\right),
 \qquad y=r\omega_l.                                             \tag{9}
$$
The parenthesis lies between $1$ and $2G$. Exact angular quadrature
for $G^2$ gives (7). In particular $\|\eta\|_\infty\le C/R$,
so the total perimeter is exponentially small in $R$.

We need two elementary estimates on the angular coefficients. First,
for $R/4\le r\le 2R$ and $0\le m\le M$,
$$
 H_m(r)=\frac{\kappa e^{ir}(-i)^m}{\sqrt r}
                 (1+O((m+1)^2/R)).                               \tag{10}
$$
Start with the [fixed-order asymptotics](https://dlmf.nist.gov/10.17)
for $m=0,1$. After removing the displayed factor, the
[three-term recurrence](https://dlmf.nist.gov/10.6) gives
$v_{m+1}=v_{m-1}+2imv_m/r$. The successive maxima grow by
at most $\prod_{s=1}^m(1+2s/r)\le \exp(m(m+1)/r)$, and summing
the increments proves (10). With $c_0$ small it also gives
$\max_{R/4\le r\le R/2}|J_m(r)|\ge c/\sqrt R$ by taking real
parts at a suitable phase.

Second, for $\sigma\le |v|\le 2$, $|q|\le3M$,
$$
 \left|\frac1{N_0}\sum_l e^{irv\cdot\omega_l-iq\beta_l}\right|
                  \le C(\sigma R)^{-1/2},\qquad R\le r<2R.        \tag{11}
$$
In the angular integral the phase divided by $r|v|$ is a shifted
cosine minus a linear function of slope at most $1/2$ in modulus,
by (2) for large $M$. Indeed $M^2\le c_0^2\sigma R$.
Where the cosine has absolute value at least $1/2$ the second
derivative is bounded away from zero. Remove the intervals where
the first derivative is smaller than $(r|v|)^{-1/2}$ on those
arcs and integrate by parts on the rest, splitting into monotone
pieces of the first derivative. On the remaining arcs the first
derivative is bounded away from zero. This proves the integral
estimate. The discrete average differs by exponentially little.
For instance, in the Taylor series of the exponential of the
cosine, terms of degree $p<N_0-|q|$ integrate exactly on this
grid after multiplication by $e^{-iq\beta}$. The remaining sum
is at most $2\sum_{p\ge N_0-|q|}(4R)^p/p!$.

**First contribution.** Insert $P_{d_j}(y)$ for the local value
in the leading term of (5). By the [addition formula](https://dlmf.nist.gov/10.23)
the coefficient at $m$ of the outgoing kernel from $y$ equals
$H_{|m|}(r)e^{-im\beta_l}$. Substitute (9) and (10). The matched
term $b_j$ gives
$$
 -i\kappa(-i)^{|m|}b_{jm}(1+O((M+1)^2/R)).
$$
The error here has vector norm at most $C(M+1)^2\sqrt M/R$.
The other terms have angular phases from $v=d_j$, $d_j-d_i$
for $i\ne j$, and $d_j+d_i$. For $v\ne0$ apply (11) to each
Fourier coefficient of the multiplying polynomials. The sum of
the absolute values of all those coefficients is at most $CJM$
by Cauchy-Schwarz and their degree and norm bounds. The relative
error factor in (10) is independent of angle and bounded, so
the total per output order is at most $CJM/\sqrt{\sigma R}$.

If $d_i=-d_j$ the term from $\overline{b_i}$ has no angular phase
and has radial phase $e^{2ir}$. Its average over the integer
radii is $O(1/R)$ by the geometric sum. Including the error in
(10) costs at most $C(M+1)^2/R$ times the coefficient modulus.
Thus even this exceptional contribution has vector norm at most
$C(M+1)^2\sqrt M/R$.

**Repeated scattering.** For any coefficients $c_y$ the map
$$
 c\longmapsto
   \left(\sum_{r,l} c_{r\omega_l} H_{|m|}(r)e^{-im\beta_l}\right)_{|m|\le M}
$$
has $\ell^2$ operator norm at most $C\sqrt R$. At each radius use
discrete angular orthogonality with factor $\sqrt{N_0}$ and
(10) with factor $C/\sqrt R$, then Cauchy-Schwarz in the $R$
radii. By (7)–(8) the error in the coefficient vector due to
replacing $P_{d_j}(y)$ by the true values is bounded by
$$
 C\sqrt R\|\eta\|_\infty J\sqrt{MR}
      \le C \frac{J^2M}{\sqrt R}\sqrt M .
$$
The remaining errors $E_y$ in (5) sum to a regular field on
$B_{R/2}$ bounded by
$C R^{-1/2}\|\eta\|_\infty\|\eta\|_2\|u\|_{\mathcal H}$.
Taking an angular coefficient on a circle where $|J_{|m|}|$
is at least $c/\sqrt R$ as above bounds the coefficient in
the regular basis by $C J^2 M^{3/2}/R$. In total
$$
 \|e_j\|_2\le C\sqrt M
 \left(\frac{(M+1)^2}{R}+\frac{JM}{\sqrt{\sigma R}}+
       \frac{J^2 M}{\sqrt R}+\frac{J^2 M^{3/2}}R\right).
$$
Choosing $c_0$ small proves (4), uniformly even when $J$ grows.

**Remainder and feedback.** Let $X$ be the space of regular
waves on a sufficiently large fixed $\overline B_L$ with the
supremum norm. Use the outgoing space $Y$ of Cauchy pairs on
a fixed circle of radius $r_0$, $b<r_0<L$, with the sum of
the two supremum norms as in the
[observation formula](two-prescribed-finite-receivers.md).
Put $V_d=P_d+S_A P_d$ and $T w=S_A w$ on $\overline B_L$.
Exterior Green representation bounds $w$ on all disk neighborhoods
by $C R^{-1/2}\|w\|_Y$. Thus (5), (7), (8) imply
$$
 \sup_d\|V_d\|_{C(\overline B_{R/2})}\le C(1+J\sqrt M),
 \qquad \|T\|_{Y\to X}\le CJ\sqrt{M/R}=o(1).                      \tag{12}
$$
Indeed the scattered part on $B_{R/2}$ is bounded by
$C R^{-1/2}\|\eta\|_2\|u\|_{\mathcal H}$. The small bound in
(12) holds on that larger disk as well and for any input bounded
by $CR^{-1/2}$ on the array balls.

For $g=V_{d_j}+Tw_j$ we claim
$$
            \|(I-\mathcal P_M)g\|_X\le \xi,\qquad
            \xi=M^{-M/2}=o(\tau^2).                              \tag{13}
$$
To see uniformity even when $J$ is large compared with $M$,
put $U=JM\le c_0\sqrt{\sigma R}$. Equations (10) and (11)
apply with order bounds $U,3U$ by the same proofs. In the range
$M<|m|\le U$ the angular averages for the matched and opposite
terms in (9) vanish exactly by degree. The other phase estimates
still give $CJM/\sqrt{\sigma R}$ per coefficient. The repeated
scattering bound $C J^2 M\sqrt M/\sqrt R$ for the vector still
holds by orthogonality, and the bound for each coefficient of
the $E_y$ sum is unchanged. Thus every regular coefficient in
this range is $O(1+\sqrt M)$, including the incident plane term.
Summing on $B_L$ gives at most $C(1+\sqrt M)(C_L/M)^M$
by the Bessel series.

For $m>U$ use $J_m(\sqrt U)\ge(3/4)(\sqrt U/2)^m/m!$
by the alternating series, while $|J_m(s)|\le C_L(L/2)^m/m!$
for $0\le s\le L$. Taking Fourier coefficients on the circle
of radius $\sqrt U$ and summing both signs on $B_L$ bounds
the remainder by $C(1+J\sqrt M)(L/\sqrt U)^{U+1}$ by (12).
Since $U\ge2M$ this proves (13).

## 4. From the controlled orders to the two measured patterns

We recall the needed results from
[Sections 1–3 of the finite receiver proof](two-prescribed-finite-receivers.md).
For two fixed disks $B_a,B_b$, there are regular circular inputs
$p^{(1)},p^{(20)}$ proportional to $\phi_1,\phi_{20}$ and common
outgoing corrections $w^{(1)},w^{(20)}$ for the respective inputs.
For any integer $l>b+20$,
$$
 \Delta=S_{B_a}-S_{B_b},\qquad
 \Delta\phi_{\pm l}=\delta_l\psi_{\pm l},\qquad \delta_l\ne0 .
$$
Fix one such $l$. For each $p$ in a neighborhood of $p^{(1)}$
in $X$ there are analytic walls enclosing $K(p)\Subset W(p)$
and a common outgoing correction $w(p)$ for that input. The
graphs in $C^2$ and $w(p)$ in $Y$ depend locally Lipschitz
continuously on $p$ and take the reference values at $p^{(1)}$.
The central solution maps $S_D:X\to Y$ are locally Lipschitz
in the graphs there. For the latter estimate, in the combined
layer argument of the cited proof the logarithmic coefficient
and the bounded remainder obey difference bounds by the $C^2$
graph difference. In the double layer use the quadratic Taylor
remainder of the curve dotted with its normal, divided by the
squared chord length. After removing the squared parameter
distance each factor is locally Lipschitz and the denominator
is bounded below. The inverse identity for the trace operators
and evaluation on the separated observation circle preserve
the estimate.

Choose further complex controls $s_i$, $2\le i\le J$, each in
the closed unit disk. In (4) take
$$
\begin{array}{lll}
 f_1=p^{(1)},& w_1=w^{(1)},\\
 f_2=p^{(20)}+\tau(\phi_l+s_2\phi_{-l}),&w_2=w^{(20)},\\
 f_i=s_i\phi_{-l},&w_i=0 & (3\le i\le J).
\end{array}                                                       \tag{14}
$$
For every choice of all controls use the auxiliary regular inputs
$$
 \widetilde V_i=V_{d_i}-
       \mathcal P_M(V_{d_i}+Tw_i-f_i)
      = f_i-Tw_i+O_X(\xi)                                         \tag{15}
$$
by (13). This subtraction lets us use the local wall equations
on the **whole** control set. At a zero of all equations (4)
with $z_j+e_j=0$ the subtraction disappears.

Solve $p=\widetilde V_1+Tw(p)$ by contraction on a fixed small
ball using (12). Equation (15) gives
$\|p-p^{(1)}\|_X=O(\xi)$. Set $K=K(p)$, $W=W(p)$ and
$$
 Q=(I-S_KT)^{-1}S_K-(I-S_WT)^{-1}S_W .
$$
Use $Q_0$ for the same expression with $B_a,B_b$ in place
of $K,W$, keeping the **same** $T$. The Lipschitz estimates
and (12) give
$$
 \|Q-Q_0\|=O(\xi),\qquad \|Q_0-\Delta\|=o(1),\qquad
 Q_0(p^{(20)}-Tw_2)=0 .                                           \tag{16}
$$
For the last identity the outgoing solution of either feedback
equation is exactly $w_2$.

For the bilinear bracket
$$
 [f,v]=\int_{\partial B_{r_0}}(f\,\partial_r v-v\,\partial_r f)\,ds,
 \qquad [\phi_m,\psi_n]=4i\,\mathbf 1_{m+n=0},
$$
both $[f,Qg]$ and $[f,Q_0g]$ are symmetric in the two regular
inputs. Indeed $[f,S_Dg]=[g,S_Df]$ by Green's identity for
the two total fields between $D$ and the circle. The bracket
of two regular fields vanishes, as does that of two outgoing
fields. Similarly $[Tv,w]=[Tw,v]$ by applying Green's identity
to $v+S_Av,w+S_Aw$ outside the circle and the array, using
outgoing behavior at infinity. For
$v_f=(I-S_DT)^{-1}S_D f$ insert $f+Tv_f,g+Tv_g$ into the
central identity and cancel the terms involving $T$.

Set $g_2=\phi_l+s_2\phi_{-l}$. By (15)–(16)
$$
 Q\widetilde V_2=\tau\Delta g_2+o_Y(\tau).
 \tag{17}
$$
Symmetry and the exact kernel identity for $Q_0$ eliminate
both cross terms in the quadratic expression at $i=2$, yielding
$$
\begin{aligned}
 [\widetilde V_2,Q\widetilde V_2]
   &=\tau^2[g_2,Q_0g_2]+O(\xi)
     =8i\delta_l\tau^2(s_2+o(1)),\\
 [\widetilde V_i,Q\widetilde V_2]
   &=4i\delta_l\tau(s_i+o(1)),\qquad 3\le i\le J.
\end{aligned}                                                       \tag{18}
$$
All errors tend to zero after the displayed normalizations,
uniformly in the controls and in each index.

Now apply Brouwer to the product of the $z_j$ balls and the
$s_i$ disks, viewed as a compact convex set in a finite real
vector space for each $R$. The map in the $z_j$ coordinates
is $-e_j$ from (4). In the $s_i$ coordinates take the negatives
of the errors in parentheses in (18), defined by the exact
normalized left sides minus $s_i$. The estimates make this a
continuous self-map. At a fixed point $\widetilde V_i=V_{d_i}$
for every $i$ and all the brackets in (18) vanish.

At this point $p=V_{d_1}+Tw(p)$, so the first full far fields
agree exactly. For the second use the physical formula
$$
 F(-e,d_2)=\frac{\kappa}{4i}[V_e,Q V_{d_2}],\qquad e\in S^1 .
 \tag{19}
$$
It follows by applying Green's identity outside the central
circle, as in the [observation proof](two-prescribed-finite-receivers.md).
Equation (18) gives the required zeros, including the case
$e=d_2$. For $e=d_1$ the bracket is zero by symmetry since
$Q V_{d_1}=0$. Equations (12), (17), (19) give the upper
bound of (3).

For the lower bound integrate (19) against a smooth density
in $e$ generating the regular wave $\phi_{-l}$, of modulus
one with normalized angular measure. By linearity the first
entry becomes $\phi_{-l}+S_A\phi_{-l}=\phi_{-l}+o_X(1)$ by
(12), since this fixed order is $O(R^{-1/2})$ on the array.
The integral therefore equals
$\kappa\delta_l\tau+o(\tau)$ by (17), independently of the
value of $s_2$. Its modulus bounds the supremum from below.
This proves (3). In particular **the second full pattern
does differ**.

Finally the actual incident field at the smaller center for
the second wave is $V_{d_2}+T(I-S_KT)^{-1}S_K V_{d_2}$,
which tends to $p^{(20)}$ by (12) and (15). The first tends
to $p^{(1)}$. The four real and imaginary components converge
on the indicated closed subannuli to nonzero real radial factors
times the four orthogonal angular functions of orders $1,20$.
This proves uniform independence. Strict convexity and nesting
follow from $C^2$ convergence and connected exteriors from the
separation of the finitely many convex components.

## 5. Outcome

The estimate (6) uses oscillation in propagation between disks.
Summing absolute values there would lose a factor of order
$\sqrt R$. The coefficient controls then handle multiple scattering
before the high angular orders are discarded. Correcting the
return $Tw_2$ in (14)–(16) is what keeps terms of polynomial
size from dominating the small measured error.

A [numerical check](check_annulus_phases.py) isolates the first
response in (9) at orders $-2,\ldots,2$. For opposite incidences,
as $R$ increases from $32$ to $256$, the error in the matched
term drops from $0.092$ to $0.0114$ and the extra opposite term
from $0.0448$ to $0.0104$. Other terms drop more slowly, from
$2.35$ to $0.81$. These are checks on the phases and orders of
magnitude using the large-radius expansion. They do not simulate
the fixed point or certify a small full-pattern error at those
particular radii.

The construction still changes the obstacles with $R$. The
normalization in (18) uses a positive $\tau$ and degenerates
if one sets $\tau=0$. Letting the receiver set grow does not
give identity of two complete patterns for a fixed pair.

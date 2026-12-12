# Two conformal levels with a branch at the center

In this note $F$ is a conformal map, not a far-field difference.
Suppose $F$ is holomorphic, regular and one-to-one on a neighborhood
of the closed unit exterior, with a simple pole at infinity. Write
$$
 F(t)=A t+A_0+O(1/t)\quad(t\to\infty),\qquad A\ne0.
$$
Fix $L>0$. Let $K,W$ be the solids enclosed by the images of
$|t|=1,e^L$, respectively. Here we compare the two solids themselves,
without auxiliary components. The two walls are nested since $F$ is
univalent on the exterior.

**Theorem.** Suppose that $F$ can be continued from the rim along
a path in $0<|t|<1$ to a germ at zero meromorphic in $t^{1/d}$
for an integer $d\ge1$. Use just that determination, allowing
other singularities away from the continuation. Suppose that

* the germ is bounded, or
* its leading power is $t^{-m}$ with $m>0$, $m\ne1$, or
* it has an ordinary simple pole with a holomorphic remainder.

Then the full complex sound-soft far fields of $K,W$ differ
at **every** positive frequency and **each** prescribed plane
wave. In particular any two distinct waves distinguish them.
Only one path to one such determination is needed.

For example $F(t)=t+\epsilon(1-c/t)^{j/d}$ for $0<c<1$,
positive integers $j,d$ and $j/d\ne1$ qualifies for sufficiently
small nonzero $\epsilon$. Use the branch equal to one at infinity
for the second factor, and continue around $c$ to approach zero.
The function $(1-cz)^{j/d}$ has bounded derivative on a slightly
enlarged unit disk. The divided difference of the perturbation
in the exterior is thus uniformly small by
$|1/t-1/u|=|t-u|/|tu|$. The theorem also allows arbitrarily
many other singularities. The case of a leading $t^{-1}$ with
fractional lower powers is **not** included by the third bullet.

The main issue is $m>1$. The
[finite Fourier proof](../scratchpad2/finite-level-commutator.md)
uses a single-valued periodic solution and a highest harmonic
in its equation on the physical annulus. Here the map can change
sheets and the continued solution need not be periodic even
after the map returns. We instead use a finite interval of
unwrapped arguments far along one continuation. We prove small
endpoint errors on that interval and a sharp bound for the
normal derivative at the larger wall.

## 1. The two zeros on the same continuation

Assume that the patterns agree. Set $p=k^2/4$ and write
$X=x_1+i x_2$, $Y=x_1-i x_2$ as independent complex coordinates.
The incident wave is $\exp(\eta X+\sigma Y)$, with
$\eta\sigma=-p$, $|\eta|=|\sigma|=k/2$. The total field $U$
of $K$ vanishes on both walls by Rellich's theorem and satisfies
$U_{XY}=-pU$.

Use $z$ on the logarithmic cover and put
$$
 P(z)=F(e^z),\qquad Q(z)=F^\#(e^{-z}),\qquad
 F^\#(t)=\overline{F(\bar t)}.
$$
Take the conjugate of the assumed path for the argument of
$F^\#$. Keep the first coordinate on the cover of the exterior
of $K$, using $X=P(u)$, $\Re u>0$. On the selected continuation
write $H(X,z)=U(X,Q(z))$. We have
$$
 H(P(z),z)=H(P(z+2L),z)=0,\qquad
 H_{Xz}=-pQ'(z)H .                                                \tag{1}
$$
The lifts in (1) are $u=z,z+2L$. These identities hold for
$\Re z$ sufficiently large and all finite unwrapped arguments.

Here and below, the continuation uses
[Section 1 of the finite-singularity proof](two-levels-at-finite-singularities.md).
To recall the argument, the Green formula first defines the
complexified field on both covered exteriors. The analytic
Dirichlet rim supplies the local germ across the inner circle.
Integration of the mixed equation on rectangles carries this
germ across the second rim variable for the other coordinate
in any compact exterior patch. Both zeros then persist by
analytic continuation. Indeed after the rim one can continue
$D=H_X$ by the linear equation
$$
 D_z(X,z)=-pQ'(z)\int_{P(z)}^X D(S,z)\,dS,\qquad
 H(X,z)=\int_{P(z)}^X D(S,z)\,dS .                                \tag{2}
$$
Primitives are on the cover. On any compact path use a compact
rectangle in $u$ with interior containing the two lifts and
the required observation points. The operator on the right
is bounded in the supremum norm there. Iteration in $z$ gives
continuation without division by $Q'$ and preserves the second
identity of zero by holomorphy. Thus either lower endpoint
may be used in (2). The final half-plane in $z$ is simply
connected and $Q$ is holomorphic there by the assumed expansion.

At any fixed reached $z_0$, on each bounded range of lifted
arguments of large $X$,
$$
H(X,z_0)=\exp(\eta X+\sigma Q(z_0))+O(\exp(C\sqrt{|X|})).
\tag{3}
$$
The differentiated version holds too. Initially this follows
by the Hankel series in Green's formula at fixed exterior
$Y$. Subtract the plane and integrate the mixed equation
on a rectangle with one compact edge in $z$ and the other of
length $O(1+|X|)$ in $X$. The data on the compact edge are
bounded. Ordered integration on the two edges costs at most
$\sum_{j\ge0}(C(1+|X|))^j/(j!)^2$, proving (3).

## 2. Slower growth and an ordinary simple pole

First take a bounded germ or $0<m<1$. Choose $\theta$ so
$\eta A e^{i\theta}=a>0$. Put $x(t)=P(\log t+i\theta)$,
$y(t)=Q(\log t+i\theta)$ for large positive $t$. The variation
of $y$ from a fixed large $t_0$ up to $t$ is $o(t)$ by the
convergent series, and $|x'|$ stays bounded. Write
$E(X,Y)=\exp(\eta X+\sigma Y)$ and
$D_0(X,t)=D(X,\log t+i\theta)-E_X(X,y(t))$. By (2)
$$
 \partial_t D_0(X,t)=-p y'(t)\int_{x(t)}^X D_0(S,t)\,dS
                              +p y'(t)E(x(t),y(t)).
$$
For $t\le u\le e^{2L}t$, this gives
$|D_0(x(u),t)|\le\exp(a t+o(t))$. Indeed iterate on the
triangle $t_0\le t'\le u'\le e^{2L}t$ with primitives along
the $x$ curve. The two sets of integrations are ordered and
have total lengths bounded by $O(t)$ and $o(t)$, respectively.
The series costs $\exp(o(t))$. The initial error is
$\exp(O(\sqrt t))$ by (3), and the integrated source is bounded
by $\exp(a t+o(t))$. Integrating from the first zero to the
second would now give
$$
 |E(x(e^{2L}t),y(t))|\le \exp(a t+o(t)).
$$
Its logarithm is $a e^{2L}t+o(t)$, a contradiction.

Next suppose $Q(z)=B_0 e^z+b_0+O(e^{-z})$, $B_0\ne0$,
with an ordinary convergent Laurent series in $e^{-z}$.
Invert near infinity in $Y=Q(z)$. The two zeros are
$$
 X=c_iY+\delta_i(1/Y),\qquad c_1=A/B_0,\quad c_2=e^{2L}c_1,
$$
where the $\delta_i$ are holomorphic at zero. On bounded
intervals of lifted arguments the vertical traces at fixed
$X$ have growth at most $\exp(C|Y|)$. To check this using (2),
take a terminal radial path in $e^z$ on a fixed ray, starting
at a sufficiently large radius. On that path $P(z)$ traverses
a curve of length $O(|Y|)$ and $Q$ has variation $O(|Y|)$.
At $X=P(z)$ use first the forward triangle of the preceding
argument, now for $D$ itself. Its initial size is $\exp(O(|Y|))$
and its ordered series costs $\exp(O(|Y|))$. For the opposite
triangle write $h(u,t)=H(x(u),\log t+i\theta)$ for $u\le t$.
Then $h(u,u)=0$ and
$$
 h_t(u,t)=-x'(t)D(x(t),\log t+i\theta)
           -p y'(t)\int_t^u h(v,t)x'(v)\,dv .
$$
On iterating from the diagonal the times decrease and the
spatial parameters increase. This gives the same exponential
bound at the fixed starting point. A bounded change of $X$
costs only $\exp(O(\sqrt{|Y|}))$ by the rectangle estimate,
so the assertion follows uniformly on each fixed sector.

Apply the [equal-order Laplace test](../scratchpad2/equal-track-laplace-test.md)
to each zero, with the same sufficiently large real starting
$Y_0$ and $X_i=c_iY_0+\delta_i(0)$. Its hypotheses follow
from (1), (3), and the preceding vertical bound. For
$$
 H_i(\zeta)=\int_0^\infty e^{-\zeta t}
           H(X_i,z(Y_0+t))\,dt
$$
the test gives continuation along every path avoiding $0,c_i\eta$
and a nonzero simple pole term with at most a logarithmic
remainder at $c_i\eta$. On a compact lifted path from $X_1$
to $X_2$ the mixed equation and integration by parts give
$$
 H_2(\zeta)=e^{-p(X_2-X_1)/\zeta} H_1(\zeta)
   +\frac1\zeta\int_{X_1}^{X_2}e^{-p(X_2-X)/\zeta}
                       H_X(X,z(Y_0))\,dX .
$$
The integral is holomorphic away from zero and the multiplier
never vanishes. Continue on a path to $c_1\eta$ avoiding
$0,c_2\eta$ and with a final straight segment. The second
transform is regular there and the first has the pole term,
which is impossible.

## 3. A faster pole and growth on a strip

It remains to treat a convergent expansion
$$
 Q(z)=B_0 e^{mz}(1+O(e^{-z/d})),\qquad m>1,\quad md\in\mathbb Z,
 \qquad B_0\ne0 .
$$
Use $s\in[0,L]$, $w=r+i\theta$ and put
$$
 V(w,s)=H(P(w+s),w-s),\quad q=m+1,\quad b=m-1,\quad
 \mu=q/2,\quad C=k^2 m|A B_0|.
$$
Then (1) gives
$$
 V(w,0)=V(w,L)=0,\qquad
 V_{ww}-V_{ss}+k^2P'(w+s)Q'(w-s)V=0.                              \tag{4}
$$
The leading term of the coefficient is $k^2m A B_0 e^{qw-bs}$.
Take angular endpoints $\theta_*,\theta_*+2\pi d$
for which the leading coefficient is positive real. We can
also translate this interval by integer multiples of $2\pi d$.
No periodicity of the solution will be used.

**Upper bounds.** Uniformly on fixed compact sets of complex
shifts in $w,s$ for $r$ large, $V$ has a bound $\exp(C' e^{\mu r})$.
To prove it, write $x_j(t)=P(\log t+i\theta+2jL)$ for $j=0,1$
and $y(t)=Q(\log t+i\theta)$. Equation (2) along the radius is
$$
 \partial_t D(x_j(u),\log t+i\theta)
 =-p y'(t)\int_t^u D(x_j(v),\log t+i\theta)x_j'(v)\,dv .
 \tag{5}
$$
For $u\ge t$ with $u=O(t)$, (3) and the ordered integral series
give the claimed bound, since the lengths cost $O(t)$ and
$O(t^m)$. Use $j=0$ and integrate in $X$ to obtain the bound
for $V$ on the strip. For other compact shifts continue from
a point there using (2) at the same $z$ and the mixed equation
on rectangles, or use the following direct estimate.
At fixed large $t$ use the vertical edge $X=x_0(t)$ for
all times from $t_0$ to $t$, bounded by the same forward
triangle. The other edge at $t_0$ goes from $x_0(t)$ to
any desired $X$ of comparable modulus on bounded lifted
angles and costs $\exp(O(t))$ by (3). Its length is $O(t)$.
The rectangle estimate gives the claim, also for independent
bounded changes of both logarithms. Cauchy estimates apply
to all fixed derivative orders.

At the larger wall the sharper estimate is
$$
 \log^+ |V_s(r+i\theta,L)|
    \le \left(\frac{\sqrt C}{\mu}e^{-bL/2}+o(1)\right)e^{\mu r}.
 \tag{6}
$$
Indeed in (5) take $j=1$. Let $a(t)=|x_1'(t)|$,
$b_1(t)=p|y'(t)|$ and $\beta(t)=\sqrt{b_1(t)/a(t)}$.
This last function increases to infinity for large $t$, by
termwise differentiation of the convergent expansions and
$m>1$. The positive function
$$
 M(u,t)=C_2\exp\left(\int_{t_0}^t2\sqrt{a(v)b_1(v)}\,dv+
                         \beta(t)\int_t^u a(v)\,dv\right)
$$
majorizes the initial trace at $t=t_0$ by (3) if $t_0$ is
large enough, since $\beta(t_0)$ can exceed $|\eta|+1$.
For $u\ge t$ it satisfies
$$
 \partial_t M\ge \sqrt{a(t)b_1(t)}M
             \ge b_1(t)\int_t^u a(v) M(v,t)\,dv .
$$
Positive iteration in (5) bounds $|D|$ by $M$. At $s=L$
we have $V_s=2P'(w+L)D$ since $V_w=0$ there. Substitute
$t=e^{r-L}$ and
$2\sqrt{a(t)b_1(t)}\sim \sqrt C e^L t^{(m-1)/2}$ to get (6).

**Small values at the ends in angle.** At either chosen endpoint
of the angular interval, (4) on the real $r$ line is a wave
equation with positive leading potential $H_0=C e^{qr-bs}$
and error $O(e^{-r/d}H_0)$. Differentiate
$$
 \mathcal E(r)=\int_0^L
       (|V_r|^2+|V_s|^2+H_0|V|^2)\,ds .
$$
The boundary terms vanish and the mixed error is bounded by
$C'(1+e^{(\mu-1/d)r})\mathcal E$. Hence $\log(1+\mathcal E)=o(e^{\mu r})$. The same conclusion for the energy of $V_r$
follows by differentiating (4) in $r$. The forcing term has
$L^2$ norm at most $C'e^{\mu r}\mathcal E^{1/2}$, so the
estimate for the square root of the new energy follows by
integration. From (4) we also control $V_{ss}$ in $L^2$.
One-dimensional Sobolev bounds now give
$$
 \sup_{0\le s\le L}(|V|+|V_w|+|V_s|)
                       \le \exp(o(e^{\mu r}))                       \tag{7}
$$
on both ends. This estimate will replace periodic boundary
conditions in angle.

**Positive growth somewhere.** At least one of the translated
angular intervals has
$$
 \limsup_{r\to\infty} e^{-\mu r}\log^+\sup_{\theta,s}|V(r+i\theta,s)|>0 .
 \tag{8}
$$
Otherwise take both intervals adjoining $\theta_*$. In a fixed
narrow neighborhood $|\theta-\theta_*|\le h$ the real part
of the potential in (4) is at least $c e^{2\mu r}$ for some
$c>0$. At fixed $r$ the equation is elliptic in $\theta,s$
since $\partial_w^2=-\partial_\theta^2$. Thus
$$
 (\partial_\theta^2+\partial_s^2)|V|^2
                          \ge 2c e^{2\mu r}|V|^2 .
$$
The boundary values at $s=0,L$ vanish. Compare by the maximum
principle with
$$
 \exp(o(e^{\mu r}))\,
 \frac{\cosh(\sqrt{2c}e^{\mu r}(\theta-\theta_*))}
      {\cosh(\sqrt{2c}e^{\mu r}h)}
$$
using the assumed bounds at the two sides. On the middle half
we get $|V|\le\exp(-c' e^{\mu r})$. Cauchy's estimate on a small
fixed $w$ disk then gives exponential smallness for $V_w$ and
$V_{ww}$ at $\theta_*$. Use (4) and integrate $-V_{ss}\bar V$
in $s$ to obtain the corresponding $L^2$ bound for $V_s$. Hence $\mathcal E(r)$ decays like
$\exp(-c''e^{\mu r})$. But the estimate for $|\mathcal E'|$
above also applies backwards, forcing $\mathcal E$ to be
identically zero. This would make $V$ zero for all $s$ on
that ray, hence by analyticity on an open set in both variables,
contradicting (3). This proves (8). Fix such an interval.

## 4. Fourier coefficients on a finite interval of arguments

Use either of the real analytic weights $f$ specified in Section 6.
Write
$$
 W_f(w,s)=V(w-f(s),s),\quad \alpha=f',\qquad
 T=\limsup_{r\to\infty} e^{-\mu r}
                    \log^+\sup_{\theta,s}|W_f(r+i\theta,s)|.
$$
Then $0<T<\infty$ by (8) and boundedness of $f$.
Use a sequence of radii attaining this limsup and set
$M=\mu T e^{\mu r}$ there. Constants in what follows may
depend on $f$, but $M$ tends to infinity.

Let $a_n(s)$ be the Fourier coefficients of $W_f(r+i\theta,s)$
on the chosen interval of length $2\pi d$, with $n\in d^{-1}\mathbb Z$
and convention $e^{in(\theta-\theta_*)}$. For
$|n-M|\le 3\varepsilon M$ with a small fixed $\varepsilon>0$,
$$
 |a_n(s)|\le\exp(M/\mu-\chi(n)+o(M)),\qquad
 \chi(n)=\frac{n\log(n/M)-n+M}{\mu}.                               \tag{9}
$$
Indeed shift the contour in $r$ by $u=\mu^{-1}\log(n/M)$.
The new bound is $\exp((M/\mu)e^{\mu u}-nu+o(M))$,
using the definition of $T$ uniformly for bounded $u$. The
two horizontal segments cost at most
$C\exp(|nu|+o(M))$ by (7), smaller than the bound in (9) if
$\varepsilon$ is small. No identification of the ends was made.

For any fixed small $\rho>0$ the sum of squares of the coefficients
with $|n-M|>\rho M$ is at most $\exp(2M/\mu-c_\rho M)$, uniformly
in $s$. For the upper tail use a small fixed positive shift
and for the lower tail a small fixed negative one. The shifted
integrals have a geometric bound in each tail. For $n$ in the
lower tail and positive the horizontal cost is at most
$\exp(M|u|+o(M))$, acceptable for small $|u|$. On either
infinite tail where $nu>0$ the horizontal costs are bounded by
$C\exp(o(M))/(1+|n|)$ by integrating the exponential along
the short segments.

The $L^2(d\theta\,ds)$ norm of $W_f$ has logarithm
$M/\mu+o(M)$. For the lower bound at the supremum, every
fixed order of derivatives in the real variables $\theta,s$
is bounded by $C_j\exp(C' M)$ with one $C'$ independent of
the order, by the compact-shift bound. The first derivatives
are then at most $\exp(M/\mu+o(M))$. Indeed along a coordinate
segment use the interpolation bound
$C_j(\|W_f\|_\infty/h+h^{j-1}\|\partial^j W_f\|_\infty)$
from Taylor's formula at $j$ equally spaced points on the
available side. Set $h=e^{-\epsilon M}$, then take $j$
large and $\epsilon>0$ arbitrarily small. This bounds both
first derivatives, including at the edges. A rectangle of
area $\exp(-o(M))$ about the maximum, cut down at the edges,
therefore suffices for the lower bound.

Fix $0<\delta<1$ and set
$$
 v_n=Z^{-1}\mathbf1_{|n-M|\le\varepsilon M}
       \exp\big(-M/\mu+\chi(n)-\delta(n-M)^2/(2M)\big)a_n,
 \qquad \sum_n\|v_n\|_{L^2(0,L)}^2=1.                              \tag{10}
$$
Here $\log Z=o(M)$. For the upper bound use (9). For the lower
bound use Parseval on $|n-M|\le\rho M$ and let $\rho\downarrow0$.
For any fixed relative neighborhood of $M$, the mass outside
it is exponentially small by (9)–(10). Write $D_n=-i\partial_s/n$
on rows near $M$, and $(S_\ell v)_n=v_{n-\ell}$ for shifts on
the full lattice. Outside the band, use zero rows. Put
$$
 B_f(s)=\frac{C}{(\mu T)^2}e^{-bs-q f(s)} .
$$

By a constant unitary change of phases on the rows to make the
leading shift negative, the equation for (10) becomes
$$
 \mathcal P v=O(M^{-4}),\qquad
 \mathcal P=D^2+1-\alpha^2-i(\alpha D+D\alpha)
                              -\sum_\ell c_{n,\ell}(s)S_\ell .
 \tag{11}
$$
The sum can be taken over a **fixed finite set** of
$\ell=q-j/d$, $j\ge0$. Near the band, through two $s$ derivatives,
$$
\begin{array}{ll}
 c_{n,q}=B_f+O(\delta+M^{-1}),&
 c_{n,\ell}=O(M^{-2/(dq)})\quad(\ell<q).
\end{array}                                                       \tag{12}
$$
The differences of these errors over any fixed shift in $n$
gain another factor $1/M$.

Here are details justifying the reduction. Before weighting,
$\partial_s$ at fixed original $w$ becomes
$\partial_s+\alpha\partial_w$ on $W_f$. Integrate by parts
in $\theta$ using $\partial_w=-i\partial_\theta$. Replacing
$\partial_w$ by $n$ costs at most $(1+|n|)\exp(o(M))$
in the second-order equation by (7), exponentially small
after (10). The coefficient of $V$ in (4), after the shift
by $-f(s)$, has a convergent series
$\sum_\ell b_\ell(s)e^{\ell r+i\ell(\theta-\theta_*)}$ with
$b_q=C e^{-bs-q f(s)}$. The other coefficients with their
first two derivatives are bounded by $C_3^{1+j}$ by convergence
on a fixed larger annulus in the small variable $e^{-w/d}$.
Multiplication on the angular interval shifts the Fourier rows
exactly, even for a nonperiodic trace. Divide by $n^2$.
Apart from phases, the new coefficients are
$$
 \frac{b_\ell e^{\ell r}}{n^2}
 \exp\left(\chi(n)-\chi(n-\ell)-
        \frac{\delta}{2M}(2\ell(n-M)-\ell^2)\right).
 \tag{13}
$$
For fixed $\ell$ the difference of the $\chi$ terms is
$(\ell/\mu)\log(n/M)+O(1/M)$ with differentiated error
$O(M^{-2})$. Since $q/\mu=2$ and $e^{\mu r}=M/(\mu T)$,
this proves (12) with the stated difference bounds. The phase
change can be made by multiplying the rows by $e^{i\pi n/q}$.

For completeness, terms with $|\ell|>\varepsilon M/2$ cost
$\exp(-c M\log M)$ directly from the convergent series,
the unweighted supremum bound and the size of the multiplier
in (10). For $|\ell|\le\varepsilon M/2$ the exponential in
(13) is at most $\exp(C_4|\ell|)$ on the enlarged band.
If a shift crosses the cutoff in (10), its missing weighted
row is exponentially small there by (9) and the Gaussian.
The same estimate holds for rows just outside the band in
the resulting equation. Hence one can truncate after a fixed
$j$ with $(j+1)/(d\mu)>5$ by summing the operator norm bounds
$C_5^{1+j}M^{-j/(d\mu)}$. This leaves the stated error in
the direct sum norm. The differential part commutes with the
row cutoff. This proves (11).

## 5. The commutator inequality

We give the calculation because the angular interval and the
set of shifts in (11) differ from the finite Laurent case.
Suppose
$$
 \alpha(0)\le0,\qquad
 \alpha(L)\ge0\quad\text{or}\quad
 T>\frac{\sqrt C}{\mu}e^{-bL/2-\mu f(L)} .                         \tag{14}
$$
In the strict inequality case the upper boundary values of
$D v_n$ are exponentially small if $\varepsilon$ was chosen
small enough. Indeed $V_w(w,L)=0$, so the derivative of $W_f$
at $L$ is the shifted $V_s$. Use (6) and (10), with
$\chi(n)=O(\varepsilon^2 M)$.

Write $D=D_n$ on each row and use the inner product linear
in the first argument. By (11) and integration by parts with
$v_n(0)=v_n(L)=0$,
$$
 \|D v\|^2\le\|D^2v\|\|v\|,\qquad
                   \|D^2v\|\le C'(1+\|Dv\|).
$$
Both norms are bounded. Off each fixed relative neighborhood
of $M$ both tend to zero by the same estimates restricted to
those rows, using concentration and the finite shifts.

Split $\mathcal P=X_0+iY_0$ into its formally Hermitian parts
using the full coefficient adjoints. All operators are needed
only a bounded number of shifts from the band, where $n>0$.
Since $v=0$ and $Y_0v=-2\alpha Dv$ at the endpoints,
$$
 \|\mathcal P v\|^2=\|X_0v\|^2+\|Y_0v\|^2+
    \langle i[X_0,Y_0]v,v\rangle+
       2\sum_n\left[\frac{\alpha}{n}|D v_n|^2\right]_0^L .
 \tag{15}
$$
The last term is nonnegative up to an exponentially small
error by (14). With $S=S_q$, $\mathcal C=(S+S^*)/2$,
$\mathcal J=(S^*-S)/(2i)$ the leading parts are
$$
 X_*=D^2+1-\alpha^2-B_f\mathcal C,\qquad
 Y_*=-(\alpha D+D\alpha)+B_f\mathcal J .
$$
Using $[D,h(s)]=-ih'/n$ and
$[D,S_\ell]=-(\ell/n)S_\ell D$ gives
$$
\begin{aligned}
 M\langle i[X_0,Y_0]v,v\rangle
   =\big\langle\big(&-4\alpha'(D^2+\alpha^2)
       +2B_f'\mathcal J D+2qB_f\mathcal C D^2\\
       &-2\alpha B_f'\mathcal C+2q\alpha B_f\mathcal J D
                         \big)v,v\big\rangle+O(\delta)+o(1).
\end{aligned}                                                     \tag{16}
$$
Indeed the two shift commutators are
$[D,\mathcal C]=iq\mathcal J D/n$ and
$[D,\mathcal J]=-iq\mathcal C D/n$ with $1/n$ acting
on the output. Commuting a differential term with a
coefficient error gains $1/M$ and commuting two weighted
shifts takes a difference of a coefficient, so (12) controls
the discarded terms after multiplication by $M$. Two
successive derivatives of a coefficient cost $O(1/M^2)$.
The replacement of $M/n$ by one uses the concentration of
$v,Dv,D^2v$ just proved. In particular (16) is bounded,
so (11), (14), (15) give
$\|X_0v\|+\|Y_0v\|=O(M^{-1/2})$.

It follows that
$$
 B_f\mathcal C v=(D^2+1-\alpha^2)v+O(\delta)+o(1),\qquad
 B_f\mathcal J v=2\alpha Dv+O(\delta)+o(1).
$$
Move the Hermitian shifts in (16) onto the undifferentiated
argument and use these replacements. Since
$B_f'/B_f=-b-q\alpha$, taking real parts and using (15) yields
$$
\begin{aligned}
 2q\|D^2v\|^2+\int_0^L\!\sum_n
 \big\{&(2q-2b\alpha-4\alpha')|D v_n|^2\\
 &+[2\alpha(b+q\alpha)(1-\alpha^2)-4\alpha^2\alpha']|v_n|^2
                      \big\}\,ds\le O(\delta)+o(1).
\end{aligned}                                                     \tag{17}
$$
Here the real part of $\langle hD^2v,v\rangle$ for a smooth
real coefficient $h$ equals $\int\sum h|Dv_n|^2+O(1/M)$.
The constants in $O(\delta)$ are independent of small $\delta$.
All limits in $M$ can first be taken with $\delta$ fixed.

## 6. Incompatible growth bounds

For the first weight use $f(s)=\epsilon s^2$ with $\epsilon>0$
sufficiently small. Then (14) holds, the coefficient of
$|Dv_n|^2$ in (17) is positive, and the coefficient of $|v_n|^2$
is positive for $s>0$ and zero at zero. The last assertion follows
from $b>0$ and $\alpha=2\epsilon s$. First let $M\to\infty$
and then $\delta\downarrow0$, or take a diagonal sequence.
Both derivative norms tend to zero and the unit mass concentrates
at $s=0$. Thus (11) gives $\|v-B_f S v\|\to0$. The shift preserves
the distribution in $s$ and the norm. Since $B_f(0)>0$, we get
$B_f(0)=1$ and hence
$$
                           T=\sqrt C/\mu.                           \tag{18}
$$

For the second weight take $0<\eta_0<b/(2q)$, $\nu>q^2/b$ and
$$
 f(s)=-\frac bq s+\frac{\eta_0}{\nu}(1-e^{-\nu s}).
$$
Its growth $T$ is at least the value in (18) because this
weight is nonpositive and the first was nonnegative. Explicitly,
at a maximizing point for the first shifted function change
$r$ to $r-f_{\rm first}(s)+f_{\rm second}(s)$ for the second.
This bounded change decreases the denominator $e^{\mu r}$.
Since $f(L)>-bL/q$, the strict inequality of (14) holds.
Now $-b/q<\alpha<-b/(2q)$ and $\alpha'=-\nu\eta_0 e^{-\nu s}$.
The derivative coefficient in (17) is positive and the remaining
coefficient is
$$
 2\alpha\eta_0 e^{-\nu s}\big(q(1-\alpha^2)+2\nu\alpha\big)>0
$$
uniformly on the closed interval. This contradicts the unit
normalization as the right side of (17) tends to zero.
The proof for $m>1$ is complete.

## 7. What this test resolves

The contour shift in (9) retains the leading high-frequency
term despite the change of sheet. The growing weight in (5)
uses the motion of the larger zero itself and gives exactly
the constant needed for (14). Using only an unweighted estimate
of the form $\exp(C'e^{\mu r})$ there would leave a gap.

The [symbolic checks](check_branched_center.py) verify the
principal commutator polynomial, its reduction in (17), the
row normalization and the constant in (6). They do not replace
the contour and remainder estimates.

For a leading simple pole, $b=0$ eliminates the key positive
coefficient in (17). The Laplace argument in Section 2 uses
a bounded holomorphic shift from a straight line and does
not handle a fractional power that grows without bound.
Also, arbitrary nested walls need not be two exterior levels
of the same map. The argument leaves the general two-wave question undecided.

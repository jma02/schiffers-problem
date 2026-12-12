# Two prescribed waves distinguish images of eccentric nested circles

Let $F$ be regular and one-to-one on a neighborhood of the closed
unit exterior in the sphere, holomorphic there with a simple pole at
infinity. Let $K,W$ be the filled Jordan domains with boundaries
$$
    F(\{|w|=1\}),\qquad F(\{|w-c|=R\}),
                   \qquad c>0,\quad R>1+c.
 \tag{1}
$$
A rotation of the parameter makes the displaced center positive.
In particular $\overline K\subset W$. Put
$$
    b=R^2-1-c^2,\qquad v_*=-\frac{2c}{b+\sqrt{b^2-4c^2}}\in(-1,0).
$$

**Theorem.** Suppose $F$ continues from the inner side of $-1$
along a path in $0<|v|<1$ avoiding the positive real axis, to a
meromorphic germ at $v_*$. Allow a pole of any order there. For
every $k>0$ and **every** prescribed pair $d_1\ne d_2$ in $S^1$,
including opposites, at least one of the two full complex
sound-soft patterns of $K$ differs from that of $W$.
In particular this applies to **every rational $F$** satisfying
the exterior hypotheses, regardless of the other poles.
The comparison is of the two solids in (1) themselves.

A single prescribed wave suffices if the limiting germ is regular
or a pole of order greater than one. The proof for these two cases
also allows a convergent series in fractional powers at the endpoint,
provided the leading growth is bounded or is a pole of order strictly
greater than one in the original variable. Section 4 treats the
simple pole. It uses both waves.

The eccentricity matters in applying
[the concentric theorem](all-algebraic-exterior-levels.md). The
normalized exterior map of $K$ is fixed up to rotation of its
parameter. Changing the two circles to concentric ones by a
nonaffine fractional linear transformation moves infinity.
In this problem that point carries the incident plane wave.

## 1. The two zeros meet at a point in the fluid

Assume equality of the patterns for the incidences being used.
Write $X=x_1+i x_2$, $Y=x_1-i x_2$, $p=k^2/4$ and
$F^\#(v)=\overline{F(\bar v)}$. The total field for $K$ vanishes
on both walls by Rellich's lemma. In the independent complex
coordinates, write $U$ for its continuation, also using $U$ for
linear combinations of the measured total fields and their
physical conjugates. Use the variable $v$ for the second coordinate
$Y=F^\#(v)$. On the continued branch we have
$$
 \begin{aligned}
 U_{Xv}&=-p Y'(v) U,\qquad U(q_1(v),v)=U(q_2(v),v)=0,\\
 q_1(v)&=F(1/v),\qquad
 q_2(v)=F\big(c+R^2/(v-c)\big).
 \end{aligned}
 \tag{2}
$$

Here and below a continuation of a physical conjugate is obtained
by first conjugating on the real plane and then complexifying.
The precise lifts in (2) matter. Use the cover $X=F(e^z)$,
$\Re z>0$. Near the exterior product the Green layers give
holomorphic functions on the product of the two covers. The
outer identity starts at $v=c-R$ on the physical lift. Move $v$
on the negative real ray to $-1$. Its reflected parameter
$c+R^2/(v-c)$ stays below $-1$. The lifts are the physical ones
there, with opposite arguments in the two parameters. At the
inner rim the analytic Dirichlet germ supplies the first identity.
As in [the mixed continuation proof, Section 1](two-levels-at-finite-singularities.md),
integration of the mixed equation on rectangles carries this germ
across the second rim variable on each compact part of the first
cover. In detail, take one edge in the exterior product and a
second edge in the local analytic germ. Ordered integration of
the equation on the two paths gives a convergent series bounded
on compact sets by a multiple of $\sum C^j/(j!)^2$.

Now follow the conjugate of the assumed continuation path. On the
slit disk both reflected parameters stay in the unit exterior, since
$|v-c|<R$ and $R-c>1$. Continue $D=U_X$ on every compact part
of the cover by
$$
       D_v=-pY'(v)\int_{q_1(v)}^X D(T,v)\,dT,\qquad
       U(X,v)=\int_{q_1(v)}^X D(T,v)\,dT .
 \tag{3}
$$
The primitive is a bounded operator on the space of functions
holomorphic on the interior of a closed rectangle in $z$, continuous
up to its edges, with the supremum norm. Take a rectangle containing
both lifted tracks and the desired compact observation set in its
interior. Linear evolution gives continuation on compact paths,
and the second zero persists by the identity theorem. Either
lower endpoint can therefore be used in (3).

The two reflected parameters agree when $cv^2+bv+c=0$. At $v_*$
they give the same lift, since the slit disk is simply connected
and on the negative real approach both remain negative. Their
common physical point is
$$
 a=F(1/v_*)\in\mathbb C\setminus\overline K,\qquad
 \lambda=\frac{q_2'(v_*)}{q_1'(v_*)}
          =\frac{R^2v_*^2}{(v_*-c)^2}\in(0,1).
 \tag{4}
$$
Indeed $|v_*|<1$ and the root equation gives
$\lambda=|v_*|(1+c|v_*|)/(|v_*|+c)<1$.

Use a local variable $t$ vanishing at $v_*$ so that the two
endpoints are exactly $P(t),P(\lambda t)$, with
$P(t)=a+A t+O(t^2)$, $A\ne0$. To see this, the local map
$q_1^{-1}\circ q_2$ in coordinates centered at $v_*$ is
$h(u)=\lambda u+O(u^2)$. On a small disk $|h(u)|\le l|u|$
with $\lambda<l<\sqrt\lambda$. The functions
$\lambda^{-j}h^{\circ j}(u)$ converge normally since successive
differences are $O((l^2/\lambda)^j |u|^2)$. The limit has derivative
one and conjugates $h$ to multiplication by $\lambda$.
Use $Y(t)$ for the second coordinate in this variable. We have
$$
    U_{Xt}=-pY_t U,\qquad U(P(t),t)=U(P(\lambda t),t)=0 .
 \tag{5}
$$
The field is holomorphic on a fixed disk about $a$ and the lifted
punctured $t$ disk. These statements also hold on every fixed
finite extension in the lifted argument. The argument so far
explains a more general test. Any two zero graphs on the same lift
with a meeting in the first exterior, nonzero derivatives and
ratio in $(0,1)$ give (5) by the same local change of variable.

## 2. A finite limit and the higher poles

If $Y$ has a finite limit with a convergent series in $t^{1/d}$
for some integer $d\ge1$, (3) in that parameter extends $D$
to zero with nonzero limiting germ for any nontrivial field.
Indeed the evolution is invertible, and identically zero $D$
on a slice would give identically zero $U$ by (3).
Suppose the limiting germ starts with $C(X-a)^j$, $C\ne0$.
On $|X-a|\le C_1|t|$ with $C_1$ sufficiently large, evolve from
zero along a radius to $t$. The primitive costs $O(|t|)$ on that
disk, the variation of $Y$ is bounded, and the starting norm is
$O(|t|^j)$. Thus $D$ differs from its initial germ by
$O(|t|^{j+1})$ there. Its integral from $P(\lambda t)$ to $P(t)$
has leading term
$$
          C(At)^{j+1}(1-\lambda^{j+1})/(j+1)\ne0 ,
$$
contrary to (5).

Suppose next $Y(t)=B t^{-m}(1+O(t^{1/d}))$ in a convergent
fractional series, $m>1$, $md\in\mathbb Z$, $B\ne0$. We give
the details needed to apply the
[strip argument, Sections 3–6](two-levels-at-a-branched-center.md)
when the first coordinate **shrinks** to a finite point.
Set
$$
 \begin{gathered}
 L=-\tfrac12\log\lambda,\quad
 V(w,s)=U(P(e^{-w-s}),e^{-w+s}),\quad w=r+i\theta,\quad 0\le s\le L,\\
 q=m-1,\qquad b_1=m+1,\qquad \mu=q/2,\qquad C=k^2m|AB|.
 \end{gathered}
$$
Both end values in $s$ are zero, and the equation is
$$
 V_{ww}-V_{ss}+Q(w,s)V=0,\qquad
 Q(w,s)=-k^2m AB\, e^{q w-b_1 s}(1+O(e^{-r/d})).
 \tag{6}
$$
Indeed the coefficient is $k^2$ times the product of the
derivatives of $P(e^{-z}),Y(e^{-z})$ at $z=w+s,w-s$.
It has a convergent expansion in descending powers of $e^{w/d}$,
uniform for $s$ near the indicated interval, with the same
estimates after any fixed number of derivatives.

Here are the growth bounds. On a fixed argument $\theta$ put
$$
 x(u)=P(\lambda e^{-i\theta}/u),\qquad
 y(u)=Y(e^{-i\theta}/u),\qquad
 l(u)=|x'(u)|,\qquad g(u)=p|y'(u)|.
$$
Use (3) with this lower endpoint. On a fixed small disk
about $a$ containing the moving endpoint for $h\ge h_0$ use
$$
 \mathcal M(X,h)=C_0\exp\left(
  \int_{h_0}^h 2\sqrt{l(v)g(v)}\,dv
       +\beta(h)|X-x(h)|\right),\qquad
               \beta(h)=\sqrt{g(h)/l(h)} .
$$
Here $l(h)\sim\lambda |A| h^{-2}$ and
$g(h)\sim p m|B|h^{m-1}$. Thus $\beta$ is increasing eventually
by differentiated convergence. The initial derivative $D$ is
bounded on the disk. Almost everywhere in $h$ we have
$$
 \partial_h\mathcal M\ge\sqrt{l(h)g(h)}\,\mathcal M
                \ge g(h)\int_{[x(h),X]}\mathcal M(T,h)\,|dT| .
$$
The last integral is on the straight segment. Iterating the
integral inequality from (3) bounds
$|D(X,e^{-i\theta}/h)|$ by $\mathcal M(X,h)$.
The constants are uniform on bounded intervals of lifted arguments.

For $|X-a|=O(1/h)$ the logarithm of this bound is $O(h^\mu)$.
The primitive gives the same upper estimate for $U$, hence
$\log^+|V|=O(e^{\mu r})$ including fixed compact complex shifts
of $w,s$. At $s=L$ the last term of the majorant vanishes and
$h=e^{r-L}$. Since $V_w=0$ there, $V_s$ is twice $D$ times
the derivative of the first coordinate. Integration of
$2\sqrt{l(h)g(h)}\sim\sqrt C e^{-L}h^{\mu-1}$ gives
$$
    \log^+|V_s(r+i\theta,L)|
       \le \left(\frac{\sqrt C}{\mu}e^{-b_1 L/2}+o(1)\right)e^{\mu r}.
 \tag{7}
$$

For clarity, these are precisely the hypotheses used from (6)
onward in the [strip proof](two-levels-at-a-branched-center.md),
with $b_1$ here in place of its $b$. Choose $\theta_*$ to make
$-AB e^{iq\theta_*}$ positive. The interval has length $2\pi d$,
so its ends have the same leading coefficient. The energy estimate
on its ends and the elliptic comparison giving positive growth on
at least one translated interval use (6), $\mu=q/2>0$ and the
convergent remainder. The Fourier shifts are in $d^{-1}\mathbb Z$
and the leading shift is $q$. The normalization and commutator in
Sections 4–5 use $q/\mu=2$, the logarithmic spatial derivative
$-b_1$ of the leading coefficient, and (7) for the upper endpoint.
They impose no upper bound on $b_1/q$. Explicitly the first weight
$f(s)=\epsilon s^2$ gives weighted type $\sqrt C/\mu$ by (17)–(18)
there. The second weight has derivative
$\alpha=-b_1/q+\eta e^{-\nu s}$, $0<\eta<b_1/(2q)$,
$\nu>q^2/b_1$, and value zero at zero. Its type is at least
$\sqrt C/\mu$, so (7) gives the strict endpoint inequality there.
The derivative coefficient in (17) is positive and the mass
coefficient becomes
$$
 2\alpha\eta e^{-\nu s}\big(q(1-\alpha^2)+2\nu\alpha\big)>0 ,
$$
since $\alpha<-b_1/(2q)$. This contradicts the unit mass in that
inequality exactly as in Section 6. This excludes $m>1$.

## 3. A finite-dimensional space at the simple pole

Suppose $Y(t)=B/t+O(1)$ with an ordinary meromorphic germ,
$B\ne0$. Continue each measured field and its physical conjugate
around $t=0$ any integer number of times. Let $\mathcal V$ be
the complex span of all these continuations on the lifted punctured
disk with $X$ near $a$. All satisfy (5). A turn defines an
invertible linear map $M$ of this space to itself. We first show
$$
                 \dim\mathcal V<\infty .
 \tag{8}
$$
This does not assume that the fields are single-valued after any
number of turns.

Set $t=e^{-r}$ for large real $r$, and for $U\in\mathcal V$ let
$$
 f(\xi,r)=D(a+t\xi,t),\qquad
 h(r)=\frac{P(t)-a}{t},\qquad g(r)=-p t\,\frac{dY(t)}{dr}.
$$
Equation (3) gives
$$
       \partial_r f=-\xi\partial_\xi f+
           g(r)\int_{h(r)}^\xi f(\eta,r)\,d\eta .
 \tag{9}
$$
The coefficient and the lower limit stay bounded. Use the norm
$\|f\|=\sum_{j\ge0}|f_j|H^j$ for the Taylor coefficients in
$\xi$, with $H$ fixed sufficiently large. For large $r$ these
functions are holomorphic on the disk of twice that radius by
the fixed $X$ disk. All calculations on bounded $r$ intervals
are justified by absolute convergence there. Write $B_r$ for
the integral term including $g$. It has bounded operator norm
and, writing $\Pi_{\ge j}$ for projection onto powers at least $j$,
$$
                  \|\Pi_{\ge j} B_r\|\le C_H/j,\qquad j\ge1 .
 \tag{10}
$$
Indeed the only contribution of the lower endpoint is to the
constant coefficient and integration divides a coefficient by
its new order.

Fix a large integer $N$ and put $\alpha=N+1/2$. On any interval
$[r_0,r_1]$ with $r_0$ sufficiently large we claim
$$
 \Pi_{\le N} f(r_1)=0
   \quad\Longrightarrow\quad
 \|f(r)\|\le 2e^{-\alpha(r-r_0)}\|f(r_0)\|
                      \quad(r_0\le r\le r_1).
 \tag{11}
$$
Use the supremum norm in $r$ of $e^{\alpha(r-r_0)}f(r)$.
In (9) the diagonal part on the weighted coefficient of order
$j$ is $\alpha-j$. Integrate backwards from zero terminal data
for $j\le N$, and forwards from the initial data for $j>N$.
For $j<N/2$ the backward integral operator costs at most
$2\sup\|B_r\|/N$. For the remaining backward group and the
forward group the diagonal exponentials decay at least as
$e^{-|r-r'|/2}$ in the integration direction. Their integral
costs are $O_H(1/N)$ by (10), taking the norm of each group
before integrating in time. The forward initial term costs
at most $\|f(r_0)\|$. Absorb the sum of the integral bounds
to obtain (11).

For a lower bound use $V$ from Section 2, now with $m=1$.
At real $w=r$ its equation (6) has uniformly bounded coefficient.
Put
$$
 \mathcal E(r)=\int_0^L(|V_r|^2+|V_s|^2+|V|^2)\,ds .
$$
The zero end values and integration by parts give
$|\mathcal E'|\le C_2\mathcal E$. This is a positive definite
quadratic form on the solution space at each sufficiently large
$r$. Indeed zero energy gives zero Cauchy data and then zero
solution by the energy inequality. The coordinate change in (6)
has nonzero Jacobian there, so this implies the zero germ by
analytic continuation. Also
$$
             \mathcal E(r)\le C_3
                    \sup_{r-L\le u\le r}\|f(u)\|^2 .
 \tag{12}
$$
In fact put $u=r-s$. The primitive in (3) for $V(r,s)$ is
$e^{-u}$ times the integral of $f(\cdot,u)$ from $h(u)$ to
$(P(e^{-r-s})-a)e^u$. Both endpoints are in $|\xi|<H/2$
by choice of $H$ and their first derivatives are bounded.
Equation (9) and the interior derivative estimate bound the
needed derivatives of $f$ there by $C\|f(u)\|$.

Choose $N$ large enough in (11) that $2\alpha>C_2$. If the
space contained a subspace of dimension $N+2$, for each
$r_1>r_0+L$ it would contain a member with
$\Pi_{\le N} f(r_1)=0$ and $\mathcal E(r_0)=1$. The norms
$\|f(r_0)\|$ are uniformly bounded on this unit sphere of the
fixed finite-dimensional subspace. Now (11) and (12) contradict
$\mathcal E(r_1)\ge e^{-C_2(r_1-r_0)}$ as $r_1\to\infty$.
This proves (8).

## 4. Counting fields that return unchanged

We show
$$
                         \dim\ker(M-I)\le2 .
 \tag{13}
$$
First, every member of $\mathcal V$ has at most polynomial growth
in $1/|t|$ on $X=a+t\xi$ for bounded $\xi$ and bounded lifted
arguments. Indeed (9) on any fixed ray has the same form and
bounded integral operator. Forward integration of its diagonal
semigroup, which multiplies the $j$-th coefficient by
$e^{-j(r-r_0)}$, and Gronwall give $\|f(r)\|\le C e^{C r}$.
The initial norm is bounded on compact angular intervals.
Use the primitive to obtain the claim for $U$.

For a nonzero member fixed by $M$ there is therefore a Laurent
leading term
$$
              U(a+t\xi,t)=t^{-\ell}(G(\xi)+O(t)),\qquad
                          \ell\in\mathbb Z .
$$
Use any fixed disk in $\xi$ containing zero and both limiting
endpoints. Laurent expansion and differentiation are uniform on
smaller disks. Equation (5), with the $t$ derivative taken at
fixed $X$, gives
$$
         \xi G''+(\ell+1)G'+pB G=0,\qquad
                         G(A)=G(\lambda A)=0 .
 \tag{14}
$$
For each integer $\ell$ there is just one possible nonzero
analytic solution up to a scalar. Indeed its coefficients obey
$j(j+\ell)G_j=-pB G_{j-1}$ for $j\ge1$. If $\ell<0$ the first
nonzero power is $-\ell$, and otherwise it is zero. By the
[Bessel series](https://dlmf.nist.gov/10.2.E2) the solution is
proportional to
$$
      \xi^{-\ell/2} J_{|\ell|}(2\sqrt{pB\xi})
$$
using consistent powers. In particular $2\sqrt{pBA}\ne0$ must
be a zero of $J_{|\ell|}$. By Siegel's theorem on
[Bourget's hypothesis](https://www.imo.universite-paris-saclay.fr/~stephane.fischler/ezeros.pdf#page=2),
two distinct nonnegative integer orders have no shared nonzero
zero. Thus there are at most two possible leading exponents,
and each contributes at most one dimension by cancellation of
leading coefficients. This proves (13).

It remains to count what the **physical** fields require. Include
in our continuation both the access to the end and its reverse.
For each initial exterior $v_0$ in a small open patch beside
$-1$ take the trace $U(X,v_0)$ modulo entire functions of $X$ bounded by
$C\exp(C\sqrt{1+|X|})$ for some $C$. This defines a linear map
$\mathcal T$ from $\mathcal V$ to the product of these quotients of
holomorphic germs at a fixed exterior $X_0$. Use the same return path for
all germs. We have
$$
                          \mathcal T M=\mathcal T .
 \tag{15}
$$

To justify both the return and (15), first work just around
the terminal circuit at a small nonzero $t$. Put
$Jh(X)=\int_a^X h(S)\,dS$. At fixed $X$ the mixed equation gives
$$
           U_t(X,t)=-pY_t JU(X,t)+U_t(a,t).
$$
On completing a turn the propagator of the first term is the
identity since $Y$ is single-valued. The increment is an integral
of the scalar $U_t(a,t)$ multiplied by
$$
        e^{-p(Y_{\rm end}-Y(t))J}1
          =\sum_{j\ge0}\frac{[-p(Y_{\rm end}-Y(t))(X-a)]^j}{(j!)^2}.
$$
It is therefore entire of the stated growth. This also works for
negative turns. The difference of the two determinations vanishes
at $P(t)$ and obeys (3). Carry that difference back along the
fixed compact access by (3), now using entire primitives. This
passes through the rim as well, since $q_1$ is regular there,
even when the endpoint moves inside the physical obstacle.
On compact $X$ disks existence follows by bounded linear evolution,
and the extensions agree by uniqueness. The growth bound persists.
Indeed the displayed fixed-base propagator on any compact return
path has bounded $Y$ displacement. Its $j$-th primitive on a
segment costs at most $|X-a|^j/j!$ times the initial supremum on
that segment. The scalar forcing is bounded on the compact path.
Thus an entire initial difference of growth $C e^{C\sqrt{1+|X|}}$
returns with the same type of bound, with a different constant.
Adding this to the known return of each original field proves
the assertions for all finite turns and their linear combinations.
Continuation is unique, so the trace map respects all relations
among germs.

For a direction $d=(d_x,d_y)$ write
$\eta=ik(d_x-i d_y)/2$, $\sigma=ik(d_x+i d_y)/2$. At fixed
initial $Y=F^\#(v_0)$ the physical total has incident term
$e^{\eta X+\sigma Y}$ and the conjugate has the negative
exponents. The scattered terms are bounded by
$C\exp(C\sqrt{1+|X|})$ on any bounded range of lifted arguments
at infinity, by the compact Green layers and Bessel series.
Distinct incident exponents are independent modulo that growth
bound. For each selected exponent use a ray along which its real
growth is maximal. The other distinct exponents, all of the same
modulus, then have strictly smaller real growth. In particular
if $d_2\ne-d_1$ the image of $\mathcal T$ has dimension at least
four. But by (8), (13) and (15),
$$
     \operatorname{rank}\mathcal T\le
        \dim\big(\mathcal V/(M-I)\mathcal V\big)
           =\dim\ker(M-I)\le2 .
 \tag{16}
$$

**Opposite directions.** Write $U_j=e^{ikd_j\cdot x}+w_j$ on
the real plane. There are two distinct exponents. If (16) holds,
their two independent images span the image, so both
$$
       H=U_1-\overline{U_2}=w_1-\overline{w_2},
        \qquad \overline H
$$
are in the kernel of $\mathcal T$. Indeed they have no plane
terms and no nonzero linear combination of the two distinct
exponentials can have the smaller growth.

In particular both return unchanged upon a circuit in the first
coordinate about $K$ on the physical exterior product. To see
this, each horizontal trace is an entire function on the initial
open patch of second coordinates. The absence of a change on this
patch extends by analytic continuation. We spell out why this
makes $H$ an entire Helmholtz solution. At large real radius
about $a$ expand $w_1$ and $\overline{w_2}$ in outgoing and
incoming cylindrical waves with coefficients $a_j,b_j$ respectively,
using $H_{|j|}^{(1)}(kr)e^{ij\theta}$ and
$H_{|j|}^{(2)}(kr)e^{ij\theta}$, $j\in\mathbb Z$. A positive
turn of $X-a$ at fixed $Y$ changes each outgoing term by
$-2J_{|j|}(kr)e^{ij\theta}$ and each incoming term by the
opposite, before multiplying by the coefficient. Indeed in the
[Bessel expansion](https://dlmf.nist.gov/10.8.E1) the integer
power signs cancel those of the angular factor, and $\log r$
increases by $\pi i$. One can start with both independent
distances $|X-a|,|Y-\bar a|$ arbitrarily large. The series
converge normally on a turn there by the factorial decay of
the coefficients from any fixed enclosing circle and the integer
order series. Equivalently the same change follows from the
[logarithmic Green term](two-zeros-at-an-essential-end.md).

The zero change of $H$ gives $a_j+b_j=0$ by taking angular
coefficients on all large real circles. Thus $H$ has the regular
expansion with coefficients $2a_j$ multiplying
$J_{|j|}(kr)e^{ij\theta}$. It extends to an entire function of
the independent coordinates, agreeing with the physical solution
by continuation. The same holds for $\overline H$.

In particular these entire functions give their own continued
values in (5). At $X=a$ the polynomial bound from (9) on a
full angle interval implies polynomial growth of both entire
functions in $Y$ at infinity, since $Y=B/t+O(1)$ has a simple
pole. Their restrictions to $X=a$ are polynomials. On this slice
the regular cylindrical expansion of $H$ leaves the powers
$(Y-\bar a)^l$ with coefficients $2a_{-l}(k/2)^l/l!$, $l\ge0$.
For the conjugate it leaves $2\overline{a_l}(k/2)^l/l!$.
Consequently only finitely many $a_j$ are nonzero.

This is impossible. The resulting finite outgoing sum for $w_1$
continues throughout the connected exterior of $K$ minus $a$.
The actual $w_1$ is regular at $a$ by (4), whereas every nonzero
outgoing angular coefficient is singular there, including the
logarithmic order zero. Angular projection on small circles shows
all coefficients are zero. Then the nonvanishing plane wave alone
would satisfy the Dirichlet condition. This contradiction finishes
the proof. $\square$

**What worked and what remains.** The meeting in (4) supplies
a common exterior point and an exact contraction between the
two zero locations. At a simple pole the decay of high Taylor
orders in (9) competes with the lower energy bound on the interval
between the zeros. This gives a finite-dimensional problem for
continuation around the singular point. Opposite directions
still give more than two independent classes of horizontal data.

For one wave alone, the same calculation requires both exponents
$\ell=n,-n$ for some $n\ge1$ in (14). In particular
$J_n(k\sqrt{BA})=J_n(k\sqrt{\lambda BA})=0$ is necessary for
a one-wave coincidence at a simple pole. At a fixed geometry
these conditions leave at most countably many frequencies.
The present proof makes no assertion of a coincidence there.

For instance $F(w)=w+\epsilon/(w-v_*)$ with
$0<|\epsilon|<(1-|v_*|)^2$ satisfies the exterior hypothesis
by its divided difference and has the simple pole exactly at
the meeting parameter. More poles away from that point may be
included if exterior regularity and injectivity are maintained.
The [checks](check_eccentric_circles.py) verify the reflection
identities, the contraction, the Bessel recurrence and the change
of the two Hankel factors on a turn. They do not test the
infinite-dimensional estimates.

An arbitrary outer wall need not produce a meeting with the
properties in (4). There can also be obstacles to reaching it on
one lift. A simple leading pole with additional fractional powers
does not give integer exponents in (14) by the proof above.
These restrictions leave the general two-wave problem undecided.

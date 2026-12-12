# An annulus map with an arbitrary entire positive part

Keep the hypotheses and orientation of the
[one-component theorem](one-component-of-a-continued-annulus.md).
Thus $F$ sends the inner parameter circle to $\partial K$ and the
outer one to $\partial W$, and the same arbitrary separated obstacles
$A$ are allowed outside $W$.

**Theorem.** At every $k>0$ and every incident direction, $K\cup A$
and $W\cup A$ have different full sound-soft far fields if

$$
          F(t)=f(t)+\sum_{j=1}^q b_jt^{-j},
          \qquad f\ \text{entire},\qquad q\ge0 .
 \tag{1}
$$

There is no growth assumption on $f$ and no injectivity assumption
away from the closed annulus and its neighborhood. The theorem
includes every entire map regular and injective on that neighborhood.
For example $F(t)=t\exp(\epsilon t^3+\epsilon t^4)$ on any fixed
annulus works for small enough nonzero real $\epsilon$, by convergence
to the identity on a larger disk.

The proof for a polynomial $f$ is the
[finite Laurent exclusion](finite-laurent-annulus-exclusion.md).
Here we treat the case of a transcendental entire $f$. We use both
zero traces to estimate the field at complex arguments, then compare
it with the physical plane wave at a carefully chosen sequence of
those arguments.

## 1. Coordinates for the continued field

Suppose there is equality. Scale the parameter so $b=1$, and write
$a=e^{-L/2}$ with $L>0$. Let $U$ be the total field of $K\cup A$.
Use $G,\sigma,H,T,V$ from (2)–(3) of the one-component proof for
this single wave. In particular,

$$
 F=H\circ G,\quad V=T\circ G,\quad
 H(\xi)=c\xi+c_0+O(1/\xi)\quad(\xi\to\infty),\qquad c\ne0 .
 \tag{2}
$$

Here $G$ is holomorphic and nonvanishing on $\mathbb C^*$.
It cannot have an essential singularity at zero. Otherwise
Casorati-Weierstrass would give sequences approaching zero on which
$H(G(t))$ tends to different finite values, contrary to (1).
Its order at zero is its winding around zero on a parameter circle,
which is $m=0$ or $1$ by the one-component proof. Consequently

$$
      G(t)=t^m e^{g(t)},\qquad
      \ell(u)=mu+g(e^u),\qquad G(e^u)=e^{\ell(u)}
 \tag{3}
$$

for an entire function $g$, by taking a logarithm of the nonvanishing
entire quotient. If $m=1$, $G$ is locally invertible at zero, so
$H=F\circ G^{-1}$ is meromorphic there with pole order at most $q$.
Thus $H$ is a finite Laurent polynomial with highest power one.
In either case $g$ is nonconstant, since otherwise $F$ would be
constant or a finite Laurent polynomial.

Write $h^\#(z)=\overline{h(\bar z)}$ for any holomorphic $h$.
There is an entire function $\mathcal T(u,v)$ of two independent
complex variables such that $\mathcal T(u,\bar u)=T(e^u)$.
To verify this, write $u=s+i\theta$ on the real cylinder. The field
$T(e^u)$ solves

$$
 (\partial_s^2+\partial_\theta^2)T(e^u)
             + k^2|e^u H'(e^u)|^2 T(e^u)=0 .
$$

We give the extra detail needed because we have no zero boundary
values for $T$ on coordinate circles. Fix $B>0$, work on
$I=[-2B-2,2B+2]$ and put $\delta(s)=\operatorname{dist}(s,\partial I)/2$.
For angular coefficients $T_n(s)$ use the finite supremum

$$
      M_N=\sup_{s\in I,n\in\mathbb Z}
           e^{\delta(s)\min(|n|,N)}|T_n(s)|.
$$

For $n\ne0$ the homogeneous solution with the given endpoint values
is bounded by a constant times $e^{-|n|\operatorname{dist}(s,\partial I)}$.
The Dirichlet Green kernel is bounded by
$e^{-|n||s-s'|}/(2|n|)$. Moving the weight across this kernel costs
at most $e^{|n||s-s'|/2}$. The Fourier coefficients of the potential
are summable with weight $e^{(B+1)|n|}$ uniformly on $I$, by shifting
the entire periodic angle into a larger strip. Thus each weighted
row is bounded by $C_I+C_I M_N/n^2$. Absorbing the high rows and
using boundedness of the finitely many low rows gives a bound
independent of $N$. Near zero the Fourier coefficients decay faster
than every exponential since $B$ was arbitrary. The equation and a
difference quotient give this also for their first derivatives.

Solve the Fourier equations from zero along complex $s$-segments of
length at most $R$. The coefficient is the entire extension obtained
by using $s+i\theta$ and $s-i\theta$ in the two factors, with the
second factor reflected by $\#$. Its Fourier coefficients have every
exponential sum bound uniformly on that disk. For any $D>0$ use
weights $e^{(D+R-\tau)|n|}$ at arclength $\tau$ for the pairs
$(T_n,T'_n/(1+|n|))$. The free propagator costs at most
$C_R e^{|n|h}$ over length $h$ and the convolution is bounded in
the weighted sums. The ordered integral series converges normally
by the factor $R^j/j!$ at step $j$, as in the
[annular extension](finite-laurent-annulus-exclusion.md).
This gives an entire function of $s,\theta$ since $R,D$ are arbitrary.
The linear change $u=s+i\theta,\ v=s-i\theta$ gives $\mathcal T$.

Define

$$
 \mathcal V(u,v)=\mathcal T(\ell(u),\ell^\#(v)),\qquad P(u)=F(e^u).
$$

It agrees with $V(e^u)$ on $v=\bar u$. The Helmholtz equation and
the two zero traces give

$$
 4\mathcal V_{uv}=-k^2P'(u)(P^\#)'(v)\mathcal V,\qquad
 \mathcal V(u,-u)=\mathcal V(u,-u-L)=0
 \quad(u\in\mathbb C).
 \tag{4}
$$

The first identity follows by analytic continuation from the real
slice. For each trace the identity theorem in one variable applies
on the vertical line corresponding to its original circle.

When $m=0$, $g$ must be a polynomial. In fact the outer identity is

$$
             \mathcal T(g(t),g^\#(1/t))=0\quad(t\ne0).
$$

If $g$ is transcendental, the open sets $g(\{|t|>n\})$ are dense
in the plane by Casorati-Weierstrass, so their intersection is dense
by the Baire theorem. Each $z$ in this intersection occurs along a
sequence $t_j\to\infty$. The points $g^\#(1/t_j)$ tend to
$g^\#(0)$ and take infinitely many distinct values by local finite
multiplicity. Thus $\mathcal T(z,\cdot)$ vanishes identically for a
dense set of $z$, impossible for a physical total field.

## 2. An upper bound using both zero lines

Fix $v_0\in\mathbb C$ and restrict real $\theta$ to a bounded
interval. For $X\ge1$ set

$$
 D_1=1+\int_0^X |P'(x+i\theta)|\,dx,\qquad
 D_2=1+\int_0^{X+L}|(P^\#)'(-y-i\theta)|\,dy .
$$

We claim

$$
 \log^+|\mathcal V(X+i\theta,v_0)|
            \le C(1+X)(1+\sqrt{D_1D_2}).
 \tag{5}
$$

Write $Z(x,y)=\mathcal V(x+i\theta,-y-i\theta)$. Then
$Z_{xy}=a_1(x)a_2(y)Z$ with $|a_1|,|a_2|$ equal to the respective
integrands times $k/2$. We have $Z(x,x)=Z(x,x+L)=0$.
On a rectangle with data bounded by $M$ on two adjoining edges,
integration of this differential equation gives a bound

$$
       3M\sum_{j\ge0}\frac{(A_1A_2)^j}{(j!)^2}
           \le 3M e^{2\sqrt{A_1A_2}}
 \tag{6}
$$

where $A_i$ are the integrals of $|a_i|$ on the respective sides.
The two factorials come from independent ordering in $x$ and $y$.
The bound follows by iterating the integral identity, with remainder
tending to zero by boundedness on the compact rectangle.

Start with the bounded values $Z(0,y)$ for $0\le y\le L$.
Suppose we know the left edge $Z(c,y)$ for $0\le y\le c+L$.
Put $d=\min(c+L,X)$. Three integrations advance this information.

1. For $c\le x\le y\le d$ use

$$
 Z(x,y)=Z(c,y)-Z(c,x)+
       \int_c^x\int_x^y a_1(s)a_2(t)Z(s,t)\,dt\,ds .
$$

The integral stays in the triangle and its iterations are bounded
by the same ordered integrals as in (6). This bounds the top edge
$Z(x,d)$.

2. On $[c,d]\times[0,d]$ use the left and top edges in (6).
This bounds $Z(d,y)$ for $0\le y\le d$.

3. If $d=c+L$, use the second zero line in the triangle
$d\le y\le x+L,\ c\le x\le d$ to write

$$
 Z(x,y)=Z(x,d)-Z(y-L,d)+
       \int_{y-L}^x\int_d^y a_1(s)a_2(t)Z(s,t)\,dt\,ds .
$$

Again the integration stays inside the triangle and (6) applies.
This supplies the missing edge up to $y=d+L$.

After at most $1+X/L$ steps this bounds $Z(x,0)$ for $0\le x\le X$.
To move the second logarithm from $-i\theta$ to $v_0$, use one
rectangle with that straight segment and the first segment
$i\theta$ to $X+i\theta$. The extra initial edge at $i\theta$ is
bounded on a compact set and the second path has bounded variation
under $P^\#$. This proves (5). In particular, by (1),

$$
                    D_2\le C(1+e^{q(X+L)}).
 \tag{7}
$$

For $q=0$ the integrand decays like $e^{-y}$.

## 3. The plane wave on one fixed complex line

Write $\delta=d_1+i d_2$ for the complex form of the unit incident
direction $d=(d_1,d_2)$, and put $\beta=ik\bar\delta/2$,
$\gamma=ik\delta/2$. Choose $v_0$ so that
$\eta=\ell^\#(v_0)$ has sufficiently large real part. This is
possible since $G$ extends to a nonconstant entire function.
For $\Re w$ sufficiently large we have

$$
 \mathcal T(w,\eta)
 =\exp\!\left(\beta H(e^w)+\gamma H^\#(e^\eta)\right)
       +O\!\left((1+|w|)\exp(Ce^{\Re w/2})\right).
 \tag{8}
$$

Here $\Im w$ is unrestricted. To verify the estimate, represent the
physical scattered field outside a large enclosing circle by its
outgoing Green formula on that circle. For a point $y$ of the
circle, identified with its complex coordinate, the continued squared
distance in the kernel is

$$
              Q=(H(e^w)-y)(H^\#(e^\eta)-\bar y).
$$

On the product of the two right half-planes its logarithm is
$w+\eta+\log|c|^2$ plus bounded holomorphic terms obtained by taking
the small logarithms in (2). This is the physical choice when
$\eta=\bar w$. By (3) of the one-component proof, the inverse near
infinity is exactly $\sigma$, so the Green formula agrees there
on the real slice with $T$ minus the plane wave. Holomorphic
continuation gives the formula on the product. For fixed $\eta$,
$|Q|\asymp e^{\Re w}$. The series of $H_0^{(1)}(k\sqrt Q)$ consists
of a constant times $J_0(k\sqrt Q)\log Q$ and an entire series with
coefficients bounded by $C^{j+1}(1+j)/(j!)^2$ at $Q^j$.
The same estimate with extra polynomial factors in $j$ suffices
for the normal derivative in $y$ since $|\partial_\nu Q|=O(|Q|)$.
Summing as in (6) proves (8), including the linear cost of any
extra turns in the logarithm.

## 4. Choosing the radii and angles

We need a sequence on which the endpoint of the first path grows
rapidly without a much larger excursion earlier along the path.
Here are details allowing $g$ in (3) to have arbitrary growth.

Put $M(X)=\max_{|t|=e^X}|g(t)|$ and $\phi(X)=\log M(X)$.
There are $X_j\to\infty$, angles $\alpha_j\in[-\pi,\pi]$ of maximum
modulus, and positive $N_j$ bounded below away from zero, such that
with $M_j=M(X_j)$,

$$
 \frac{g(\exp(X_j+i\alpha_j+z/N_j))}
      {g(\exp(X_j+i\alpha_j))}\longrightarrow e^z
        \quad\text{locally uniformly on }\mathbb C ,
 \qquad N_j=O(1+\phi(X_j)^2).
 \tag{9}
$$

Moreover $\phi(X_j+s/N_j)-\phi(X_j)\to s$ uniformly on bounded real
$s$-intervals. For a polynomial take $N_j=\deg g$ and use its leading
term. Otherwise $\phi$ is convex by the three-circles theorem and
its right derivative increases to infinity by the Cauchy coefficient
bounds. For large integers $n$ let $x_n$ be the first $X\ge0$ where
this derivative reaches or exceeds $2^n$. Then $x_n\to\infty$, so
infinitely many intervals $[x_n,x_{n+1}]$ have length at least
$2^{-n/2}$. In the middle half of each such interval put
$\lfloor 2^{n/4}\rfloor$ equal consecutive subintervals.
One has derivative variation at most
$2^n/\lfloor 2^{n/4}\rfloor$ by monotonicity, taking variation on
the interior. Take its midpoint for $X_j$ and the right derivative
there for $N_j$. The distance to its ends times $N_j$ tends to
infinity, while $\phi(X_j)\ge\phi(x_n)+2^{n/2}/4$. These facts
give both the bound on $N_j$ and the asserted linear increment.
The quotients in (9) are locally bounded, and any subsequential
limit has modulus at most $e^{\Re z}$ with value one at zero.
Multiplying by $e^{-z}$ and using the maximum principle proves (9).
Derivatives converge as well.

Write $g(\exp(X_j+i\alpha_j))=M_j e^{i\psi_j}$ with $|\psi_j|\le\pi$.
First shift the angle by $-\psi_j/N_j$, then by $s/N_j$ with
$|s|\le 10\pi/M_j$. Throughout this range the value of $g$ divided
by $M_j$ tends to one, and the derivative of $\Im\ell$ with
respect to $s$ is $(1+o(1))M_j$ by (9). Choose $s$ in that range
so that at the resulting bounded angle $\theta_j$,

$$
 w_j=\ell(X_j+i\theta_j),\qquad
 \beta c e^{w_j}=|\beta c|e^{\Re w_j},\qquad
 \Re w_j=(1+o(1))M_j,\qquad |w_j|=O(M_j).
 \tag{10}
$$

Here $X_j=o(M_j)$ since a nonconstant coefficient of $g$ gives
$M_j\ge c_1 e^{X_j}$ for some $c_1>0$ and large $j$.
In particular (8) implies

$$
 \log|\mathcal V(X_j+i\theta_j,v_0)|
          \ge \tfrac12 |\beta c| e^{\Re w_j}
 \tag{11}
$$

for large $j$. It remains to estimate $D_1$ on these same rays.

**Case $m=1$.** Here $H$ has no powers below $-q$.
Fix $C_0>0$ so large that $(1+q)e^{-C_0}<1/4$.
On $0\le x\le X_j-C_0/N_j$ the maximum modulus principle and the
linear increment for $\phi$ give

$$
 |g(e^{x+i\theta_j})|\le(e^{-C_0}+o(1)) M_j .
$$

On $X_j-C_0/N_j\le x\le X_j$, (9) gives, uniformly,

$$
 \frac{\Re g(e^{x+i\theta_j})}{M_j}
                 =e^{N_j(x-X_j)}+o(1)>0
$$

for large $j$. Hence for the full ray $u=x+i\theta_j$, both
$\Re\ell(u)$ and $-q\Re\ell(u)$ are bounded above by
$(1+o(1))M_j$. Also

$$
 \sup_{0\le x\le X_j}|\ell'(x+i\theta_j)|\le C(1+N_j M_j).
$$

Indeed apply Cauchy's estimate to $g(e^u)$ on disks of radius
$1/N_j$ and use $M(X_j+1/N_j)\le C M_j$.
Differentiating $P(u)=H(e^{\ell(u)})$ now yields

$$
                    D_1\le \exp((1+o(1))M_j).
 \tag{12}
$$

The factors $1+X_j$ and $1+N_j M_j$ contribute $o(M_j)$ to the
logarithm by (9).

**Case $m=0$.** We proved $g$ is a polynomial, say of degree $n$
and leading coefficient $g_n$. From (10) and the choice of angles,
$g_n e^{in\theta_j}/|g_n|\to1$. Therefore for a fixed sufficiently
large $x_0$, all large $j$ and every $x\ge x_0$,

$$
 \Re g(e^{x+i\theta_j})\ge |g_n|e^{nx}/2 .
$$

On this part of the ray only the expansion at infinity in (2) is
needed to bound $|e^\ell H'(e^\ell)|$ by $C e^{\Re\ell}$.
The initial part stays in a fixed compact subset of the parameter
plane away from zero after applying $G$. Thus (12) holds again.

Finally (5), (7) and (12) give

$$
 \log^+|\mathcal V(X_j+i\theta_j,v_0)|
                  \le \exp((1/2+o(1))M_j).
$$

This contradicts (10)–(11), proving the theorem.

**Outcome.** The positive part of the annulus map can now be any
entire function. The proof controls the complex growth by propagating
between both zero lines. One zero line alone would leave the last
triangle in Section 2 without data. If zero is an essential singularity
of $F$, (7) may fail and $G$ need not have the representation (3)
with $g$ entire. In particular this proof does not cover arbitrary
analytic annuli, even when their boundaries lie very close to circles.

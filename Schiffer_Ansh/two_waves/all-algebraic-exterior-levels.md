# Any two levels of an algebraic exterior map are distinguishable

Let $F$ be holomorphic, regular and one-to-one on a neighborhood
of the closed unit exterior in the sphere, with a simple pole at
infinity. For $R\ge1$ let $D_R$ be the bounded solid enclosed by
the image of $|t|=R$.

**Theorem.** If $F$ is algebraic, then for every $k>0$, every
$d\in S^1$ and every $1\le R_1<R_2$ the sound-soft far fields satisfy
$$
 u^\infty_{D_{R_1}}(\cdot,d)\ne u^\infty_{D_{R_2}}(\cdot,d).
 \tag{1}
$$
Here algebraic means that a nonzero polynomial $P$ satisfies
$P(t,F(t))=0$. The result applies to the two solids themselves.
In particular two prescribed waves distinguish them, including
opposite incidences.

After replacing $F(t)$ by $F(R_1t)$ let $R_1=1$, $R_2=e^L$.
The following weaker assumption suffices. From the inner side of
the unit rim there is **one** continuation in $0<|t|<1$ to a
germ at zero meromorphic in $t^{1/d_0}$ for some integer $d_0>0$.
For an algebraic map choose its irreducible polynomial and avoid
the zeros of the leading coefficient and discriminant on the
way to zero. These sets are finite. Near zero a finite number
of turns returns the chosen root. In that covering parameter
the polynomial root bound gives at most polynomial growth in
the inverse radius, so the isolated singularity is meromorphic.

The [branched-center proof](two-levels-at-a-branched-center.md)
settles every such germ except a leading simple pole with
fractional lower powers. We prove the missing case. For example,
it includes the branch at infinity of
$$
 F(t)=t+\epsilon/t+\epsilon\sqrt{1-c/t},
 \qquad 0<c<1,\qquad 0<|\epsilon|\ll1 .
$$
Univalence on a slightly enlarged closed exterior follows by
bounding the derivative of $z+\sqrt{1-cz}$ on a slightly enlarged
unit disk and using $|1/t-1/u|=|t-u|/|tu|$.
On continuing around $c$ towards zero the first correction to
the pole is of order $t^{-1/2}$.

## 1. Two zero curves and the growth of their derivatives

Assume equality. Use Section 1 of the
[branched-center proof](two-levels-at-a-branched-center.md).
In independent coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$
the total field satisfies $U_{XY}=-pU$, $p=k^2/4$.
On the chosen continuation write
$$
 P_0(z)=F(e^z)=A e^z+O(1),\qquad
 Q(z)=F^\#(e^{-z})=B e^z(1+O(e^{-z/d_0})),
 \qquad F^\#(t)=\overline{F(\bar t)},
$$
where $AB\ne0$. The series converge for large $\Re z$ and
can be differentiated. On the **same** continuation the zeros
are $(P_0(z),Q(z))$ and $(P_0(z+2L),Q(z))$. The field is
holomorphic on the product of the lifted exteriors of two
sufficiently large disks. Indeed $P_0$ and $Q$ have inverse
logarithmic coordinates there. For $Q$ this follows by inverting
$Q(z)^{-1/d_0}$ as a holomorphic function of $e^{-z/d_0}$
with a simple zero. Logarithms throughout are followed by
continuation, with bounds uniform on bounded intervals of
unwrapped arguments. On a fixed horizontal line we have
$$
 U(X,Y_0)=\exp(\eta X+\sigma Y_0)+O(\exp(C\sqrt{|X|})),
 \qquad \eta\sigma=-p,\qquad\eta\ne0 .                              \tag{2}
$$

Choose $s_0^2=-p A e^{2L}/B$ and use $x=-pX/s_0$, $y=s_0Y$,
so that $U_{xy}=U$. Keep the same letter $U$ for the field.
Put $\rho=e^{-L}<1$ and define
$$
 f(w)=-pP_0(w-\log(s_0 B))/s_0,\qquad
 g(w)=s_0 Q(w-\log(s_0 B)).
$$
Thus $f(w)\sim\rho^2 e^w$, $g(w)\sim e^w$. In the normalized
variables the curves have the form
$$
 x=x_1(y)=\rho^2 y+O(y^{1-1/d_0}),\qquad
 x=x_2(y)=y+O(y^{1-1/d_0}),                                       \tag{3}
$$
where the subscript labels the wall. Both are convergent series
in fractional powers. The interval between the zeros will give
a **strict** inequality in the growth estimate for one trace.

Put $V(w,s)=U(f(w+s),g(w-s))$ for $0\le s\le L$. Then
$$
 V(w,0)=V(w,L)=0,\qquad
 V_{ww}-V_{ss}=4 f'(w+s)g'(w-s)V .
$$
On $w=r+i\theta$ the right-hand coefficient is
$4\rho^2 e^{2r}(e^{2i\theta}+O(e^{-r/d_0}))$.
Write $D=2\rho e^r$ and
$$
 E=\int_0^L (|V_r|^2+|V_s|^2+D^2|V|^2)\,ds .
$$
Differentiation and integration by parts give
$$
 E'\le [2+2D|\cos\theta|+O(D e^{-r/d_0})]E .
$$
Indeed the cross term involves $D^2(1+e^{2i\theta})V\bar V_r$
inside twice a real part, and $|1+e^{2i\theta}|=2|\cos\theta|$.
The same square-root energy estimate holds for $V_r$ with an
additional forcing of size $O(D)E^{1/2}$ from the differentiated
coefficient. Integrating with a common upper integrating factor
adds only a factor $O(1+e^r)$ to the bound for the square roots.
The equation now bounds $V_{ss}$ in $L^2$. By the one-dimensional
Sobolev inequality,
$$
 \sup_s |V_s(r+i\theta,s)|
      \le \exp\big(2\rho e^r|\cos\theta|+o(e^r)\big).               \tag{4}
$$

At each endpoint $V_w=0$, so $V_s=2f'U_x=-2g'U_y$ there.
At $s=0$ we have $y\sim e^w$, while at $s=L$ we have
$x\sim\rho e^w$. Consequently, using the inverse $y_2$ of
$x_2$ near infinity,
$$
\begin{aligned}
 |U_y(x_1(y),y)|&\le \exp(2\rho|\Re y|+o(|y|)),\\
 |U_x(x,y_2(x))|&\le \exp(2|\Re x|+o(|x|)).
\end{aligned}                                                       \tag{5}
$$
The constants in front of the real parts will matter.

## 2. From a zero curve to a Laplace transform

Here is the trace estimate we need. Suppose $U_{xy}=U$ and
$U(F_0(t),t)=0$ on lifted exterior charts, with
$F_0(t)=a^2t+o(t)$, $a>0$, given by a convergent series as in
(3). Suppose
$$
 |U_y(F_0(t),t)|\le \exp(2a|\Re t|+o(|t|)).
$$
Choose $t_0$ sufficiently large positive, set
$b(t)=F_0(t_0+t)-F_0(t_0)$,
$n(t)=U_y(F_0(t_0+t),t_0+t)$, and consider the vertical trace
$h(y)=U(F_0(t_0),t_0+y)$. Then
$$
 H(s)=s\int_0^\infty e^{-s y}h(y)\,dy
$$
initially for large positive $\Re s$ continues holomorphically
to the logarithmic cover of $|s|>a$. For every $a'>a$,
in a sufficiently small sector about the positive real axis,
$$
                      |h(y)|+|h'(y)|\le C_{a'} e^{a' |y|}.           \tag{6}
$$

To prove this, put $J(z)=\sum_{j\ge0}z^j/(j!)^2$. The zero value
and the transverse derivative on the curve give
$$
 h(y)=\int_0^y J(-b(t)(y-t))\,n(t)\,dt .
$$
In fact the local solution in translated coordinates is
$\int_{b^{-1}(x)}^y J((x-b(t))(y-t))n(t)\,dt$.
Direct differentiation gives the equation and both data, since
the moving endpoint terms in the mixed derivative vanish.
The data determine the analytic germ because $b'(0)\ne0$.
At $x=0$ the displayed formula then continues along the positive
axis. The series bound $|J(z)|\le e^{2\sqrt{|z|}}$ gives at most
exponential growth there. By integration in $y$ first,
$$
                  H(s)=\int_0^\infty e^{-s t-b(t)/s} n(t)\,dt .      \tag{7}
$$
Indeed the Laplace integral of $J(-b(t)v)$ in $v$ equals
$s^{-1}\exp(-b(t)/s)$ by the series. The integrations are
absolutely convergent for large positive $\Re s$.

For continuation rotate the terminal ray in $t$ to an angle
$\theta$ satisfying
$$
         \Re\big((s+a^2/s)e^{i\theta}\big)>2a|\cos\theta| .
 \tag{8}
$$
This strict inequality handles the two $o(|t|)$ errors. For
$s=R e^{i\phi}$, $R>a$, the imaginary part of $s+a^2/s$
is $(R-a^2/R)\sin\phi$. Thus for $0<\phi<\pi$ take
$\theta=-\pi/2$, and for $\phi=\pi$ take $\theta=-\pi$.
At $\phi=0$ use $\theta=0$. Near either end the two adjacent
choices join through angles satisfying (8). For example near
zero on the positive side the real part exceeds $2a$ and
the imaginary part is positive, giving (8) on $[-\pi/2,0]$.
Continue in this way in both directions by half turns. Compact
connecting arcs at a large radius keep the chosen determination.
Cauchy's theorem on the intervening sectors, with exponential
decay on the distant arcs, proves the continuation. The
construction works locally uniformly in $R>a$.

To obtain (6), fix a small $\epsilon>0$. At large $|s|$ in
$|\arg s|\le\pi/2+\epsilon$ one can use the full straight ray
$\theta=-\arg s$ from zero in (7), since $t_0+t$ stays in
the large charts there if $t_0$ was chosen sufficiently large.
The integral is $O(1/|s|)$ uniformly by exponential decay
on the ray. Hence $H(s)/s=O(|s|^{-2})$. Invert the Laplace
transform first on a vertical line far to the right for real
$y>0$. Move the line to the arc $|s|=a''$, $a<a''<a'$,
$|\arg s|\le\pi/2+\epsilon$, with its two outward rays at
the endpoint angles. The horizontal connections at large
imaginary parts have vanishing integrals by the inverse-square
bound and $\Re s$ bounded above. The new integral continues
to $|\arg y|<\epsilon/2$ and is bounded by $C e^{a''|y|}$
there. Cauchy's estimate gives (6) on a smaller sector.

Apply this estimate with $x,y$ interchanged at the **outer**
curve in (5). In the normalized coordinates the horizontal
plane factor in (2) is $e^{\lambda x}$ with
$\lambda=-\eta s_0/p$. The Laplace transform of a shifted
horizontal trace multiplied by $s$ has a genuine pole at
$s=\lambda$. In fact the exponential contributes a nonzero
multiple of $s/(s-\lambda)$, and the remainder continues
holomorphically on the logarithmic cover of $s\ne0$ by
rotating the terminal integration ray, using (2).
The outer estimate with $a=1$ therefore gives
$$
                           0<|\lambda|\le1.                         \tag{9}
$$
At the **inner** curve use (6) with $a=\rho$. Choose and fix
$\rho<a'<1$. Translate both coordinates to the inner point
$(x_1(t_0),t_0)$, and keep the names $x,y,U$ for the translated
variables. We have $U(0,0)=0$ and
$$
\begin{aligned}
 U(x,0)&=A_1(e^{\lambda x}-1)+u_0(x),\qquad A_1\ne0,\qquad
                       |u_0(x)|\le C e^{C\sqrt{|x|}},\\
 U(0,y)&=h(y),\qquad |h(y)|+|h'(y)|\le C e^{a'|y|}.
\end{aligned}                                                       \tag{10}
$$
The first bound is for all bounded intervals of terminal arguments,
the second near the positive axis. Moreover $H(s)$ from the
inner point is holomorphic on the log cover of $|s|>\rho$.
These estimates also hold on the opposite determination obtained
by changing $s_0$ to $-s_0$ after half a turn. Then $\lambda$ changes
sign. We can use a different fixed translation there.

## 3. The outer curve cannot have fractional powers

On the translated outer curve introduce
$$
 R=2\sqrt{xy},\qquad q=\tfrac12\log(x/y),\qquad
 x=R e^q/2,\qquad y=R e^{-q}/2 .
$$
Choose the branch with $q\to0$. The convergent expansion at
infinity in (3) gives a convergent series for $q$ in $R^{-1/d_0}$
by analytic inversion in the small parameter. We may take
$R\to+\infty$ on either of the two determinations just described.

The calculation below adapts the Gaussian expansion of the
[unequal-order test](../scratchpad2/unequal-track-laplace-test.md)
to the strict bound $a'<1$. We give the details of how the
two estimates in (10) enter. First suppose $\lambda\ne1$ on the
determination under consideration. Set
$$
 M(t)=H(t)+\int_0^\infty e^{-v/t}u_0'(v)\,dv
                   +\frac{A_1\lambda t}{1-\lambda t}.
 \tag{11}
$$
This is holomorphic near $t=1$ and is **not identically zero**.
The integral continues along every path avoiding zero by rotation
and (10). The last term has a pole at $1/\lambda$, where the
first term continues holomorphically by (9) and $\rho<1$.

For some fixed small $\theta_0>0$ and $c>0$, the zero on the
outer curve gives
$$
 \sqrt{\frac R{2\pi}}\int_{-\theta_0}^{\theta_0}
 e^{-R(1-\cos\theta)} M(e^{q+i\theta})\,d\theta=O(e^{-cR}).
 \tag{12}
$$
Indeed the solution with the two traces in (10) is the sum of
$$
 \int_0^y J(x(y-v))h'(v)\,dv,\qquad
 \int_0^x J((x-v)y)u_0'(v)\,dv,\qquad
 \frac{A_1}{2\pi i}\oint
  e^{ty+x/t}\frac{\lambda t}{1-\lambda t}\frac{dt}{t}.             \tag{13}
$$
Use a positively oriented circle of radius less than $1/|\lambda|$
in the last term. The formulas follow by differentiation and
the two traces, or by multiplying the series.

For the first two terms use
$J(xy)=(2\pi i)^{-1}\oint e^{ty+x/t}\,dt/t$ on
$t=e^{q+i\theta}$, $-\pi\le\theta\le\pi$. The unshifted
exponent is $R\cos\theta$. On the central interval the paths
in $v$ can be extended to infinity along the rays through
$y,x$, respectively. For $v$ equal to a real multiple
$u\ge1$ of either endpoint the real part of the subtracted
exponent is $uR\cos\theta/2$. It dominates the costs in (10)
since $\cos\theta_0>a'$ and $q=o(1)$. The extended integrals
give the first two terms of (11) by rotating these short angular
changes back to positive rays. For $0\le u\le1$, outside that
central interval, after removing $e^R$ the logarithmic bound
divided by $R$ for the first integrand is
$$
 (1-u/2)\cos\theta-1+u a'/2+o(1).
$$
This is strictly negative uniformly by checking $u=0,1$.
The second integrand has the same estimate with $a'=0$.
These estimates absorb the factors from the path lengths.
For the last term of (13) deform to the same circle. If
$|\lambda|=1$ and $\lambda\ne1$, detour a fixed small distance
inward near $1/\lambda$ to keep the pole outside. There is
strict exponential loss on that detour since
$\Re(\lambda+1/\lambda)<2$. This proves (12).

Let $j$ be the finite vanishing order of $M(e^q)$ at $q=0$.
Write $d=R^{-1/2}$. Equation (12) implies that either $q$ has
only integer powers of $1/R$, or
$$
                 q=b d+O(d^2),\qquad b\in\mathbb R\setminus\{0\}.
 \tag{14}
$$
Here are details. With $v=2\sin(\theta/2)$ the integrand is
Gaussian times an analytic amplitude in $q,v$. Taylor expansion
on a small fixed interval and the Gaussian tail estimate give
an expansion to every fixed order, with uniform remainder near
$q=0$. Its formal series uses only even powers of $d$. Its
lowest homogeneous part in $q,d$ is a nonzero constant times
$$
 \sum_{l=0}^{\lfloor j/2\rfloor}
 \frac{j!(-1/2)^l}{l!(j-2l)!}\,q^{j-2l}d^{2l}.
$$
Indeed it comes from the Gaussian mean of $(q+i v)^j$ at
variance $d^2$. At $d=1$ this is the monic Hermite polynomial,
with simple real roots by orthogonality for the positive
Gaussian weight. Orthogonality follows by integrating its
Rodrigues formula by parts, and fewer than $j$ real sign
changes would contradict orthogonality against the product
of the corresponding linear factors.

After substitution of the convergent fractional series for $q$
every coefficient must vanish by (12). If $j=0$ this is already
impossible. Otherwise $q/d$ stays bounded by the leading
homogeneous part, and its limit is one of the simple roots.
After division by $d^j$ the simple root recursively determines
$q/d$ as a series in ordinary powers of $d$, unique also among
fractional series by the first differing coefficient. When
the root is zero, replacing $d$ by $-d$ leaves the original
equation unchanged with the same limiting root. Thus $q$ is
even in $d$, proving the first alternative. The other roots
give (14).

If $\lambda\ne\pm1$, apply this conclusion on both opposite
determinations. A half turn in the original $R$ coordinate
multiplies the nonzero coefficient in (14) by $i$ or $-i$.
Changing both coordinate signs restores the asymptotically
positive $R$ convention and does not change their ratio.
The new translations only change $q$ by $O(1/R)$ and $R$
by $O(1)$. Thus (14) cannot hold on both determinations or
on just one of them. We obtain an ordinary series in $1/R$.
It converges because the initial fractional series converges.
Inverting $y=R e^{-q}/2$ now gives
$x_2(y)=y+\delta(1/y)$ with $\delta$ holomorphic at zero,
also after undoing the translations.

This implies the germ of $F$ at the center is an ordinary
simple pole. Indeed on the outer curve $x$ is a nonzero
constant times $F(e^{z+2L})$, which has a simple pole and
an ordinary inverse near infinity in $e^z$. Hence $e^z$ is
meromorphic with a simple pole in $1/y$. Inverting once
more gives an ordinary Laurent series for $Q(z)$ in $e^{-z}$.
This case was excluded in
[Section 2 of the previous proof](two-levels-at-a-branched-center.md).

It remains to consider $\lambda=\pm1$. Choose the sign giving
$\lambda=1$. On the other determination the preceding Gaussian
argument applies with $\lambda=-1$. Thus on this one
$q=i b R^{-1/2}+O(R^{-1})$ for some real $b$, allowing zero.
For the first two integrals in (13) the same bounds give
$O(e^R/\sqrt R)$. In the last integral choose
$t=\exp((-c_0+i u)/\sqrt R)$ with $c_0>0$ fixed and
$|u|\le\pi\sqrt R$. After division by $A_1 e^R$ its limit is
$$
 \frac1{2\pi}\int_{\mathbb R}
       \frac{\exp((-c_0+i u-i b)^2/2)}{c_0-i u}\,du
    =\frac1{\sqrt{2\pi}}\int_0^\infty e^{-v^2/2+i b v}\,dv .
 \tag{15}
$$
Indeed the phase is $R\cosh(\log t-q)$ and its real part
minus $R$ is bounded by $C-c_1 u^2$ by the cosine bound.
Also $\sqrt R|1-t|$ is bounded below. These give dominated
convergence. For the equality insert
$1/(c_0-i u)=\int_0^\infty e^{-v(c_0-i u)}\,dv$ and integrate
the Gaussian. The real part of the right side is
$\tfrac12 e^{-b^2/2}>0$. The last term therefore cannot be
canceled by the first two. This contradicts the outer zero
and proves (1).

## 4. Outcome and scope

The estimate of the normal derivative uses the two zero curves
together. Integrating its absolute value directly in the trace
formula would lose the sharp constant. Formula (7) and rotation
of its ray recover that constant and produce the strict gap
$\rho<1$ needed for (12). The argument uses both determinations
of the same continued field. It requires no second measurement.

The [numerical checks](check_algebraic_levels.py) test the
zero-curve integral against an exact solution, the rotation
in (7) for a square-root correction, and both parts of (15).
At 42 decimal digits all absolute errors were below $10^{-24}$.
They test identities only and are unnecessary for the proof.

The theorem assumes that the boundaries are levels of **one**
exterior map. Two unrelated algebraic boundaries need not
have this property. The argument also leaves arbitrary common
exterior components and general pairs of sound-soft obstacles
outside its scope.

# A continued annulus needs no growth bound

Let $K,W$ be bounded Jordan domains in the plane with $\overline K\subset W$. Allow the same finite collection $A$ of separated bounded Jordan domains outside $\overline W$ on both sides, with positive gaps, or take $A$ empty. Assume $A\cup K$ and $A\cup W$ are admissible sound-soft obstacles with $C^2$ walls and connected exteriors.

**Theorem.** Suppose a conformal map
$$
            F:\{a<|t|<1\}\longrightarrow W\setminus\overline K
$$
takes the inner circle to $\partial K$, is regular and one-to-one on a neighborhood of the closed annulus, and extends holomorphically to $\mathbb C^*=\mathbb C\setminus\{0\}$. Then
$$
       u^\infty_{A\cup K}(\,\cdot\,,d)
       \ne u^\infty_{A\cup W}(\,\cdot\,,d)
                \qquad(k>0,\ d\in S^1).
$$
There is no growth condition at either end and no injectivity condition on the continuation away from the indicated neighborhood. In particular **each** member of any prescribed pair of waves distinguishes these obstacles. The outer radius has only been normalized by scaling the parameter.

For example take $F(t)=t+\epsilon(\exp(\exp t)+\exp(\exp(1/t)))$ for sufficiently small nonzero real $\epsilon$. On a slightly larger closed annulus the divided difference of the perturbing function is bounded, including the diagonal. This gives regularity and injectivity. Along the positive real axis neither end satisfies the [previous finite growth bound](finite-growth-at-both-ends-of-an-annulus.md).

The main step is a rigidity statement for two zero curves. The curves can intersect after a turn in the logarithmic coordinates. At such a meeting the two tangent directions must have the same ratio of absolute values. Comparing the two radii forces a meeting where these ratios differ unless the change of coordinates is linear in the logarithm.

## 1. The two curves and their allowable tangents

Assume equality for a single direction. Use [Sections 1 and 2 of the surface construction](one-component-of-a-continued-annulus.md). Its hypotheses are exactly those above. The proof first continues the total field pulled back to the annulus through both ends of the cylinder, using the two zero traces. Identifying local continuations that give the same physical field gives
$$
 F=H\circ G,\qquad G:\mathbb C^*\to\mathbb C^*,\quad
 H:\mathbb C^*\to\mathbb C,\qquad
 H(\xi)=c\xi+c_0+O(\xi^{-1})\quad(\xi\to\infty),\quad c\ne0,
 \tag{1}
$$
where both maps are holomorphic and $G$ has winding $m=0$ or $1$. Write
$$
 G(e^z)=\exp(\ell(z)),\qquad
 \ell(z)=c_*+mz+P(e^z)+Q(e^{-z}).                                   \tag{2}
$$
Indeed $G(t)t^{-m}$ has a single-valued holomorphic logarithm on $\mathbb C^*$. Its Laurent series gives entire $P,Q$ with $P(0)=Q(0)=0$.

Write $f^\#(z)=\overline{f(\bar z)}$ and $h(z)=H(e^z)$. By the [continuation in two logarithms](annulus-with-an-entire-positive-part.md), Section 1, the total field on the surface gives a nonzero entire function $\mathcal T$ of two variables with
$$
 \mathcal T_{ZY}=-(k^2/4)h'(Z)(h^\#)'(Y)\mathcal T,\qquad
 \mathcal T(Z+2\pi i,Y-2\pi i)=\mathcal T(Z,Y).                      \tag{3}
$$
Only the continuation of the field on the surface is used here. It requires holomorphy of $H$ on $\mathbb C^*$ and the real analytic field there supplied by (1). The equation and period follow on $Y=\bar Z$ and then everywhere. The plane wave plus an outgoing field cannot vanish identically. For $r=a,1$ put
$$
 \Gamma_r(s)=(U_r(s),V_r(s))=
       \big(\ell(\log r+s),\ell^\#(\log r-s)\big).
$$
We have
$$
        \mathcal T(\Gamma_r(s))=0,\qquad
        \Gamma_r(-w)=(V_r^\#(w),U_r^\#(w)).                         \tag{4}
$$
The first identity holds for imaginary $s$ by the zero boundary values and hence for every complex $s$. The second follows by substitution. In particular we have the simultaneous period in (3). We never assume a period in either coordinate separately.

At any zero of $\mathcal T$ its lowest nonzero homogeneous Taylor term has the form
$$
                       C_1(\Delta Z)^j+C_2(\Delta Y)^j,\qquad j\ge1.
$$
For $j\ge2$ compare terms of degree $j-2$ in (3). For $j=1$ this form is automatic. Each nonzero tangent $(b_1,b_2)$ to a parametrized zero through this point therefore satisfies $C_1 b_1^j+C_2 b_2^j=0$. Two such tangents $(b_1,b_2)$ and $(d_1,d_2)$ must satisfy
$$
                        |b_1 d_2|=|b_2 d_1|.                         \tag{5}
$$
This follows by taking the determinant and includes zero entries. It also applies at two points differing by an integer multiple of the period in (3), by translating the second germ. Critical points of $H$ do not affect (5).

## 2. An exact intersection from a local limit

Suppose for one of the two radii there are complex $s_j$, real $\lambda_j>0$, and real $M_j\to\infty$ such that locally uniformly for complex $u$,
$$
         \frac{\Gamma_r(s_j+u/\lambda_j)}{M_j}
                        \longrightarrow (A_1,A_2)e^u,\qquad
                  |A_1|\ne |A_2|.                                   \tag{6}
$$
This is impossible. To prove it choose positive integers $n_j$ with $2\pi n_j/M_j\to1$. Put $s=s_j+u/\lambda_j$, $w=\bar s_j+v/\lambda_j$ and solve the two equations
$$
 \frac1{M_j}
 \begin{pmatrix} U_r(s)-V_r^\#(w)\\ U_r^\#(w)-V_r(s)\end{pmatrix}
            =\frac{2\pi i n_j}{M_j}\binom{1}{1}.                    \tag{7}
$$
The sign in the second equation is reversed so that (4) gives $\Gamma_r(s)-\Gamma_r(-w)=(2\pi i n_j,-2\pi i n_j)$. By (6) the limiting equations are
$$
  \begin{pmatrix} A_1&-\overline{A_2}\\-A_2&\overline{A_1}\end{pmatrix}
       \binom{e^u}{e^v}=i\binom{1}{1}.
$$
The determinant $\Delta=|A_1|^2-|A_2|^2$ is nonzero and
$$
         e^u=i(\overline{A_1}+\overline{A_2})/\Delta,\qquad
         e^v=i(A_1+A_2)/\Delta
$$
are nonzero. Take any logarithms $u_0,v_0$ of these two numbers. The derivative of the limiting system at $(u_0,v_0)$ is invertible.

For clarity, subtract the right side of (7) to form a map $f_j$ and let $D$ be the limiting derivative there. On a sufficiently small fixed closed ball about $(u_0,v_0)$, the map $x\mapsto x-D^{-1} f_j(x)$ has derivative norm at most $1/2$ for large $j$, by local uniform convergence of the derivatives. It takes the center to within $o(1)$ of itself, so it maps the ball into itself. Its fixed point gives an exact solution tending to $(u_0,v_0)$.

Differentiate the two parametrizations $\Gamma_r(s)$ and $\Gamma_r(-w)$ with respect to $u$ and $v$ respectively, and divide by $M_j$. At these solutions the two tangents converge to
$$
                (A_1,A_2)e^{u_0},\qquad
                (\overline{A_2},\overline{A_1})e^{v_0}.
$$
Their two products in (5) tend in modulus to $|A_1|^2 |e^{u_0+v_0}|$ and $|A_2|^2 |e^{u_0+v_0}|$. These differ, contradicting (5) for large $j$. This proves the obstruction (6).

## 3. Choosing one of the two circles

Suppose at least one of $P,Q$ is nonzero. If both are polynomials, let $p\ge1$ be the highest degree present and let $P_p,Q_p$ be the corresponding coefficients, allowing one to vanish. Take $s_j=\log R_j$ with $R_j\to\infty$, $\lambda_j=p$ and $M_j=R_j^p$. Then
$$
            (A_1,A_2)=(P_p r^p,\overline{Q_p}r^{-p})
$$
in (6), since constants, linear terms in $s$ and lower powers disappear after division by $M_j$. Equal moduli are possible at at most one radius, proving the contradiction in this case.

Now assume at least one is transcendental. Compare the two entire functions
$$
 f_1(t)=P(t),\qquad f_2(t)=Q^\#(t/a),\qquad
 M(x)=\max_{\nu=1,2}\ \max_{|t|=e^x}|f_\nu(t)|,\qquad
 \phi(x)=\log M(x).                                                 \tag{8}
$$
The factor $1/a$ puts the two possible large terms on the same scale. The three-circles theorem gives convexity of $\phi$, and the Cauchy coefficient estimates give $\phi'_+(x)\to\infty$. We need points $x_j\to\infty$ and numbers $\lambda_j\to\infty$ with
$$
          \phi(x_j+t/\lambda_j)-\phi(x_j)\longrightarrow t          \tag{9}
$$
uniformly on every bounded real $t$-interval.

For large integers $n$ let $b_n$ be the first $x\ge0$ with $\phi'_+(x)\ge2^n$. Since $b_n\to\infty$, infinitely many intervals $[b_n,b_{n+1}]$ have length at least $2^{-n/2}$. Divide the middle half of each such interval into $\lfloor 2^{n/4}\rfloor$ equal subintervals. On the interior of one of them the variation of the right derivative is at most $2^n/\lfloor 2^{n/4}\rfloor$. Take its midpoint $x_j$ and $\lambda_j=\phi'_+(x_j)$. The distance from the midpoint to either endpoint times $\lambda_j$ tends to infinity, and the relative derivative variation tends to zero. Integration proves (9).

Set $M_j=M(x_j)$ and choose $T_j$ on $|t|=e^{x_j}$ and an index $\nu$ with $|f_\nu(T_j)|=M_j$. Pass to a subsequence with $\nu$ fixed and $f_\nu(T_j)/M_j\to\eta$, $|\eta|=1$. Then
$$
              f_\nu(T_j e^{u/\lambda_j})/M_j\longrightarrow\eta e^u
                     \quad\text{locally uniformly in }u.            \tag{10}
$$
Indeed (9) bounds these holomorphic functions on each compact set. Every subsequential limit has modulus at most $e^{\Re u}$ and value $\eta$ at zero. Multiplication by $e^{-u}$ and the maximum principle give (10). At the same time, for either index $\mu$,
$$
              f_\mu(aT_j e^{u/\lambda_j})/M_j\longrightarrow 0        \tag{11}
$$
locally uniformly. On each compact set the numerator is bounded by $M(x_j+\tfrac12\log a)$ for large $j$. The ratio tends to zero because the slopes of $\phi$ tend to infinity and $\tfrac12\log a<0$ is fixed.

Take $s_j$ to be a logarithm of $T_j$ with bounded imaginary part. For $s=s_j+u/\lambda_j$ the terms $c_*$, $m(\log r\pm s)$ and the entire functions evaluated at arguments tending to zero contribute $o(M_j)$, since $x_j=o(M_j)$. The two remaining terms in $\Gamma_r(s)$ are
$$
                (P(r e^s),\,Q^\#(e^s/r)).
$$
If $\nu=1$, choose $r=1$. These terms are $(f_1(e^s),f_2(a e^s))$. If $\nu=2$, choose $r=a$. They are $(f_1(a e^s),f_2(e^s))$. Thus (10) and (11) give (6) with $(\eta,0)$ or $(0,\eta)$, respectively. Even a tie for the maximum in (8) causes no problem. Both possibilities contradict Section 2.

## 4. Returning to the physical problem

We have proved $P=Q=0$. In fact Sections 2 and 3 required only a nonzero entire solution of a mixed derivative equation as in (3) with entire coefficient, its simultaneous period and the two identities (4). No far-field estimate entered the intersection argument.

By (2), $G(t)=e^{c_*}t^m$. The case $m=0$ makes $F$ constant. Hence $m=1$ and (1) gives
$$
                      F(t)=c e^{c_*} t+c_0+O(1/t)
                         \qquad (t\to\infty).
$$
In particular $F$ has a simple pole at infinity. The [theorem for a meromorphic end](two-zeros-at-an-essential-end.md) applies to this same $F$, the same obstacles and the same incident wave, and rules out equality. This final use of the physical scattering result is essential. For example a linear $\ell$ by itself gives parallel lines in (4), with no forced intersection. $\square$

**Checks and scope.** The [numerical checks](check_scaled_intersections.py) solve (7) and compare both sides of (5) for individual examples of (2). They test the signs, conjugations and scale choices. They do not assume these examples come from scattering data. The proof uses no numerical hypothesis.

Comparing $P$ and $Q^\#$ at the same argument can fail when they have identical growth. The factor $1/a$ in (8) ensures that at one of the two rims the other term is sampled at a strictly smaller radius. The argument still needs the continuation of the gap map to all of $\mathbb C^*$. A general analytic pair of walls only guarantees an annulus map on a neighborhood of the closed annulus. Neither arbitrary planar pairs nor higher-dimensional obstacles are covered.

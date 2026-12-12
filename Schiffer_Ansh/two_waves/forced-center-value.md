# The first wave forces the value of the second input at the center

Use the planar setup and the two reference inputs of
[the angular spread estimate](angular-spread-and-measured-error.md).
Here $p_j$ denotes the regular input in the central ball, including
the radiation from the common array in the smaller configuration.
The value $p_j(0)$ is well defined even though the center is inside
the central solid. It is **not** the value of the physical total field
inside the material.

Fix the crossing of angular orders $1,20$ with radii

$$
 a\approx19.9098813094657940,\qquad
 b\approx26.1975756078954376 .
$$

Take $p_1\to p_1^0$, $p_{20}\to p_{20}^0$ uniformly on the fixed
large disk, and the two walls tending to the circles in $C^2$.
Suppose the two complete patterns agree for each of the two waves.
Write $f=p_1-p_1^0$ and $f_m$ for its coefficient of
$J_{|m|}(r)e^{im\theta}$. Then

$$
 \delta_0 p_{20}(0)=C_{19} f_{-19}
             + C_{21}\overline{f_{21}} + o(\|f\|_X),
 \tag{1}
$$

with coefficients defined below satisfying the verified bounds

$$
 \begin{aligned}
 0<|\delta_0|&<0.01,\\
 214<19^2|C_{19}|&<215,\qquad
 309<21^2|C_{21}|<310 .
 \end{aligned}
 \tag{2}
$$

The error in (1) is bounded by $\|f\|_X$ times a quantity tending
to zero. There is **no relative rate assumption on $p_{20}-p_{20}^0$**.
In particular the other angular orders of the second input can have
much larger perturbations than those of the first input.

## 1. Derivation

Write $H_j=J_j+iY_j$ and take

$$
 Z_j(r)=\frac{Y_j(a)J_j(r)-J_j(a)Y_j(r)}{|H_j(a)|},
 \qquad q_{j,r}=Z'_j(r),\qquad
 \delta_m=\frac{J_m(b)}{H_m(b)}-\frac{J_m(a)}{H_m(a)}.
$$

Use the reference inputs with this choice of signs for $Z_j$.
For $m=19,21$ define the rows and the matrix

$$
 R_m=(q_{1,a}/H_m(a),-q_{1,b}/H_m(b)),\qquad
 L=\begin{pmatrix} R_{19}\\ \overline{R_{21}}\end{pmatrix}.
$$

In this note $L$ denotes the two-by-two matrix only. Put

$$
 (C_{19},C_{21})=
 (q_{20,a}/H_0(a),-q_{20,b}/H_0(b))
       L^{-1}\operatorname{diag}(\delta_{19},\overline{\delta_{21}}).
 \tag{3}
$$

For the first exact match the [moving-wall parametrization](two-prescribed-annulus.md)
applies with the scalar $g$ retained as in Section 3 of
[the angular spread proof](angular-spread-and-measured-error.md).
At $p_1^0$ the two walls are concentric circles for every $g$ near
$g_0$, by rotation equivariance. Their radii depend continuously on
$g$. Let $D_g(p_1,p_{20})$ be the difference of the central outgoing
corrections at the second input. Let $[D]_0$ denote the coefficient
of $H_0(r)$ on the reference observation circle. This is a bounded
linear functional on outgoing Cauchy pairs. Thus

$$
 [D_g(p_1^0,p_{20})]_0=\delta_0(g)p_{20}(0),
             \qquad \delta_0(g)\to\delta_0 .
$$

Subtract this value from the same expression at $p_1^0+f$. By
continuity of the first derivative in all parameters the difference
is the first variation in $f$ at $(p_1^0,p_{20}^0,g_0)$, plus
$o(\|f\|_X)$. No derivative in the second input or in $g$ is being
approximated.

To compute the variation let $h_{r,l}$ be the $l$-th Fourier
coefficient of the first variation of the radial graph at radius $r$.
For the first wave, the outgoing coefficient at order $1+l$ from
this wall is

$$
   -\frac{q_{1,r}h_{r,l}+J_{|1+l|}(r)f_{1+l}}{H_{|1+l|}(r)}.
$$

This follows by differentiating the zero trace of the reference
field $Z_1(r)e^{i\theta}$. Equate the two walls' coefficients for
$l=-20$ and the conjugates for $l=20$. The speeds are real, so

$$
 L\binom{h_{a,-20}}{h_{b,-20}}=
 \binom{\delta_{19} f_{-19}}
       {\overline{\delta_{21}}\ \overline{f_{21}}}.
$$

At fixed second input $p_{20}^0$ the outgoing variation of order zero
at $r$ is $-q_{20,r} h_{r,-20}/H_0(r)$. Consequently the variation of
the difference is minus the right side of (1) without the remainder.
Exact agreement requires $D_g(p_1,p_{20})=0$, since both auxiliary
responses then coincide for the second wave. As $\delta_0\ne0$ this
first gives $p_{20}(0)=O(\|f\|_X)$ and then allows replacement of
$\delta_0(g)$ by $\delta_0$ with the stated remainder. This proves
(1), including the case $f=0$.

## 2. A direct exclusion for narrow averages

Suppose the first local input satisfies

$$
 p_1=p_1^0+P_\alpha-\int P_{\alpha+s}\,dM(s)+o(\sigma),
 \quad
 B=\int\sin s\,dM,\quad V=\int(1-\cos s)\,dM,\quad
 \sigma=|B|+V>0 ,
$$

where $M$ is a probability measure supported on offsets tending
uniformly to zero. Then **exact equality for both waves requires**

$$
               \liminf\frac{|p_{20}(0)|}{\sigma}>300.
 \tag{4}
$$

In particular any second input tending to $p_{20}^0$ whose value at
zero is $o(\sigma)$ is excluded. This includes a second cancellation
by any average of plane waves of total mass one, up to errors of that
size at the center. No condition on the angular width of this second
average or the size of the array's return operator is needed.

Indeed $f=-B P'_\alpha-V P''_\alpha+o(\sigma)$ since the integral
of $|s|^3$ is $o(V)$ when $V>0$. For $m=19,21$ the magnitudes of
the two coefficients in (1) are
$m^2\sqrt{V^2+(B/m)^2}+o(\sigma)$ before multiplication by $C_m$.
By the reverse triangle inequality and (2),

$$
 \begin{aligned}
 |\delta_0 p_{20}(0)|
 &\ge (309-215\cdot21/19)\sqrt{V^2+(B/21)^2}+o(\sigma)\\
 &\ge \frac{309-215\cdot21/19}{\sqrt{442}}\,\sigma+o(\sigma).
 \end{aligned}
$$

The last coefficient exceeds $3.3$, giving (4). When $B=0$ the
first line can use $309-215=94$ in place of $309-215\cdot21/19$.
The numerical size refers to the stated normalization of the unit
radial modes and to the limit at the specified crossing.

## 3. Checking the constants

The [interval check](check_center_value.py) uses Python with
python-flint at 256 bits. For reproducibility put

$$
 g_j(x,y)=J_j(x)Y_j(y)-Y_j(x)J_j(y),\qquad G=(g_1,g_{20})^T .
$$

On the closed box of radius $10^{-20}$ in maximum norm centered at

$$
 z_0=(19.909881309465794021964404171612,
      26.197575607895437587958112828082),
$$

take $B_0=DG(z_0)^{-1}$. The check bounds the maximum norm of
$B_0G(z_0)$ by half the radius and the maximum absolute row sum of
$I-B_0DG$ by $0.1$ on the box. Thus $z\mapsto z-B_0G(z)$ maps the
box into itself contractively. Its unique fixed point is an exact
crossing. Interval min-max bounds for the radial operators locate
the order-one level between the first and third and the order-20
level below the second, as in the [annulus proof](two-prescribed-annulus.md).
The check verifies a nonzero determinant in (3) and encloses the
three magnitudes in (2) throughout the box. The two scaled moduli
are approximately $214.059$ and $309.947$.

**What worked and what remains.** No optimization over the other
Fourier coefficients of the second input can change (1) to first
order. The argument uses just one center value, so it also indicates
how a proposed construction could pass this test by changing that
value. Doing so would still leave the remaining angular equations.

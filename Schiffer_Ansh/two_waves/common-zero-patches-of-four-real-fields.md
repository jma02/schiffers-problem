# Common zero patches among the four real fields of two nonparallel waves

Let $D$ be a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior $E$ in $\mathbb R^n$, $n\ge2$. Take distinct nonopposite incident unit directions $d_1,d_2$ at a fixed $k>0$. Write
$$
 F=(\Re U_1,\Im U_1,\Re U_2,\Im U_2)
$$
for the real four-vector of the two physical total fields in $E$.

**Theorem.** There exists a real analytic scalar function $H$ on $E$, not identically zero, which vanishes on **every** relatively open $C^2$ hypersurface patch in $E$ where two independent real linear combinations of the four fields vanish. Equivalently on such a patch $F$ takes values in a fixed real two-dimensional plane through the origin in $\mathbb R^4$. This plane can be different on every patch.

Thus even though the possible coefficients are unrestricted, along a closed line segment in $E$ with $H$ nonzero somewhere on it there are only finitely many possible intersection points with all such patches combined. The theorem is used in the [six-solution finiteness proof](six-solutions-and-nonparallel-directions.md).

## 1. A necessary differential identity

Use the dimensionless coordinates
$$
       X=k(d_1+d_2)\cdot x/2,\qquad Y=k(d_1-d_2)\cdot x/2
$$
together with coordinates on the perpendicular complement. Write $\partial_X=b_X\cdot\nabla$ and $\partial_Y=b_Y\cdot\nabla$, so
$$
       b_X=\frac{d_1+d_2}{k(1+d_1\cdot d_2)},\qquad
       b_Y=\frac{d_1-d_2}{k(1-d_1\cdot d_2)} .
$$
Put $M=[F,F_X,F_Y,F_{XY}]$ with four columns and $\Delta_0=\det M$. For real variables $u,v$ form homogeneous quadratic polynomials by
$$
 \begin{pmatrix}A\\ B\\ C\\ Q\end{pmatrix}
   =\operatorname{adj}(M)(u^2 F_{XX}+2uv F_{XY}+v^2 F_{YY}).
$$
Here the adjugate is the matrix of cofactors transposed. Define a homogeneous quintic
$$
 \begin{split}
 R(u,v)={}&\Delta_0(u^2+v^2)(u\partial_X+v\partial_Y)Q(u,v)\\
           &-(-v B+u C)(-v\partial_u+u\partial_v)Q(u,v).
 \end{split}                                                        \tag{1}
$$
All coefficients are analytic, including where $\Delta_0=0$. Use
$$
                       H=\Delta_0\operatorname{Res}(Q,R),            \tag{2}
$$
where the homogeneous resultant can be defined as the determinant of $(g_4,g_1)\mapsto g_4 Q+g_1 R$ from pairs of homogeneous polynomials of degrees $4,1$ to homogeneous polynomials of degree $6$, in monomial bases. Both dimensions are seven. A common projective root makes the determinant zero by evaluation. If the forms have no common complex projective root the determinant is nonzero, since coprimality would force $Q$ to divide the linear $g_1$ in a kernel vector.

Consider a patch as in the theorem at a point where $\Delta_0\ne0$. The coordinate plane of $X,Y$ is transverse to the patch. Otherwise $F,F_X,F_Y$ there would all belong to the fixed two-plane. Intersect the patch with the coordinate plane and use arc length in its $X,Y$ coordinates. Write $(u,v)$ for its unit tangent and $\kappa(-v,u)$ for its acceleration. The vectors $F$ and $u F_X+v F_Y$ along the curve are independent and span the given two-plane. The second derivative along the curve must belong to that same span. Computing its last coordinate and its transverse coordinate in the frame $M$ gives
$$
              Q=0,\qquad \Delta_0\kappa=-(-vB+uC).
$$
Differentiate the first equality along the curve and use the second. This gives (1) equal to zero. This differentiation needs only the first derivative of the tangent. Hence (2) vanishes on the patch.

## 2. The identity fails at infinity

The incident field by itself would give an identically vanishing resultant. The first scattered term is needed. For calculating coordinates in the frame, use the four complex rows indexed by $\sigma,\tau=\pm1$, with entries
$$
       F_{++}=U_1,\quad F_{+-}=U_2,\quad
       F_{--}=\overline U_1,\quad F_{-+}=\overline U_2 .
$$
This is an invertible constant row operation. It does not change frame coordinates. The incident entries are $E_{\sigma\tau}=\exp(i(\sigma X+\tau Y))$. The incident frame $M_0$ has rows
$$
              E_{\sigma\tau}(1,i\sigma,i\tau,-\sigma\tau).
$$
It is uniformly invertible. Along a ray $x=r\theta$ let
$$
  \epsilon=r^{-(n-1)/2},\qquad
  \alpha=k\theta\cdot b_X,\qquad \beta=k\theta\cdot b_Y,\qquad
  W_{\sigma\tau}=\epsilon e^{i\sigma kr}a_{\sigma\tau}(\theta),
$$
where $a_{\sigma\tau}$ are the corresponding far-field coefficients, conjugated on the conjugate rows. The physical entries are $E_{\sigma\tau}+W_{\sigma\tau}+O(\epsilon/r)$. For the scattered parts the same expansion is valid through three derivatives, with leading factors $i\sigma\alpha$ per $X$ derivative and $i\sigma\beta$ per $Y$ derivative. This follows by differentiating the exterior layer representation. In particular $M$ is invertible for all large $r$.

Use subscripts $0,1,2,3$ for coordinates in $M$. Put
$$
     p=M^{-1}(F_{XX}+F),\qquad q=M^{-1}(F_{YY}+F).
$$
These are $O(\epsilon)$ together with their first derivatives since the corresponding incident terms vanish exactly. In particular
$$
 \frac{Q}{\Delta_0}=p_3 u^2+2uv+q_3 v^2,\qquad
 \frac{B}{\Delta_0}=p_1 u^2+q_1 v^2,\qquad
 \frac{C}{\Delta_0}=p_2 u^2+q_2 v^2 .                               \tag{3}
$$
There are just two projective roots of $Q$, with representatives $(1,O(\epsilon))$ and $(O(\epsilon),1)$. On these roots the derivative of the factor $\Delta_0$ in $Q$ makes no contribution. Substituting (3) into (1), the two values of $R/\Delta_0^2$ in the order just given are
$$
    \partial_X p_3-2p_2+O(\epsilon^2),\qquad
    \partial_Y q_3-2q_1+O(\epsilon^2).                              \tag{4}
$$
For example in the first expression the transverse coefficient is $p_2+O(\epsilon^2)$, and the angular derivative of $Q/\Delta_0$ is $2+O(\epsilon)$.

To calculate (4) to first order replace $M^{-1}$ by $M_0^{-1}$, with error $O(\epsilon^2)$ including first derivatives of the resulting coordinates. On a single row the weights for coordinates $1,2,3$ of the inverse are respectively
$$
           \frac{\sigma}{4i E_{\sigma\tau}},\qquad
           \frac{\tau}{4i E_{\sigma\tau}},\qquad
           -\frac{\sigma\tau}{4 E_{\sigma\tau}} .
$$
In particular the ratio of the weight for coordinate 2 to that for 3 is $i\sigma$, and for 1 to 3 it is $i\tau$. Consequently (4) becomes
$$
 \begin{aligned}
 &\sum_{\sigma,\tau}
    \frac{-\sigma\tau}{4}(1-\alpha^2)\,i\sigma(\alpha-3)
                      \frac{W_{\sigma\tau}}{E_{\sigma\tau}}+o(\epsilon),\\
 &\sum_{\sigma,\tau}
    \frac{-\sigma\tau}{4}(1-\beta^2)\,i(\sigma\beta-3\tau)
                      \frac{W_{\sigma\tau}}{E_{\sigma\tau}}+o(\epsilon).
 \end{aligned}                                                       \tag{5}
$$
Here differentiating the ratio in the first sum contributes $i(\sigma\alpha-\sigma)$ before the $-2p_2$ term. The second sum uses $i(\sigma\beta-\tau)$ before $-2q_1$.

Choose $\theta$ so the displayed scalar factors are nonzero and the four real frequencies
$$
                 \sigma k-(\sigma X(\theta)+\tau Y(\theta))
$$
are distinct, where $X,Y$ are the linear coordinates above. Exclude also the zero sets of the four amplitudes. This is possible since the frequency collisions and excluded scalar factors lie in finitely many proper hyperplane sections of the sphere, and each far field is analytic and not identically zero. Zero scattering would force an incident plane wave to vanish on the wall.

After division by $\epsilon$ the leading sums in (5) are nonzero trigonometric polynomials in $r$. Their product is not identically zero, hence is bounded away from zero along some sequence tending to infinity by its positive mean square. The errors tend to zero on this sequence. Thus neither root of $Q$ is a root of $R$ there, which proves $H\not\equiv0$.

**What worked.** The second derivative along a patch determines two possible tangents and the required curvature for each. The first radiation term makes both curvature conditions fail at some distant points. Analyticity then gives one equation for every possible patch.

**Where this stops.** A single vanishing linear combination does not force the two-plane condition. For opposite incident directions the incident frame is singular and the calculation (3)–(5) cannot be used in that form.

[Checks](check_six_solutions.py) compare the leading expressions with the exact directional calculation on plane-wave perturbations and test the two types of planes used at infinity.

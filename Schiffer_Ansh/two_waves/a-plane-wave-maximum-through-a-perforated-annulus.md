# A plane-wave maximum through a perforated annulus

Scale lengths by the wavenumber, so $k=1$. This first result concerns a real solution in the plane. The incident wave and the circles do not have to arise from an inverse problem.

**Theorem 1.** Fix $34\le s<R$ with $R\log(R/s)\le 2.49$. This includes $0<R-s\le 2.4$. In $s<|x|<R$ remove any finite number of smooth closed holes strictly inside the annulus. Let $v$ be a real solution of $(\Delta+1)v=0$ in the remaining region with zero data on the holes. For
$$
                       P(x)=\cos(d\cdot x+\beta),\qquad |d|=1,
$$
there is a constant $\epsilon(s,R)>0$ such that
$$
  \|v\|_{C(S_s)}+\|v-P\|_{C^2(S_R)}
                  +\|\partial_r(v-P)\|_{C(S_R)}\ge\epsilon(s,R).    \tag{1}
$$
Here $S_t$ is the circle of radius $t$ about zero. We assume the indicated classical boundary data and continuity up to the holes. The bound is uniform in the phase, direction and holes. In particular no minimum width of the fluid at either circle is required.

The test uses one point at which $P=1$, close to a point where $d$ is tangent to the circle. The outward derivative there is zero. If the inner value is small, comparison forces the derivative at that point to be strictly positive in the limit.

## 1. Comparison on a strip

Suppose (1) fails along a sequence. Rotate the coordinates and pass to a phase limit so that the limiting outer data are those of $P$ above. Pick a point on $S_R$ where $d\cdot x+\beta$ is a multiple of $\pi$ and $|d\cdot x|\le\pi/2$. Change the overall sign if necessary to obtain $P=1$ there. Use the angle $\theta_0$ of this point and coordinates
$$
             z=R(\theta-\theta_0),\qquad y=R\log(R/r),\qquad
             H_0=R\log(R/s),\qquad H=2.49 .
$$
The first variable has period $2\pi R$. In these coordinates
$$
      -v_{zz}-v_{yy}=e^{-2y/R}v,\qquad \partial_r v|_{r=R}=-v_y|_{y=0}.
$$
The claim about thickness follows since $(s+D)\log(1+D/s)$ increases in $D$ and decreases in $s$. At $D=2.4,s=34$ it is less than $H$.

For periodic nonnegative data $f$, let $W_f$ solve
$$
       -W_{zz}-W_{yy}=W,\qquad W(z,0)=f(z),\quad W(z,H)=0 .
$$
The vertical Dirichlet inequality has constant $\pi^2/H^2>1$, giving uniqueness, existence by the coercive energy form, and nonnegativity by testing the negative part. Use this with
$$
             f_n(z)=\max\{v_n(z,0),0\},\qquad
             e_n=\|v_n\|_{C(S_s)}/\sin H_0 .
$$
In the perforated strip of height $H_0$ we have
$$
                         v_n\le W_{f_n}+e_n\sin y .
$$
Indeed the right side is nonnegative and is a supersolution since $e^{-2y/R}\le1$. It dominates the values on both edges and on the holes. The same vertical inequality on zero extensions proves comparison. At $(0,0)$ there is equality for large $n$ since $v_n(0,0)\to1$. Taking the one-sided derivative gives
$$
               \partial_r v_n(0,0)\ \ge\ \Lambda f_n(0)-e_n,
                      \qquad \Lambda f=-\partial_y W_f|_{y=0}.      \tag{2}
$$
The left side tends to zero and $e_n\to0$.

## 2. A positive lower bound at the maximum

Write $\alpha_j=j\pi/H$ and $\lambda_j=\sqrt{\alpha_j^2-1}$ for $j\ge1$. Use the periodic extension of $f$ to the line. Then
$$
 \Lambda f(0)=\cot H\, f(0)+
 \sum_{j=1}^\infty \frac{\alpha_j^2}{H\lambda_j}
     \int_0^\infty e^{-\lambda_j z}
          [2 f(0)-f(z)-f(-z)]\,dz .                               \tag{3}
$$
For a Fourier frequency $\xi$ the multiplier on the strip is $q\coth(qH)$ with $q^2=\xi^2-1$, using the continuous value at zero. Its difference from the constant-mode multiplier $\cot H$ is
$$
                 \frac2H\sum_{j\ge1}
                 \frac{\alpha_j^2}{\lambda_j^2}
                    \frac{\xi^2}{\xi^2+\lambda_j^2}.
$$
For example, subtract the vertical solution at frequency zero from the one at frequency $\xi$. Their difference has zero endpoint values. The sine coefficient of the zero-frequency solution $\sin(H-y)/\sin H$ is $2\alpha_j/(H\lambda_j^2)$ by integration by parts. Multiply this coefficient by $-\xi^2/(\xi^2+\lambda_j^2)$ to obtain that of the difference, and differentiate at zero. Integration of the exponential against $1-\cos(\xi z)$ gives (3).

The formula extends from smooth data to Lipschitz data smooth near zero by periodic smoothing. Indeed, the second difference in (3) is $O(z^2)$ locally, and bounded globally, giving a summable $O(j^{-2})$ tail. The solutions converge uniformly by comparison with a multiple of $\sin(H-y)/\sin H$, and their derivatives at zero converge by local boundary estimates. The same argument in (3) gives $\Lambda f_n(0)\to\Lambda f(0)$ where $f=P_+$ on the outer circle. We have uniform local $C^2$ bounds and uniform convergence. Only the local second difference and global value bounds are needed for passage in (3).

Now $f(0)=1$ and every integral in (3) is nonnegative. Set $c=0.99$. Orient $z$ so the phase difference at the selected point is increasing. Its derivative has modulus at most one. For $|z|\le\pi/(2c)$ the derivative is at least
$$
                \cos\big(\arcsin(\pi/(2R))+\pi/(2cR)\big)>c
$$
since $R\ge34$. The derivative stays positive up to $|z|=3\pi/2$ by the same angle bound with $3\pi/(2R)$ in the second term. Consequently for either sign,
$$
 \begin{array}{ll}
   f(\pm z)\le\cos(cz),& 0\le z\le\pi/(2c),\\
   f(\pm z)=0,&\pi/(2c)\le z\le 3\pi/2 .
 \end{array}
$$
In the second interval the absolute phase difference lies between $\pi/2$ and $3\pi/2$. Drop all later integration and keep only 120 terms. Thus
$$
 \Lambda f(0)\ge\cot H+
 \sum_{j=1}^{120}\frac{2\alpha_j^2}{H\lambda_j}
   \left(\frac{1-e^{-3\pi\lambda_j/2}}{\lambda_j}
    -\frac{\lambda_j+c e^{-\pi\lambda_j/(2c)}}{\lambda_j^2+c^2}\right)
                      >\frac4{1000}.                              \tag{4}
$$
The [rational check](check_grazing_maximum.py) bounds $\pi$ by arctangent series, each square root by integer squaring, $\cot H$ by sine and cosine series and $e^{-t}$ from above by the reciprocal of the degree 16 Taylor sum of $e^t$ for $t>0$. The positive lower bound contradicts (2), proving Theorem 1. $\square$

## 3. Application to the two prescribed waves

**Theorem 2.** In the setting of [no early contact](no-early-contact-on-any-ray.md), let $a,b$ be the planar crossing radii of orders 1 and 20, $p=b^2/a$, and assume that the common material is contained in $|x|\le p+2.4$. If both complex patterns agree between the two configurations, **each** of the two measured patterns has supremum norm bounded away from zero along the sequence. This holds for varying distinct prescribed directions, even if they are exactly opposite.

In particular every Hausdorff limit of the common material contains the entire circle $S_p$ and misses the open disk $B_p$. For each fixed $L>p+2.4$,
$$
  \sup_{\substack{\|u\|_{H^1(B_L)}\le1\\ u=0\ {\rm a.e.\ on}\ C_n}}
                        \|u\|_{L^2(S_p)}\longrightarrow0 .          \tag{5}
$$
Here $C_n$ denotes the common material. The central solids converge as radial graphs in $C^2$ to the circles of radii $a,b$, the material has fixed positive clearance from $S_b$ on its outside and the sound-soft configurations have connected exteriors, as in the linked result.

**Proof.** Suppose one measured pattern tends uniformly to zero on a subsequence. For that incidence take the total field $U_n$ for the smaller configuration. After extraction its Cauchy data on any fixed circle strictly outside the enclosing disk converge smoothly to those of a plane wave. This follows from [exterior compactness](doubling-through-perforated-disks.md), Theorem 1 and its discussion, and Rellich uniqueness for the limit. Equivalently every scattered Fourier coefficient on the fixed circle tends to zero from its outgoing Hankel representation and the far field.

Take $s<p$ close enough to $p$ and $R>p+2.4$ sufficiently close to $p+2.4$ that $s>34$ and $R\log(R/s)<2.49$. This is possible by the strict inequality in Section 1. By [no early contact](no-early-contact-on-any-ray.md) all common material lies strictly between these circles for large $n$. The norm of the smallest real combination
$$
        \min_{|\zeta|=1}\|\Re(\zeta U_n)\|_{L^2(\operatorname{int}W_n\setminus K_n)}
                                                                    \tag{6}
$$
must tend to zero. Otherwise take a subsequence where it stays bounded below. The two real rows $\Re U_n,\Im U_n$ then give a two-dimensional space bounded on every fixed disk relative to the gap norm, as follows.

Normalize any combination with $|\zeta|=1$ by its gap norm. The fields are bounded in the gap in $L^2$, and on $S_s$ in supremum by the compact convergence of the two gap-normalized rows in Section 1 of the no-early-contact proof. That convergence holds on the whole fixed circle now that there is no limiting material before $p$. The $L^2$ bound inside $S_s$ follows by the same convergence on the closed collar from the outer gap edge to $S_s$, the gap norm itself and zero extension on $K_n$. On and beyond $S_R$ the exterior bounds apply since the normalizing divisors are bounded below. In the intervening band, compare both signs to a fixed multiple of
$$
                         \cos(y-H_0/2).
$$
This function is strictly positive on the strip and is a supersolution just as in Section 1. Thus the bound extends throughout the band, independently of the holes and the combination. This contradicts [Theorem 2 on two bounded fields](two-bounded-fields-exclude-the-critical-circle.md), which uses both exact matches.

Choose minimizers in (6) and pass to a limit of the phases. For $v_n=\Re(\zeta_n U_n)$ we now have $\|v_n\|_{C(S_s)}\to0$ by the same compact convergence after gap normalization. On $S_R$ we have the limiting Cauchy data of a real plane wave of unit amplitude. Theorem 1 is a contradiction. This proves the asserted lower bounds for either incidence. The conclusions about the circle and (5) follow by subsequences from no early contact and [Theorem 1 on critical traces](vanishing-traces-on-the-critical-circle.md). $\square$

**What worked.** The comparison keeps the tangential oscillation of the positive part of the boundary values. The constant Fourier mode alone would give a negative derivative at this width. A single small real combination suffices, so no bound on the other combination is needed.

**Limit.** This rules out the disappearance of a measured pattern in this band. A match with nonzero patterns and material forcing (5) is a separate possibility. The derivative argument needs a strip narrower than $\pi$ and the explicit positive estimate (4) uses the stated smaller width.

# A buried competitor must amplify the field or vary rapidly on its front wall

Fix a bounded strictly convex planar sound-soft host $D$ with real analytic boundary of strictly positive curvature. Fix an incident direction $d$ and choose a unit vector $b$ perpendicular to $d$. Let $\overline D\subset B(0,R)$, $R\ge1$. Suppose $k\to\infty$ and the admissible sound-soft obstacles $K=K_k$ are strictly buried in $D$ and give exactly its far field for the incident plane $e^{ikd\cdot x}$. They need not be convex, connected, or free of trapping.

Assume that at a most upstream point the first wall along the direction $d$ is a single graph over a fixed transverse width. More precisely for some $0<a\le R$, writing $s_k$ for the transverse coordinate of that point, the first point of $\overline K$ on the line $(s_k+t)b+\mathbb R d$ in the direction $+d$ is
$$
       q_k(t)=(s_k+t)b+f_k(t)d,\qquad |t|\le a,
       \qquad f_k(0)=\min_{\overline K} x\cdot d,\quad |f'_k|\le\delta .
                                                                    \tag{1}
$$
Take $\delta>0$ sufficiently small depending only on $D,d$. The graphs are $C^2$ individually. All other material behind this first graph is unrestricted. Let $U_K$ be the physical total field and set
$$
    M_k=1+\left(\int_{B(0,20R)\setminus\overline K}
              |U_K|^2+k^{-2}|\nabla U_K|^2\,dx\right)^{1/2},
       \qquad l_k=(\log k/k)^{2/3}.
$$

**Theorem.** Under these hypotheses
$$
       \frac{M_k\big(1+\int_{-a}^a |f_k''(s)|\,ds\big)}
                     {k^{1/3}(\log k)^{2/3}}
                          \longrightarrow\infty .                  \tag{2}
$$
In fact, for $I=[-a/16,a/16]$ define
$$
 \begin{split}
   E_k(t)&=\sup_{|t+z|\le a}
     \frac{k\,|f_k(t+z)-f_k(t)-zf'_k(t)|}{(1+k|z|)^4},\\
   A_k&= k^{-1}+\int_I E_k(t)\,dt .
 \end{split}
$$
Then
$$
                              M_k A_k/l_k\longrightarrow\infty .    \tag{3}
$$
The quantity $E_k$ measures how far the graph lies from its tangent on the scale of one inverse wavenumber. It requires no bound on the second derivative.

**Consequences for two prescribed opposite waves.** For a fixed smooth strictly convex planar host of positive curvature at high frequency, [the smooth host theorem](two-waves-for-smooth-nonanalytic-convex-hosts.md) reduces every different matching rival to the hypotheses on $D$ and strict burial above. Thus (2)–(3) hold separately at both ends whenever the respective front graphs exist. The estimates use the total field of the corresponding incidence. In particular:

* If $K$ is star-shaped about any interior point, $M_k$ is bounded independently of the star center and the inradius by the star-shaped estimate with a fixed cutoff, as in [the convex rival proof, Section 1](one-wave-against-all-convex-planar-rivals.md). Even at **one** end, (1) with $\int |f_k''|=O(k^{1/3}(\log k)^{2/3})$ rules out a different rival along such a sequence.
* A uniform $C^{1,2/3}$ bound on the front graph of fixed width at one end also rules out these star-shaped rivals. One can shrink the width by a fixed factor to ensure (1) since $f'_k(0)=0$. For general rivals with that bound (3) forces $M_k/(\log k)^{2/3}\to\infty$.
* A bounded total absolute curvature on the patch forces $M_k/(k^{1/3}(\log k)^{2/3})\to\infty$ under (1), since $|f_k''|\,dt=(1+(f'_k)^2)|\kappa_K|\,ds$ on a graph. Thus even several other components and arbitrarily complicated geometry behind a front of this kind would require substantial growth of the field.

For these deductions, a $C^{1,\alpha}$ bound for $0<\alpha\le1$ gives $E_k\le C k^{-\alpha}$. Also
$$
                 A_k\le\frac{C}{k}\left(1+\int_{-a}^a|f_k''|\right)
                                                                    \tag{4}
$$
by Taylor's integral formula. Indeed, for a displacement $z$ the remainder is at most $|z|\int_{|u-t|\le |z|}|f_k''(u)|\,du$ over the graph interval. After multiplying by the weight in $E_k$, bound its integral kernel by $(1+k|u-t|)^{-3}$ and integrate in $t$. Thus (3) implies (2).

## 1. Testing from a line above the obstacles

Assume along a subsequence that $M_k A_k\le C l_k$. In particular $M_k\le C k l_k$ is polynomially bounded. Write $Q_K=\partial_{\nu_K}U_K$. On the middle part of the front we have
$$
             \int_{-3a/4}^{3a/4}|Q_K(q_k(t))|^2\,dt
                                   \le C k^2 M_k^2.                 \tag{5}
$$
Use the part of the fluid upstream of the graph, with a smooth cutoff inside the transverse interval and equal to one over the indicated arc. It can be cut off longitudinally outside $[-2R,2R]$. Integrate the divergence of
$$
       2\Re((Z\cdot\nabla\overline{U_K})\nabla U_K)
                         +Z(k^2|U_K|^2-|\nabla U_K|^2)
$$
times this nonnegative cutoff, with constant $Z=-d$. The uncut divergence vanishes. The graph flux is $-(Z\cdot\nu_K)|Q_K|^2$ with $Z\cdot\nu_K$ bounded below, and cutoff terms cost $C k^2 M_k^2$. This proves (5), irrespective of how thin the solid is behind that graph.

Let $P_k(t)$ be the centered maximal average at $t$ of $|Q_K(q_k(\cdot))|/k$ on the indicated middle interval, set to zero outside the interval before taking averages. By the maximal inequality and (5), $\|P_k\|_{L^2(I)}\le C M_k$. The nonnegative functions
$$
                   B_k(t)=E_k(t)/A_k+P_k(t)/M_k                    \tag{6}
$$
have uniformly bounded integrals over $I$. In particular $\liminf B_k(t)<\infty$ for almost every $t$.

At any such $t$ use any subsequence with $B_k(t)$ bounded. Center coordinates at $q=q_k(t)$ with $X$ along the unit tangent $T$ in the increasing graph direction and $Y$ along the outward normal $n$. Write $\gamma(\xi)=\sqrt{1-\xi^2}$. Take a fixed smooth cutoff $\chi$ supported in $|\xi|<1/10$ and equal to one near a subsequential limit of $d\cdot T$. We may shrink its support about that limit. Take $\delta<1/100$. Use
$$
     \Phi(X,Y)=\frac{1}{2\pi}\int
           \chi(\xi)e^{-ik\xi X}\frac{\sin(k\gamma(\xi)Y)}{\gamma(\xi)}
                                                              \,d\xi .
$$
Its value vanishes at $Y=0$. On $|Y|\le 2|X|$ we have
$$
       |\Phi(X,Y)|\le C_N k|Y|(1+k|X|)^{-N},\qquad
       |\nabla\Phi(X,Y)|\le C_N k(1+k|X|)^{-N},                      \tag{7}
$$
by integration by parts in $\xi$ followed by integration from zero in $Y$.

Let $H=5R$. Define the line integral
$$
     L_k(t)=\int_{\mathbb R}
         (U_D\,\partial_Y\Phi-\Phi\,\partial_Y U_D)(X,H)\,dX .
$$
This line lies above both obstacles. We claim that
$$
                       |L_k(t)|\le C P_k(t)E_k(t)+O(k^{-2})
                                          =O_t(l_k).                 \tag{8}
$$
Here all evaluations of $U_D$ use the moving frame. The same integral uses $U_K$ by equality of far fields and Rellich's lemma.

To verify the claim consider the upstream fluid up to this line and use Green's identity with a cutoff of $\Phi$ in $X$. The following explicit choice describes its support. Put $L=a/16$. In the moving coordinates the front graph $Y=g(X)$ exists at least for $|X|\le 4L$, with $g(0)=g'(0)=0$, $|g'|\le 3\delta$, by (1). For $Y\le0$ use a cutoff equal to one at $|X|\le L$ and zero at $|X|\ge2L$. For $Y>0$ expand these widths so the inner one is at least $Y/2$ and the outer one at most $2L+Y$. For instance use inner width $L+\theta(Y)/2$ and twice this as outer width, smoothing the positive part to a function $\theta$ zero on $Y\le0$ and between $\max(0,Y-L)$ and $Y$ for $Y>0$. On the side transition $|Y|\le 2|X|$ within the fluid above the graph. For $Y\le 2L$ the support used above the graph is within the graph chart. For $Y\ge2L$ the entire cutoff support is upstream of the global minimum in (1), since
$$
    (q+XT+Yn)\cdot d
        \le f_k(0)+\delta L+\delta(2L+Y)-\sqrt{1-\delta^2}\,Y
        < f_k(0).
$$
Thus there is no obstruction on the sides of this expanding region. Equivalently integrate in the part $g(X)<Y<2L$ of the local chart and then above $2L$ with the expanding cutoff. All side errors are $O(k^{-N})$ for any fixed $N$ by (7), the fixed lower bound on $|X|$ on the transitions and the polynomial volume bound. The omitted top tails have the same property by the fixed-host layer formula. The cutoff is constant near the central top interval, and its differentiated terms there vanish.

On the lower graph $U_K$ vanishes. At its point with original parameter $t+z$, $|X|\asymp |z|$ and
$$
              |g(X)|\le |f_k(t+z)-f_k(t)-z f'_k(t)|.
$$
By (7), $|\Phi|\le C E_k(t)(1+k|X|)^{-4}$ on the part retained. On $|X|\le r$ the integral of $|Q_K|$ there is at most $C k r P_k(t)$ by the definition of the maximal average. Summing on dyadic intervals bounds the graph term by $C E_k(t)P_k(t)$. This proves (8). In particular no assumption about a support line through $q$ is needed.

## 2. Only two other possible locations survive the modulus test

The line integral is precisely the expression in [the supporting line argument, (10)](one-wave-against-all-convex-planar-rivals.md), namely
$$
 L_k(t)=e^{ikd\cdot q}
   -\frac{i}{4\pi}\int\frac{\chi(\xi)}{\gamma(\xi)}
       \int_{\partial D} Q_D(y)e^{ik\omega(\xi)\cdot(q-y)}\,ds_y\,d\xi,
          \qquad \omega(\xi)=\xi T+\gamma(\xi)n .                  \tag{9}
$$
Here $Q_D=\partial_{\nu_D}U_D$. Indeed all the host sources lie below $Y=H$. In the transformed outgoing layer, $e^{ik\gamma H}$ multiplies the line coefficient, and the derivative supplies $ik\gamma$. Taking the combination with the cosine and sine in the definition of $L_k$ cancels $e^{ik\gamma H}$. The incident wave gives the opposite vertical sign and the same cancellation. This uses only the host field on the upper line, with no continuation of that field to $q$.

Pass to a subsequence along which $s_k\to s_*$ and $f_k\to f$ uniformly by the slope bound. Write $q_*(t)=(s_*+t)b+f(t)d$. We describe **every** subsequential limit of the normals at a given $t$ along which $B_k(t)$ is bounded. For that limit use the angle $\vartheta$ in
$$
  n(\vartheta)=\sin\vartheta\, b-\cos\vartheta\, d,\qquad
  T(\vartheta)=\cos\vartheta\, b+\sin\vartheta\, d,\qquad
  \beta=\cos\vartheta,\quad \alpha=\sin\vartheta .
$$
The slope is $\tan\vartheta$. Write $p(\vartheta)$ for the support point of $D$ with this normal, $\kappa(\vartheta)>0$ for its curvature, and $r=d+2\beta n$ for the reflected direction. These functions are real analytic by the inverse theorem for the normal map.

By (8), $L_k(t)\to0$. As in Sections 4–5 of the supporting line argument, the incident term in (9) cannot be canceled unless
$$
                      q_*(t)=p(\vartheta)+v r(\vartheta)             \tag{10}
$$
for some real $v$. For clarity, a shrinking choice of the **fixed** angular support around the limiting tangential frequency $d\cdot T(\vartheta)$ isolates the candidate illuminated stationary point $p(\vartheta)$. Failure of (10) would give nonstationary phase with that choice for every large index of the subsequence. At a joint critical point the Hessian determinant is
$$
   -\frac{\beta_y^2}{\gamma(\xi)^2}
              \left(1+\frac{2\kappa(y)v_k}{\beta_y}\right),
      \qquad q_k(t)=y+v_k r(y),\quad \beta_y=-d\cdot\nu_D(y).
$$
If $1+2\kappa(\vartheta)v/\beta\ne0$, the critical point persists and the modulus of the reflected leading contribution is
$$
             \left|1+\frac{2\kappa(y)v_k}{\beta_y}\right|^{-1/2}
                                                               +O(k^{-1}).
$$
This formula holds with either sign of the determinant. A change in signature alters only a factor of modulus one. With (8) it forces $v=0$ or $v=-\beta/\kappa(\vartheta)$. If $v=0$, the same estimate gives $|v_k|=O_t(l_k)$, contradicting [the inward illuminated clearance, (1)–(2)](inward-continuation-at-the-two-thirds-scale.md) since the stationary wall points stay on a compact illuminated arc and the competitor is strictly buried. That clearance holds for every fixed multiple of $l_k$.

We have therefore proved, without assuming that the limiting graph has any curvature, that
$$
        q_*(t)\in\{C(\vartheta),P(\vartheta)\},\qquad
 C=p-\frac{\beta}{2\kappa}r,\qquad
 P=p-\frac{\beta}{\kappa}r .                                       \tag{11}
$$
The first possibility retains the entire degenerate case and makes no assumption about an asymptotic formula at a focus. The second accounts for equal reflected modulus beyond the focus.

## 3. Neither curve can support a limiting graph

Differentiate in $\vartheta$, so $p'=T/\kappa$, $r'=2(\beta T-\alpha n)$. For any scalar function $v(\vartheta)$,
$$
    (p+v r)'\cdot n=\beta v'-2\alpha v
                      =\frac{(\beta^2 v)'}{\beta},\qquad
    (p+v r)'\cdot(\beta T-\alpha n)=\beta/\kappa+2v .              \tag{12}
$$
In particular $C'$ is parallel to $r$. Also $P'(0)\cdot b=-1/\kappa(0)\ne0$. Choose $\delta$ in (1) so small that $P\cdot b$ has derivative bounded away from zero throughout $|\tan\vartheta|\le\delta$, $|\vartheta|<\pi/2$, and so that $|r\cdot d|>\delta |r\cdot b|$ there.

The curve $C$ meets the limiting graph at only finitely many transverse parameters in this range. In fact $C'$ is a multiple of $r$ with finitely many zeros. By (12) its normal component is $-(\beta^3/\kappa)'/(2\beta)$, which has finitely many zeros on this compact interval by analyticity. The function $\beta^3/\kappa$ is not constant on any subinterval since it extends to zero at grazing and is positive in the open illuminated half. Between consecutive zeros of $C'$ the axial component of $C'$ has fixed sign and exceeds $\delta$ times the absolute transverse component in magnitude. Integrating shows that two different points on such an arc cannot both belong to a graph of Lipschitz constant $\delta$. This also covers the endpoints by adding finitely many points.

Since $\liminf B_k(t)$ is finite almost everywhere, (11) now implies that almost every $q_*(t)$ lies on $P$, and hence **all** by continuity and compactness of the angle interval. Denote the unique angle there by $\vartheta(t)$, using the inverse of $P\cdot b$. This function is continuous and has nonzero derivative in the interior of $I$. The only possible normal limit on any subsequence with bounded $B_k(t)$ is $n(\vartheta(t))$ except at the finite exceptional set.

The slopes actually converge in measure on $I$ to $\tan\vartheta(t)$. For fixed $m,\epsilon>0$ the indicators of
$$
             B_k(t)\le m,\qquad
                    |f'_k(t)-\tan\vartheta(t)|\ge\epsilon
$$
tend to zero almost everywhere, by compactness of the angles and the preceding uniqueness of the subsequential normal. The omitted sets $B_k>m$ have length at most $C/m$ by (6). Integrating these indicators and then increasing $m$ proves convergence in measure. The slopes are bounded, so convergence holds in $L^1$ as well. Integrating along the graph yields $f'(t)=\tan\vartheta(t)$ in the interior of $I$.

Thus $q_*'(t)$ is perpendicular to $n(\vartheta(t))$. But $q_*(t)=P(\vartheta(t))$, so (12) gives $(\beta^3/\kappa)'=0$ throughout an interval of normal angles. This contradicts the same analyticity argument. Hence (3) holds, proving (2) and the consequences stated above. $\square$

**What worked.** The measurement can be transported from a line outside both obstacles through a region of fluid above the first wall. This removes the global support-line assumption. Using average errors in (6) permits rapid slope oscillations on small sets. The two possible reflected locations in (11) can be tested geometrically without assuming positive limiting curvature or convergence of the rival normals in advance.

**Where it stops.** There may be no front graph of fixed width and small slope at either end. Even when such graphs exist, large internal fields or sufficiently rough graphs are not excluded. The [checks](check_buried_front.py) verify the upper-line identity, the geometry of (11)–(12), and the scale of the averaged graph error.

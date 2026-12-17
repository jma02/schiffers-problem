# One wave at every frequency near an ellipsoid against convex competitors

**Theorem.** In any $\mathbb R^n$, $n\ge2$, let $E$ be a fixed solid ellipsoid with positive semiaxes. There is a neighborhood of $\partial E$ in the $C^\infty$ topology on smooth embedded walls such that for every host $D$ bounded by a wall in this neighborhood,
$$
 \begin{gathered}
  k>0,\quad d\in S^{n-1},\qquad K\text{ a bounded convex }C^2
                                  \text{ sound-soft obstacle},\\
      u_D^\infty(\hat x,d)=u_K^\infty(\hat x,d)
             \quad\text{for all }\hat x\in S^{n-1}
                       \quad\Longrightarrow\quad D=K .
 \end{gathered}                                                     \tag{1}
$$
One neighborhood works for the entire frequency axis and all incident directions. There is no derivative closeness assumption on the competitor. The neighborhood may be specified by smallness of a normal graph in some finite $C^r$ norm among smooth walls. The order $r$ and radius are not made explicit.

We prove the following high-frequency assertion, which also strengthens the [fixed-host theorem](one-wave-against-convex-rivals-in-every-dimension.md).

**Moving-host assertion.** If $D_j$ tend in smooth boundary charts to a fixed smooth strictly convex body $D$ of strictly positive principal curvatures, $k_j\to\infty$ and $d_j$ are arbitrary unit vectors, then no sequence of distinct convex competitors $K_j$ as in (1) can match these columns.

For (1), otherwise choose violating smooth hosts tending to the ellipsoid in $C^\infty$, taking the $j$th normal graph small in $C^j$. If the wavenumbers have a bounded subsequence, use [the bounded-frequency ellipsoid neighborhood theorem](../scratchpad2/ellipsoid-convex-piece-rivals.md), which includes all $0<k\le k_+$ and allows even a union of at most $n$ convex pieces. The other case contradicts the moving-host assertion.

The key additional issue at high frequency is that an analytic continuation radius for a fixed illuminated wall need not persist as the host changes. We instead compare the two zero walls on the scale $1/k$, and then use a thin-domain argument on a still smaller scale. All fields used in the comparison are evaluated in their physical fluids. A smooth reflected approximation alone is evaluated inside the larger wall.

## 1. Reduction to a point within a bounded number of wavelengths

Suppose there is a violating sequence. Pass to a subsequence with $d_j\to d$ and put $m=n-1$. We use Sections 1–4 of [the fixed-host proof](one-wave-against-convex-rivals-in-every-dimension.md), referred to by the prefix F, **without** the logarithmic clearance (F.2) or the final contradiction. We specify the uniformity needed to reach (F.15).

* The reflected-ray compactness input (F.3) already allows smooth convergence of the hosts and moving directions. See [unrestricted convex rivals and the incident shadow](../scratchpad2/unbounded-convex-rivals-and-the-incident-shadow.md). The convexity, multiplier and maximal-average arguments for (F.4)–(F.9) use only the fixed inball of the rivals, a common enclosing ball for the hosts and their uniform local energy bounds. The latter follow from the same star-shaped multiplier, because each host has a common interior center for large $j$. There is a fixed polynomial bound on the $H^1$ norm of $U_{K_j}$ on every fixed ball intersected with its fluid by that multiplier with a cutoff at radius $O(1+k_j)$.
* For (F.10) and (F.13)–(F.14), the fixed positive incidence margin at the selected front and smooth convergence give the uniform input described below. In particular one needs only the ordinary outgoing expansion away from tangency and rapid decay of pairings away from the tangential incident frequency. The nondegeneracy and positive matrix in (F.11)–(F.12) are properties of the **limit** surfaces, and persist at the nearby stationary point by continuity. The stationary point $y_j$ belongs to $\partial D_j$, which tends smoothly to the limiting wall.
* On any sufficiently small compact strictly illuminated patch about that limiting source, the true exterior has nonzero total field along each outer normal segment of some fixed small length. Here and below $Q_j=\partial_{\nu_j}U_{D_j}$, with $\nu_j$ the outer normal. On this patch
$$
 e^{-ik_j d_j\cdot y} Q_j(y)= 2ik_j\, d_j\cdot\nu_j(y)+O(1)          \tag{2}
$$
with bounded remainders in all fixed smooth norms. The near-wall nonvanishing follows from the ordinary exterior reflected expansion: the leading reflected amplitude is one at the wall and decreases at a uniformly positive rate in outward normal distance by positive curvature. The higher terms vanish at the wall and have demodulated first derivatives $O(k_j^{-1})$ there and on the collar. Equivalently, carry the expansion to two further orders to bound the demodulated first derivative remainder and use the exact Dirichlet trace at the wall.

We recall the basis for the smooth-family use of the exterior estimates here. See [the regular and glancing localization argument](../../scratchpad/simplex-illuminations-for-a-positively-curved-wall.md), [the moving-wall version](../../scratchpad/one-prescribed-wave-near-any-ellipsoid.md), and [Galkowski, Appendix C, Lemmas C.25–C.27 and (C.41)](https://www.homepages.ucl.ac.uk/~ucahalk/ScatteringByThinBarriers.pdf#page=168). For clarity, the required boundary localization is the following. On any fixed compact set of wall coordinates and bounded frequencies separated from the differential of the incident phase on the wall, a smooth frequency cutoff there applied to $Q_j$ gives errors smaller than every inverse power of $k_j$, with frequency measured in units of $k_j$. This suffices for the negligible part of the integral in (F.9). Where the two tangential frequencies differ use complementary frequency cutoffs. Where they agree, $d_j-\omega$ is normal and is bounded away from zero since the tested outgoing directions stay separated from $d_j$. The wall points are therefore strictly illuminated or in deep shadow. In deep shadow the plane itself has the outgoing normal root, so the outgoing solution with its negative trace cancels it to all orders. In illumination the other normal root gives (2) and the reflected expansion up to the wall.

In using this local parametrix one can keep an auxiliary smooth real parameter for the varying wall. Indeed after taking a subsequence the walls are normal graphs tending to zero in $C^j$ faster than $2^{-j^2}$ and the directions converge at that rate. Interpolate the graph errors by disjoint smooth bumps centered at $2^{-j}$ of widths $2^{-j-3}$ and similarly interpolate the directions and renormalize. This is a smooth family at parameter zero by differentiation, retaining a fixed positive lower curvature bound. The local constructions use the strict root separation off glancing and the simple glancing normal form at glancing. The latter has nonzero normal derivative of the tangential principal symbol at unit tangential frequency by the curvature lower bound. The phase coordinate changes and transport integrations can be taken on smaller common charts with the parameter held fixed, by smooth dependence of the characteristic flows, implicit inversions and the transport equations. The symbol constructions to each finite order then have bounded seminorms on compact parameter charts. In (C.41) the Airy multiplier is in the normal form variables, independent of the wall parameter. Its wavefront relation is contained in the identity relation, and conjugation by the mutually inverse graph changes preserves that inclusion. Thus the off-frequency estimates hold on smaller common charts with the same separation. The outgoing correction of residuals costs at most a fixed power by the uniform star-shaped estimate and rescaled elliptic regularity. This explains the parameter use of the exterior inputs. We need no uniform assertion about any analytic continuation of $D_j$.

Consequently (F.15) supplies a subsequence, points $q_j\in\partial K_j$ and $y_j\in\partial D_j$, and numbers $v_j$ such that
$$
   q_j=y_j+v_j r_j(y_j),\qquad
   r_j(y)=d_j-2(d_j\cdot\nu_j(y))\nu_j(y),\qquad
   |v_j|\le C/k_j,\qquad -d_j\cdot\nu_j(y_j)\ge b>0 .              \tag{3}
$$
The outer normal $N_j$ at $q_j$ and $\nu_j(y_j)$ have the same limit, by (F.10) and the choice of the nearby stationary point. Crucially, at **these same points** the rival graphs in tangent coordinates $(x,y)$ centered at $q_j$, with $y$ positive along $N_j$, satisfy on a fixed small disk
$$
  -C|x|^2\le g_j(x)\le0,\qquad |\nabla g_j(x)|\le C|x|,\qquad
  \int_{\partial K_j,\ |x|\le s}^{\rm local} |Q_{K_j}|\,ds_{\partial K_j}
                                          \le C k_j s^m .          \tag{4}
$$
These are the estimates at the center of (F.7), with the gradient estimate following from convex difference quotients. The last integral is over the graph in the local box. The whole region just below it there belongs to the solid.

Write the nearby true graph in the same frame as $y=F_j(x)$. Its derivatives are uniformly bounded, $|F_j(0)|\le C/k_j$, and the gradients at zero tend to zero by (3). We have $F_j>g_j$ on a fixed smaller disk for large $j$. Indeed a point of the rival graph strictly above the true one would be a zero of $U_{D_j}$ in the small exterior collar just described, by connectedness of the joint exterior. The uniform choice of disk follows from (3), (4), and the uniform true graph bounds. Equality at any point would be exposed same-side contact and imply $D_j=K_j$ by [the contact theorem](../scratchpad/cusp.md), since both boundaries are connected. Thus
$$
             0<\delta_j=F_j(0)\le C/k_j,\qquad
                         |\nabla F_j(0)|\le C\sqrt{\delta_j}.        \tag{5}
$$
For the second estimate use $0<F_j(x)-g_j(x)\le\delta_j+\nabla F_j(0)\cdot x+C|x|^2$ and take a step of length $\sqrt{\delta_j}$ opposite the gradient.

## 2. An extra order in the real part of the comparison

Suppress $j$. For a physical point $z$ in the fixed illuminated patch use the reflected coordinates $z=p+v r(p)$ with $p\in\partial D_j$. They are smooth on both sides for small $|v|$, with uniform bounds by transversality. Set
$$
 \psi(z)=d_j\cdot p+v,\quad
 \beta=-d_j\cdot\nu_j(p),\quad u=d_j+\beta\nu_j(p),\quad
 G=\beta I+\beta^{-1}u u^*,\qquad
 A(z)=\det(I+2v S G)^{-1/2},
$$
where $S$ is the derivative of the host normal on its tangent space at $p$. We have $\nabla\psi=r(p)$ and $A$ solves $2\nabla\psi\cdot\nabla A+(\Delta\psi) A=0$. Indeed the derivative of $r$ in a tangent displacement $w$ is $2\beta S w-2\nu_j(u\cdot S w)$. Projection along $r$ onto the tangent plane changes this to $2G S w$. Hence the ratio of ray volume Jacobians at $v$ and zero is $\det(I+2v G S)$, whose logarithmic derivative along the rays is $\operatorname{div} r$. This proves the transport assertion.

Use the comparison function in physical coordinates
$$
       W(z)=c(p)\left(e^{ikd_j\cdot z}-A(z)e^{ik\psi(z)}\right),
 \quad
 c(p)=\frac{e^{-ikd_j\cdot p} Q_j(p)}
                 {-2ik\beta-\partial_{\nu_j}A(p)} .                 \tag{6}
$$
Then $W=0$ and $\partial_{\nu_j}W=Q_j$ on the true graph. We have $c=1+O(k^{-1})$ with every fixed derivative of the error $O(k^{-1})$ by (2). Consequently $(\Delta+k^2)W=O(1)$ on this fixed real patch. The first-order terms cancel by transport for the reflected part, and each derivative falling on $c$ gains a factor $k^{-1}$. This is only a smooth comparison function.

Use the scaled variables $X=kx$, $Y=ky$, with tangent frame $T_j$ at $q_j$ as in the support-plane proof, so
$$
  z=q_j+k^{-1}(T_j X+N_j Y),\quad
  g(X)=k g_j(X/k),\qquad F(X)=k F_j(X/k).
$$
Denote $W$ and $U_{K_j}$ in these coordinates after division by $e^{ikd_j\cdot q_j}$ by $w$ and $u_K$, respectively. In $|X|\le 2k^{1/4}$ both graphs lie in a bounded $Y$ interval by (4)–(5), with
$$
        |g(X)|\le C |X|^2/k,\qquad |\nabla g(X)|\le C|X|/k .        \tag{7}
$$
The functions $w$ and all its fixed scaled derivatives are bounded and $(\Delta_{X,Y}+1)w=O(k^{-2})$. On the top graph $u_K-w$ has value and normal derivative zero by equality of exterior fields. On the lower graph $u_K=0$. Define on it, with $\nu_g$ pointing upward,
$$
          P_k(X)=\partial_{\nu_g}(u_K-w)(X,g(X)).
$$
By (4) and the scaling of derivatives,
$$
                    \int_{|X|\le s}|P_k|\,dX\le C s^m ,
                             \qquad 0<s\le 2k^{1/4}.                \tag{8}
$$

For any solution $\Phi$ of $(\Delta_{X,Y}+1)\Phi=0$ which is Schwartz in $X$ together with its derivatives on bounded $Y$ intervals, Green's identity gives
$$
   \int\left[\Phi(X,g(X))P_k(X)+w(X,g(X))\partial_{\nu_g}\Phi(X,g(X))\right]
                          \sqrt{1+|\nabla g|^2}\,dX=O_\Phi(k^{-2}).  \tag{9}
$$
Here and below the integrals in the comparison are taken with a smooth cutoff equal to one on $|X|\le k^{1/4}$ and zero outside $|X|\le 2k^{1/4}$. The omitted terms from its derivatives are smaller than any inverse power. Indeed $u_K$ has at most polynomial local volume norm after scaling, and the test and its derivatives there have arbitrary power decay. The term of order $k^{-2}$ comes from the volume residual of $w$ on a bounded vertical interval. Formula (9) follows by using the difference $u_K-w$ in the strip $g<Y<F$; on its lower boundary the outer normal of the strip is $-\nu_g$.

We use tests with the two independent data on $Y=0$. For any Schwartz function $a(X)$ whose Fourier transform has compact support, the extension with data $(a,0)$ is given by the multiplier $\cos(Y\sqrt{1-|\xi|^2})$. The extension with data $(0,a)$ uses $\sin(Y\sqrt{1-|\xi|^2})/\sqrt{1-|\xi|^2}$. Both multipliers are smooth through $|\xi|=1$ by their series, and all derivatives are bounded for bounded $Y$ on each fixed compact frequency support. In particular arbitrary large fixed frequency supports are permitted.

**First test.** Use $(a,0)$ in (9). The value on the lower graph differs from $a(X)$ by at most $C_N k^{-2}(1+|X|)^{-N}$ by (7) and Taylor expansion. The normal derivative costs $C_N k^{-1}(1+|X|)^{-N}$. Thus by (8)
$$
                           \int a(X)P_k(X)\,dX=O_a(k^{-1}).        \tag{10}
$$
It follows that the cutoff measures $P_k\,dX$ tend weakly to zero against all continuous compactly supported functions. Indeed (8) bounds their action by a common weighted supremum norm with exponent $m+2$; first approximate a smooth compactly supported function by smooth Fourier truncations in the Schwartz topology, then use uniform approximation on compact sets. This also gives convergence against continuous test functions varying with $k$ which are precompact on each compact set and have uniform rapid decay. To see it, truncate a common tail by (8) and take a uniformly convergent subsequence on the remaining compact set.

**Second test.** After passage to a convergent frame subsequence let $\alpha=\lim T_j^* d_j$ and $\beta_*=\lim(-d_j\cdot N_j)>0$. Choose a real even Schwartz function $a_0$ with Fourier transform compactly supported and identically one near zero, and put
$$
                         a(X)=e^{-i\alpha\cdot X}a_0(X).
$$
Use data $(0,a)$ in (9). Multiplying the first integral term by $k$ still gives a quantity tending to zero. Indeed $k\Phi(X,g(X))$ is locally equibounded and equicontinuous by (7) since $\Phi(X,0)=0$, with uniform rapid decay. The surface factor may be replaced by one using (7)–(8). Apply (10) and its weak convergence consequence. In the other term,
$$
 \sqrt{1+|\nabla g|^2}\,\partial_{\nu_g}\Phi(X,g(X))
                           = a(X)+O_N(k^{-2}(1+|X|)^{-N}).
$$
This uses $\Phi_{YY}(X,0)=0$ and $\nabla_X\Phi(X,0)=0$. Taylor expansion of $w$ therefore gives
$$
      \int a(X)w(X,0)\,dX+
                   \int a(X)g(X)w_Y(X,0)\,dX=o(k^{-1}).            \tag{11}
$$

For this particular test
$$
                         \int a(X) w(X,0)\,dX=w(0,0)+O(k^{-2}).     \tag{12}
$$
Here the constant value of the Fourier transform near zero, including the vanishing of all positive-order derivatives there, is essential. In each term of (6) expand the amplitude to first order in $X/k$ and the phase in the exponent to quadratic order. After taking out the constant and linear phase factors the result is the amplitude at the center plus a polynomial in $X$ with no constant term and coefficients $O(k^{-1})$, up to $O(k^{-2}(1+|X|)^6)$. The bound follows from real phases, Taylor's formula and $|e^{it}-1-it|\le t^2/2$. The two linear tangent frequencies are $T_j^*d_j$ and $T_j^*r_j(y_j)$, both tending to $\alpha$ by (3). Consequently integration against $a$ takes the constant exactly and kills every other polynomial term up to the rapidly decreasing cutoff error. This proves (12).

Equations (7), (11)–(12) first give $w(0,0)=O(k^{-1})$. At the center $A=1+O(k^{-1})$ by (3), so (6) yields
$$
                  e^{ik(\psi(q_j)-d_j\cdot q_j)}=1+O(k^{-1}).
$$
It follows by differentiating (6) in the scaled $Y$ variable that
$$
                  w_Y(X,0)\longrightarrow
                       -2i\beta_* e^{i\alpha\cdot X}
$$
locally uniformly. Hence the real part of the second integral in (11) is $o(k^{-1})$ because $kg(X)$ is real and bounded by $C|X|^2$, and the limiting product $a(X)w_Y(X,0)$ is purely imaginary. Use the rapid tails and the uniform derivative bound. We conclude that
$$
                   \Re w(0,0)=o(k^{-1}).
$$
The real part of the phase factor at the center differs from one by $O(k^{-2})$ since it has modulus one. Also $c-1=O(k^{-1})$ multiplies a difference already $O(k^{-1})$. Thus
$$
          o(k^{-1})=1-A(q_j)+O(k^{-2})
                       =v_j\,\operatorname{tr}(SG)+O(k^{-2}).
$$
The trace at $y_j$ has a uniform positive lower bound. This gives $v_j=o(k^{-1})$ and consequently $\delta_j=o(k^{-1})$ by (3) and the graph slope bounds.

## 3. A gap thinner than the wavelength

Return to physical coordinates and write $\delta=\delta_j$. By (4), (5) and Taylor expansion, for some fixed $c_0>0$,
$$
           \delta/2\le F_j(x)-g_j(x)\le 2\delta
                          \quad (|x|\le c_0\sqrt\delta).
                                                                    \tag{13}
$$
Let $V=U_{K_j}$ in this gap. It vanishes on both walls. On the top wall its derivative from the gap is the true physical normal derivative by exterior equality, so there $|\partial_{\nu_j}V|\ge c k$ by (2).

For $s\le c_0\sqrt\delta$ write $B(s)$ for the integral of $|V|^2$ in the gap over $|x|<s$. For a real lateral cutoff $\eta(x)$ supported in the disk in (13), integration by parts gives
$$
          \int|\nabla(\eta V)|^2
                  =k^2\int |\eta V|^2+\int|\nabla\eta|^2 |V|^2.
$$
The left side is at least $\pi^2(2\delta)^{-2}\int|\eta V|^2$ by the vertical Dirichlet inequality. As $k\delta\to0$, taking a cutoff one over radius $s$ and zero at radius $s+C_0\delta$ with derivative at most $2/(C_0\delta)$ yields
$$
                     B(s)\le\tfrac12 B(s+C_0\delta)
$$
for sufficiently large fixed $C_0$ whenever the larger disk fits. Iterate over a fixed fraction of the disk radius. The outer $L^2$ bound is at most a fixed power of $k$ by Section 1, so
$$
                   B(c_0\sqrt\delta/2)\le C k^P e^{-c/\sqrt\delta}.
$$
At $(0,F_j(0))$ the true graph has a one-sided patch of radius $c'\delta$ in this gap, by (13) and the slope bounds. Scaling by $\delta$, the boundary gradient estimate for the Dirichlet equation on the true graph gives
$$
              |\partial_{\nu_j} V(0,F_j(0))|
                      \le C\delta^{-1-n/2}\,B(c_0\sqrt\delta/2)^{1/2}.
$$
Only the smooth host graph enters this estimate. The other wall is outside the smaller scaled ball, and $k\delta$ is bounded. Since $k\le1/\delta$ eventually, the last bound tends to zero, contradicting (2). This proves the moving-host assertion and (1). $\square$

**What worked.** At the selected point the gap is initially only bounded by a fixed number of wavelengths. The first test recovers the current difference weakly on that scale. In the second test the real part of the leading wall displacement term vanishes. This forces a gap smaller than any fixed fraction of a wavelength. The two zero traces then make the field exponentially small in the middle, even if the gap itself is extremely small.

**Limits.** The all-frequency conclusion uses closeness of the host to an ellipsoid in smooth boundary charts, and convexity of the rival. It does not allow arbitrary Hausdorff perturbations at arbitrarily high frequencies. The [checks](check_moving_host.py) concern the test identities, phase cancellation, transport and thin-domain scales. They do not independently verify the smooth-family scattering estimates.

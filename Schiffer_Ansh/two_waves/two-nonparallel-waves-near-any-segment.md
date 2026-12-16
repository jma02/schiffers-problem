# Two nonparallel waves near a segment in any orientation

Work in the plane at a fixed wavenumber and scale lengths so $k=1$. The obstacles are closed sound-soft solids with $C^2$ boundary and connected exterior. The measurements are the full complex far fields.

**Theorem 1.** For every $R<\infty$ and $\gamma>0$ there exists $\delta>0$ with the following property. Let $D\subset\overline B_R$ be **connected** and contained within distance $\delta$ of some straight line. Every pair of incident directions with
$$
                        |\det(d_1,d_2)|\ge\gamma                 \tag{1}
$$
identifies $D$ against every admissible competitor. The line can make **any angle** with the prescribed directions. No bound is placed on the size or number of components of the competitor.

There is no smallness requirement on the length of $D$ relative to the wavelength. The thickness is qualitative and may depend on $R,\gamma$. The [parallel-plane theorem](uniqueness-near-parallel-planes.md) handles certain alignments even for disconnected material, in every dimension and without (1). Here the new ingredient is rigidity for the limiting segment itself.

**Theorem 2.** Let $I=[-a,a]$ on the real axis with $a>0$. Suppose $U_1,U_2\in H^1_{\rm loc}(\mathbb R^2)$ solve Helmholtz off $I$, have zero trace on $I$, and are the respective plane waves plus outgoing fields near infinity. If $d_1,d_2$ are nonparallel, there is no common real analytic zero arc in $\mathbb R^2\setminus I$.

We first prove Theorem 2. The main difficulty is that continuing around just one endpoint can change the solution. We keep the logarithmic coordinates until controlling this change.

## 1. Two independent complex coordinates

Write $\Phi(s)=a\cosh s$. The physical point $z=x_1+i x_2=\Phi(s)$ for $\Re s>0$ parametrizes the slit exterior once modulo $2\pi i$. Pull back the total fields by $\Phi$ and extend them oddly across $\Re s=0$. The resulting functions $V$ on the whole $s$-plane are smooth and solve
$$
                 \Delta_s V+|\Phi'(s)|^2 V=0 .                   \tag{2}
$$
Indeed Dirichlet energy is conformally invariant. Near an endpoint the square root change of coordinates costs at most a constant times $1/|z\mp a|$ in the squared-value integral. This is integrable against $|U_j|^2$ by local $H^1$ and the finite-exponent Sobolev embeddings in two dimensions. Thus the zero trace on the diameter gives an $H^1$ odd reflection. The coefficient is even across that line. The equation holds weakly across it by testing on the original side with the difference of a test and its reflection, approximating zero-trace tests by interior ones. Interior regularity gives (2) also at the branch points.

For each of $U_1,\overline U_1,U_2,\overline U_2$ use the resulting $V$. There is an entire function $T(s,t)$ with $T(s,\bar s)=V(s)$ and
$$
 \begin{split}
       T_{st}&=-\tfrac14\Phi'(s)\Phi'(t)T,\\
       T(s+2\pi i,t-2\pi i)&=T(s,t),\qquad
       T(-t,-s)=-T(s,t).                                         \tag{3}
 \end{split}
$$
Here is a direct formula. Set
$$
 J(X,Y)=\sum_{l\ge0}\frac{(-XY/4)^l}{(l!)^2},\qquad
 K(\zeta,\bar\zeta)=J(\Phi(s)-\Phi(\zeta),\Phi(t)-\Phi(\bar\zeta)).
$$
Then
$$
 T(s,t)=V(\bar t)+\int_{\bar t}^{s}
       \big(V_\zeta K\,d\zeta+V K_{\bar\zeta}\,d\bar\zeta\big).     \tag{4}
$$
The form is closed because $V_{\zeta\bar\zeta}$ and $K_{\zeta\bar\zeta}$ equal the same multiplier times the respective functions. At the upper endpoint $K=1,K_{\bar\zeta}=0$. At the lower endpoint $K=1$, so the derivative with respect to $\bar t$ cancels that from $V(\bar t)$. Thus (4) is holomorphic in both variables, and the diagonal gives the data. The equation and the two identities in (3) follow there and then everywhere by uniqueness on the real diagonal. This is the same integral as in [the straight-wall argument](straight-segments-and-nonanalytic-walls.md), now in the coordinates of the branched map.

By the first period in (3) all four functions are single valued in
$$
              u=e^s\in\mathbb C^*,\qquad L=s+t\in\mathbb C,
                            \qquad v=e^t=e^L/u .                  \tag{5}
$$
A joint zero will mean a zero of all four.

## 2. Controlling the real part of the logarithm

We prove two facts for some finite $B>0$.

* On the set of joint zeros with $\Re L>B$, projection to $L$ is proper over that half-plane.
* There are no joint zeros with $L$ real and sufficiently large positive.

Write $x=\Re s,\ y=\Re t$. We need the following imbalance bound for $x\ge y$, $x$ large, $x+y>0$,
$$
                       e^x\le C(e^{|y|}+1+|L|)                    \tag{6}
$$
at every joint zero. The same holds interchanging the two coordinates by conjugation and (3).

Use the period to take $|\Im s|\le\pi$. Write $s_0=X_0+i\Im s$ for a fixed large $X_0$. Let $T$ denote either a total field or its conjugate. Subtract the corresponding incident term
$$
       P(s,t)=\exp\big(\pm(\alpha\Phi(s)+\beta\Phi(t))\big),
      \qquad \alpha=i(d_x-i d_y)/2,\quad\beta=i(d_x+i d_y)/2 .
$$
It solves the mixed equation in (3). For $Z=T-P$ we claim
$$
 |Z(s,t)|\le C\exp\big(C\sqrt{e^x}+C N+C\sqrt{e^x N}\big),
                     \qquad N=e^{|y|}+1+|L|.                      \tag{7}
$$

First fix the second coordinate at $\bar s_0$ and move the first from $s_0$ to $s$ horizontally. On this segment the bound is $C\exp(C\sqrt{e^x})$. In fact the physical scattered field is represented outside a fixed large circle enclosing $I$ by Green's formula with the outgoing Hankel kernel, or the incoming kernel for the conjugate. For a source point $b$ on that circle the squared argument is
$$
                    (\Phi(s)-b)(\Phi(t)-\bar b).                  \tag{8}
$$
Take $X_0$ large enough that the two factors stay away from zero. The continued logarithm from the physical starting point costs $O(1+x)$ along this segment. The [order-zero series](https://dlmf.nist.gov/10.8#E2) bounds the kernel and its first source derivatives by the claimed exponential, absorbing polynomial factors. This formula for the continued trace follows from agreement on the real diagonal near the starting point and continuation along the segment.

Next fix the first coordinate at $s_0$ and move the second from $\bar s_0$ to $t$ by way of the imaginary axis, putting all vertical travel on that axis. The developed length, meaning the integral of $|\Phi'|$ along the path, and its ordinary length are both $O(N)$, and $|\Phi|=O(N)$ throughout. Formula (4) gives $C\exp(CN)$ for this trace, integrating on the conjugate path back to $s_0$. Indeed $V$ is bounded and $|V_\zeta|\le C(1+|\Phi'|)$ from (2) on compact sets modulo the period and the physical plane and radiation bounds at the ends. The kernel and its first derivatives cost at most a polynomial times $\exp(CN)$ by the series. The incident term satisfies the same bound.

Integrate the mixed equation over the two paths and iterate. The remaining factor is bounded by
$$
             \sum_{l\ge0}\frac{(C e^x N)^l}{(l!)^2}
                              \le \exp(C'\sqrt{e^x N}),
$$
by ordered integration in each variable. This proves (7).

The two real linear forms $z\mapsto\Re(\alpha_j z)$ are independent by nonparallelism. For at least one field and one choice of sign the incident modulus is at least $\exp(c_0 e^x-C e^{|y|})$ for $c_0>0$. At a joint zero it equals the modulus in (7). This proves (6).

If $L$ stays in a compact subset of a right half-plane and $x\ge y$ tends to infinity, then $y=\Re L-x<0$ eventually and $e^{|y|}=e^{x-\Re L}$. For $\Re L>B$ with $C e^{-B}<1/2$ this contradicts (6). Interchanging coordinates gives compactness in (5), proving properness.

Suppose now $L$ is real tending to $+\infty$. Assume $x\ge y$ by conjugate interchange. Then $x\ge L/2$, and (6) first rules out $y<0$, then gives $x-y=O(1)$. Hence both coordinates have large positive real parts. In (8),
$$
         (\Phi(s)-b)(\Phi(t)-\bar b)
                    =\frac{a^2}{4}e^L\big(1+O(e^{-L/2})\big).     \tag{9}
$$
There is no extra turn of the logarithm here. For large positive $x,y$ the logarithm of (8) continued from the physical diagonal is
$$
   L+2\log(a/2)
      +\log(1-2b e^{-s}/a+e^{-2s})
      +\log(1-2\bar b e^{-t}/a+e^{-2t}),                           \tag{10}
$$
using the small analytic logarithms at one. The square root therefore has large positive real part and bounded imaginary part. By the [Hankel asymptotics](https://dlmf.nist.gov/10.17#E5) for both signs, the kernels and their first source derivatives are $O(e^{-L/4})$. For the derivatives, the ratios of the factors in (8) to the square root are bounded because $x-y$ is bounded. Thus both the incident exponential and its reciprocal would have to tend to zero, a contradiction.

A nonconstant holomorphic function on a connected Riemann surface is open. Consequently if an irreducible curve of joint zeros has nonconstant $L$ and enters $\Re L>B$, its image there is open and closed in the half-plane by properness, contradicting the missing real values. This can be applied on the normalization of the curve, since normalization of a closed analytic curve is proper. The reflection in (3) yields the same assertion for $\Re L<-B$.

## 3. Descending the common zeros to two punctured planes

Bounded real part of $L$ alone would allow infinitely many values of its imaginary part above one compact set of $(u,v)$. We deal with this problem before using boundedness.

Denote the four functions in (3) by $T_i$. There exist entire functions $M_i(z,w)$ and holomorphic functions $G_i(u,v)$ on $(\mathbb C^*)^2$ such that
$$
                 T_i(s,t)=G_i(u,v)+L M_i(\Phi(s),\Phi(t)).         \tag{11}
$$
Indeed on the large positive ends the Green representation used above has dependence on the logarithm (10) **linear** with coefficient a constant times $J_0$ of the square root in (8), by the order-zero series. The coefficient, including the corresponding differentiated term in the source derivative, is entire in the developed coordinates $z,w$ since $J_0(\sqrt{\cdot})$ is entire. Integration gives $M_i$. Increasing $s$ by $2\pi i$ adds $2\pi i M_i$ there, hence everywhere by analytic continuation. The same holds for $t$ by (3). Subtracting $L M_i$ gives (11). Henceforth also write $M_i$ for its composition with $z=a(u+1/u)/2$, $w=a(v+1/v)/2$.

Either all $M_i$ vanish identically or some minor $G_i M_j-G_j M_i$ is nonzero as a holomorphic function. To prove this choose a field with nonzero coefficient $M_i$. The coefficient for its conjugate is the conjugate on the physical diagonal by (10)–(11), or by conjugating the logarithmic increment with reversed turn. The diagonal value $m$ of $M_i$ is a nonzero entire physical Helmholtz solution. It is a superposition of $J_0$ kernels and their source derivatives on the fixed circle. On real rays $r\omega$ it has
$$
         m(r\omega)=r^{-1/2}
            \big(b_+(\omega)e^{ir}+b_-(\omega)e^{-ir}\big)
                            +O(r^{-3/2}).                         \tag{12}
$$
The continuous coefficients cannot both vanish in all directions. Otherwise the uniform remainder would imply that every circular Fourier coefficient is $O(r^{-3/2})$, impossible for a nonzero multiple of $J_{|l|}(r)$, the regular radial solution of order $l$. If the minor for this conjugate pair vanished identically, we would have $U\bar m-\bar U m=0$ physically. Choose a ray where the pair in (12) is nonzero and $d\cdot\omega\notin\{0,1,-1\}$. Multiply by $\sqrt r$ and use $U=e^{ir d\cdot\omega}+O(r^{-1/2})$. The four frequencies $\pm d\cdot\omega\pm1$ are distinct. Mean square averaging forces both coefficients in (12) to vanish there. This proves the assertion.

Suppose a real analytic common zero arc exists off the segment. In $(u,v)$ it gives a nonconstant holomorphic curve germ, by complexifying the parametrization $v=\bar u$ on the arc. There is a local choice of $L=\log(uv)$ real on the arc.

If all $M_i$ vanish along the germ, take an irreducible component $Y$ of the analytic set $G_i=M_i=0$ containing a subgerm. This set has dimension at most one since the fields are nontrivial. Every lift to (5) over $Y$ is a joint zero. Otherwise choose $M_i$ not identically zero along the germ, and take an irreducible component $Y$ of the zero set of a nontrivial minor containing the germ. On the connected normalization of $Y$ the meromorphic function
$$
                       \Lambda=-G_i/M_i
$$
equals $L$ locally away from isolated zeros of the denominator. Thus $\exp\Lambda=uv$ wherever $\Lambda$ is finite by analytic continuation. No pole is possible because the exponential would have an essential singularity and $uv$ is holomorphic and nonvanishing. Likewise $G_j+\Lambda M_j=0$ for all four entries everywhere on this normalization. In both cases $Y$ is a closed irreducible analytic curve in $(\mathbb C^*)^2$.

We claim $uv$ is constant there. If it is nonconstant, the logarithm on the normalization in the second case is a nonconstant open map. In the first case take instead all lifts $e^L=uv$ of the normalization, on each of which $L$ is locally nonconstant. In either case the image in $\Re L>B$ is closed relative to that half-plane. Indeed for any sequence tending to a point there, Section 2 bounds $u,v$ in a compact subset of $(\mathbb C^*)^2$. Use closedness of $Y$, properness of normalization and, in the first case, convergence of the chosen logarithms. The image is open there too, so is empty by the missing real values. The analogous argument on the left gives
$$
                        e^{-B}\le |uv|\le e^B\quad\text{on }Y.    \tag{13}
$$

Projection to $u$ is now proper, since (13) bounds $v$ above and away from zero when $u$ is in a compact annulus. It is nonconstant on our germ, so it maps the normalization onto $\mathbb C^*$ with finite degree. The elementary symmetric functions of the values of $uv$ in its fibers are bounded holomorphic functions on $\mathbb C^*$, counting multiplicities. At branch values this follows by removability. They are constant by removal at zero and infinity. Thus $uv$ takes only finitely many values, a contradiction. This proves the claim.

## 4. A confocal ellipse cannot be a zero wall

On the original physical arc, $uv=|u|^2$ is constant with $|u|>1$. Thus the arc lies on $\Re s=b_0>0$, and the whole ellipse is a zero by analyticity. The physical solution $V(x+i\theta)$ from Section 1 vanishes also at $x=0$. Its equation is
$$
             (\partial_x^2+\partial_\theta^2)V
                   +\frac{a^2}{2}(\cosh 2x-\cos 2\theta)V=0 .
$$
Expand in an orthonormal eigenbasis of the periodic operator $-\partial_\theta^2+(a^2/2)\cos 2\theta$. For eigenvalue $\lambda$ the radial coefficient satisfies
$$
             f''+\big((a^2/2)\cosh 2x-\lambda\big)f=0,
                                      \quad f(0)=f(b_0)=0 .
$$
If $\lambda>(a^2/2)\cosh(2b_0)$, integration against $\bar f$ gives $f=0$ between the two zeros and hence everywhere. Thus all angular traces lie in one fixed finite-dimensional space.

But as $x\to+\infty$ the scattered part is uniformly $O(e^{-x/2})$ and the incident trace is
$$
       \exp\big(i a e^x(d_x\cos\theta+d_y\sin\theta)/2\big)
                           +O(e^{-x}).
$$
It tends weakly to zero in angular $L^2$ by integration by parts away from the two stationary points followed by density. Its norm tends to $\sqrt{2\pi}$. This is impossible in a fixed finite-dimensional space, proving Theorem 2.

## 5. Passing from thin obstacles to the segment

If Theorem 1 fails, take sequences $D_l,H_l$ of distinct matching obstacles with $D_l$ connected in bands of thickness tending to zero and directions satisfying (1). Pass to converging directions and a Hausdorff limit of $D_l$. After rigid motions and constant phase adjustments the thin bands are horizontal and the limit is a segment $I$ or a point. Indeed the projections onto the horizontal axis are intervals by connectedness. Use a larger fixed enclosing ball if necessary.

The zero-extended physical total fields $U_{l,j}$ for $D_l$ are uniformly bounded in $H^1$ on each fixed ball, and the scattered parts are uniformly $O(|x|^{-1/2})$ far out. This follows from [the energy proof of (10) and (13) in the parallel-plane note](uniqueness-near-parallel-planes.md#2-a-uniform-estimate-for-obstacles-with-small-incident-data). For detail, use a fixed cutoff times the incident plane as the lift in (9) there. If the uniform estimate failed, divide by the diverging norm. Compactness near the outer sphere and the imaginary flux identity give a zero outgoing limit outside. Every compact set off $I$ is eventually free, so the weak limit solves Helmholtz throughout the connected complement of $I$, hence vanishes there. Since $I$ has area zero, strong $L^2$ convergence and the real energy identity contradict normalization. Thus the estimate and then the far bound by representation hold for both waves. Exposed farthest points now bound $H_l$ in a fixed ball, since the scattered modulus for the first incidence would have to be one there.

After extraction the total fields tend weakly in local $H^1$, strongly in local $L^2$ and smoothly on compact sets off $I$ to $U_1,U_2$ with the prescribed incident and outgoing parts. On each closed subinterval of the interior of a nondegenerate $I$, every vertical line meets $D_l$ within distance $\delta_l\to0$ of the axis for large $l$. By the fundamental theorem on vertical lines,
$$
          |U_{l,j}(x,0)|^2\le
               \delta_l\int_{-\delta_l}^{\delta_l}
                                |\partial_y U_{l,j}(x,y)|^2\,dy
$$
for almost every such $x$. Integration and weak trace convergence give zero trace on $I$. If the limit is a point, it is removable for the weak equation by logarithmic cutoffs with gradient norms tending to zero. The limit fields then equal their incident waves by entire outgoing uniqueness.

Let $G_l$ be the unbounded common exterior. If $H_l\subset D_l$, a nonempty open component of $\operatorname{int} D_l\setminus H_l$ carries a nonzero Dirichlet solution for $H_l$ at eigenvalue one by agreement outside. Faber–Krahn contradicts $|D_l|\to0$. Otherwise take a connected component $\Omega_l$ of $(\mathbb R^2\setminus D_l)\setminus\overline G_l$ containing a point of $\operatorname{int}H_l$ outside $D_l$. Its boundary values of $U_{l,j}$ vanish by matching and the native condition. In both uses, membership in $H^1_0$ follows by truncating the real and imaginary parts away from zero, and nontriviality by continuation in the native exterior. Thus $|\Omega_l|$ is bounded below, and
$$
                         W_{l,j}=\mathbf 1_{\Omega_l} U_{l,j}
$$
are bounded in $H^1$ with supports in one fixed ball. Pass to limits weakly in $H^1$, strongly in $L^2$ and pointwise almost everywhere, denoted by $W_j$. We may also assume almost everywhere convergence of the original fields. The limit of $W_{l,1}$ is nonzero. Indeed $U_1$ is nonzero almost everywhere by analyticity off $I$, and strong $L^2$ convergence together with the area lower bound precludes vanishing on $\Omega_l$ in norm.

Off $I$ the common zeros of $U_1,U_2$ are locally finite by Theorem 2. To see this use a nontrivial real component. Near each zero its nodal set consists of finitely many analytic arcs by the leading homogeneous harmonic term and the implicit function theorem in polar coordinates after division by the leading radial power. Accumulation on an arc would give a whole common arc by analyticity. In the point case there are no zeros. The complement of $I$ and the common zeros is connected, since compact paths off $I$ need only detour around finitely many points. On that open set,
$$
             \frac{W_1\overline U_1+W_2\overline U_2}
                            {|U_1|^2+|U_2|^2}
$$
is locally $H^1$ and takes just the values zero and one almost everywhere by the common indicators. It is constant, by differentiating its square, and is zero far away. This gives $W_1=0$ almost everywhere, a contradiction. $\square$

**What worked.** The sum of the two logarithms controls the number of turns needed in the estimate for very unequal coordinates. Nonparallel incidences give properness over the two extreme half-planes. Removing the linear logarithmic term then gives a closed curve in the two punctured planes, where boundedness of the product forces a confocal ellipse.

**What did not suffice.** Reflection across the limiting line does not generally reflect the incident wave to a measured one. The imbalance estimate (6) uses two independent real linear forms and loses uniformity when the directions become parallel. The proof also uses connectedness to obtain zero trace on an entire limiting segment. The [checks](check_two_waves_near_any_segment.py) verify the coordinate identities, period bookkeeping, kernel equation and separation formula.

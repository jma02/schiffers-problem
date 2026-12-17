# No detached sound-soft component in a fixed scaled box at a tangency

Let $D$ be a fixed smooth strictly convex planar obstacle of strictly positive curvature. Use one fixed incident plane wave $e^{ikx}$ and take the origin at either tangency, with exterior above the graph
$$
       y=f(x),\qquad f(0)=f'(0)=0,\qquad f''(0)=-\kappa<0 .
$$
Write $U$ for the physical total field and put $h=k^{-1/3}$. We use **Cartesian** coordinates
$$
        (x,y)=(hS,h^2T),\qquad
        G=\{(S,T):T>-\kappa S^2/2\},\qquad
        v_h(S,T)=e^{-iS/h^2}U(hS,h^2T).
$$

**Theorem.** On each compact subset of $G$ the functions $v_h$ converge with all derivatives to a nontrivial real analytic solution of $v_{TT}+2iv_S=0$. Consequently for every compact $K\subset G$ and all sufficiently large $k$ there is no nonempty bounded connected $C^2$ domain $\Omega$ whose closure lies in $\{(hS,h^2T):(S,T)\in K\}$ and on whose whole boundary $U=0$.

In particular this excludes a detached component of a matching rival lying in such a box whenever its wall is reached from the joint exterior. There is no lower size or regularity bound uniform in $k$ on that component. The theorem does not require an analytic host. The restriction to compact subsets strictly above the scaled wall is important.

## 1. Boundary data and the limiting integral

Use the demodulated outward current with the graph length factor
$$
 Q_h(u)=h^2 e^{-iu/h^2}\sqrt{1+f'(hu)^2}\,
                   \partial_\nu U(hu,f(hu)),\qquad
 F_h(u)=h^{-2} f(hu).
$$
On a small fixed graph $|hu|<\delta$ the surface expansion gives, for each fixed $j$,
$$
 |\partial_u^j Q_h(u)|\le C_j(1+|u|)^{1-j},\qquad
 Q_h\longrightarrow Q(u)=b\,\Psi(-\sigma u)\quad\text{in }C^\infty_{\rm loc},
                                                                    \tag{1}
$$
where $b\ne0$, $\sigma>0$, and $\Psi$ is the entire transition function of [Domínguez, Graham and Smyshlyaev, (5.2)–(5.8)](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16). To verify (1), use the expansion in [the two-sided collar, (2)](two-sided-clearance-through-grazing.md), reversing the inward sign and including the smooth graph factor. Its defining function $Z$ is positive for $x<0$ and $Z(hu)/h\to-\sigma u$ with all derivatives on compact sets. The terms are smooth coefficients times $h^{2\ell+3m}\Psi^{(\ell)}(Z(hu)/h)$. On the illuminated side the profile derivative of order $a$ costs at most $C_a(1+|u|)^{1-a}$, and on the shadow side each derivative decays rapidly. A derivative on a smooth coefficient costs $h\le C/(1+|u|)$, and the $j$th derivative of the argument for $j\ge1$ costs $O(h^{j-1})$. The differentiated remainder in (5.8) is arbitrarily small in powers of $h$ for any fixed number of scaled derivatives. This proves (1). Comparing the leading current on the illuminated side with $2ik\,d\cdot\nu$ after demodulation, where $d=(1,0)$, gives
$$
                    Q(-z)=-2i\kappa z+O(z^{-2}),\qquad z\to+\infty,
                                                                    \tag{2}
$$
with differentiated remainders. Indeed $d\cdot\nu=-f'/\sqrt{1+f'^2}$, and the leading coefficient after multiplication by the graph factor is $-2if'$. Compare first at fixed $x<0$ and take its first-order expansion at zero.

We will show that the limit is
$$
 v(S,T)=1+C_0\int_0^\infty z^{-1/2}
         \exp\left(i\frac{[T+\kappa(S-z)^2/2]^2}{2z}\right)Q(S-z)\,dz,
          \qquad C_0=-\frac{i}{4}\sqrt{\frac2\pi}\,e^{-i\pi/4}.      \tag{3}
$$
At real points the value integral converges at zero absolutely and at infinity as an oscillatory improper integral. Derivatives can be computed using smooth cutoffs at both ends with the estimates below.

Use the outgoing layer formula $U=e^{ikx}-\int_{\partial D}(i/4)H_0^{(1)}(kR)\partial_\nu U\,ds$, with $R$ the physical source distance. Off a fixed small graph the integral is $O(h^M)$ for every $M$ with all fixed scaled derivatives, uniformly on compact subsets of $G$. In fact at the limiting observation point the incident line meets the strictly convex obstacle only at the tangency. Any illuminated reflecting stationary point would minimize the convex function $d\cdot y+|y|$ on $\overline D$, by its inward normal gradient. Its minimum zero occurs only at the origin. A glancing stationary point would require the same incident line. Thus away from the graph use nonstationary phase and rapid current decay in the deep shadow. Here the global derivative bounds of [Ecevit and Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216#page=5) cost at most $O(k^{1/3})$ per derivative after extracting the current phase, while integration by parts gains $k^{-1}$.

In the graph integral let $z=S-u$, include a smooth cutoff $\zeta(h(S-z))$ equal to one near zero, and write
$$
 B=T-F_h(S-z),\qquad R_h=(z^2+h^2 B^2)^{1/2},\qquad
 \phi_h=\frac{R_h-z}{h^2}.
$$
Here $R=h R_h$. On the support and for $(S,T)$ in a fixed compact subset of $G$, $R_h\ge c h$ for small $h$, using $B\ge c>0$ near $z=0$. The local term of $v_h$ is exactly
$$
 C_0\int_{\mathbb R} e^{i\phi_h} R_h^{-1/2} H(R_h/h^2)
                 Q_h(S-z)\zeta(h(S-z))\,dz .                        \tag{4}
$$
We have written $H_0^{(1)}(w)=\sqrt{2/(\pi w)}e^{i(w-\pi/4)}H(w)$, where $H(w)=1+O(w^{-1})$ and $H^{(j)}(w)=O_j(w^{-1-j})$ for $j\ge1$ at positive infinity. These follow from the [Hankel expansion](https://dlmf.nist.gov/10.17.E5) and Cauchy's formula on a smaller sector. All powers of $h$ cancel in (4). On each compact positive $z$ interval the phase $B^2/(R_h+z)$ and amplitude converge smoothly to those of (3).

## 2. Uniform estimates on the remaining parts

Fix a compact observation set in $G$. All cutoffs used to separate scales below are smooth. On a shell of size $r$ the cutoff has $j$th derivative $O_j(r^{-j})$. The estimates hold after any fixed number $m$ of derivatives in $S,T$ at fixed $z$. In each case rescale a shell to unit size. If the rescaled phase derivative has magnitude at least $c\Lambda$ with higher derivatives $O_j(\Lambda)$, integrating by parts $n$ times gives a factor $C_n\Lambda^{-n}$ against finitely many rescaled amplitude derivatives.

* **Near zero on the positive side.** For $h\le z\asymp r\ll1$, $B$ stays bounded away from zero and all its derivatives are bounded. The formula $\phi_h=B^2/(R_h+z)$ gives rescaled derivatives $O_j(1/r)$, also after observation derivatives. The first rescaled derivative has magnitude at least $c/r$ because
$$
             \partial_z\phi_h=-\frac{B^2}{R_h(R_h+z)}
                                  +\frac{B B_z}{R_h}.                \tag{5}
$$
The second term is $O(1/r)$ compared with the first of size $r^{-2}$ before rescaling. With the measure included the amplitude and its rescaled derivatives cost $C r^{1/2}$. Hence the shell after $m$ observation derivatives is $O_{m,n}(r^{1/2-m+n})$.

* **Central interval.** For $|z|\le 2h$ use $z=hw$. The phase is $h^{-1}(\sqrt{w^2+B^2}-w)$. Its rescaled derivative has magnitude at least $c/h$ because $B$ stays away from zero and $\partial_w B=O(h)$. The same bound as above with $r=h$ follows.

* **Negative side.** For $-z\asymp r\ge h$, use
$$
        \partial_z\phi_h=h^{-2}\big(z/R_h-1+h^2B B_z/R_h\big).
$$
We have $R_h\asymp r$ and $|hB_z|=|f'(h(S-z))|$ small by the graph choice. Hence the rescaled derivative has magnitude at least $c r/h^2$. Higher rescaled derivatives of the phase are $O_j(r/h^2)$. Indeed $hB/r$ and all its rescaled derivatives are bounded by Taylor estimates for $f$ and $h\le r\le C/h$. These bounds remain valid under any fixed observation derivatives, since $h/r\le1$. The amplitude including measure costs $C r^{1/2}(1+r)$ with all fixed rescaled derivatives by (1). Thus the shell is $O_{m,n}(r^{1/2}(1+r)(r/h^2)^{m-n})$. Its sum tends to zero for sufficiently large $n$.

* **Large positive side.** For $z\asymp r\gg1$ the variable $z/r$ is in a fixed positive interval. There $B/r^2$ is arbitrarily close in each required finite derivative to $\kappa(z/r)^2/2$ by making $r$ large and the fixed graph small. Indeed $|h(S-z)|$ is small and $f$ vanishes to second order. For a fixed graph the higher derivatives are bounded regardless, and only first-order closeness is needed. Also $hr$ is small. Thus $\phi_h/r^3$ is close in first derivative to $\kappa^2(z/r)^3/8$, with bounded higher derivatives including observation derivatives. This gives $\Lambda=r^3$ and the shell is $O_{m,n}(r^{3/2+3m-3n})$ by (1).

On compact negative intervals away from zero the negative-side estimate applies as well. The Hankel factor preserves each amplitude bound because the rescaled derivatives of $R_h$ are bounded by a constant times $R_h$. Derivatives on the graph cutoff obey the same rescaled bounds. Summing over dyadic shells proves uniform smallness of the positive tails as their endpoints go to zero and infinity and of the nonpositive part as $h\to0$. In using a smooth partition the central interval includes overlap from both sides. This proves $C^\infty_{\rm loc}$ convergence to (3). The limiting differential equation follows by passing to the limit in $v_{h,TT}+2iv_{h,S}+h^2 v_{h,SS}=0$.

## 3. Analyticity and nonvanishing as a function

In (3) bend the small positive $z$ end down by a fixed small angle, and the large positive end up by a fixed small angle. At the small end the singular phase is $(T+\kappa S^2/2)^2/(2z)$ with positive real numerator, giving exponential damping on the new ray. At infinity the leading phase is $\kappa^2 z^3/8$. On the large sector $Q(S-z)=O(1+|z|)$ by the positive complex sector estimate in [the collar proof, (3)](two-sided-clearance-through-grazing.md). For real $S,T$ the connecting arc at large radius $R$ has integral bounded by
$$
             C R^{3/2}\int_0^\epsilon e^{-cR^3\theta}\,d\theta
                           =O(R^{-3/2}),
$$
since the lower phase powers have real coefficients and their imaginary parts cost at most $C R^2\theta$. The small connecting arc contributes $O(\sqrt{|z|})$. With the principal square root no singularity is crossed. On the new contour both ends converge locally normally for complex $S,T$ near every real point of $G$, proving real analyticity.

For a direct check that $v$ is not identically zero, take $S=0$, $T\to+\infty$. Put $z=\sqrt T\,w$. The large parameter is $T^{3/2}$ and the phase divided by this parameter is
$$
   \Phi(w)=\frac1{2w}+\frac{\kappa w}{2}+\frac{\kappa^2 w^3}{8}.
$$
Its unique positive critical point is $w_*=\sqrt{2/(3\kappa)}$. After extracting $T^{3/4}$ the amplitude without $C_0$ is $T^{-1/2} w^{-1/2} Q(-\sqrt T\,w)$, converging near $w_*$ with all derivatives to $-2i\kappa\sqrt w$ by (2). The tails are nonstationary uniformly. On $w\asymp r$ the amplitude with measure costs $C(r^{3/2}+T^{-1/2}r^{1/2})$ with its scaled derivatives. The scaled phase derivative including the large parameter has size comparable to $T^{3/2}/r$ for small $r$ and $T^{3/2}r^3$ for large $r$. Two integrations by parts and summation suffice. Ordinary stationary phase therefore gives
$$
       |v(0,T)-1|\ \longrightarrow\
       |C_0|\,2\kappa\sqrt{w_*}\sqrt{\frac{2\pi}{\Phi''(w_*)}}
                  =\frac{1}{\sqrt3}<1.
$$
Thus the limit is nontrivial on the connected set $G$. Its analyticity and the paraxial equation guarantee some transverse derivative is nonzero at each point. The [closed-wall exclusion theorem](no-closed-walls-in-a-paraxial-limit.md) now gives the conclusion. $\square$

**What worked.** Small longitudinal separations in the exact outgoing integral have nonstationary phase because the observation stays strictly above the scaled graph. At large separations the curvature produces cubic oscillation. Together these estimates control all the scaled derivatives needed for shrinking components.

**Where it stops.** The proof does not cover a sequence of components whose scaled closures reach the wall or leave every compact set. It gives no pointwise exclusion of isolated zeros in the limiting diffraction field. The [checks](check_tangency_limit.py) test the phase and stationary coefficient.

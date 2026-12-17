# The remaining opposite line forces a simple graph at infinity

Use the planar rational exterior hypotheses of [the equal modulus theorem](opposite-waves-for-equal-pole-moduli.md) with $|a|=|b_1|$ and $c=a/\bar b_1$. Consider exactly the line excluded there,
$$
      d,-d\quad\text{with}\quad c\bar d^2=1 .
$$
Use the coordinates $X=f(1/t)-f(1)$, $Y=\overline{f(\bar u)-f(1)}$ on the continued product, and let $X=P(Y)=cY+\Delta(Y)$ be the original diagonal $t=u$ at the pair $t=u=0$. Here $\Delta$ is holomorphic at infinity. Normalize the incident terms at $X=Y=0$.

**Necessary condition.** Suppose a distinct admissible sound-soft competitor with connected exterior matches both complete far fields. For every fixed positive integer $l$ the continued off-rim common zero curve has $l$ successive determinations at the pair $t=u=0$ with the following properties. At each one choose the incident sign so that, with $\lambda=k^2/4$ and $\alpha=ik\bar d/2$ for that sign,
$$
    T^2=-\lambda XY,\qquad s=T/X,\qquad N=2T,\qquad
    s\to\alpha,\qquad y=\log(s/\alpha)\to0.
$$
The sign switches at each half-turn. The determinations use the same two lifted ends and the same limiting log ratio before those sign switches. In a sector about positive real $N$, for all sufficiently large $|N|$, there is a common zero graph
$$
                  X=P(Y)+C+O(1/N).                                       \tag{1}
$$
Its log ratio $y$ is holomorphic in $N$ there and has an expansion to every order in integer powers of $1/N$. For each fixed bound on $|X-P(Y)|$ it is the only possible zero of the chosen sign in that range, and it is simple in the ratio coordinate. The constant $C$ is fixed by a linear formula (5) below on each determination. It is not assumed the same on different determinations.

This gives a local constraint on a counterexample. It neither constructs one nor rules out this line.

## 1. Selecting the determinations

We give the changes in Sections 1–2 of the equal modulus argument. Here $\beta=ikd/2=c\alpha$, $\gamma=\beta/c=\alpha$ and $\sigma=c\alpha=\beta$. For one sign the two singularities of the angular amplitude occur at the same spectral point $\alpha$. The **angular differential** has a pole there of residue two plus an at most logarithmic remainder, on any fixed continuation. This is the addition of residues in Section 1 of the [equal modulus proof for three lines](equal-residue-at-zero.md). It applies in untranslated spectral coordinates. With translated axes the common residue has the same nonzero translation factor in both terms.

In the omitted angle test of Section 1 of the equal modulus theorem, the arguments $h,j$ now satisfy $hj=1$. Thus $p(h)=p(j)$, where $p(w)=1-(w+1/w)/2$. At the large fixed ratios in that test $|h|\ll1$ and the common projection is nonreal, since $j$ is near the imaginary axis in angle. It is a single spectral point on one inverse angular branch, with the residue just computed. Use the field $W$ with its incident term canceled as the regular comparison, by [the second integral proposition](the-second-integral-when-the-angular-amplitude-vanishes.md). The quantitative circle construction uses the singleton argument of [Section 1 here](two-nonparallel-waves-for-every-simple-center.md). The regular path to the projected point and the estimate on its possible logarithmic remainder give the same single pole contradiction. This proves the omitted angle test and hence gives the same fixed lifts, excluding the additional growing ends as there.

At the all-scale centers we again have comparable moduli and limiting $|s|=|\alpha|$. The two reciprocal moduli otherwise give a single dominant residue after a bounded phase rotation. Choose a fixed disk in the all-scale comparison large enough for $l$ successive half-turns. Equation (3) of [that argument](affine-comparison-on-every-scale.md) supplies the $l$ points on a common vertical line in the logarithm of the square root. This works with any fixed disk radius. The two signed sets are now singletons at $\alpha,-\alpha$. If the initial limiting $s$ differs from both, each projection is strictly between zero and two. Use either sign to fix a circle. On the actual sequence the single projection stays accessible against $W$ and gives a contradiction. Thus the initial limits must be $\pm\alpha$.

At each index use the sign whose pole is **opposite** the initial saddle to fix the circle. Its projection there is two, but the saddle amplitude is regular near the saddle, and the singleton estimate still bounds it on the side. Work in a sufficiently small fixed ratio disk about the initial limit. We show that a sequence on the positive ray can be chosen with actual limiting ratio equal to the initial one.

The possible limits in this disk on nearby rays are zeros of the retained amplitude, a finite list. Use proper projection to choose a sequence on a fixed ray of $N$ close to positive real, avoiding $\Re(Np(w))=0$ for all these candidates with $w=\alpha/s\ne1$, using the sign at the initial saddle. If the actual limiting $w\ne1$, either its modulus is one and the two inversion circles can bulge outward away from the saddle, or precisely one pole is swept. In the latter case strict excess gives an impossible dominant residue. In strict deficit the swept pole is away from the saddle angle, since a positive real $w\ne1$ has $p(w)<0$. The two inversions then give the angular estimate including the slit bound, by [Section 1 of the fixed lift proof](fixed-lifts-with-shared-poles.md). One may continue their saddle germs together. The combined residue is two on continuation, independent of the choice of banks. The projection near zero is isolated and the retained amplitude regular on the short segment, a contradiction. Hence $w=1$ at the limit. A smaller circle about this zero of the retained amplitude, containing no other zero, now has no common zeros on its side for all sufficiently large $|N|$ on the connecting sector by the Gaussian estimate. Proper projection from a point of the tilted sequence gives the desired positive sequence. Use the construction on all $l$ indices at the same sufficiently large initial center. This fixes a finite sequence of determinations, without asserting that the resulting local graphs already join one another.

## 2. The two poles at the saddle have opposite signs in the field

On one of these determinations write $U$ for the chosen sign, whose pole is at the limiting saddle. In $(N,y)$ coordinates
$$
              X=\frac{N}{2\alpha}e^{-y},\qquad
              Y=\frac{N}{2\beta}e^y,\qquad
              X-cY=-\frac{N}{\alpha}\sinh y .
$$
The field of the other sign has regular nonzero angular amplitude as a germ. By the scaled Hermite estimate of [Section 2 of the angular comparison](different-poles-of-the-two-angular-integrals.md) its zero equation on the positive sequence forces $\sqrt N y$ bounded, with real subsequential limits.

Let $z=\sqrt N y$ and keep $z$ in a fixed complex disk. We claim the locally uniform limit, also on a sufficiently small sector about the positive ray,
$$
           e^{-N}U\longrightarrow
                L(z)-L(-z),\qquad
           L(z)=\frac{1}{\sqrt{2\pi}}\int_0^\infty
                                      e^{-zt-t^2/2}\,dt .                  \tag{2}
$$
Here the two inversion contours are taken **separately**. In the horizontal spectral variable the pole has residue one in the inversion differential with the translation included. In the vertical inversion variable its residue is minus one, since $\gamma=\alpha$ and the differential is taken with respect to the vertical variable itself. The reversal used in adding angular residues in Section 1 has not been made. The two poles have the same exponent at coincidence.

To verify (2), take the horizontal and vertical radii near their saddles with outward factor $\exp(A/\sqrt N)$ for $A>2+\sup|z|$, using a small complex rotation of each arc when $N$ is tilted. The respective variables on these arcs are
$$
                s e^{A/\sqrt N+i\theta},
                  \qquad (-\lambda/s)e^{A/\sqrt N+i\theta} .
$$
Both poles stay on the inner side, uniformly after shrinking the sector. The normalized exponent is $N(\cosh(A/\sqrt N+i\theta)-1)$. The real part is at most $C-c_0 |N|\theta^2$ on a small fixed arc. The tails and the remaining arcs have a strict linear gap as in the [shifted Gaussian proof](opposite-waves-for-rational-exteriors.md). Use $v=\sqrt N\theta$. The two leading integrals are
$$
             \pm\frac1{2\pi}\int_{\mathbb R}
                        \frac{\exp((A+iv)^2/2)}{A\pm z+iv}\,dv .
$$
For a tilted $N$ the limiting line is rotated by $\arg N/2$. It can be returned to the real line by Gaussian decay without crossing the poles on the prescribed disk, reducing the sector if needed. The remaining logarithmic term contributes $O(|N|^{-1/2}\log|N|)$ since the pole distance is at least a constant times $|N|^{-1/2}$ there. These bounds justify uniform passage to the limit, and the elementary Gaussian integral gives (2). The convergence holds with derivatives on smaller disks by holomorphy.

The right side of (2) vanishes on the real axis only at zero, by strict decrease of $L$ there. Its derivative at zero is $-2/\sqrt{2\pi}$. Thus on the positive sequence $\sqrt N y\to0$. The regular field of the other sign then gives the full formal series for $y$, with central Hermite root zero. Its powers are integral in $1/N$ by the same sign invariance of the formal implicit root as in [Section 1 of the branch point proof](opposite-waves-past-the-second-branch-point.md). In particular $y=O(1/N)$ on this sequence.

## 3. The local graph and its constant

Use $b=X-P(Y)$ as a coordinate on bounded disks at fixed $N$. The analytic inversion of the displayed coordinates in Section 2 gives
$$
                 y=-\alpha(b+\Delta(\infty))/N+O(N^{-2}),
              \qquad \partial_b y=-\alpha/N+O(N^{-2}).
$$
By (2), on these disks
$$
                  \partial_b\big(\sqrt{2\pi N}e^{-N}U\big)\to2\alpha .       \tag{3}
$$
Let $U_{\rm m}$ be the same field with matching diagonal accesses. It vanishes identically on $X=P(Y)$ and $U-U_{\rm m}$ has two small traces by the [small trace proposition](equal-pole-small-traces.md). Define
$$
      A_0=\lim_{N\to+\infty}
         \left.\sqrt{2\pi N} e^{-N}(U-U_{\rm m})\right|_{b=0}.              \tag{4}
$$
The limit exists and equals the ordinary saddle amplitude of the difference at $s=\alpha$ by the Gaussian integral for small traces, as in Section 2 of [the opposite wave argument](opposites-with-large-residue.md). The same limit holds in the small sector. It can be zero. Combining (3)–(4) gives locally uniformly
$$
        \sqrt{2\pi N} e^{-N}U=A_0+2\alpha b+o(1),\qquad
                            C=-\frac{A_0}{2\alpha}.                       \tag{5}
$$
Rouché on a small fixed circle around $C$ gives one simple root for all sufficiently large $N$ in the sector. The derivative limit gives uniqueness on any bounded disk for large enough $|N|$. Hence the root is holomorphic, and the original positive sequence lies on this graph eventually.

We justify the simultaneous zero assertion since a discrete sequence alone would not suffice. At each of its sufficiently large points the common analytic curve is locally contained in the simple zero graph of $U$. A one-dimensional analytic germ contained in a regular graph coincides with it locally. Consequently each of the other continued fields vanishes on an open piece of the graph and hence throughout it by the identity theorem. In particular the regular opposite saddle equation holds everywhere there. Its central implicit expansion now gives the asserted full series uniformly on smaller sectors, yielding (1).

**What worked.** The separate shifted contours give a difference of Gaussian integrals with a simple zero. On every fixed bounded displacement disk the chosen field then has the nonzero limiting derivative (3), even if the regular amplitude of the opposite field vanishes to high order at the saddle. The [checks](check_exceptional_line.py) test both Gaussian signs, the derivative and the coordinate inversion.

**What remains.** Equation (5) determines the displacement from the changed traces. It does not prove $A_0=0$ or identify the resulting graph with the matching diagonal. The previous comparison of two distinct spectral points divides by $\alpha-\gamma$, which vanishes here.

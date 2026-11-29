# Two finite complex continuations inside the protected sectors

The two native sectors in the [ninefold construction](two-open-passages-around-a-resonant-insert.md) lie outside the physical disk of radius $1.8$. Their soft boundaries can block both complex-coordinate paths to infinity. Two central ovals nevertheless force contradictions using only finite continuation.

The native total $U$ extends holomorphically to $|z|,|w|<1.8$ with $z=x+iy$ and $w=x-iy$. Indeed its outgoing layer is supported outside the disk. For each physical source $p$, the nonvanishing product $(z-p)(w-\bar p)$ has a single holomorphic logarithm on the bidisk, fixed by its positive value on the real diagonal. The compact-source Hankel layer gives a single physical analytic germ throughout this bidisk. A regular Helmholtz solution on an open disk has the same property in every strictly smaller bidisk, by Green representation on an intermediate circle.

## The radial ripple has incompatible tangent lines at an accessible ordinary point

For $R(t)=1+(t^9+t^{-9})/40$, the characteristic projection of the radial graph is $(f,g)=(tR,R/t)$. Take $t=s e^{i\pi/9}$ and $s_\pm=(20\pm\sqrt{399})^{1/9}$. On the reciprocal parameter segments $1\le s\le s_+$ and $s_-\le s\le1$, $R=1-(s^9+s^{-9})/40$ decreases from $0.95$ to zero when moving from $1$ to either endpoint. The **two projected physical points** $f,\bar g$ run on the same radial half-line with moduli $sR$ and $R/s$. Their largest modulus is
$$
 M=y^{1/9}\left(1-\frac{y+y^{-1}}{40}\right)<1.043,\qquad
 y=2+\sqrt{24/5}.
$$
Differentiation of $sR$ on $s\ge1$ gives $s^9=y$ at the maximum. Replacing $s$ by $1/s$ exchanges the projections. The entire continuation uses less than the stated empty disk.

At both endpoints $(f,g)=(0,0)$, and the tangent slope $dg/df=t^{-2}$ exists and is nonzero because each zero of $R$ is simple. The slopes have different moduli. If $U$ vanished on the original central boundary, the physical analytic function on the bidisk would vanish along both branches. The first nonzero homogeneous term of its Taylor expansion at zero is harmonic by $4U_{zw}+k^2U=0$, hence equals $A z^m+B w^m$ with $m\ge1$. This polynomial cannot vanish at both such tangent directions. The contradiction excludes the original ripple for every traveling wave. This applies to both independent interior eigenfunctions as well: neither can extend as a nontrivial regular Helmholtz wave to a disk of radius greater than $M$. [General algebraic tangent obstruction](algebraic-tangent-entire-waves.md)

Rotating this explicit path gives nine necessary material intersections for any attempted native realization of this ripple: each of its nine indentation rays must meet native material between physical radii $0.95$ and $M$. An intersection blocks the indicated path only.

The smooth native sector pieces themselves have no open real Cartesian algebraic arc. On any radial analytic piece of their boundary the angular coordinate has the form $P(r)\pm Q(r)[1-((r-11.4)/9.6)^{24}]^{1/24}$, where $P,Q$ are polynomials and $Q$ is nonzero. This is a nonconstant algebraic function $\Theta$ of $r$: the bracketed polynomial has simple zeros, so its 24th root is nonrational. A Cartesian polynomial relation after $z=r e^{i\Theta},w=r e^{-i\Theta}$ would make $e^{i\Theta}$ algebraic over $\mathbb C(r)$. Indeed distinct monomials give distinct pairs of radial degree and exponential power. But $\Theta$ has a pole on its compact normalization where $e^{i\Theta}$ has an essential singularity. The finitely many seams and radial extrema contain no open wall arc.

## The smooth affine replacement has another accessible real zero branch

For the [first implicit replacement](counterexample_implicit_oval_passages.py),
$$
 P=zw-1-0.015(z^9+w^9).
$$
On every axis $\theta_j=2\pi j/9$ the equation $r^2-1-0.03r^9=0$ has a central root $r_c\in(1,1.02)$ and a second root $r_*\in(1.5,\sqrt{2.5})$. Indeed $(r^2-1)/r^9$ increases to its maximum at $r^2=9/7$ and decreases thereafter. Between these roots take $p=zw$ on the real interval $(r_c^2,r_*^2)$. The two roots $X,Y$ of
$$
 X+Y=(p-1)/0.015,\qquad XY=p^9
$$
are positive real, since $(p-1)/(0.03p^{9/2})>1$ there. Then $z=e^{i\theta_j} X^{1/9}$, $w=e^{-i\theta_j}Y^{1/9}$ give a path from the small real oval to the tip of the other real branch. Both projected moduli are below $100^{1/9}<1.67$ since $p<2.5$. The two endpoints are regular points of the complex algebraic curve. The zero trace thus continues onto both outer real arms near their turning point and along each arm up to its first hit on native material.

Take the axis $40^\circ$ halfway between the two physical passages at $0^\circ$ and $80^\circ$ of the stored layout. The outer arms have angles $40^\circ\pm\phi(r)$, where
$$
 \phi(r)=\tfrac19\arccos[(r^2-1)/(0.03r^9)]<\pi/18,\qquad r>r_*.
$$
Until radius two, the small sector is centered at $40^\circ$ and fills a symmetric angular interval at each radius on which it is present. At $r=2$ it covers both arms and the entire interval between them:
$$
 ((11.4-2)/9.6)^{24}
 +[(\pi/18)/(2\pi/9-0.21)]^{24}<1 .
$$
At its first arm contact, therefore, the entire cross-section between the arms is solid. The portion of the wedge accessible from just beyond the outer branch tip before that contact is a nonempty bounded fluid region. Its boundary consists only of the continuing zero arms and the zero native wall. The other physical sector is on the complementary angular interval and does not enter this cap.

On each radial slice the angular width is at most $\pi/9$. Extending a Dirichlet function by zero across any removed angular intervals and applying one-dimensional Poincaré gives a lower Rayleigh bound $(9/2)^2=20.25$ for this cap. The restriction of $U$ would be a nonzero Dirichlet eigenfunction there. Its zero trace also gives $H^1_0$ by truncating the real and imaginary parts above and below small positive thresholds, since each is continuous with zero boundary values. On the other hand the central domain contains the disk of radius $0.98$, so its second eigenvalue is at most $(j_{1,1}/0.98)^2<16$. This contradiction excludes the indicated fixed layout, independently of the computed scattering residual.

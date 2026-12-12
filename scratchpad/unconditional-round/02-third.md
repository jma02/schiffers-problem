# Exactly two fillings of a smooth join for a single Herglotz incidence

In every dimension $n\ge3$ there is an explicit family of source-free exterior scattering problems in which precisely two sound-soft solids in a smooth enclosure give the same nonzero far field. The smaller candidate has one obligatory radiating component. The other candidate adds a detached component with empty alternative filling. Both real quadratures are independent in its interior, which has exactly one complex nonzero chamber. Thus component switching, chamber filling and local Dirichlet gluing cannot by themselves produce a third candidate. The incident density in this construction is smooth on the sphere. The single prescribed traveling plane wave remains open.

## The field

Scale to $k=1$. Put $m=n/2$, $J(t)=t^{-m}J_m(t)$, $Y(t)=t^{-m}Y_m(t)$ and $H=J+iY$, using the ordinary Bessel functions. Set $A=0$, $B=L e_3$, $z=x_1+i x_2$, $r=|x-A|$ and $s=|x-B|$. Consider

$$
 U=z\,[Y(r)+J(s)],\qquad
 p=z\,[iJ(r)+J(s)],\qquad
 w=-izH(r).
$$

Then $U=p+w$. Translation by $B$ preserves $z$. For either center the Laplacian on $z f(t)$ reduces to $z[f''+(n+1)f'/t]$, so all three fields solve Helmholtz off $A$. The incident $p$ is entire Herglotz with smooth density. Indeed $zJ(t)$ is a nonzero constant times the derivative $(\partial_1+i\partial_2)\int_{S^{n-1}}e^{i\omega\cdot(x-C)}\,d\omega$ for center $C=A,B$, by the radial Bessel derivative identity. The Hankel asymptotic gives $w$ outgoing with far field a nonzero constant times $\omega_1+i\omega_2$. The total has a nonremovable dipole singularity at $A$.

## The two solids and the exact count

Let $a,b$ be the first positive zeros of $Y,J$, respectively. Both are simple. For large $L$, the real amplitude $Q(x)=Y(r)+J(s)$ has a smooth analytic radial zero graph near radius $a$ about $A$, and another near radius $b$ about $B$. Let $K,P$ be their filled solids. To check the graphs and their interiors, take fixed disjoint radius intervals about the two first zeros in the respective radial coordinates, on each of which the native derivative has constant sign bounded away from zero. The remote term tends uniformly to zero in $C^1$ on each fixed center neighborhood by large-argument Bessel asymptotics. Each ray has exactly one zero in its interval by monotonicity and opposite endpoint signs. On the ball below that interval the native amplitude has fixed sign and is bounded away from zero, since $J(0)\ne0$ and $Y(t)\to-\infty$ as $t\downarrow0$. The remote term cannot add a zero there. In particular $Q\ne0$ in both punctured interiors, and also at $B$. The two closed solids are separated for large $L$.

Both $K$ and $W=K\cup P$ have connected exterior and analytic boundary. Restricting $U$ gives the physical Dirichlet solution for either, hence the same nonzero far field. On $P^\circ$ the two real quadratures are $x_1Q,x_2Q$, independent even on any open subset. Removing their common axis of codimension two leaves that interior connected. The regular field on both sides of $\partial P$ makes its component far field zero by Green's identity.

Now allow **any** matching $C^2$ solid $S\subseteq W$ with connected exterior. Rellich and continuation identify its total field with $U$ throughout $E_S\setminus\{A\}$, which is connected because puncturing a connected open set in dimension at least two preserves path connectivity. The pole forces $A\in S^\circ$. If it were on the wall, an open exterior cone contains a ray with $z/r\ne0$, along which $zY(r)$ diverges like $r^{1-n}$, contradicting boundary continuity. At every other wall point one therefore has $U=0$. In $K^\circ\setminus\{A\}$ and $P^\circ$, this zero set is contained in $\{z=0\}$. A wall point in either open set would supply an entire hypersurface patch in a codimension-two plane. Hence each connected interior is wholly occupied or wholly free. The pole makes $K$ compulsory. Regular closedness leaves exactly $K$ and $K\cup P$. In particular their join is minimal among pair joins inside $W$, independently of the list outside $W$.

The usual room-replacement rigidity already limits whole-room replacements on a transverse switching carrier to the two original fillings. Here the join is smooth and there is only one local choice to switch. The example preserves the homogeneous Helmholtz equation, outgoing radiation, nonzero measured scattering, independent interior quadratures and the exact relative count. It does not supply the plane-wave asymptotic or assert global finiteness for Herglotz incidence. A proof by forcing a third needs an additional property that rules out this topology for the prescribed single atom. [Minimal pair join](../../finite-list/finite_list.tex#L9377) · [Whole-room replacements](../../finite-list/finite_list.tex#L18639)

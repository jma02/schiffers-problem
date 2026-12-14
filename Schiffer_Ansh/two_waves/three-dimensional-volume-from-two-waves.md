# A three-dimensional volume bound for two prescribed plane waves

Let $D_1,D_2$ be bounded sound-soft solids in $\mathbb R^3$ with $C^2$ boundaries and connected exteriors $E_1,E_2$. The solids may have any finite number of components. Let $G$ be the unbounded component of $E_1\cap E_2$. Assume that for $k>0$ and two fixed distinct incident directions $d_1,d_2$, possibly opposite,
$$
        u^\infty_{D_1}(\hat x,d_j)=u^\infty_{D_2}(\hat x,d_j)
         \qquad(\hat x\in S^2,\ j=1,2).
$$

**Theorem.** Every nonempty connected component $C$ of either $E_i\setminus\overline G$ satisfies
$$
               |C|>2.035\,\frac{4\pi}{3}\left(\frac{\pi}{k}\right)^3.
 \tag{1}
$$
The same holds if $G$ includes any bounded joint-fluid components on which both total fields agree. In particular, when the joint exterior is connected, two prescribed waves distinguish $D_1\ne D_2$ whenever each component of either open material difference has volume at most the right side. This applies to strictly nested obstacles. When the joint exterior is disconnected, the regions in (1) can include fluid cut off from infinity.

This is a volume restriction with no convexity or shape condition. The unit of volume is that of a ball having first Dirichlet eigenvalue $k^2$. The [earlier three-dimensional estimate](../scratchpad/soft-third-eigenvalue-volume-gap.md) gives the factor $2+1.8\cdot10^{-14}$ from three low eigenvalues. Here we use four eigenfunctions at the same eigenvalue. The main idea is that on a small enough region both signs of any eigenfunction must be concentrated near their maxima. With four independent eigenfunctions we can make the convex hulls of the positive and negative maximum sets intersect. Quantitative concentration then conflicts with orthogonality.

## 1. From the two measurements to the maximum sets

We recall the [four independent solutions argument](two-prescribed-eigenspaces.md). On $C$ the two total fields for $D_i$ vanish on $\partial C$. At points of the native wall this is the boundary condition. At boundary points in $E_i$ the other wall gives zero by taking limits through $G$, using Rellich uniqueness and continuation there. The fields are continuous up to this boundary and belong to $H^1_0(C)$ by truncating real components above positive height in absolute value and passing to the limit in $H^1$. This uses no regularity of $\partial C$. The component is bounded. If the solids differ, some such component exists because the solids are closures of their interiors.

A real linear relation among the four real and imaginary parts on $C$ would give $\Re(c_1 u_1+c_2 u_2)=0$ throughout $E_i$, writing $u_j$ for the two total fields. At infinity the real combination of the plane waves would tend to zero, hence vanish identically by averaging squared modulus on a ray separating the distinct frequencies. The remaining scattered combination is purely imaginary and outgoing, hence also incoming, so it is zero. The incident combination itself therefore vanishes on the obstacle wall. For nonopposite directions the real incident relation already gives $c_1=c_2=0$. For opposites the incident combination is constant along every line perpendicular to $d_1$. Its vanishing on the wall forces vanishing throughout the bounded solid, again giving $c_1=c_2=0$.

Rescale lengths by $k/\pi$ so the eigenvalue becomes $\pi^2$. Denote the rescaled region by $\Omega$, put $V_0=4\pi/3$, and take the real four-dimensional span of the restrictions. Each member is a Dirichlet eigenfunction, analytic inside $\Omega$ and continuous after extension by zero. Each nonzero member changes sign, by simplicity and positivity of the ground state on a connected open set.

There is a nonzero member $u$ for which the convex hulls of the points attaining $\max u$ and $\max(-u)$ meet. Indeed on the $L^2$ unit sphere of the span, which is a three-sphere, consider
$$
             u\longmapsto
             \frac{\int_\Omega x\,u_+^m}{\int_\Omega u_+^m}
              -\frac{\int_\Omega x\,u_-^m}{\int_\Omega u_-^m},
         \qquad u_\pm=\max(\pm u,0).
$$
For each positive integer $m$ this is continuous and odd into $\mathbb R^3$, so has a zero by Borsuk–Ulam. Pass to a subsequence with $m\to\infty$ on which the chosen functions converge uniformly to a member $u$ of the unit sphere, by finite dimensionality. Outside any neighborhood of the positive maximum set the limiting value of $u_+$ is strictly below its maximum. A ball about a maximizer has values above that outside bound by a fixed margin, also for all sufficiently late functions. Thus the fraction of the positive weight outside the neighborhood tends to zero by a geometric bound. Apply the same argument to the negative weight. Any limit of the common centers is in both compact convex hulls. In particular there are finite convex combinations of positive and negative maximum points with the same center.

Write
$$
 f_\pm=\frac{u_\pm}{\|u_\pm\|_2},\qquad
 v_\pm=\frac{|\{\pm u>0\}|}{V_0},\qquad
 c_\pm=\frac{\|f_\pm\|_\infty}{\sqrt{\pi/2}} .
$$
The two functions $f_+,f_-$ are orthonormal after extension by zero. Testing the eigenfunction equation by the sign parts gives $\|\nabla f_\pm\|_2^2=\pi^2$. Faber–Krahn gives $v_\pm\ge1$. To prove (1), suppose
$$
               v_++v_-\le 2.035,\qquad 1\le v_\pm\le1.035 .
 \tag{2}
$$

## 2. A lower bound on the two maxima

Let $f$ denote either normalized sign part, $v$ its volume ratio, $c$ its normalized maximum, and let $R=v^{1/3}$. Its symmetric decreasing rearrangement $g$ has norm one, maximum $\sqrt{\pi/2}\,c$ and vanishes at radius $R$. The Pólya–Szegő inequality gives $\int|\nabla g|^2\le\pi^2$.

For $q>0$ set
$$
              S=\pi+q-\arctan q,\qquad \lambda=S/R,\qquad s=q/\lambda .
$$
On $s<r<R$ the positive radial function $\sin(\lambda(R-r))/r$ solves the eigenfunction equation at $\lambda^2$, vanishes at $R$ and has zero derivative at $s$ because $\lambda(R-s)=\pi-\arctan q$. Consequently the energy of $g$ in this shell is at least $\lambda^2$ times its squared norm there. This follows also by dividing a test function by the positive solution and integrating the cross term, then using density for functions with zero outer trace. The inner ball has squared mass at most $(4\pi/3)s^3(\pi/2)c^2$. Therefore
$$
      \pi^2\ge\lambda^2\left(1-\frac{2\pi^2}{3}s^3 c^2\right),
 \qquad
      c^2\ge B_q(v):=\frac{3S}{2\pi^2 q^3}
                           \left(\frac{S^2}{v}-\frac{\pi^2}{v^{1/3}}\right).
 \tag{3}
$$
The function $B_q$ is decreasing and convex for $1\le v\le1.035$ by differentiation, since $S\ge\pi$. Use $q=1$ separately and $q=4/5$ for the average. By (2)–(3),
$$
       c_\pm^2\ge B_1(1.035)>0.574,\qquad
       \frac{c_+^2+c_-^2}{2}\ge B_{4/5}(1.0175)>0.655 .
 \tag{4}
$$
The rational checks at the end include both inequalities.

## 3. An incompatible upper bound from translated balls

Let
$$
 \phi(x)=\sqrt{\pi/2}\,\frac{\sin(\pi|x|)}{\pi|x|}
              \ \ (|x|<1),\qquad \phi(x)=0\ \ (|x|\ge1)
$$
with its continuous value at zero. This is the positive unit-norm first eigenfunction of the unit ball, extended by zero. Write $\phi_z(x)=\phi(x-z)$. For every maximizer $z$ of the normalized sign part $f$,
$$
                        \langle f,\phi_z\rangle\ge c .
 \tag{5}
$$
Indeed $\Delta f+\pi^2 f\ge0$ distributionally on the entire space. To see this for the positive sign, test the equation of $u$ by a nonnegative smooth compactly supported function times $\min(1,u_+/\epsilon)$. The derivative falling on the truncation contributes a nonnegative gradient square. Drop it and let $\epsilon\downarrow0$. Use $-u$ for the other sign. For smooth mollifications of $f$, the spherical mean $m(r)$ about $z$ then satisfies $(rm)''+\pi^2(rm)\ge0$. The initial data of $rm$ are $0,m(0)$. The kernel $\sin(\pi(r-t))/\pi$ is nonnegative for $0\le t\le r\le1$. Thus $m(r)\ge m(0)\sin(\pi r)/(\pi r)$ there. Passing to $f$ by continuity and integrating against $\phi_z$ proves (5).

For two centers at distance $r$ write $K(r)=\langle\phi_z,\phi_{z'}\rangle$. It is nonincreasing by writing each factor as an integral of indicators of concentric balls and using monotonicity of intersection volume with distance. Spherical integration gives
$$
 K(r)=\left(1-\frac r2\right)\frac{\sin(\pi r)}{\pi r}
             +\frac{1-\cos(\pi r)}{\pi^2r}\quad (0<r\le2)
 \tag{6}
$$
and $K(0)=1$, $K(r)=0$ for $r>2$. For example the radial integral after integrating the angle is
$$
  \frac1{\pi r}\int_{\max(0,r-1)}^1
          \sin(\pi t)\left(\cos(\pi(t-r))-
                    \cos(\pi\min(1,t+r))\right)\,dt ,
$$
which gives (6) on both sides of $r=1$. We use
$$
 \begin{array}{ll}
      K(r)\le 1-0.71 r^2 & (0\le r\le1.1),\\
      K(r)\ge 0.972-1.2 r^2 & (r\ge0).
 \end{array}
 \tag{7}
$$

Two maximizers of the same sign have distance less than $1.1$. In fact by (5), $2c\le\|\phi_z+\phi_{z'}\|_2$, so $K(r)\ge2c^2-1>0.148$. But $K(1.1)\le1-0.71(1.1)^2=0.1409$.

Take the two finite convex combinations of maximizers from Section 1. Write their points as $x_i,y_j$, their weights as $a_i,b_j$ and their common center as $z_*$. Set
$$
       P=\sum_i a_i\phi_{x_i},\quad Q=\sum_j b_j\phi_{y_j},\quad
       W=\sum_i a_i|x_i-z_*|^2+\sum_j b_j|y_j-z_*|^2.
$$
The weighted squared distance between one point of each sign averages to $W$. The sum of the corresponding averages within the two signs is $2W$. Consequently (7) gives
$$
        \|P\|_2^2+\|Q\|_2^2\le2-1.42 W,\qquad
        \langle P,Q\rangle\ge0.972-1.2 W .
 \tag{8}
$$

For $0<t<1$ use orthogonal projection onto $f_+,f_-$ and complete squares on each of these two directions. The form $\|P\|^2+\|Q\|^2-2t\langle P,Q\rangle$ is nonnegative on the orthogonal complement. In the $f_+$ direction it bounds $(1-t^2)\langle P,f_+\rangle^2$ from below, and in the $f_-$ direction it bounds $(1-t^2)\langle Q,f_-\rangle^2$ from below. By (5),
$$
       (1-t^2)(c_+^2+c_-^2)
         \le\|P\|^2+\|Q\|^2-2t\langle P,Q\rangle .
$$
Choose $t=71/120$, for which $1.2t=0.71$. The terms in $W$ in (8) cancel and yield
$$
             \frac{c_+^2+c_-^2}{2}
                 \le \frac{1-0.972t}{1-t^2}<0.654 .
$$
This contradicts (4). Scaling back proves (1).

## 4. Arithmetic verification and scope

The [verification script](check_three_dimensional_volume.py) uses exact fractions for all comparisons. We give the details for reproducibility. For (4) use
$3.141592653589<\pi<3.141592653590$ from the alternating series in Machin's formula. Use $\arctan(4/5)=\pi/4-\arctan(1/9)$, and lower bounds $1.0115,1.00579$ on the cube roots of $1.035,1.0175$, respectively. Substitute a lower bound for $S$ and an upper bound for $\pi$ in the positive subtracted expression in (3) as implemented in the script.

For (7) group (6) in pairs of powers,
$$
         K(r)=\sum_{j=0}^\infty
           \frac{(-1)^j\pi^{2j}r^{2j}}{(2j+1)!}
                          \left(1-\frac{jr}{2j+2}\right).
$$
On $[0,1.1]$ the absolute terms decrease from $j=1$ onward, since $(1.1\pi)^2<20$ and the factors in parentheses decrease. The sum through $j=5$ bounds $K$ below and through $j=6$ bounds it above. Use the lower and upper endpoints for $\pi$ according to the sign of each paired term. For the lower inequality in (7) subtract $0.972-1.2r^2$ from this lower polynomial. For the upper inequality subtract the upper polynomial from $1-0.71r^2$ and remove a factor $r^2$. Both resulting polynomials have positive Bernstein coefficients on each of 16 equal subintervals. Explicitly, after mapping the subinterval to $[0,1]$, for coefficients $a_j$ of the ordinary powers and degree $m$ the Bernstein coefficients are $\sum_{j=0}^i a_j\binom ij/\binom mj$ for $0\le i\le m$. This proves positivity by the nonnegative Bernstein basis. Above $1.1$ the lower inequality follows from nonnegativity.

The volume calculation applies to any four-dimensional real subspace of a single Dirichlet eigenspace on a bounded connected open subset of $\mathbb R^3$ whose members extend continuously by zero. It needs the measured fields only to produce such a subspace. The bound leaves larger discrepancies possible. It gives no upper bound on their size from the two patterns and does not establish unrestricted uniqueness.

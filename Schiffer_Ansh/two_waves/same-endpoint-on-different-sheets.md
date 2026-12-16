# Two zero curves with the same limiting point and different windings

Use one prescribed incident plane wave at any $k>0$ in the plane. Let $D,D'$ be bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors. Suppose their full complex far fields agree. Write $E$ for the exterior of $D$. Use the independent complex coordinates $X=x_1+i x_2$, $Y=x_1-i x_2$. The complexified total field $U$ solves $U_{XY}=-pU$, $p=k^2/4$.

In the [distinct endpoint argument](two-distinct-limits-at-an-isolated-singularity.md) two continued zero arcs have to reach **different** points in $E$ for a contradiction. Here the points **coincide**. We prove that every material component about which the two paths have different winding can be deleted without changing the pattern. If two prescribed waves match, **the same components can be deleted simultaneously for both waves**. In particular, winding about the whole obstacle excludes agreement even at a single direction. No bound on the order of branching is needed, and the test also applies to logarithms.

## 1. The paths and the result

Start at a real analytic arc of $\partial D'$ in $E$ exposed to the unbounded common exterior, at a marked point $P_o$. Use a second real analytic arc of $\partial D$ at $P_i$. The local arc equations in the independent coordinates are $X=S_o(Y)$ and $X=S_i(Y)$. Both are zero curves of $U$, the first by exterior equality and the second by analytic Dirichlet regularity. We identify physical points with their complex coordinates $X$.

We give a precise version of the access needed for the test.

* Follow a piecewise smooth physical path in $E$ from $P_o$ to $P_i$, with only the terminal point on $\partial D$. The vertical coordinate $Y$ follows its conjugate path. Along this path continue the outer horizontal zero $q_o=S_o(Y)$ inside $E$. At $P_i$ start the second horizontal zero $q_i=S_i(Y)$. All continuations are by holomorphic germs in a common parameter, with $Y$ regular at both marks. We allow critical points of $Y$ after leaving the marks.
* Continue $Y,q_o,q_i$ on either of two further paths, labeled $+$ and $-$. The two $q$ tracks stay in $E$ on departure. Along **both** paths the horizontal tracks approach the same point $Q\in E$. The continuation of $Y$ after the second mark is unrestricted by the material.
* The two horizontal accesses to $Q$ on each path consist of the outer track, and the physical path to $P_i$ followed by the inner track. Join them at $Q$ to make a closed loop, following the outer track forward and the inner access in reverse. At $P_i$ round the path through its local exterior. Use a fixed short completion in a disk in $E$ about $Q$ on any sufficiently late portion. Require the same horizontal lifts at $Q$ for the two terminal paths, for each track separately. Equivalently the two routes for each track are homotopic relative to their ends in $E$ after this rounding. Let $m_j$ be the winding of the resulting closed loop about the $j$-th connected solid component $D_j$ of $D$.

The following simple sufficient escape condition is convenient. Use a real parameter $t\to+\infty$ on the two continuations, with finite total lengths of the terminal $q$ tracks. For one complex unit $\omega$ assume
$$
    Y_\pm(t)=\pm t\omega+o(t),\qquad
             \operatorname{var}_{[1,t]}Y_\pm=O(t).                 \tag{1}
$$
For example one can turn around a pole to select two opposite rays. Section 5 gives a logarithmic example where neither path is a ray in the parameter.

**Theorem.** Under these access hypotheses and (1), deleting every component with $m_j\ne0$ leaves the same scattered field in $E$. If $D$ is connected, $m_1\ne0$ is impossible. The same impossibility holds if every $m_j$ is nonzero. For any particular nonzero $m_j$, $k^2$ must be a Dirichlet eigenvalue in $D_j$. For agreement at two distinct prescribed directions the real multiplicity in each such $D_j$ is at least four.

The winding condition and all the paths involve only the geometry. There is no need to choose the second wave using the first observation. In particular, among the obstacles producing a given pair of patterns, if $D$ has the smallest possible number of material components, **all these windings are zero**.

## 2. An integral around a closed horizontal path

Take a fixed $Y_b$ on the initial physical portion between the marked points. The argument works for all $Y_b$ on a small open subarc of that portion. Translate the horizontal coordinate to $x=X-Q$, and put $y=Y-Y_b$. Fix a polygonal path $\Gamma$ from 0 to 0 in $E-Q$ connecting the specified two lifts. The two lifts need not be the same. Choose $\Gamma$ in the homotopy class starting on the inner lift and ending on the outer lift. It may intersect itself. We arrange that it has finitely many transverse double points, distinct initial and final short segments and no interior visit to 0. Write $W(x,y)=U(Q+x,Y_b+y)$ with continuations along these paths. Define
$$
     f(x)=W_x(x,0),\qquad
     I(\lambda)=\int_\Gamma e^{-\lambda x} f(x)\,dx,\qquad
     C(z)=\int_\Gamma\frac{f(x)}{x-z}\,dx .                         \tag{2}
$$
Each passage takes its own determination of $f$. In particular $I$ is entire of exponential type.

We first show that for **every** $\epsilon>0$,
$$
            \sup_{|\lambda|\le R}|I(\lambda)|\le
                  C_\epsilon e^{\epsilon R}\qquad(R>0).           \tag{3}
$$

For the continuation along the two vertical paths, use the construction of [Section 2 of the distinct endpoint proof](two-distinct-limits-at-an-isolated-singularity.md). On the initial physical portion one has the Green formula in both coordinates, with the analytic rim germ at $P_i$. Beyond it use, with $h=W_x$ and either moving zero $u=q-Q$ on its own lift,
$$
        \frac{d}{dt}h(x,y(t))=-p y'(t)\int_{u(t)}^x h(s,y(t))\,ds ,
         \qquad W(x,y(t))=\int_{u(t)}^x h(s,y(t))\,ds .             \tag{4}
$$
The primitive on the simply connected horizontal cover is single valued. The first zero gives (4) on the approach to the second arc and continuation through it, so the second zero also persists on its marked lift. On compact paths the bounded primitive on a finite chain of disks gives existence and uniqueness by iteration. This use of (4) permits the two endpoints of $\Gamma$ in the same horizontal disk downstairs to have different values.

Along either terminal path we need the estimates
$$
   \sup_{x\in\Gamma}|W_x(x,y(t))|\le C e^{C\sqrt t},\qquad
   |W(0_{\rm start},y(t))|+|W(0_{\rm end},y(t))|
                                        \le e^{o(\sqrt t)} .       \tag{5}
$$
For clarity, the last bound means an upper bound by $C_\epsilon e^{\epsilon\sqrt t}$ for every $\epsilon>0$. Here is the proof. Fix a finite chain of closed disks along the lifted $\Gamma$ with joints in successive overlaps and a terminal disk at either end. Work late enough that each moving zero stays in its terminal disk. Give the chain its length distance through the specified joints, keeping separate passages separate. For fixed $H>0$ weight the supremum of $|h|$ by $\exp(-H\operatorname{dist}(x,u(t)))$. In this norm the primitive based at $u(t)$ has norm at most $1/H$ by integration along a shortest path. The change in norm due to moving the base over length $l$ costs at most $e^{Hl}$. Thus from time $T$ to time $t$ the weighted norm grows by a factor at most
$$
               \exp\!\left(H\operatorname{length}(u|_{[T,t]})
                         +p\operatorname{var}_{[T,t]}y/H\right).
$$
This also follows directly by Gronwall with the moving weight. Take $H=\sqrt t$ and use the finite diameter to obtain the first bound. For a prescribed small $\delta>0$ start so late that both the remaining length and the distance to the corresponding endpoint are below $\delta$. Use $H=\sqrt{t/\delta}$, integrate just from that zero to its endpoint, and apply the estimate separately at the two ends. The cost is $C_\delta\exp(C\sqrt{\delta t})$, proving (5).

The identity
$$
 \frac{d}{dt}\left(e^{-\lambda x+p y/\lambda}W_x\right)
         =\frac{p y'}{\lambda}
               \partial_x\left(e^{-\lambda x+p y/\lambda}W\right)
                                                                    \tag{6}
$$
holds also on the initial continuation, with its path parameter. Both endpoints project to **the same** $x=0$. Fix a unit complex $\zeta$ with $|\Re(\omega/\zeta)|\ge\delta>0$ and put $\lambda=R\zeta$. Choose the sign in (1) making $\Re(\pm\omega/\zeta)\le-\delta$, and integrate up to $t=TR^2$. At the terminal time the integral of the left-hand primitive over $\Gamma$ is bounded by
$$
          C\exp\!\left(R\big(\max_\Gamma|x|+C\sqrt T
                                  -p\delta T+o(1)\big)\right).
$$
Choose $T$ fixed sufficiently large for this to decay exponentially. The integral of the endpoint difference on the right in (6) has size $e^{o(R)}$ by (5), since $p\Re(y/\lambda)$ is bounded above along the entire chosen path for $R\ge1$ and $\operatorname{var} y=O_T(R^2)$. The fixed initial part has bounded cost. All these bounds are uniform on the stated angles. Thus $\log^+|I(R\zeta)|=o(R)$ there.

On the omitted arcs of total length $O(\delta)$ use $\log^+|I(R\zeta)|=O(1+R)$ directly from (2). The Poisson bound for the subharmonic function $\log^+|I|$ on $|\lambda|\le R/2$ costs at most three times the boundary mean. First let $R\to\infty$ with fixed $\delta$, then let $\delta\downarrow0$. This proves (3).

## 3. The endpoint jump and the physical components

By Cauchy's inequalities and (3) the moments $\mu_l=\int_\Gamma x^l f(x)\,dx$ satisfy $\limsup_{l\to\infty}|\mu_l|^{1/l}=0$. Indeed $|\mu_l|=|I^{(l)}(0)|$ and we can take radius $l/\epsilon$ in Cauchy's inequality. Hence
$$
                          -\sum_{l\ge0}\mu_l z^{-l-1}               \tag{7}
$$
is a single-valued holomorphic function on $\mathbb C\setminus\{0\}$. It agrees with $C$ near infinity.

Continue $C$ from infinity in $E-Q$ to a small disk about 0, off the end segments. Arrange transverse crossings of ordinary segments, avoiding the double points and vertices. At each crossing the continuation differs from the direct integral by a signed $2\pi i$ times the corresponding density, by contour deformation. All such previously added terms continue to the whole final small disk, since the horizontal access is in the physical exterior. A further small positive circle about 0 crosses the initial and final segments with opposite orientations. The change is therefore, up to overall sign,
$$
                      2\pi i(f_{\rm end}-f_{\rm start})
$$
as a germ. The single-valued expression (7) forces the two density germs to agree. This step uses both coincident endpoints. With distinct endpoints the term on the right of (6) would contain another exponential in $\lambda$.

At a physical vertical base $Y_b$ the change in $f$ between the two sheets is the $X$ derivative of
$$
 P(X,Y)=-\frac{i}{2}\sum_j m_j\int_{\partial D_j}
            J_0\!\left(k\sqrt{(X-s)(Y-\bar s)}\right)
                    \sigma_j(s)\,ds_{\rm arc},                    \tag{8}
$$
where $\sigma_j=-\partial_\nu U$ for the normal pointing out of $D$. Indeed the outgoing single layer uses $(i/4)H_0^{(1)}$, whose logarithmic term is $-(4\pi)^{-1}J_0(k\sqrt z)\log z$ with $z=(X-s)(Y-\bar s)$. See [the physical circuit calculation](one-wave-at-a-simple-pole.md), Section 2. Thus $P_X$ vanishes near $Q$ for each of the indicated $Y_b$. Since $P$ is entire, $P_X=0$ identically. Then $P=0$ by $P_{XY}=-pP$.

Let $w_j$ be the outgoing layer of $\sigma_j$ on $\partial D_j$ alone. The physical restriction of (8) is a nonzero constant times the integral of plane waves with angular density equal, up to normalization, to the far field of $\sum_j m_j w_j$. This follows by the angular average formula for $J_0$. Fourier uniqueness and Rellich imply $\sum_j m_j w_j=0$ on $E$. For each $m_j\ne0$ the other terms divided by $-m_j$ extend $w_j$ through its own solid, since the components are separated. This gives an entire outgoing solution, hence $w_j=0$ outside its own solid. This independence argument allows individual layers which already vanish outside their sources.

Removing all such components now works by using the incident wave plus the remaining layers. The resulting total wave is defined through the removed components and has all the required traces on the others. The exterior stays connected. At least one component remains, since otherwise the incident plane wave would vanish on the original boundary. Each removed component supports the nonzero continued total field with zero Dirichlet trace, proving the eigenvalue assertion. With two distinct waves the [four real fields are independent](two-prescribed-eigenspaces.md) on each removed open set, proving the multiplicity assertion. This completes the theorem.

## 4. Escape only along a sequence, including an isolated essential singularity

The same theorem holds under the following alternative to (1). On a common finite root cover near a terminal parameter $s=0$, suppose $q_o,q_i$ are holomorphic through zero with value $Q$, while $Y$ has a nonremovable isolated singularity there. Use one common access to this end. There is **no** assumption on the relative vanishing orders of the horizontal tracks. Together with the [different endpoint result](two-distinct-limits-at-an-isolated-singularity.md), for a connected $D$ the only remaining possibility in that setting is equality of the limiting point **and** equality of the winding about $D$.

For a pole the inverse in a local root coordinate supplies (1). For an essential singularity use [Section 3 of the different endpoint proof](two-distinct-limits-at-an-isolated-singularity.md) with any unit rotation of $Y-Y_b$. We specify the estimates used. There are $M_j\to\infty$ and accesses to $y=\pm M_j\omega$ of variation $O(M_j)$ in $y$. The initial approach to size $o(M_j)$ has variation $o(M_j)$. The rest consists of rotation at that small modulus and a straight radial increase in $y$. The horizontal tracks have bounded length on the initial approach and length $o(1)$ on the rest, where they are within $o(1)$ of $Q$. Indeed the maximum-modulus construction there first follows a fixed compact access, a bounded turn and a radius in the $s$ disk towards 0. In the final logarithmic chart the $s$ length is $o(1)$, and both horizontal derivatives in $s$ are bounded. One can make all the turns after a fixed initial access in a disk in which the two horizontal images lie in a single disk about $Q$ in $E$. Thus the two horizontal lifts are fixed, independent of $j$ and of the sign.

On the initial approach the weighted estimate of Section 2 with $H=\sqrt{1+\operatorname{var}y}$ gives $e^{o(\sqrt{M_j})}$ on the chain. On the remaining part take $H=\sqrt{M_j/\delta_j}$ with $\delta_j\downarrow0$ dominating the lengths and distances just described. This gives $e^{o(\sqrt{M_j})}$ at the two endpoints throughout, using the full chain bound from the end of the initial approach as starting bound. For the whole chain use $H=\sqrt{M_j}$ to obtain $e^{O(\sqrt{M_j})}$. On a chosen sign path, $\Re(y/\zeta)\le o(M_j)$ for angles with that sign favorable.

In (6) set $R_j=\sqrt{M_j/T}$. For fixed $\delta>0$ choose $T$ sufficiently large as before. We get the same bound away from the two omitted arcs on these circles. The Poisson estimate gives
$$
       \limsup_j R_j^{-1}\sup_{|\lambda|\le R_j/2}
                         \log^+|I(\lambda)|\le C\delta ,
$$
with $C$ independent of $\delta$. Let $\delta$ decrease and select a diagonal sequence of radii $N\to\infty$ on which $\sup_{|\lambda|\le N}|I(\lambda)|\le e^{o(N)}$.

For this weaker bound we replace (7) by an approximation. On a disk not containing 0 choose a fixed unit $\alpha$ with $\Re(\alpha z)$ strictly negative throughout the closed disk. Use
$$
                   C_{N,\alpha}(z)=
                      \int_0^{N\alpha} e^{\lambda z}I(\lambda)\,d\lambda .
$$
These functions are bounded there by $e^{o(N)}$. On an initial disk far to the left with $\alpha=1$ they approximate $C$ with error exponentially small in $N$, by (2) and direct integration. Along any fixed path avoiding 0, take finitely many small such disks with overlapping interiors. On smaller overlap disks consecutive formulas differ by exponentially little. Indeed deform the endpoint along the shorter arc of radius $N$ joining the two directions. The real exponent stays strictly negative after division by $N$ on the compact overlap and the integrand is entire in $\lambda$. The directions can be chosen arbitrarily close on adjacent disks. Exponential accuracy propagates along the path wherever $C$ continues, by applying the three-circles inequality to the errors on a chain of smaller disks. The outer bound is $e^{o(N)}$ and only finitely many steps are needed.

At the end of a small circuit of 0 choose exactly the starting direction on the final disk. The approximant is unchanged, so the continued $C$ returns unchanged there. The jump calculation and (8) now apply without change.

## 5. An explicit pair with a logarithmic singularity

Take $a=1/2$, $\rho=1/4000$, $\gamma=(-\log4+2\pi i)/3000$ and
$$
 \begin{aligned}
             P_0(t)&=(1-t/1000)(1-t/4000),\\
             F(t)&=t e^{\gamma t}+10^{-6}P_0(t)\log(1-\rho/t).
 \end{aligned}                                                    \tag{9}
$$
Take the branch real for the logarithm at real $t>\rho$. Let $D$ and $D'$ be the open insides of $F(|t|=a)$ and $F(|t|=1)$ respectively. These two strictly nested obstacles are distinguished at **every** positive frequency and **every single direction**.

Here are details checking the geometry. On $0.49\le|t|\le1.01$ the divided differences of $F(t)-t$ have modulus below $0.01$. For the first term subtract the identity and bound the derivative on the entire disk by $2u e^u$ with $u=1.01|\gamma|$. For the logarithm use its absolutely convergent power series in $1/t$, giving modulus at most $\rho/(0.49-\rho)$ and divided differences at most $\rho/(0.49(0.49-\rho))$. The other factor and its derivative have modulus less than 2 there. Thus the two curves are simple and regular and the annulus is mapped injectively. The inner curve lies in $|X|<0.51$, the outer outside $|X|\le0.99$, and each winds once about zero by the same small perturbation bound. For $1\le t\le4000$ the modulus $t\exp(t\Re\gamma)$ has its minimum at one endpoint by concavity of its logarithm, and is greater than $0.99$. The correction has modulus below $10^{-8}$. So $F(t)$ is in $E$ for $a<t\le4000$ by the annulus and these estimates.

Use the vertical parameter $s$ with
$$
                 Y(s)=\overline{F(\bar s)},\qquad
                 q_o(s)=F(1/s),\qquad q_i(s)=F(a^2/s).
$$
Start at $s=1$, go down the positive axis through $s=a$ to $s=\rho+\rho/100$. On the two physical circles the reciprocal formulas give the corresponding reflected coordinates, so they continue the two marked zeros. The initial physical path is $F([a,1])$ traversed from 1 to $a$. Continue along either spiral
$$
             s=\rho+(\rho/100)\exp(-u\pm i u^2),\qquad u\ge0 .
$$
Throughout $|s-\rho|\le\rho/100$, the two reciprocal arguments stay within $1/99$ of their respective centers **in relative error**. Their centers are 4000 and 1000. For $t$ in either disk, $|t e^{\gamma t}|$ is at least its central modulus times $(1-1/99)\exp(-4000|\gamma|/99)$. Both central moduli exceed 600 and the correction is smaller than $10^{-6}$ there. Thus the horizontal coordinates stay in $E$, extend holomorphically across $s=\rho$, and have finite path lengths since the spirals do. Their common limit is
$$
                  Q=F(4000)=F(1000),
$$
using $e^{3000\gamma}=1/4$. The two choices have the same respective lifts since one can contract the horizontal continuations through the images of this parameter disk. The vertical logarithm continues as $\log(s-\rho)-\log s$, with imaginary part $\pm u^2+O(1)$. Since $P_0(\rho)>0$, (1) follows with $t=10^{-6}P_0(\rho)u^2$ and $\omega=i$. Indeed the derivative in $u$ has magnitude $O(1+u)$.

To compute winding we may therefore complete along the straight real segment to $\rho$ in the horizontal tracks. The inner access goes from $F(1)$ to $F(a)$ and back along the same track to $F(1000)$, with an exterior rounding at $F(a)$. The outer access goes from $F(1)$ to $F(4000)$. Cancellation leaves just $F([1000,4000])$. Its two ends are fixed as the logarithmic correction is turned off and the curve stays outside the inner solid. The argument of $t e^{\gamma t}$ increases by exactly $2\pi$ on that interval. Hence $m_1=1$, contradicting the theorem if there were a match.

**What worked.** The two escapes control opposite semicircles of the integral (2). The vanishing exponential type recovers a single-valued Cauchy integral despite the original multiple determinations. Only horizontal winding enters the final physical calculation. The [checks](check_same_endpoint.py) verify bounds in (9), the vertical scaling and a closed-contour jump with a test density.

**What remains.** The argument gives no contradiction if the two lifts already coincide or wind only about components with zero individual radiation. It also requires actual continuations approaching the same exterior point. It does not show that arbitrary matching walls supply these paths.

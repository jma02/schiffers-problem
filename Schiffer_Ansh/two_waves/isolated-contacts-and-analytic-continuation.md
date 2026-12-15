# Isolated contacts and the size of analytic continuation near them

Let $E$ be the connected exterior of a bounded nonempty planar sound-soft obstacle with $C^2$ boundary. Fix $k>0$ and two distinct plane wave directions in advance. They may be opposite. With $z=x_1+i x_2$, $w=x_1-i x_2$, let $\mathcal C$ be the union of the complex curves of common zeros of the real and imaginary parts of both total fields, continued on the same determination. Take all determinations and project down to $E\times E^*$, where $E^*=\{\bar z:z\in E\}$. Omit isolated zeros. A contact below is a pair
$$
               (a,b)\in\overline{\mathcal C},\qquad
                            a\in\partial E,\quad b\in E^* .
$$
The second coordinate is called free because it is strictly in the conjugate fluid.

**Theorem.**

1. If the wall is smooth near $a$ but not real analytic at $a$, it is real analytic at **every other point** of some wall neighborhood of $a$.
2. For any compact part of the wall lying in smooth patches and any $\epsilon>0$, there are only finitely many contacts there at nonanalytic wall points with $\operatorname{dist}(b,\partial E^*)\ge\epsilon$. These are counts of pairs across all determinations. In particular for a smooth obstacle the nonanalytic contacts with the second coordinate free form at most a countable set. Distinct such pairs can accumulate only with the other coordinate approaching its wall as well.
3. There is a quantitative statement at each contact in part 1. Translate and rotate to put $a=0$, with horizontal tangent and fluid above. Choose any arriving determination carrying the joint graph $w=B_a(z)$ at the pair. Let $2s+1$ be the first order at which the four normalized derivative ratios differ, which exists with $s\ge1$ by [exclusion of agreement to every order](excluding-agreement-to-every-order.md). Let $Z$ be a regular conformal chart from an upper half-disk to the fluid, with $Z(0)=0$, $Z'(0)=1$, smooth up to the diameter. Then for some $c>0$ and every sufficiently small real $x_0\ne0$, both
$$
                      Z(\xi),\qquad B_a(Z(\xi))
$$
extend holomorphically across $x_0$ to the disk
$$
                         |\xi-x_0|<c |x_0|^{s+1}.                 \tag{1}
$$
The coordinate $Z$ is one-to-one on that disk, and after reducing $c$ the remote graph extends to a disk of the same radius scale about $Z(x_0)$ in the first coordinate.

In particular if the nonanalytic set of a smooth wall has no isolated points, a joint curve can reach a nonanalytic point only when both coordinates approach walls. The conclusion allows analytic arcs between the nonanalytic points. This strengthens the earlier [existence of some analytic subarc](../scratchpad2/finite-wall-free-characteristic.md) for the two prescribed waves under the smoothness assumption.

## 1. The local data at a nonanalytic point

Fix a determination with arriving joint zeros. By the [smooth wall result](one-branch-at-a-smooth-wall.md) the branch is unique there and $B_a(z)=b+\lambda z^N+O(z^{N+1})$, with $\lambda\ne0$, $N\ge1$ an integer. The continued column $V$ satisfies $V_{zw}=-pV$, $p=k^2/4$. Put $r=2s+1$. Take two rows whose normalized ratios differ at degree $r$. In the notation of the [coefficient proof](two-more-coefficients-at-a-smooth-wall.md), along the wall
$$
 \begin{aligned}
      q_i(z)&=V_{i,z}(z,\bar z)\sim d_i z^{h_i-1},\\
      K_i(z)&=z^{-e}V_{i,z}(z,B_a(z))/q_i(z),\\
      K_2(z)-K_1(z)&=\gamma z^r+O(z^{r+1}),
                             \qquad d_i\gamma\ne0 .                \tag{2}
 \end{aligned}
$$
Here $e$ is the common integer $Nm_i-h_i$ with $m_i$ the row order at $b$. All the functions used in (2), including the graph and the ratios, are smooth up to the edge in their respective variables. In particular the last expansion holds with differentiated remainders on the edge, as justified in Section 1 of the coefficient proof. The use of analytic continuation will be local about the moving point $x_0$ and will require uniform estimates as $x_0\to0$.

Write $\psi(\xi)=\overline{Z(\bar\xi)}$ in the lower half-disk, $d=|x_0|$, $a_0=Z(x_0)$, and $\rho=c d^{s+1}$, $0<c\le1$. We work on the closed lower half of the disk (1) and separately on its real diameter. Use the norm
$$
                    \|f\|=\sup |f|+\rho\sup |f'|
$$
with continuous first derivatives, holomorphy in the interior in the half-disk problem, and the sum norm for a pair. This is a Banach algebra norm. Integration from $x_0$ has norm at most $2\rho$. The derivative on the diameter is in the real parameter.

Choose polynomials $Z_0(\xi),B_0(z)$ matching the actual $Z$ at $x_0$ and $B_a$ at $a_0$ through degree $J$. For each row construct a reference solution $V_i^0$ with
$$
        V_i^0(a_0,w)=V_i(a_0,w),\qquad
        V_i^0(z,b)=\text{Taylor polynomial of }V_i(z,b)
                                      \text{ at }a_0\text{ through degree }J .
$$
Use the physical lift and a bounded path to the chosen lift at $b$. These are compatible data on two axes. Integration of the mixed equation gives a holomorphic function of the trial argument $z$ on a full disk, including at $w=\psi(\xi)$ on its physical side and near $b$ on its remote side. The bounds for fixed orders of derivatives are uniform as $x_0\to0$ for fixed $J$. Indeed the axis data in $w$ are smooth near the physical edge, holomorphic in a disk at $b$ and bounded on the joining path by the one-sided field estimates. The iterated primitives have bounded length and the iteration in $z$ converges uniformly on a small fixed disk. The difference from the actual field on the original side has order at least $J+1$ in $z-a_0$ by the series (3) of the coefficient proof based at $a_0$. These statements also follow by integrating from the edge along paths in the closed fluid patch. Local paths of length $O(|z-a_0|)$ suffice there.

Write
$$
       Q_i=V_{i,z}^0(Z_0,\psi),\qquad
       K_i^0=Z_0^{-e} V_{i,z}^0(Z_0,B_0(Z_0))/Q_i .
$$
Uniformly in the two norms (diameter and half-disk) we have
$$
 \begin{aligned}
  \|Q_i\|&\le C d^{h_i-1},\quad \|1/Q_i\|\le C d^{1-h_i},\\
  \|Q_i/Q_i(x_0)-1\|&\le C\rho/d,\qquad \|K_i^0\|\le C,\\
  \|K_2^0-K_1^0\|&\le C d^r,\qquad
                   \|(K_2^0-K_1^0)^{-1}\|\le C d^{-r}.            \tag{3}
 \end{aligned}
$$
To check this first use Taylor expansion about $x_0$ of the unnormalized numerators and denominators. Their derivatives through any needed fixed order agree at the center with those of the original diameter traces if $J$ is sufficiently large. For $Q_i$ this gives variation $O(\rho d^{h_i-2})$ in value and scaled derivative from the center. For the difference of the ratios, apply the same argument to the cross product of the two numerators before division by $Z_0^e Q_1 Q_2$. Its leading power at zero is $r+e+h_1+h_2-2$, with nonzero coefficient by (2). Thus it too changes by a relative $O(\rho/d)$, giving (3). Here $\rho/d\to0$.

## 2. A uniform estimate for continuation across the diameter

The unknowns $\delta,\eta$ vanish at $x_0$. Set
$$
          X=Z_0+\delta,\qquad T=B_0(X)+B_0'(X) X^{-e}\eta .
$$
We seek them on a ball of radius $d^L$ for large fixed $L$. On the real diameter the true data are $\delta=Z-Z_0$, $\eta=Z^e(B_a(Z)-B_0(Z))/B_0'(Z)$, well-defined because $B_0'(Z)\sim N\lambda a_0^{N-1}$ on this small disk. The high degree of approximation puts them in the ball.

For the correction to the trial field define
$$
 \begin{aligned}
     F_i(\xi)&=-V_i^0(X,T),\\
     P_i(\xi,w)&=F_i(\xi)
       -p\int_{T(\xi)}^w\int_{x_0}^{\xi} P_i(u,y)X'(u)\,du\,dy,\\
     M_i&=(V_i^0(X,\psi)+P_i(\xi,\psi))/Q_i .
 \end{aligned}                                                     \tag{4}
$$
The actual diameter data satisfy $M_i=0$. Indeed the difference from $V_i^0$ has zero axis value at $z=a_0$, solves the mixed equation, and has value $F_i$ at the actual remote root. The difference extends in $w$ to the disk needed in (4) by the primitive formula based at $b$. Integration first in the $z$ variable and then from the moving root gives precisely the middle equation of (4).

We detail the estimates needed for a contraction. For the given ball write $\operatorname{Lip}$ for the Lipschitz constant in the pair norm and, for a remainder $R$ on it, put
$$
            [R]=d^{-L}\|R(0,0)\|+\operatorname{Lip}(R).
$$
For $L$ sufficiently large, then $J$ sufficiently large, the equations satisfy
$$
 \begin{aligned}
 M_i={}&\delta+K_i^0\eta+
  p(B_0(Z_0)-\psi)\,
        \frac{1}{Q_i}\int_{x_0}^{\xi}
                Q_i(u)K_i^0(u)\eta(u)Z_0'(u)\,du+R_i,\\
                      [R_i]&\le C\rho^2+o(d^r).                  \tag{5}
 \end{aligned}
$$
In the estimate $c$ is held fixed as $d\downarrow0$ and the displayed constant $C$ is independent of $0<c\le1$.

To prove (5), Taylor expansion gives
$$
    V_i^0(X,\psi)/Q_i=\delta+E_i,\qquad
                      F_i/Q_i=K_i^0\eta+\widetilde E_i,\qquad
                    [E_i]+[\widetilde E_i]=o(d^r).                \tag{6}
$$
The approximate traces vanish through degree $J$ at the center. For the remote trace, differentiating $V_i^0(z,B_0(z))$ shows that its variation in $\delta$ vanishes through degree $J-1$ and that $-B_0' V_{i,w}^0$ may be replaced by $V_{i,z}^0$ up to the same order. The terms of degree at least two in the increments cost at most $C d^{L-M}$ in the remainder norm for a fixed $M$ coming from (3) and the powers of $X$. Specifically $\|X^{-1}\|\le C d^{-1}$, $\|X-Z_0\|\le d^L$, and $\|T-B_0(Z_0)\|\le C d^{L-|e|-1}$, with the corresponding Lipschitz estimates after removing $d^L$. Taylor's formula with bounded derivatives gives the quadratic estimate, including in the scaled first derivative norm.

For precision in choosing the degrees, one may take
$$
  M=20(1+r+N+|e|+h_1+h_2),\qquad
                    L>2M,\qquad J>4L .
$$
All quadratic products in (6) lose at most $2(|e|+2)+\max h_i+2$ powers from the multipliers and their derivatives. Base Taylor remainders in (6) cost at most $C d^{-L-M}\rho^{J-2}$ after division and weighting. In estimating $X'$ below an additional factor $\rho^{-1}=c^{-1}d^{-s-1}$ in a variation is harmless with these choices. Bounds with such a factor times a sufficiently high power of $d$ are included in $o(d^r)$ for each fixed $c$.

For (4) use a fixed disk in $w$ with both evaluations in its interior, with the supremum in $w$ in the scaled norm. The double integral has operator norm $O(\rho)$ there, since $X'$ and $T'$ are bounded uniformly for sufficiently small $d$. Differentiation in $\xi$ uses the endpoint of the inner integral and the derivative of $T$ times the inner integral. Evaluation at $\psi$ is bounded by Cauchy estimates on the smaller disk. Replacing $X,T$ in the operator by $Z_0,B_0(Z_0)$ costs $o(d^r)$ in operator norm, also in Lipschitz constant multiplied by $d^L$. This follows from (6)'s multiplier estimates and $\|\delta'\|_\infty\le d^L/\rho$. For movement of the endpoint use bounded $w$ derivatives on the interior disk. Thus one may use these fixed coefficients in the geometric series for (4), with error $o(d^r)$ in the remainder norm after normalizing by $Q_i$. Here the input is $Q_i(K_i^0\eta+\widetilde E_i)$, and $\|Q_i\|\|1/Q_i\|$ is uniformly bounded by (3). Terms with two or more integrations in $\xi$ now cost $O(\rho^2)$. The first iteration on $Q_i K_i^0\eta$ is exactly the integral displayed in (5). This proves (5).

Call the integral terms in (5) $I_i$. Their separate bounds are $[I_i]\le C\rho$. But (3) gives
$$
                   [I_2-I_1]\le C \rho(d^r+\rho/d).               \tag{7}
$$
Indeed replace $Q_i$ by $Q_i(x_0)$ inside and outside the integral. The relative error is $O(\rho/d)$ in the norm including the scaled derivative. Once these factors have cancelled, only $K_2^0-K_1^0$ varies between the integrals. This proves (7).

Use $M_1=0$ and $(M_2-M_1)/(K_2^0-K_1^0)=0$. The algebraic part is $(\delta+K_1^0\eta,\eta)$ with uniformly bounded inverse. The remainder in the two equations has combined bound
$$
        C\left(\rho+\frac{\rho^2}{d^{r+1}}+
                         \frac{\rho^2}{d^r}\right)+o(1)
                             \le C'(c^2+\rho)+o(1),
$$
using $r=2s+1$. Choose first $c$ small and then $d$ small. Multiplying the negative remainder by the inverse gives a contraction of the closed ball into itself. All equations vanish at the center for the zero increments there, so the map preserves vanishing at $x_0$. The construction works both on the half-disk and on the diameter. Restriction commutes with the equations. The actual diameter solution in the ball is therefore the trace of the lower half-disk solution.

Gluing $X,T$ to $Z,B_a(Z)$ on the upper half-disk gives (1). The extended first coordinate has derivative uniformly close to $1$, since $Z_0'=1+O(d)$, $\|\delta'\|_\infty\le d^L/\rho$ and the original chart has the same limiting derivative. Integration on segments gives injectivity. The image contains the disk of radius $\rho/3$ about $a_0$, for instance by comparison with the affine map on the circle of radius $2\rho/3$. This proves part 3 and hence part 1, since $x_0$ was arbitrary on the two punctured sides.

## 3. Counting contacts over all determinations

The [one-wave bound](one-wave-up-to-rough-walls.md) confines both coordinates to a fixed disk, also for the common curves of two waves. Near a limiting pair $(a,b)$ with $b$ free, a finite list of actual determinations suffices to cover all the joint germs in a smaller neighborhood, by [Section 4 of the tangency proof](tangency-at-the-wall.md). The argument there transports germs to a fixed interior sample by proper projection in the free coordinate and chooses a determination at each of the finitely many normalized points of that sample. It applies also to a limit defined by a sequence instead of one incoming path. In particular at least one actual determination has joint germs approaching the limiting pair. This justifies the choice at the start of the local proof.

Suppose infinitely many different nonanalytic contact pairs existed as in part 2. Pass to a convergent subsequence by the fixed disk bound and compactness. The limit is a contact with its second coordinate still free. The first coordinate is nonanalytic because analyticity is relatively open along the wall. By part 1 all the first coordinates in a tail must then equal the limiting point $a$. By the finite list of determinations one fixed determination gives infinitely many distinct limiting values $b_j\to b$ over $a$, after taking a subsequence. Indeed each contact is a limit of joint germs in the smaller neighborhood, and one of the finitely many choices occurs arbitrarily close to it. Continuity gives $V(a,b_j)=0$ on that determination. The identity theorem contradicts finite order of any nonzero row at $b$, as proved in [Section 2 of the matching-orders argument](matching-orders-at-a-wall.md). This proves part 2. Interchanging the coordinates gives the reflected statements.

**What worked and what remains.** The finite first difference keeps the two equations independent on both punctured sides. Subtracting their normalized integrals gives the extra factor in (7) controlling the disk size. The [checks](check_isolated_contacts.py) test the scale and row subtraction. The disk radius can still tend to zero at the exceptional point. The theorem gives no positive clearance from an analytic wall or from a pair of simultaneous wall limits, so it does not decide whether a rival exists.

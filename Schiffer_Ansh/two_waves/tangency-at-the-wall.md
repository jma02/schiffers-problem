# Tangency at a wall with the other coordinate free

Let $D$ be a bounded planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$, at $k>0$. Use the real and imaginary parts of the total fields of one or two prescribed plane waves. In the two-wave case the directions are distinct and may be opposite. Write $V$ for the column formed by complexifying these real solutions in the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$. Thus
$$
       V_{zw}=-p V,\qquad p=k^2/4,\qquad E^*=\{\bar z:z\in E\}.
$$
A row below may be any constant complex linear combination of entries. We consider continuations of the column from the physical exterior on which all entries vanish along the same complex curve.

Suppose the first coordinate approaches a wall point, and the second coordinate approaches a point $b\in E^*$. Translate and rotate the physical plane to put the wall point at $0$ and its tangent along the real axis. Use $s$ for points of the conjugated wall near $0$, so the physical zero is at $(\bar s,s)$ and $\bar s=s+O(|s|^2)$. In particular $b\ne0$. Use a fixed determination near $(0,b)$ from the fluid side. As in [Section 1 of the finite wall argument](../scratchpad2/finite-wall-free-characteristic.md), realize its logarithmic changes by a path in the second coordinate starting at the physical determination. Thus we use the physical lift at $s$ and a specified remote lift at $b$.

**Theorem.** Suppose one row, denoted by $V_1$, satisfies
$$
           V(0,b)=0,\qquad V_{1,w}(0,b)\ne0.                      \tag{1}
$$
Let $w=b+t(z)$ be its local zero graph on the fluid side, and assume the whole column vanishes on this graph. It is enough to have joint curve germs accumulating at the pair on this determination. The graph has a $C^1$ extension up to the wall with $t(0)=0$. Suppose $t'(0)=0$.

If another row $V_2$ satisfies, for some integers $h\ge1$, $m\ge\max(2,h)$ and $c\ne0$,
$$
 \begin{aligned}
              V_2(0,b+v)&=O(|v|^m),\\
              V_{2,z}(\bar s,s)&=c s^{h-1}+o(|s|^{h-1})
                              \quad(s\text{ on the conjugated wall}),
 \end{aligned}                                                     \tag{2}
$$
then the physical wall is real analytic **at the specified point**. The graph $t$ extends holomorphically through $0$. In particular there is a uniform finite bound on the number of first coordinates near $0$ over any nearby fixed second coordinate on this determination.

The earlier [unramified crossing result](../scratchpad2/unramified-wall-endpoint.md) allows moving the contact point along the wall. It does not control a concentration of partners at the original point. Here the two simultaneous vanishings in (2) permit continuation even when the usual system for the derivatives has a singular matrix at the contact.

**Consequence for two waves.** At a contact with nonzero remote derivative vector $r=V_w(0,b)$, put
$$
          Q(s)=V_z(\bar s,s).
$$
This vector is a common nonzero scalar factor times the column of physical normal derivatives, with the factor depending on the normal. If $Q(0)$ is outside the complex span of $r$, take a row killing $r$ but not $Q(0)$ and use $h=1,m=2$. If
$$
                        Q(s)=Q(0)+s Q_1+o(|s|)
$$
and $Q(0)$ is in that span but $Q_1$ is outside, use $h=m=2$. Consequently an unbounded number of nearby partners on such a graph requires
$$
                   Q(0),Q_1\in\operatorname{span}_{\mathbb C} r     \tag{3}
$$
when the first-order expansion exists. The same assertion holds for the normal derivative column and its tangential derivative when the latter exists, by the $C^1$ normal and the product rule. A nonzero $t'(0)$ already gives a locally one-to-one graph by a short path estimate. With four entries one can also impose vanishing of the first two or three remote derivatives and use (2) at higher orders. These are deterministic tests on a fixed obstacle at its fixed illumination data.

## 1. The two zero identities with the remote value held fixed

The layer formula gives continuous one-sided first derivatives in the wall chart, including the mixed derivative by the equation. For the second coordinate use a fixed path from the chosen lift of $b$ to the physical chart at $0$, with short terminal pieces in the chart. The same regularity holds on compact parts of the path, with holomorphic dependence away from the edge. These statements follow by the integrable logarithm and the Cauchy transform of the Hölder conormal density, as in the finite wall argument cited above. A small contour at $b$ isolating the simple root of row 1 gives its graph by the contour mean of the root. In particular $t$ is holomorphic on the fluid side and $C^1$ up to the boundary. All other rows vanish on it by the identity theorem if joint germs there accumulate at $(0,b)$. Any such germ sufficiently close is a piece of that same graph. The graph is nonconstant by the incident exponential growth on a ray in the free first coordinate against layer growth at most $\exp(C\sqrt{|z|})$.

For $j=1,2$ let $a_j(z)=V_j(z,b)$ and put $m_1=1$, $m_2=m$. Define
$$
 Jf(w)=\int_b^w f(u)\,du,\qquad
 Y_j(z,w)=(e^{-p z J}V_j(0,\cdot))(w).
$$
Integrals follow the chosen path of continuation. One can use overlapping disks joined successively along the path, with the last chart on the fluid side and its closure at the wall. The primitive is bounded in the supremum norm since paths to all evaluation points have bounded length. In the last chart use boundary graph coordinates to join nearby points. Thus the exponential series is entire in $z$, with continuous first $w$ derivatives up to the edge. We have
$$
    Y_j(z,b)=0,\quad Y_{j,z}=-pJY_j,\qquad
    Y_j(z,b+v)=O(|v|^{m_j})
$$
uniformly for small $z$. The last assertion follows since taking a primitive at $b$ raises the vanishing order there. The row 1 derivative at $b$ stays equal to $V_{1,w}(0,b)$.

There is an exact decomposition
$$
 \begin{aligned}
        V_j(z,w)&=Y_j(z,w)+a_j(z)+R_j(z,w),\\
        \partial_z R_j&=-p\big(JR_j+a_j(z)J1\big),\qquad
                           R_j(0,\cdot)=0.                        \tag{4}
 \end{aligned}
$$
Indeed integrate the mixed equation from $b$ to $w$ and subtract the equation for $Y_j$. The remainder takes values in the space of functions holomorphic in a fixed large $w$ disk and continuous on its closure, with the supremum norm. The disk contains $0,b$ and the chosen path in its interior. This follows by solving (4) there with $J1=w-b$ and ordinary primitives, then using uniqueness on the chain. Thus evaluations of $R_j$ and its derivatives at points near $0,b$ are bounded linear operations. No extension of $V_j$ through the first wall has been assumed.

On the physical edge write $z=\bar s$ and temporarily write $t$ for $t(\bar s)$. Put $R_j=R_j(\bar s,\cdot)$ there. The two zeros give
$$
 \begin{aligned}
 a_j(\bar s)&=-Y_j(\bar s,b+t)-R_j(b+t),\\
 0&=Y_j(\bar s,s)+R_j(s)-Y_j(\bar s,b+t)-R_j(b+t).
 \end{aligned}                                                     \tag{5}
$$
Here $R_j(b)=0$. Along the wall $t=o(|s|)$ and $dt/ds=o(1)$, where differentiation along the wall is divided by the complex velocity of $s$. From (4)–(5),
$$
 \begin{aligned}
         \|R_j\|&=o(|s|^{m_j+1}),&
         \|\partial_zR_j\|&=o(|s|^{m_j}),\\
         a_j(\bar s)&=o(|s|^{m_j}),&
         a_j'(\bar s)&=o(|s|^{m_j-1}).                            \tag{6}
 \end{aligned}
$$
Indeed on either edge segment of length $O(|s|)$ from zero, the first line of (5) bounds $|a_j|$ by $o(|s|^{m_j})+C\|R_j\|$, uniformly on that segment. Integrate (4) and absorb the short length times the supremum of $\|R_j\|$. This gives the first three estimates. Differentiate the first line of (5) for the last one, using the vanishing order of $Y_j$ at $b$, $dt/ds=o(1)$ and $d\bar s/ds\to1$.

## 2. The leading terms near the physical zero

Set $h_1=1,h_2=h$, $c_1=V_{1,z}(0,0),c_2=c$. The value $c_1$ may be zero. By (2), (4) and (6), along the conjugated wall,
$$
 \begin{aligned}
       Y_j(\bar s,s)&=o(|s|^{h_j}),\\
       Y_{j,z}(\bar s,s)&=c_j s^{h_j-1}+o(|s|^{h_j-1}),\\
       Y_{j,w}(\bar s,s)&=-c_j s^{h_j-1}+o(|s|^{h_j-1}).         \tag{7}
 \end{aligned}
$$
For the last equality use the derivative of the physical zero $V_j(\bar s,s)=0$ and the bound on $\partial_w R_j$ from (6).

Here is the needed one-sided estimate for $s$ in the conjugated fluid. Uniformly for bounded complex $u$,
$$
 \begin{aligned}
   Y_j(su,s)&=\frac{c_j}{h_j}s^{h_j}(u^{h_j}-1)+o(|s|^{h_j}),\\
   Y_{j,z}(su,s)&=c_j(su)^{h_j-1}+o(|s|^{h_j-1}),\\
   Y_{j,w}(su,s)&=-c_j s^{h_j-1}+o(|s|^{h_j-1}).                 \tag{8}
 \end{aligned}
$$
For completeness, a bounded holomorphic function on this one-sided patch, continuous to the wall, which is $O(|s|^l)$ or $o(|s|^l)$ on the wall has the same estimate inside near zero. Divide by $s^l$. The patch lies in a sector of angle strictly less than $2\pi$ with vertex zero. On a smaller truncated patch compare the logarithm of the modulus of the quotient with an upper bound for its edge values plus positive harmonic barriers of the form $C |s|^\alpha\cos(\alpha\theta)$ and $\epsilon |s|^{-\alpha}\cos(\alpha\theta)$ for a small $\alpha>0$, measuring $\theta$ from the middle ray. The function being compared is at most $C+l\log(1/|s|)$ near zero. Choose the constant to be the log of any positive upper bound for the edge quotient. The cosine stays bounded below, the first barrier takes care of the outer circle and the second deals with an arbitrarily small inner circle. Let $\epsilon$ decrease to zero. For the little-oh estimate first make the edge bound arbitrarily small by shrinking the patch.

To prove (8) suppress $j$ and write $h_j=l$. Use the identity
$$
         Y(z,s)=Y(z,0)+Y(0,s)-p\int_0^z\int_0^s Y(x,y)\,dy\,dx .
$$
Initially $Y$ is bounded. If it is $O(r^a)$ for $|z|,|s|\le r$ on the indicated sides, the double integral is $O(r^{a+2})$ and its first derivatives are $O(r^{a+1})$, since paths to $s$ have length $O(r)$ within a constant multiple of that radius. By (7) we find $Y_z(\bar s,0)=O(|s|^{\min(l-1,a+1)})$ on the edge. Analyticity in the first coordinate yields $Y(z,0)=O(|z|^{\min(l,a+2)})$ since $Y(0,0)=0$. The first line of (7) now gives that same order for $Y(0,s)$ on the edge and hence inside by the one-sided estimate. This improves $a$ to $\min(l,a+2)$. Iterate to reach $l$. The derivative estimates in (7) then supply the exact leading terms on the two axes, by analyticity in $z$ and the one-sided estimate applied to $Y_w(0,s)+c_j s^{l-1}$. Integration and the double integral identity prove (8).

## 3. Solving through the tangency

On the edge the unknowns are $z=\bar s$, $t=t(\bar s)$ and the two remainders in (5). We seek their continuation to the fluid side of $s$. Normalize them by
$$
                    z=su,\qquad t=sv,\qquad R_j=s^{m_j}L_j .
$$
Their normalized limits along the edge are $u=1$, $v=0$, $L_j=0$. Write $L=(L_1,L_2)$. For $s\ne0$ solve the two scalar equations
$$
       0=\frac{Y_j(su,s)-Y_j(su,b+sv)}{s^{h_j}}
                       +s^{m_j-h_j}\big(L_j(s)-L_j(b+sv)\big),
                       \qquad j=1,2.                              \tag{9}
$$
The values $L_j(\cdot)$ here evaluate a state in the large disk space of Section 1. These equations are holomorphic in the unknowns and in interior $s$, with continuous limits at zero uniformly on small fixed balls of the unknowns. This follows from (8), $m_j\ge h_j$ and the analytic vanishing at $b$. At $(s,u,v,L)=(0,1,0,0)$ the Jacobian in $(u,v)$ is
$$
                  \begin{pmatrix}
                       c_1&-V_{1,w}(0,b)\\
                       c_2&0
                  \end{pmatrix}.                                 \tag{10}
$$
In particular when $m=h$ the second remote term may have a nonzero limit proportional to $v^m$, but its first derivative at zero is still zero. The matrix is invertible by (1)–(2).

We obtain unique solutions $u=u(s,L),v=v(s,L)$ near $1,0$, continuous to the edge, holomorphic inside and holomorphic in the states with bounded derivatives on smaller balls. This is the implicit function theorem with a continuous parameter, or contraction after multiplying the equations by the inverse of (10). We will also need $s u_s$ with $L$ held fixed. This quantity extends continuously to the edge with limit zero as $s\to0$, uniformly on a smaller ball, and is uniformly Lipschitz in $L$. Indeed the operator $s\partial_s$ applied at fixed $u,v,L$ to the right side of (9) gives a quantity tending uniformly to zero by all three estimates in (8) and the convergent expansion at $b$. For $s^{m_j-h_j}$ times the evaluations the claim follows by interior Cauchy estimates on the large disk. Implicit differentiation gives the assertion for $u$, and Cauchy estimates in the state give the Lipschitz bound. At nonzero edge points all these differentiations agree with differentiation along the edge after division by its velocity.

Define the disk-valued column $G$ by
$$
 G_j(s,L)=-p\left(JL_j-
       \left(\frac{Y_j(su,b+sv)}{s^{m_j}}+L_j(b+sv)\right)J1\right)
$$
at the implicit solutions. These are bounded and uniformly Lipschitz on a smaller ball, with continuous limits, again by the order at $b$. Equations (4)–(5) along the actual edge give
$$
     sL_j'=-m_jL_j+s z'G_j,\qquad
               z'=u+s u_s+(D_Lu)(sL').
$$
Here the prime denotes differentiation with respect to $s$ and $D_Lu$ is the linear derivative in the state. Put $ML=(m_1L_1,m_2L_2)$. Solving the displayed equations gives
$$
        z'=\frac{u+s u_s-(D_Lu)(ML)}
                       {1-s(D_Lu)G}=:B(s,L).
$$
The denominator is close to one. In particular $B$ has the same continuity and uniform Lipschitz properties. We can therefore solve
$$
       L_j(s)=s^{-m_j}\int_0^s
                       \xi^{m_j} B(\xi,L(\xi))G_j(\xi,L(\xi))\,d\xi .
                                                                    \tag{11}
$$

Use a sufficiently small simply connected patch on the conjugated fluid side. Take it to be the image of a half-disk by a local boundary graph flattening with bounded derivative and bounded inverse derivative, sending zero to zero. Each $s$ can be reached from zero along a path in the closure of length $O(|s|)$ within distance $O(|s|)$ of zero. On continuous states holomorphic in the interior with $L(0)=0$ the integral is path independent, with the edge values obtained by continuity. For example use the images of radial segments and approximate edge segments from the interior. In the supremum norm (11) maps a small closed ball into itself and is a contraction, since the bound and the Lipschitz constant of its right side are at most $C$ times the patch radius. Its solution agrees with the actual $L$ along the wall. Indeed (6) and (9) identify the actual implicit solution there, and integration of the edge equations gives (11) along the edge, where the same contraction proves uniqueness.

Consequently $s u(s,L(s))$ is holomorphic on the conjugated fluid side and equals $\bar s$ on its wall. Take a local conformal flattening $g$ of that side with nonzero continuous derivative at zero, as in [the finite wall argument](../scratchpad2/finite-wall-free-characteristic.md). Composing the new function with $g$ gives a holomorphic function on the upper half-disk agreeing on the diameter with $\overline{g(\bar\tau)}$ from the lower half-disk. Gluing continues $g$ across zero, so the wall is analytic at zero. The same gluing applied to $s v(s,L(s))$ and $t(\overline{g(\bar\tau)})$ in the flattening coordinate extends the remote graph holomorphically through zero. A nonconstant holomorphic function has bounded local valence by the argument principle on a small isolating circle. This proves the theorem.

## 4. Uniformity over determinations and the remaining cases

Here is a consequence about the entire joint curve set, not just one graph. Fix a compact subset $Q\subset E^*$ for the second coordinate. Consider only joint curve germs, omitting isolated zeros, and allow all determinations from the physical sheet. Suppose there is no uniform bound on the number of partners $z$ of $w\in Q$, counting distinct values in $E$. Then there is a limiting pair $(z_0,b)$ with $z_0$ on the wall and $b\in Q$ and an actual determination carrying joint germs approaching the pair such that, in the coordinates above, one of the following holds.

1. $V_w(0,b)=0$ as a vector.
2. The simple remote graph has $t'(0)=0$ and **no row** satisfies (2). In particular (3) is necessary if the indicated first-order expansion exists.

Indeed the [one-wave bound](one-wave-up-to-rough-walls.md) bounds both coordinates and gives a uniform count where $z$ stays a positive distance from the wall. Thus a failure of uniformity must occur locally at some wall pair, by a finite cover of the compact closure over $Q$.

We explain the finite choice of determinations there. Use [Section 1 of that proof](one-wave-up-to-rough-walls.md) interchanging the roles of $z,w$, with $w$ now in a compact free region. Take the local branches carrying all the required waves, a subcollection of the locally finite one-wave branches. For each branch use the determinations that carry all the zeros together. With the free coordinate in the compact set the projected shifts of the first wave are bounded, and each limit triple of point and shift has an isolating circle in that coordinate with a row nonzero on the circle throughout a small product patch. Use finitely many such patches by compactness. In one of these patches each corresponding branch can be carried to the same interior sample of the wall-side coordinate, staying inside the circle. This uses proper projection as in the cited proof. The joint identities persist on the chosen normalized component by continuation. There are only finitely many normalized points above this sample in the closed circle disk. At each reached point choose one actual determination carrying the joint zeros. Its integer vector in the reference chart works on the entire connected local continuation through that point by the identity theorem, since the chart in each coordinate is simply connected. This supplies a finite list of actual determinations covering the germs in question, without separately choosing sheets for different waves.

Thus a single determination must fail local uniformity. If its remote derivative vector is nonzero, its germs are on the graph of Section 1. If $t'(0)\ne0$, integrate $t'-t'(0)$ along paths of length at most a fixed multiple of the endpoint distance in a small boundary chart to see that $t$ is locally one-to-one. If $t'(0)=0$ but (2) holds, the theorem gives a finite bound. This proves the alternatives.

The [symbolic checks](check_wall_tangency.py) verify the primitive expansion, the singular scaling in (9)–(10) and the state equation used for (11). The proof leaves both alternatives above to be resolved. Even uniform partner counts alone would not exclude a single bounded additional wall matching both incident fields.

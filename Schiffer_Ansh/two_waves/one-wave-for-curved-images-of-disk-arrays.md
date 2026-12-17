# One wave for curved images of disk arrays

Let $G$ be the exterior of at least two separated closed disks, with centers $c_i$ and radii $a_i$, and let $\Lambda$ be the limit set of their reflections as in [the double comparison](comparing-the-two-projections-on-the-double.md). Let $f$ be regular and one-to-one on the closed original exterior with $f(z)=az+O(1)$, $a\ne0$, at infinity. Suppose it is holomorphic on $\mathbb C\setminus\Lambda$ and extends Hölder continuously on bounded parts of the plane. Assume
$$
                                f'(c_i)\ne0\quad\text{for every }i.        \tag{1}
$$
No comparison with any other derivative is imposed. Let $D$ be the bounded solid with exterior $f(G)$, infinity omitted.

**Theorem.** For every $k>0$ and every single prescribed $d\in S^1$,
$$
        u_D^\infty(\hat x,d,k)=u_{D'}^\infty(\hat x,d,k)
                \quad(\hat x\in S^1)\qquad\Longrightarrow\qquad D'=D
$$
against every bounded admissible $C^2$ sound-soft competitor with connected exterior. In particular this covers any two opposite illuminations. Examples with all walls noncircular are given in [the construction for four disks](two-waves-for-noncircular-images-of-disk-arrays.md), since small perturbations there are regular at all centers.

We first classify the possible compact analytic curves in the double. This part only needs the polynomial bound (1) of the double comparison and does not use (1) here. We then give the coefficient estimate which produces such a curve from a physical zero arc.

## 1. Classification on the compact double

Rotate physical space so $d=1$, and keep the symbols $Z,p_z,p_w,T,S,P,Q,\tau$ from the double comparison. Thus $Z$ is the compact surface of the exterior and its conjugate glued along the parameter circles. The antiholomorphic reflection $\tau$ interchanges its halves. At the two infinities use the two physical coordinates, with principal terms $az$ and $\bar a w$, respectively. On a reached real zero arc the second projected point is the reflection by $\tau$ of the first. Include the zero of the physical conjugate, so the two incident terms are $e^{\alpha(X+Y)}$ with $\alpha=\pm A,\ A=ik/2$.

Suppose the projected common zero germ is contained in an irreducible compact analytic curve in $Z\times Z$. Let $P,Q$ be the finite surjective maps to $Z$ from its compact normalization $C$. As in Section 3 of the double comparison, change the continuation paths near **each** point over either infinity to make both lists nonempty. This part uses just the first wave. The two inverse images of the set of punctures coincide. At every point $q$ of this set the pole orders and leading terms of the physical coordinates agree, and
$$
                                  S=T+C_q+o(1).                           \tag{2}
$$
Indeed for two nonempty lists the estimate for the signed growing real parts is uniform on fixed growing sectors. A pole of $S-T$ would violate it on a ray. All comparisons hold on the normalization since the identities continue there off the two puncture fibers.

We show that either $P=Q$, or $Q=JP$ for a **single holomorphic involution** $J$ of $Z$ exchanging the punctures, commuting with $\tau$ and preserving the leading physical coordinate at both ends. Moreover there is at most one such $J$ for the surface and these coordinates.

We give the needed fact about differentials. A meromorphic differential $\omega$ with prescribed principal parts of the form $dT$ at one or both punctures and purely imaginary periods exists and is unique by the same period normalization as in the double comparison. For real periods of $\omega/i$ take their harmonic representative $\lambda$ on the compact surface, a real harmonic one-form. These periods are defined on the filled surface since the residues vanish. To recall the construction, one may subtract the differential of the real principal primitive of $\omega/i$ multiplied by a cutoff near each puncture from $\Re(\omega/i)$ to get a smooth closed representative. Solve the scalar Poisson equation on the compact surface to subtract an exact form making it co-closed. Uniqueness follows because an exact harmonic form is the differential of a harmonic function on a compact surface. Then $\kappa=\lambda+i*\lambda$ in the orientation $*dx=dy$ is holomorphic. It is nonzero unless $\omega$ has zero periods, in which case $\omega$ has a single-valued meromorphic primitive. Pullback by a nonconstant holomorphic map commutes with the harmonic representative, since pullback of a holomorphic form is holomorphic even at ramification points and the periods pull back. In particular equality of two pulled-back meromorphic differentials implies equality of their associated pulled-back holomorphic forms.

Take first $\omega$ with the two specified principal parts. We have
$$
                             P^*\omega=Q^*\omega,                         \tag{3}
$$
since the difference has no poles by (2), and its purely imaginary periods force the real part of its primitive to be constant.

**A same-puncture pair.** Suppose $P(q)=Q(q)$ at some puncture pair. If $\kappa\ne0$, take a local primitive $F$ of $\kappa$ vanishing at that puncture. Equation (3) implies $F(P)=F(Q)$ near $q$ since both limits are zero. In the reciprocal coordinate $s$ write $F(s)=c s^n(1+O(s))$, $c\ne0$. Taking a holomorphic $n$th root gives a local coordinate. The two roots composed with $P,Q$ differ only by a constant root of unity, which is one by $(1/S)/(1/T)\to1$. Thus $P=Q$ identically.

If $\kappa=0$, write $\omega=dF$ with $F$ meromorphic. Normalize the additive constant so $F(\tau z)=\overline{F(z)}$. Indeed the reflected conjugate differential has the same principal parts and normalization, so one may average the two primitives. Now $F(Q)-F(P)$ is constant by (3), and purely imaginary by the initial real arc. At the same-puncture pair this constant equals $C_q$ by (2). For nonempty lists the leading exponential comparison for the first wave gives
$$
                            \Im(C_q+u'_1-u_1)=0 .                        \tag{4}
$$
Every first target on the first side is attainable by changing paths with both lists nonempty, as proved in Section 3 of the double comparison. Since the two starting halves are the same, the two sets of imaginary parts of the target values are the same finite set. Equation (4) makes translation by $-\Im C_q$ send this set into itself. Thus $C_q=0$. The two compositions with $F$ coincide, and $F$ has a simple pole at the common puncture, so $P=Q$ locally and hence everywhere.

**Only opposite punctures.** Suppose at every puncture pair the images differ. Take instead $\omega_z,\omega_w$ with just one principal part each, respectively at $p_z,p_w$. The same proof as for (3) gives
$$
                  P^*\omega_z=Q^*\omega_w,\qquad P^*\omega_w=Q^*\omega_z.
$$
Both associated holomorphic differentials $\kappa_z,\kappa_w$ are nonzero. A primitive of a differential with a single principal part $dT$ would give a degree one meromorphic function on $Z$, impossible since its genus is at least one.

Take primitives $F_z,F_w$ of the holomorphic forms vanishing at their respective punctures. Near every $q$ over $p_z$ by $P$ we have $F_z(P)=F_w(Q)$. The two primitive germs in $1/T,1/S$ have the same order and the same leading coefficient by (2). Taking roots with the same first derivative shows that **all** local branches give the same holomorphic function of $1/T$ for $1/S$. This applies over every such $q$. By compactness all points with $P$ sufficiently close to $p_z$ lie in these neighborhoods. A generic point of the image curve has just one inverse under normalization. Thus the degree of $P$ is one: otherwise distinct inverse images of a generic nearby $P$ value would produce the identical pair in $Z\times Z$. The same holds for $Q$. We have $Q=JP$ for an automorphism exchanging the punctures with derivative one in the respective reciprocal coordinates.

This automorphism is an involution. Indeed $J^2$ fixes $p_z$, has derivative one there, and preserves $\kappa_z$ by the two pullback identities. The root argument at $p_z$ gives $J^2=1$. The same argument gives uniqueness even among all holomorphic automorphisms exchanging these punctures with these derivatives: the composition of one with the inverse of another fixes $p_z$ with derivative one and hence preserves $\omega_z$ by period normalization, so preserves $\kappa_z$. Finally $JP=\tau P$ on the physical arc, which gives $J\tau J=\tau$ there in the first coordinate. The identity principle and $J^2=1$ give commutation. This proves the classification.

## 2. Producing the compact curve for one direction

We now use Hölder continuity and (1). With just two disks the map is affine by removability as in the double comparison, so use [the two-disk theorem](one-wave-two-disks.md). For at least three disks take a physical arc in the original or an open first reflected tile and proceed through (8) of the double comparison, using only the planar first wave. The bounds there apply with $N=0$. We explain how to prove finiteness of the constants $C_*$ on its retained good points with no second direction.

The successive reflected coordinates satisfy, by (2) in [the noncircular array proof](two-waves-for-noncircular-images-of-disk-arrays.md),
$$
 X_j(T)=u_j+v_j/T+O_j(T^{-2}),\qquad |u_j|\le C,\qquad
         |v_j|\le C\rho^j\quad(j\ge1),\qquad 0<\rho<1 .                   \tag{5}
$$
This follows by Hölder continuity on the contracting parameter images of a fixed neighborhood of infinity and Cauchy's estimate in $1/T$. In particular (1) says exactly that all first coefficients $v_1$ are nonzero: from the first half these are $a a_i^2 (f^\#)'(\bar c_i)$, and from the other half their conjugates.

Use the **first** polynomial construction of Section 4 of [the branching proof](one-wave-three-or-more-disks.md), as in the axial part of Section 2 of the double comparison. It applies since $e^{A(T-S)}$ is within $P_\epsilon(H_s)e^{-H_s}$ of a fixed finite set and the second moment of the difference of primitives is bounded. This gives, at each retained good point, a common zero branch with
$$
                           S=T+C_*+O(1/T)                                \tag{6}
$$
at infinity and $S-T$ holomorphic in a finite root of $1/T$. The same branch is used for the two growing signs, continuing by bounded turns. All subsequent expansions are on fixed histories. We need uniform bounds only on the second coefficients specified below.

Let the first step from $T$ have first coefficient $a_1=v_1$ and second coefficient $b$ in powers of $1/T$. Put $c=b/a_1$, $t_1=T-c$. The first map then takes the form
$$
                             u_1+a_1/t_1+d/t_1^3+O(t_1^{-4}).
$$
Use $t_2=S-c'$ and $a_2$ for the other side in the same way. These translations range over finite sets. Write $p=k^2/4$. The logarithm of each contribution after removing its sign and leading exponential has the expansion
$$
 \frac{2\alpha a_i}{t_i}
  +\frac{\alpha B_i+2a_i}{t_i^2}
  +\frac{\alpha E_i+2B_i+a_i(6-pa_i)/\alpha}{t_i^3}
  +O(t_i^{-4}),\qquad \alpha=\pm A.                                      \tag{7}
$$
The constants $B_i,E_i$ are independent of sign, and $|B_i|\le C$ uniformly over the lists.

Here are the details for these general analytic coordinate functions. For the first transfer use [the three coefficient calculation](multiple-zeros-of-the-schwarzian.md), equations (5)–(6). Its calculation for $a_i/t_i$ is algebraic in $a_i$ and holds for any complex coefficient. Adding $d/t_i^3$ contributes $\alpha d/t_i^3$ on the incident side after normalization. On the integral side the new term at this order comes only from the derivative $-3d/(t_i-y)^4$, with $y$ the backward ray displacement. The leading differentiated kernel coefficient is $-p(t_i-b_0)$ with translated anchor $b_0$. The integral thus changes by $3pd/(\alpha t_i^3)$ since the zeroth moment is $1/\alpha$. The change in the argument difference of the kernel is $O((1+|y|)|t_i|^{-4})$ on the last half-ray and first affects the product at order four. Subtracting the integral gives a net logarithmic change $4\alpha d/t_i^3$, since $\alpha^2=-p$. Higher Taylor terms have no effect through this order. The remainders are bounded by polynomials in the ray displacement times $O(|t_i|^{-4})$ after extracting the decaying exponential on the last half. The earlier half is exponentially negligible by the ray bounds.

Every finite step and the last bounded integral use (7)–(8) of the same coefficient calculation. For a differentiated coordinate $X_j$ and opposite bounded endpoint $Y_*$ the underlying correction is the expansion through order three of
$$
                  \alpha(Y_*-Y_0)(X_j'-X_j''/\alpha)
$$
where $Y_0$ is the anchor. The argument uses only the Taylor expansions at infinity. An endpoint depending on the other large variable via (6) has the needed expansion up to order one with $O(t_i^{-2})$ remainder. The order two coefficient in $(Y_*-Y_0)X_j'$ is $-v_j(Y_*(\infty)-Y_0)$. These give the contributions to $B_i$ with signs from each transfer, and twice these same numbers enter the sign-independent order three term. Their sum is bounded by (5), since each step uses only its two adjacent coordinates and all limit values are bounded. The first step contributes a fixed anchor term to $B_i$. This proves (7) and the claimed uniform bound.

Write
$$
                   t_2=t_1+L_*+D/t_1+F/t_1^2+G_*/t_1^3+O(t_1^{-4}),
                   \qquad L_*=C_*+c-c'.
$$
These integer orders follow successively from the signed logarithmic zero equation using (7): subtract the leading constant equality and solve for $\alpha(t_2-t_1-L_*)$ by subtracting the two corrections. No intervening fractional order is possible. The first two equations are
$$
          D=2(a_1-a_2),\qquad
          F=B_1-B_2+2a_2L_*+2(a_1-a_2)/\alpha .
$$
Thus $a_1=a_2$ by comparison of the two signs. At the next order
$$
 G_*=E_1-E_2+2L_*B_2-2a_1 L_*^2+2(B_1-B_2+2a_1L_*)/\alpha .
$$
Consequently $2a_1L_*=B_2-B_1$. The uniform bound and the positive minimum of $|a_1|$ give a uniform bound for $C_*$. Since $e^{-AC_*}$ lies in a fixed finite set, the shifts form a finite set. The final polynomial construction at the end of Section 2 of the double comparison now proves compactness as claimed.

## 3. Why the involution gives no additional competitor

In the original exterior a zero arc off the seams cannot have $P=Q$, since $Q=\tau P$ on the arc. If $Q=JP$, then $J$ commutes with $\tau$ and interchanges the two halves, since it preserves the seams as a set and interchanges the punctures. Continue along the graph of $J$ from the arc toward the original infinity staying in the first half. The second argument stays in the opposite original half, so both lists are empty. The two physical coordinates satisfy $S=T+O(1)$. At $T=-it$, $t\to+\infty$, the incident term has modulus at least $c e^{kt}$, whereas the scattered term is $O(e^{kt}/\sqrt t)$. This is the two empty lists estimate at the end of Section 1 of [the compact comparison for disks](one-wave-pairing-of-all-ends.md). In this application one can also use the exterior layer directly: along the two fixed exterior accesses followed by the terminal rays the argument is $k\sqrt{(T-\zeta)(S-\bar\zeta)}=-ikt+O(1)$ up to sign for bounded sources. Fixed turns only add a bounded multiple of the order-zero Bessel function. Thus the two large-argument Hankel bounds give the stated estimate. This excludes the arc.

The last-exit argument now gives $D'\subseteq D$. In an open first reflected tile the only remaining possibility is that the unfolded parameter on the corresponding half of $Z$ belongs to
$$
                           \operatorname{Fix}(\tau J).
$$
Indeed the other alternative $P=Q$ would lie on a seam. There is only one possible $J$ for all the arcs by Section 1. The map $\tau J$ is an antiholomorphic involution of the half, fixing its infinity and preserving its boundary as a set. If it fixes a boundary point, its fixed curve there is transverse to the seam. To see this use a local analytic coordinate flattening the seam. The derivative of the involution at that point is real on the tangent, of modulus one by the involution property, and negative since it preserves the chosen side and reverses orientation. Its fixed tangent is therefore normal to the seam. The local fixed set is a smooth curve: in a coordinate with conjugation as linear part one averages the coordinate with the conjugate of its transform to obtain a coordinate in which the involution is conjugation. Reflection into the tile and the regular physical chart at the rim preserve transversality. A $C^2$ wall tangent to the reference wall at contact cannot leave it on this fixed curve. In detail, any off-rim points nearby would be limits of regular common zero subarcs on this same fixed set, contradicting tangency. Thus contact is open as well as closed on a component and forces inclusion of the filled component by connected exterior.

If a whole component is missed, start on its free inner collar in the first reflected tile. We may join a point of the collar to an approach to the unfolded infinity avoiding the fixed set throughout. Here is a justification that does not assume a particular shape of the fixed set. Work on the open half with infinity filled. The quotient by the antiholomorphic involution is a connected surface with boundary, by the local coordinates just given. Its interior is path connected, and the free part upstairs is a two-sheeted cover of that interior. From the image of a nonfixed collar point join a point near the image of infinity by a path in the interior, followed by an approach in a boundary chart. Lift from the chosen collar point. The last path can be the projection of a growing ray: near infinity the involution in physical coordinates has leading term $\bar T+O(1)$ by (2), so the two lifts of a ray strictly away from the real axis have opposite nonzero signed growth rates. In either lifted side one may finish along a straight ray in that side, joining to it inside the small boundary chart. Use the appropriate sign for the chosen lift. Avoid isolated critical points in the open tile by small perturbations before the final ray. If no $J$ exists, no fixed set must be avoided.

Any first contact with the competitor along the path before its endpoint would give a forbidden arc in a regular chart. Otherwise the physical path and its conjugate have finite length at the endpoint, and the continued field and derivatives are bounded by comparison with the regular competitor. The characteristic formula then bounds the two trace derivatives by a fixed multiple of one plus the trace moduli and their accumulated integrals along the two paths. Integration and Gronwall bound the traces, contradicting the growing first reflected trace as in Section 4 of the double comparison. This excludes a missed component and proves the theorem.

**What worked.** Equality of the differentials with poles also transfers to ordinary holomorphic differentials by their periods. The latter have finite local primitives. This resolves the unknown additive shifts on the compact curve without comparing derivatives along long reflection lists.

**Limit.** For compactness we used the summable bounds (5) and divided by a first derivative in (1). If such a derivative vanishes the calculation bounding the shifts need not apply. The classification in Section 1 still holds if compactness can be proved separately. [Checks](check_curved_single.py) verify the Taylor perturbation, the sign comparison and the local primitive calculation.

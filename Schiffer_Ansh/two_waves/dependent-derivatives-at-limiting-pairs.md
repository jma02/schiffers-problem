# The two derivative columns must be dependent at limiting pairs

Fix a bounded planar sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, and $k>0$. Suppose distinct pairs of distinct incident directions converge, with each pair matched by a single other admissible obstacle for both full complex far fields. Allow the competitors to vary, and allow opposite or coalescing limiting directions. Use the changed component, subsequence and strip from the [finite-limit theorem](finitely-many-limiting-directions.md).

**Theorem.** At almost every good finite stop, for the four limiting real rows, the two real columns
$$
                         \Re\mu,\qquad \Im\mu                        \tag{1}
$$
are linearly dependent. Equivalently $\Im(\mu_j\overline{\mu_l})=0$ for every pair of rows $j,l$. Here $\mu$ is the derivative in the free complex coordinate from the [first derivative test](four-real-equations-at-a-limiting-pair.md). The length measure in this assertion is on auxiliary path labels, with no random choice of incidence.

In particular, testing the finitely many candidate limits for a fixed changed component now allows exclusion of a candidate if on a positive length set of good stops **any one** of those imaginary parts is nonzero. Use a strip associated to the proposed accumulation as in the finite-limit proof. The earlier rank bound on the full four-column matrix allowed (1) to be independent.

## 1. Identities at all nearby contacts

Suppose (1) are independent on a positive length set. Choose one of the stops and the controlled neighborhood given by [the all-orders derivative theorem and its proof](all-derivatives-at-limiting-pairs.md). We recall precisely the input we use. Use the four real and imaginary parts for the limiting angles, taking the angular derivative for the last two rows when the directions coalesce. Write
$$
\begin{aligned}
 X&=(z,w,P),\qquad p=k^2/4,\qquad
 J_{z,w}(x,y)=\sum_{m\ge0}\frac{(-p(x-z)(y-w))^m}{(m!)^2},\\
 R&=\Re P(z,\bar z),\qquad
 C=(P_x+\overline{P_y})(z,\bar z),\qquad
 \mu=A'(w)-P_y(z_0,w).
\end{aligned}
$$
Here $A$ is the anchored edge and $P$ the column of histories, holomorphic in the trial variables $x,y$. Use a large fixed bidisk, with all evaluations strictly inside. Each history satisfies $P_{xy}=-pP$. The physical $z$ is inside the changed component, and $\bar w$ is in the true exterior. In particular $z\ne\bar w$.

Select two pivot rows making (1) independent and work in a neighborhood where that minor stays nonzero. Determine the real linear map $T:\mathbb C\to\mathbb C$ by $\Re(C\xi+\mu T\xi)_{\rm pivot}=0$ for all $\xi$. Write
$$
       H_\xi=(\xi,T\xi,\mu J_{z,w} T\xi),\qquad
       E=\operatorname{span}_{\mathbb R}\{\Re\mu,\Im\mu\}.            \tag{2}
$$
Use the reached fluid $\Omega$ and limiting closed material $L$ of the preceding proof. There is a late mark $p_0$ on the arriving path and an $r>0$ such that the following hold.

* Along all paths in $\Omega$ of length $<r$ from $p_0$ the inverse graph $w=W(z)$ and $P$ continue holomorphically, with $dP=\mu J_{z,w}\,dw$. The fields $2R$ are single valued, real and solve the Helmholtz equation. The auxiliary determinations need not be single valued. The remaining original path of length $<r/4$ ends at the original stop on $L$. Take $r$ small compared with the distance from the mark to the rim.
* Write $Y$ for the two pivot entries of $2R$, viewed as a real vector. Near the original state use the variables $z,w,Q$ of (5) of the preceding proof. Thus $dQ=G(z,w,Q)\,dz$ with $G$ bounded analytic. The change between $(z,w,Q)$ and $(z,Y,Q)$ is real analytic in both directions with bounded derivatives. The same holds for the change between $P$ and $Q$ at fixed $z,w$.
* Uniformly with any fixed positive slack in length, the state has oscillation tending to zero on added paths of length tending to zero. Also $Y\to0$ uniformly on approach to $L$. At **every** reached contact with positive slack all of
$$
             H_{\xi_1}\cdots H_{\xi_m} R=0
       \qquad (m\ge0,\ \xi_j=1,i)                                  \tag{3}
$$
  hold by Section 3 of the preceding proof. A contact means a limit on $L$ along one of the stated paths. Analytic extension of both pivot fields across a contact along its access is impossible. Indeed just one extended real row $U=2R_j$ with $\mu_j\ne0$ solves for $W'$ by $U_z=C_j+\mu_j W'$. This gives the continuation contradiction in Section 1 of the preceding proof.

We will show that at every such contact
$$
                      T\xi=a\xi,\qquad C+\mu a=0                   \tag{4}
$$
for some complex number $a$, possibly zero. Crucially this second equality is complex. The real pivot equations by themselves do not imply (4).

## 2. The allowed motions when all the identities hold

Start at any one contact. In this section take states reached from it by finite concatenations of sufficiently short integral curves of $H_1,H_i$ and their real analytic linear combinations, within the state neighborhood. These are auxiliary motions, independent of continuation in the fluid. At all such states (3) still holds. For any word in (3), all derivatives along such a flow vanish at time zero by the product rule and (3), hence its value stays zero by real analyticity. This applies also to the bracket $V=[H_1,H_i]$, since differentiation along $V$ is the difference of the two ordered derivatives. We use the bracket for differentiation only. In particular
$$
                      \Re(C\xi+\mu T\xi)=0                        \tag{5}
$$
for **every** row along the motions.

We record an impossibility used twice below. The plane $E$ cannot stay fixed throughout a neighborhood of auxiliary motions from any reached state where $T\ne0$. Otherwise take a fixed nonzero real row $\ell$ annihilating that plane. Along every such motion $\ell P$ is fixed by (2), and $\ell\mu=0$. Since $z$ ranges over an open set, $R=0$ gives
$$
           \Re\ell P(x,\bar x)=0
$$
identically in the trial physical coordinate $x$. And since $w$ moves on at least one arc, $\ell A'(w)=(\ell P)_y(z_0,w)$ as a holomorphic identity around that arc. Consequently the constant history $\ell P$ solves the scalar history equation also backwards, first along the auxiliary motions and then along the entire original physical access. The identity for the edge continues along that path, since the fixed trial history is holomorphic on the full required bidisk. Uniqueness in the scalar equation implies that the real row of the original total field is zero on an open set. Here one can take a neighborhood of a regular preterminal mark and vary the path end there.

This contradicts real independence of the four original fields. For nonopposite distinct directions, the four incident sine and cosine terms are independent even modulo terms tending to zero, by their mean squares on expanding disks. For coalescence the derivative terms are a transverse linear coordinate times sine and cosine, and their leading growth first forces both derivative coefficients to vanish. For opposite directions, write a proposed relation as $\Re(\alpha u_+ +\beta u_-)=0$. First its real incident part is zero by the same mean square argument. The remaining outgoing combination has zero real part, so it vanishes by the radiation condition and Rellich's lemma. Indeed along sequences of radii with two different limiting outgoing phases its far coefficient must vanish. The incident combination itself must therefore vanish on the whole wall. A nontrivial such combination can have zeros only on parallel lines, which cannot contain a closed regular boundary component.

### A nonsingular $T$

Write $T\xi=a\xi+c\bar\xi$. Suppose $c\ne0$ and $T$ has rank two. These conditions persist locally. Put
$$
       B=A''(w)-P_{yy}(z_0,w),\qquad
       \kappa=T(i)-iT(1)=-2ic,\qquad v=Vw .
$$
For the bracket, direct differentiation of (2) gives
$$
       Vz=0,\qquad VP=\mu J_{z,w}v-\mu (J_{z,w})_x\kappa .          \tag{6}
$$
Indeed $d\mu=(B+p(z_0-z)\mu)\,dw$ along the lifted motions. The products of two $w$ increments cancel in the bracket, leaving the derivative of the kernel with respect to its center $z$. Since $(J_{z,w})_x(z,\bar z)=-p(\bar z-w)$, applying $V$ to the pivot entries of $R$ gives
$$
                   v=-p(\bar z-w)\kappa\ne0 .                     \tag{7}
$$
Fix a real row $\ell$ killing $E$ at the state of evaluation. Equation (6) gives $\ell VP=0$ as a trial history, so $\ell VC=0$ and $\ell V\mu=(\ell B)v$. Apply $V$ to (5), using (3) and taking $\ell$ constant in this differentiation. It follows that
$$
                        \Re((\ell B)v\,T\xi)=0
                       \qquad(\xi=1,i).
$$
As $T$ has full real rank and $v\ne0$, $\ell B=0$. This holds at every nearby reached state for every annihilator of its own plane. Thus both parts of $B$ lie in the moving plane $E$. The formula for $d\mu$ now shows that both generating columns of $E$ have derivatives in $E$ along every such motion. Their span is constant, the impossibility just proved.

### Rank one

Suppose next that $T$ has real rank one. Then $c\ne0$. Throughout sufficiently short auxiliary motions $T$ is nonzero and $c\ne0$, hence has rank one by the preceding exclusion. Locally choose a nonzero analytic direction $\xi$ in its kernel and move by $H_\xi$. Along this curve $z$ moves regularly while $w,P$ stay fixed. For any real row $\ell$ annihilating $E$ (constant on this curve), the real Helmholtz function $\Re\ell P(x,\bar x)$ has both value and gradient zero along the $z$ curve, by (3) and (5). It is identically zero by Cauchy uniqueness. Thus at every state under consideration
$$
               U(x):=\Re P(x,\bar x)\ \in E\qquad\text{for all }x . \tag{8}
$$
If the values in (8) span dimension two anywhere, the same holds locally by two fixed evaluations. Along a motion,
$$
                   \dot U(x)=\Re\{\mu\dot w J_{z,w}(x,\bar x)\}
                     \ \in E .
$$
The derivatives of the two spanning evaluations stay in their span, making $E$ fixed, again impossible. The span must therefore be exactly one at every state, since the gradient of $U$ at $x=z$ has rank one by (5) and the pivot assumption.

Write $U=\rho f$ with a real column $\rho$ and nonzero real function $f$. Fix a state and choose a motion with $\dot w\ne0$. By (5) the column $\Re(\mu\dot w)$ lies on the line of $\rho$, and $\Im(\mu\dot w)$ is independent of it by the pivot assumption. Differentiating $U=\rho f$ along the motion and passing modulo $\rho$ gives
$$
                    f(x)\ \text{proportional to}\
                               \Im J_{z,w}(x,\bar x).              \tag{9}
$$
Indeed choose the factorization differentiably by normalizing one nonzero evaluation. The projected derivative is a constant column times $f$, and from the kernel formula it is a nonzero column times $\Im J_{z,w}$, which is not identically zero.

Return now to the kernel motion. The same $U$ and $w$ would satisfy (9) for distinct $z$. This cannot happen. At $x=\bar w+t$, with $b=\bar w-z\ne0$, the first two homogeneous terms of the imaginary part are
$$
              -p\Im(b\bar t)+\tfrac{p^2}{4}\Im(b^2\bar t^2).
$$
A real proportionality multiplier between two such functions must relate the two $b$'s by that multiplier and their squares by the same multiplier. The multiplier must be one and the two $z$'s equal. This rules out rank one.

We have proved $c=0$ at every contact. Substitution in (5) gives (4).

## 3. Flux on small squares

Write $d$ for infimum length in the fluid from $p_0$, setting it infinite off the fluid. Let $G_s=\{d<s\}$ for $0<s<r$. A cutoff $\eta$ will mean a bounded real function locally Lipschitz in the fluid, with bounded gradient there, supported in $d\le s$ relative to the fluid for some $s<r$. It can be a piecewise linear cutoff in $d$, since $d$ is locally 1-Lipschitz wherever finite. Interpret products with these cutoffs as zero outside the reached fluid. No regularity of the complementary closed set is assumed.

Take either real pivot field $U$. For $s<r$,
$$
          \int_{G_s}|\nabla U|^2<\infty,\qquad
          \eta U\in H^1(\mathbb R^2),\qquad
          \nabla(\eta U)=\eta\nabla U+U\nabla\eta                  \tag{10}
$$
with the zero extensions on the right. Indeed $U$ is bounded and tends to zero uniformly near $L$ with fixed slack. For a cutoff one on $G_s$ and vanishing before $r$, test the physical equation with its square times $\operatorname{sgn}(U)(|U|-\epsilon)_+$. This has compact support in the reached fluid. Absorb the cross term into half the gradient term and send $\epsilon$ to zero for the energy estimate. Applying the same truncation to $\eta U$ by truncating $U$ first proves the extension formula, by convergence in $H^1$.

We claim that for every cutoff as above
$$
                \int (\nabla\eta\cdot\nabla U-k^2\eta U)=0 .        \tag{11}
$$
The point is that $\eta$ need not vanish near contacts. This is where the complex equality in (4) is needed.

Consider a connected arc of the positively oriented perimeter of a small square, in the fluid, ending at both ends on $L$. Allow also a whole closed perimeter in the fluid. We only need arcs meeting $d\le s$, so for small side length all points and both ends are reached with a fixed larger length bound $s'<r$. Use a lift from an interior point on the arc in both directions. If the perimeter is closed, continue one lift around it. Write $l$ for arc length and
$$
              I=\int_{\rm arc}(1+|\nabla Y|)\,ds .
$$
Use arcs where this is finite. The oscillation of the state is $O(I)$ by the regular coordinates $(z,Y,Q)$ and the bounded equation for $Q$. Endpoint displacements of the state are $O(l)$, since $Y$ has zero difference at the two ends. These facts include loops, where $Y$ is single valued. All constants can be taken uniform.

Use now $\Delta$ for the change from start to end of the arc, and a subscript $0$ for the starting state. Integration and Taylor expansion using the change of variables in Section 1 give
$$
  \Delta Q=G_0\Delta z+O(lI),\qquad
  \Delta P=\mu_0 J_{z_{\rm start},w_{\rm start}}\Delta w+O(lI).
                                                                    \tag{12}
$$
In fact the term in $\Delta z$ cancels on changing back from $Q$ to $P$ by the defining equation of $G$ in (5) of the preceding proof, and the quadratic endpoint error is $O(l^2)$. The two pivot equations for $\Delta R$ give
$$
                    \Delta w=T_0\Delta z+O(lI).
$$
For a contact arc (4) therefore yields $C_0\Delta z+\mu_0\Delta w=O(lI)$. For a closed loop the same follows from $\Delta z=0$.

On the arc, with $S=P(z,\bar z)$ for this row, the differential identity is
$$
             U_z\,dz=dS-P_y\,d\bar z+\overline{P_y}\,dz .
$$
Expanding the endpoints of $S$ with (12) and replacing both remaining coefficients by the starting ones, we obtain
$$
         \int_{\rm arc}U_z\,dz=C_0\Delta z+\mu_0\Delta w+O(lI)
                              =O(lI).                             \tag{13}
$$
In this scalar identity use the corresponding entries of $C_0,\mu_0$. All integrations at open ends follow by limits. Taking twice the imaginary part gives the integrated outward derivative. Multiplying the normal derivative by $\eta$ preserves the bound, with a constant depending on the cutoff. Indeed subtract a constant value of $\eta$ on the arc and use its oscillation $O(l)$ and $|\nabla U|\le|\nabla Y|$.

To prove (11), tile the plane by squares of side $h$. On closed squares contained in the fluid and meeting the cutoff support use Green's identity. Such squares are inside $G_{s'}$ for small $h$ by short straight connections. Interior edge integrals cancel. Squares meeting the complement and also the support in their interiors or on their edges are within $2h$ of $L$, since the whole neighborhood stays away from the rim. Their volume contributions to (11) tend to zero by (10), integrating only in the fluid. The remaining sum of edge integrals is, up to sign, the sum over the perimeters of squares meeting the complement, integrating only on their open fluid arcs and using zero contributions where the cutoff is absent. This follows by cancellation on each shared fluid edge, including edges between two squares that both meet the complement. A vertex in the fluid can join two sides of a perimeter arc. The arcs may be countably many.

By (13) the absolute value of the resulting sum is bounded by a constant times
$$
     h \sum_{\rm grid\ lines}
         \int_{G_{s'}\cap\{\operatorname{dist}(z,L)\le 2h\}}
                               (1+|\nabla Y|)\,ds .
$$
Use a translate of the grid with this bound at most twice its average over the square of translations $[0,h]^2$. The average is twice the corresponding area integral, tending to zero by (10). This averaging is just Fubini's theorem. It also gives finiteness of the required line integrals. This proves (11).

## 4. From the weak identity to analytic continuation

We give details because the fluid paths may be long compared with the Euclidean distance. An ordinary disk about the original stop need not be covered by the short paths. All cutoffs below are in fluid path length, possibly multiplied by smooth functions.

Let $f_m=\partial_z^m U$ in the fluid for $m\ge0$, with $f_0=U$. For $m\ge1$ we will prove
$$
  \partial_{\bar z}(\eta f_m)=(\partial_{\bar z}\eta)f_m
                                  -p\eta f_{m-1}                   \tag{14}
$$
as distributions on the plane. For $m=1$, the real part follows by (11) applied to $\eta$ times a smooth test. The imaginary part follows from the vanishing curl of the gradient. More explicitly the identity
$\operatorname{curl}(\eta\nabla U)=\eta_{x_1}U_{x_2}-\eta_{x_2}U_{x_1}$
passes from the compactly supported truncations in (10) to the full product by the gradient bounds. This gives (14) since $\partial_{\bar z}\partial_z=\Delta/4$.

Here are the induction details.

1. Suppose $f_m,f_{m-1}$ are square integrable on every $G_s$, and (14) holds for every cutoff. Then $\eta f_m\in H^1(\mathbb R^2)$ by the Fourier multiplier identity $\|\nabla v\|_2=2\|\partial_{\bar z}v\|_2$ for complex $v$. The claim starts by (10). In particular $f_{m+1}$ is square integrable on each smaller region. By the planar $H^1$ embedding into every finite $L^q$, using a slightly larger cutoff, both $f_m$ and $f_{m-1}$ belong to $L^q$ on the cutoff region. For $f_0$ this follows already from boundedness. The right hand side of (14) therefore belongs to $L^q$ for $q>2$. Hence $\eta f_m$ has a continuous representative. For example the Cauchy kernel $1/(\pi z)$ convolved with the compactly supported right side is continuous by Hölder's inequality and translation continuity of the kernel locally in $L^{q/(q-1)}$. The difference is distributionally holomorphic and smooth.
2. Every such representative must vanish on $L$. Otherwise it is nonzero throughout a disk about a point of $L$. Almost the entire disk must then lie in $d\le s$ for the support bound of $\eta$. Use a larger cutoff identically one on $d\le s$ with margin. By (10) and (11) **both** pivot fields with that larger cutoff solve the Helmholtz equation weakly throughout this disk, since its cutoff gradient vanishes almost everywhere there. Thus both are real analytic across the disk and agree in its reached fluid wherever the larger cutoff is one. Take a fluid point close to the center with $d\le s$ and follow a straight segment to a nearest point of $L$. The short segment stays in the disk and has positive length slack. This is the forbidden continuation of Section 1.
3. It follows from a larger cutoff that $f_m\to0$ uniformly on approach to $L$ in any $G_s$ with $s<r$. In the fluid the equation $\partial_{\bar z}f_{m+1}=-p f_m$ holds. To justify (14) for $m+1$, one must also control possible boundary terms in differentiating $f_{m+1}$. We give the argument just below.

For step 3, the extension formulas for $\eta f_m$ with either derivative hold by ordinary product differentiation in the fluid, since $\eta f_m\in H^1$ and the weak gradient vanishes almost everywhere on its zero set. In particular
$$
 \begin{aligned}
  \partial_{\bar z}(\eta f_{m+1})
    &=\partial_z\big((\partial_{\bar z}\eta)f_m-p\eta f_{m-1}\big)
                       -\partial_{\bar z}\big((\partial_z\eta)f_m\big).
 \end{aligned}
$$
The difference of the two terms containing derivatives of $\eta$ times $f_m$ is
$$
       (\partial_{\bar z}\eta)\partial_z f_m
                          -(\partial_z\eta)\partial_{\bar z}f_m .
$$
Indeed first replace $f_m$ there by its complex radial truncation $(1-\epsilon/|f_m|)_+ f_m$, defined as zero at zero. On the cutoff region this is supported away from $L$, by step 2. The identity there is the cancellation of mixed derivatives of the locally Lipschitz cutoff, valid by approximation. The truncations converge with their first derivatives in $L^2$ on this region by the bounded derivative of the truncation maps and dominated convergence. Now use $\partial_{\bar z} f_m=-p f_{m-1}$ in the fluid and the extension formula for $\partial_z(\eta f_{m-1})$, including (10) when $m=1$. The terms in $\partial_z\eta$ cancel. This proves (14) at the next index and completes the induction.

Finally these estimates have analytic size. Write $N_m(s)=\|f_m\|_{L^2(G_s)}$. A linear cutoff between $s$ and $s+h<r$, (14) and the Fourier identity give, for $m\ge1$,
$$
         N_{m+1}(s)\le C h^{-1} N_m(s+h)+C p N_{m-1}(s+h).         \tag{15}
$$
Also the $H^1$ norm with that cutoff satisfies the same bound with an extra $N_m(s+h)$. For an integer $n\ge1$ take $h=r/(4(n+2))$ and iterate from $r/2$ out to at most $3r/4$. Using the maximum of two successive norms gives
$$
                N_n(r/2)\le C_0 C_1^n n!
$$
by $(n+2)^n\le C^n n!$, with $N_0,N_1$ bounded at $3r/4$. The same factorial bound, changing constants, holds in sup norm on $G_{r/3}$. Indeed first use fixed nested cutoffs between $r/3$ and $r/2$ for the $H^1$ bound and the $L^4$ embedding. Then use (14) with another inner cutoff and the Cauchy kernel estimate of step 1. For the compactly supported product the Cauchy convolution itself gives the product, since their entire difference tends to zero at infinity.

All mixed derivatives have the same factorial bound by reality of $U$ and $\partial_z\partial_{\bar z}U=-pU$. Thus the real Taylor series of both pivot fields at each point of $G_{r/3}$ have a common positive lower bound on convergence radius. They agree with the fields locally by interior analyticity. A disk from a sufficiently late point of the original arriving tail contains the remaining tail and its end. Its analytic fields agree all along the remaining access by uniqueness of continuation. This is again impossible by Section 1. We have proved the theorem.

**What worked.** The ordered derivatives force the complex equality (4). The leading boundary flux then cancels on each short arc, even if different arcs approach different parts of the material. The grid estimate and first-order extension identities use no boundary length or component bound.

**Where this stops.** This leaves rank zero or one in (1). The theorem concerns accumulating pairs at one fixed planar obstacle. It does not exclude a single pair of matching directions, including one prescribed in advance.

[Finite checks](check_dependent_derivatives.py) test the bracket calculation, the two coefficients in (9), the cancellation in (13), and the scale factors in (15).

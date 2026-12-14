# Finite partner counts over compact exterior sets, including multiple remote zeros

Let $D$ be any bounded nonempty planar sound-soft obstacle with $C^2$ boundary and connected exterior $E$. Fix $k>0$ and a prescribed incident plane wave. Write $V$ for the column of the real and imaginary parts of its total field, complexified in the independent coordinates $z=x_1+i x_2$, $w=x_1-i x_2$. Set $E^*=\{\bar z:z\in E\}$ and $p=k^2/4$. Let $\mathcal C$ be the joint complex zero curves of $V$ in $E\times E^*$, projecting all determinations of the continuation from the physical exterior down to this product. Count points on curves, omitting isolated joint zeros.

**Theorem.** For every compact $Q\subset E^*$ there is a finite number $N_Q$ such that
$$
             \#\{z\in E:(z,w)\in\mathcal C\}\le N_Q
                                \qquad(w\in Q).                   \tag{1}
$$
The same statement holds with the coordinates interchanged. There is no minimum distance from the material for the partners being counted. In particular, for every $\delta>0$, the number in (1) is bounded uniformly over all $w$ at distance at least $\delta$ from $\partial E^*$. The same conclusions hold for the joint curves of any two prescribed incident waves, including opposite ones.

To see the distinction from the [boundedness theorem](one-wave-up-to-rough-walls.md), that theorem counts $z$ with a prescribed clearance in $E$, allowing $w$ anywhere. Here the clearance is on $w$, and **all** its partners $z$ are counted. Together the results leave a possible failure of a uniform bound only with both coordinates approaching the material.

We give the proof as an extension of [finite counts at a simple remote zero](finite-partners-at-a-simple-remote-zero.md), called the simple-zero proof below. We use its estimates for the trial coordinate, its argument on three preimages, and the finite choice of determinations. There are two additional issues. At a multiple remote zero the curve need not start as a graph on the fluid half-disk. Also the powers at the remote point can be arbitrarily high, so a direct Taylor estimate on the two terms in the integral formula separately loses precision. We give a different proof for the case of vanishing faster than every power.

## 1. A finite family of roots

By [Section 7 of the simple-zero proof](finite-partners-at-a-simple-remote-zero.md) and the [finite choice of actual determinations](tangency-at-the-wall.md), it suffices to prove a local bound at one fixed determination at $(0,b)$, where $0$ is on the wall, the tangent is real, $b\in E^*$ and $V(0,b)=0$. Indeed translate and rotate the physical coordinates at each putative failure of uniformity. The first coordinate is bounded by the one-wave bound, which also treats compact subsets of $E$. The finite choice uses only the compact-coordinate projection argument, independent of whether $V_w$ vanishes. We do not assume $V_w(0,b)\ne0$.

Use the conformal chart $z=Z(\tau)$ of the simple-zero proof, $Z(0)=0$, $Z'(0)=1$, with fluid parameter in an open half-disk. Write $r=|\tau|$. The two orders associated to any nonzero complex row combination $i$ are
$$
 \begin{aligned}
       q_i(\tau)=\partial_\tau u_i(\tau)
              &= h_i a_i\tau^{h_i-1}+o(r^{h_i-1}),\\
       V_i(0,b+t)&=c_i t^{m_i}+O(|t|^{m_i+1}),
 \end{aligned}                                                     \tag{2}
$$
where $u_i(\tau)=V_i(Z(\tau),\overline{Z(\tau)})$ is taken on the physical sheet, $a_i c_i\ne0$ and $h_i,m_i$ are positive integers. The orders are finite by the physical boundary argument and the incident growth ray in Section 1 of the simple-zero proof. Choose row 1 attaining the smallest orders of both kinds, possible by avoiding two proper linear subspaces. Choose an independent row 2 cancelling the lowest remote coefficient. Thus
$$
                        h_2\ge h_1,\qquad m_2>m_1\ge1 .
$$
The case $m_1=1$ was already proved there.

Choose a small circle about $b$ isolating the limiting zero of row 1. Its interior zeros for each small fluid $\tau$ give a proper finite family over the open half-disk by the argument principle and the local contour polynomial. They tend uniformly to $b$ as $\tau\to0$. Keep only joint curve components. This is still a proper finite family. In detail, on the normalization of the first row curve, a joint germ makes the second row vanish identically on its connected component. Each component projects properly and onto the open half-disk, since the projection is nonconstant by the finite fiber bound. Thus there are only finitely many components. If none is joint there is nothing to prove. Otherwise write $\mathcal T(\tau)$ for the nonempty finite set of their offsets $t=w-b$. Over the open half-disk it varies continuously as an unordered set, by the local power description of finite maps. No continuous choice of a root at zero is assumed. Boundary values of identities needing just one root at a point of the diameter can be taken along a sequence from inside.

We keep $J,B_i,L_i,\mathcal V_i$ from (3) of the simple-zero proof. The trial variable is $\xi$. Thus $\mathcal V_i=B_i+L_i$ solves the mixed equation in $\xi,w$, and $\mathcal V_i(\tau;Z(\tau),w)=V_i(Z(\tau),w)$. In particular
$$
       d_\tau L_i=J(\xi-Z,w-\bar Z)q_i\,d\tau
                    -J_Y(\xi-Z,w-\bar Z)u_i\,d\bar Z .           \tag{3}
$$
The estimates of Section 2 there use only the physical orders $h_i$. If $B_i(\xi,b)$ does not start with $-a_i\xi^{h_i}$ for some $i$, the first paragraph after (7) of that proof gives the desired count directly. Indeed for fixed $t$ its leading rescaled polynomial in the physical parameter has only simple nonzero roots. That argument tests the row at fixed $t$ and never differentiates a root choice. We may assume
$$
       B_i(\xi,b)=-a_i\xi^{h_i}+O(\xi^{h_i+1}),\qquad
       |t|^{m_i}=O(r^{h_i+\epsilon_0})\quad(t\in\mathcal T(\tau)) \tag{4}
$$
for some $\epsilon_0>0$. To check the second assertion when $m_i$ is large, the error from varying $w$ in $L_i$ is $O(r^{h_i+1}|t|)$, and the mixed remainder in $B_i$ is $O(r|t|(r^{h_i}+|t|^{m_i}))$ by its equation. Absorb the terms with $|t|^{m_i}$ times a small factor, using the initial $C^{1,\alpha}$ estimate and Section 2 there for the other terms.

## 2. Estimating the displacement as one difference

Use $A(d)=\max_i (h_i+d)/m_i$. Say $d>0$ is admissible if for some holomorphic $P$ near zero
$$
       Z=P+O(r^{1+d}),\qquad \max_{t\in\mathcal T(\tau)}|t|
                                          =O(r^{A(d)}).
$$
By (4) and the initial regularity this holds for all small $d>0$. Put $D_*=\sup d$ over admissible exponents. First suppose $D_*<\infty$ and let $a=A(D_*)$. Fix a noninteger admissible $d<D_*$ with
$$
            D_*-d<\tfrac18 \min(1,A(0)).
$$
Use (5)–(6) and the model $C_i(\tau)=L_i^P(\tau;P(\tau),b)$ of the simple-zero proof for this $d$. In particular
$$
        L_i(\tau;Z(\tau),b)=C_i(\tau)+O(r^{h_i+d+1}).             \tag{5}
$$

Set $A_i(z)=V_i(z,b)$, and use the decomposition (20) of that proof
$$
        V_i(z,w)=Y_i(z,w)+A_i(z)+R_i(z,w).
$$
Here $Y_i$ is obtained by the exponential of the primitive based at $b$ applied to $V_i(0,\cdot)$, and $R_i$ solves
$$
       \partial_z R_i=-p(J_b R_i+A_i(z)J_b1),\qquad R_i(0,\cdot)=0,
           \qquad J_b f(w)=\int_b^w f(v)\,dv.                     \tag{6}
$$
In particular $R_i(z,b)=0$ and $Y_i(z,b+t)=c_i t^{m_i}+O(|t|^{m_i+1})$ uniformly for small $z$. The identity at a joint root gives
$$
         |A_i(Z(\tau))|\le C|t|^{m_i}+C|t|\,\|R_i(Z(\tau),\cdot)\|.
$$
Along a radial parameter segment use a joint root at each intermediate point, without needing continuity of the choices. The bound for $t$, (6), and absorption on length $O(r)$ yield
$$
         |A_i(Z(\tau))|\le C r^{h_i+d},\qquad
                     \|R_i(Z(\tau),\cdot)\|\le C r^{h_i+d+1}.     \tag{7}
$$
This also holds up to the diameter.

For a trial displacement $v$ consider the difference of **the full fields**
$$
        \Delta_i(\tau;\xi,v)
          =\mathcal V_i(\tau;\xi,b+v)-\mathcal V_i(\tau;\xi,b).
$$
For $|\xi-Z|\le C r^{1+d}$ and $|v|\le C r^{A(d)}$,
$$
     \Delta_i=c_i v^{m_i}
         +O\big(|v|^{m_i+1}+r^{h_i+d+1}|v|\big).                 \tag{8}
$$
At $\xi=Z$ this follows from (6)–(7). At $w=b$ throughout the trial disk the field is $O(r^{h_i+d})$, since the derivative in $\xi$ there is $O(r^{h_i-1})$ by (4) and the estimates on $L_i$. Now use
$$
       \partial_\xi\Delta_i(\tau;\xi,v)
              =-p\int_0^v \mathcal V_i(\tau;\xi,b+s)\,ds.         \tag{9}
$$
The integral is bounded by $C |v|$ times the supremum on the small rectangle in $\xi,s$. Integrating also in $\xi$ and absorbing $C r^{1+d}|v|$ times this supremum gives the same $O(r^{h_i+d})$ bound on the rectangle. This proves (8). The exponent $d$ in the second error is needed, since the separate estimates for $B_i$ and $L_i$ cost $r^{h_i+1}|v|$, which need not be small enough.

Let $P_i(\tau)=\tau+O(\tau^2)$ be the holomorphic solution of $B_i(P_i,b)+C_i=0$ as in Section 3 of the simple-zero proof. From (5) and (8) there is a fixed $\epsilon>0$ such that
$$
    B_i(Z,b)-B_i(P_i,b)+c_i t^{m_i}
                     =O(r^{h_i+D_*+\epsilon})\quad(t\in\mathcal T(\tau)).
                                                                    \tag{10}
$$
Indeed the gain $A(d)$ in $|t|^{m_i+1}$ exceeds $D_*-d$. Consequently $Z-P_i=O(r^{1+d'})$ for every $d'<D_*$ sufficiently near $D_*$, using admissibility and division by the divided difference of order $h_i-1$.

## 3. The possible leading terms

Put $\tau=\rho x$ on fixed rescaled half-annuli, $U=(Z-P_1)/\rho^{1+D_*}$ and $v=t/\rho^a$. Write $b_i=h_i a_i$, $e_i=m_i a-h_i-D_*$ and let $P_0(x)$ be the degree $1+D_*$ term of $P_1-P_2$ evaluated at $x$, zero if that degree is absent or nonintegral. At least one $e_i$ vanishes and neither is negative. Exactly as in (10) of the simple-zero proof, (10) above gives
$$
 \begin{aligned}
     -b_1 x^{h_1-1} U+\mathbf1_{e_1=0}c_1 v^{m_1}&=O(\rho^\epsilon),\\
     -b_2 x^{h_2-1}(U+P_0(x))+\mathbf1_{e_2=0}c_2 v^{m_2}
                                            &=O(\rho^\epsilon).
 \end{aligned}                                                     \tag{11}
$$
Here and below one can reduce $\epsilon>0$. Before the expansion $U,v$ are bounded by $C_\delta\rho^{-\delta}$ for every $\delta>0$, which permits all positive exponent gains to be retained after reduction. The difference $P_1-P_2$ has order at least $1+D_*$ by the preceding estimates.

Eliminating $U$ gives the polynomial
$$
     G(x,v)=\mathbf1_{e_2=0}c_2 v^{m_2}
        -\mathbf1_{e_1=0}(b_2c_1/b_1)x^{h_2-h_1}v^{m_1}
        - b_2 x^{h_2-1}P_0(x)
             =x^{h_2+D_*}g(v/x^a).                               \tag{12}
$$
Use a fixed determination of the power on the half-plane. Since $m_1<m_2$, the leading coefficient in $v$ is bounded below in modulus on the half-annulus. Thus $v$ and $U$ are bounded, and every $t/\tau^a$ lies within $O(r^{\epsilon'})$ of the finite root set of $g$ for some $\epsilon'>0$.

In fact none of the roots used at small radii is zero. To see this, take disjoint small disks about the roots. The set of occupied disks is constant on a sufficiently small open half-disk by continuity of the finite family. At the same $\tau$ two choices cannot approach zero and a nonzero root respectively. Indeed the actual $U$ is the same for both choices, so subtraction of an active row of (11) forces the corresponding powers to agree in the limit. If only zero is occupied then $v=O(\rho^{\epsilon'})$ uniformly, and (11) gives a power improvement for $U$ as well. This makes a number larger than $D_*$ admissible with $P=P_1$, a contradiction. We conclude
$$
                |t|\asymp r^a\qquad(t\in\mathcal T(\tau)).        \tag{13}
$$

For each occupied nonzero root $s_0$ there is just one offset near $s_0\tau^a$ for each small interior $\tau$, and it is holomorphic there. Indeed take an active row in (11) as an equation in the trial displacement at $\xi=Z$. The convergence holds on every fixed bounded trial disk in $v$, also for its derivatives by holomorphy. Its limiting monomial in $v$ has nonzero derivative near the chosen nonzero normalized root, uniformly on the half-annulus after accounting for $x^a$. Thus the row is one-to-one on a sufficiently small disk about $s_0 x^a$, by integrating its derivative along segments. This proves uniqueness, and the local implicit functions glue. In particular each occupied family has its own continuous graph $v_\rho(x)$ with $v_\rho(x)=s_0 x^a+o(1)$ there. No such splitting was assumed at the start.

## 4. Why the double-root count still works

The possible powers of $g$ are $0,m_1,m_2$. Every nonzero root is simple or double. Indeed at a nonzero root of the derivative, the two nonconstant terms must both occur and substitution in the second derivative gives a nonzero factor $m_2-m_1$. Thus (12) gives the same simple or double roots in $x$ at fixed nonzero $v$. Use (14) of the simple-zero proof with the present $a,D_*$, that is with trial coordinates
$$
                 \xi=P_1(\rho x)+\rho^{1+D_*}U,\qquad w=b+\rho^a V
$$
and divide the rows by $\rho^{h_i+D_*}$. We verify the derivative estimates needed in Sections 4–5 of that proof. Merely changing the powers in the limiting polynomial would not by itself justify them.

For the terms at $w=b$, (5) and the analytic expansion of $B_i$ give the convergence with one real $x$ derivative and all fixed orders of trial derivatives exactly as there. For $\Delta_i$ use (8). The convergence in the trial variables follows by Cauchy estimates. For the scaled $x$ derivative at fixed trials, (3) gives two types of terms.

* Holding $\xi$ fixed, the differences of the kernels for $w$ and $b$ in (3) have the factor $(\xi-Z)\rho^a V$, both for $J$ and $J_Y$. Thus after scaling in $x$ they cost $O(\rho^{h_i+1+d+a})$, since $P_1-P=O(\tau^{1+d})$ and $\xi-Z=O(\rho^{1+d})$. Here the bounds for variable $x$ are on any fixed half-annulus.
* The remaining term is $\rho P_1'(\rho x)\partial_\xi\Delta_i$. By (9) it costs $O(\rho^{1+a+h_i+d})$. Indeed throughout the interval of trial displacements the bound on the field used for (9) applies.

Both terms, after division, are $o(1)$. These estimates also apply after trial differentiation by working on larger bounded trial disks. Consequently the exact first equation solves for $U=U_\rho(x,V)$ near the limiting value with uniform first derivative bounds. The substituted second equation $G_\rho$ converges to (12) with the indicated derivatives, and $\partial_{\bar x}G_\rho=0$ at actual roots by (4) of the simple-zero proof.

For precision, the estimate of variation of the derivative after substitution is also unchanged. Fix $V_0=v_\rho(x_0)$ from one occupied graph and let $\omega$ be the maximum of $|v_\rho(x)-V_0|$ along the segment in question. For terms at $w=b$, use (17) of the simple-zero proof, valid because the actual coordinate is $P_1+\rho^{1+D_*}U_\rho(x,v_\rho(x))$. This gives the proof there of (16) for those terms. For the first type of term above, $\xi-Z$ is zero at $x_0$ and at $U=U_\rho(x,V_0)$ its modulus is at most $C\rho^{1+D_*}\omega$. Thus the normalized variation from $x_0$ is at most $C\rho^{1+a}\omega$. For the second type use (9). The integrand after division by $\rho^{h_i+D_*}$ is bounded with bounded first scaled derivatives at the trial arguments, by the convergence just proved, uniformly also with $V$ replaced by any point between $0$ and $V_0$. The normalized variation therefore costs at most $C\rho^{1+a}|x-x_0|$. This proves the requisite estimate (16) by the same implicit differentiation as in that proof.

We can now apply Section 5 of the simple-zero proof to each occupied graph. To recall the use of the estimate, three distinct preimages of one normalized value converging to the same double root would have variation $O(l)$ on each joining segment of length $l$. Otherwise comparison at half and full variation contradicts the nonzero second trial derivative. The derivative error then varies by $o(l)$ on each such segment, so Taylor expansion on two segments from the same preimage to the farthest pair contradicts the nonzero second $x$ derivative. The argument is local to a fixed occupied graph, and there are only finitely many. By (13) it suffices to use fixed half-annuli for the count at each nonzero displacement. This proves the finite-supremum case.

## 5. Excluding a flat family by a boundary integral

Suppose $D_*=\infty$, so all the offsets in $\mathcal T(\tau)$ are $O(r^N)$ for every $N$. We use the two original real rows throughout this section. We need no holomorphic choice of offset on the half-disk. Denote the vector of their remote values by
$$
                   A(z)=V(z,b).
$$
For each $z=Z(\tau)$, a nearby joint root and boundedness of $V_w$ give $A(Z(\tau))=O(r^N)$ for every $N$, uniformly up to the diameter. This is a flatness assertion about the values. The estimates below do not differentiate it.

Use (6) componentwise and write $P(z,w)=A(z)+R(z,w)$ for the part removed from $V$ in that formula. It solves $P_{zw}=-pP$, vanishes for $z=0$, and is analytic in its second variable on a full disk containing the path. On the original physical product near zero define
$$
       V^0(z,w)=V(z,w)-P(z,w)-\overline{P(\bar w,\bar z)}.        \tag{14}
$$
This column is real on the physical slice and extends holomorphically across $(0,0)$. Indeed on $w=0$ it equals $Y(z,0)$, entire in $z$ by the primitive exponential of (6), since $P(0,\cdot)=0$. The values on $z=0$ are its reflected conjugates. These analytic axes agree at zero and determine a holomorphic solution by the mixed equation. They determine the original one-sided solution too, by integrating on the two short paths from the edge and absorbing the product of their lengths times $p$ in supremum norm. The sheet of $P$ in (14) uses precisely the second-coordinate access returning from $b$ to the physical patch in the decomposition.

For a real row combination $j$, put $f_j(x)=A_j(Z(x))$ on the real diameter. Equation (6) integrated along the physical wall gives
$$
 \|R_j(Z(x),\cdot)\|
                  \le C\left|\int_0^x |f_j(s)|\,ds\right|.        \tag{15}
$$
This follows either by variation of constants or Gronwall's inequality since $Z'$ is bounded. An analogous bound along radius segments gives flatness of $R$ in the full physical half-patch. Consequently every nonzero real row combination of $V^0$ is nontrivial on the physical plane. Otherwise the corresponding physical field would vanish to infinite order by (14), contrary to (2) and the nonzero leading harmonic polynomial of that row.

**An analytic reference arc.** The physical wall is tangent to an analytic common zero arc of $V^0$ to every order. Here are details. The restriction of $V^0$ to the actual wall is $O(|x|^N)$ for every $N$ by (14)–(15). In physical coordinates $(X,Y)$ write the wall as $Y=\phi(X)$ with $\phi(X)=o(|X|)$. For a nontrivial real row let $n\ge1$ be its order at zero. Its leading homogeneous polynomial is harmonic, with a simple angular zero on the tangent line. Indeed it vanishes there by flatness on the wall and its angular factor is a nonzero sine or cosine with phase. Divide that row evaluated at $(X,Xs)$ by $X^n$. The result is analytic in $(X,s)$ near $(0,0)$, with a simple zero in $s$ there. The implicit function theorem gives an analytic arc $Y=\phi_0(X)$, and the lower bound on the $s$ derivative gives $\phi-\phi_0=O(|X|^N)$ for every $N$. By analyticity both rows vanish on this same arc. For each nonzero real combination we have a factorization
$$
       V^0_j(X,Y)=(Y-\phi_0(X))B_j(X,Y)
$$
on the physical plane. For a row of order $n$, $|B_j(X,\phi(X))|\asymp |X|^{n-1}$ for small nonzero $X$, by the same simple angular zero. Here $|X|\asymp |x|$.

Let $M$ be the smallest remote order, and write
$$
                  V(0,b+t)=c t^M+O(|t|^{M+1}),
                      \qquad 0\ne c\in\mathbb C^2.
$$
We now choose a real row combination $j$ with $c_j\ne0$ for which
$$
        |\Re f_j(x)|\le C |x||f_j(x)|
                             + C\left|\int_0^x |f_j(s)|\,ds\right| .
                                                                    \tag{16}
$$
For each $x$ choose one limiting joint offset $t_x$ at the wall from the interior family. Such an offset exists by compactness and satisfies $|t_x|\le C_N |x|^N$ for every $N$. Since $R_j(z,b)=0$, the joint identity, (15) and the disk Cauchy estimate give for any real row
$$
         f_j(x)=-c_j t_x^M+O(|t_x|^{M+1})
                     +O\left(|t_x|\left|\int_0^x|f_j(s)|\,ds\right|\right).
                                                                    \tag{17}
$$
In particular any row with $c_j\ne0$ bounds $|t_x|^M$ by $C$ times $|f_j(x)|+|\int_0^x|f_j||$. We treat two possibilities for $c$.

* If $\Re c,\Im c$ span $\mathbb R^2$, take a row $l$ of least physical order for $V^0$ and an independent row $j$ with the leading physical term cancelled. Cancellation by a real combination is possible since all leading terms of the least order are harmonic polynomials vanishing on the same tangent line. Now $c_j\ne0$, and the factorization gives $|V_j^0|\le C |x||V_l^0|$ on the actual wall. By (17),
$$
        |f_l(x)|\le C\left(|f_j(x)|+
                 \left|\int_0^x(|f_j|+|f_l|)\right|\right).
$$
  Gronwall on each side of zero allows the $|f_l|$ integral to be dropped after enlarging $C$. Use (14)–(15) for row $l$, the above factorization inequality, and then (14)–(15) for row $j$. This gives (16).
* If $\Re c,\Im c$ span a line, choose $j$ with $c_j\ne0$ and a nonzero real $l$ with $c_l=0$. For every integer $N>0$, (17) and flatness give
$$
       |f_l(x)|\le C_N |x|^N
             \left(|f_j(x)|+\left|\int_0^x(|f_j|+|f_l|)\right|\right).
$$
  Again Gronwall removes the $|f_l|$ integral, retaining the factor $|x|^N$ since it is nondecreasing away from zero. On the actual wall the factorization gives $|V^0_j|\le C |x|^{-n}|V_l^0|$ for some finite integer $n\ge0$. Use $N>n+1$ in the last bound and apply (14)–(15) for the two rows. This proves (16) in the second case as well.

**The weighted identity.** Take $f(\tau)=A_j(Z(\tau))$, holomorphic on the fluid half-disk. Its boundary values are $f_j$. For every integer $n\ge1$ the function $f(\tau)/\tau^n$ extends continuously to zero by flatness. Integrate its square over the boundary of a half-disk of fixed small radius $R$, using an interior approximation. On the diameter the weight $x^{-n}$ is real. Since $\Re(f^2)=2(\Re f)^2-|f|^2$,
$$
 \int_{-R}^R |x|^{-2n}|f_j(x)|^2 dx
     \le 2\int_{-R}^R |x|^{-2n}|\Re f_j(x)|^2 dx
                   +\pi R^{1-2n}\sup_{|\tau|=R}|f(\tau)|^2,       \tag{18}
$$
where the supremum is over the fluid semicircle. On each side of zero,
$$
 |x|^{-n}\left|\int_0^x |f_j(s)|\,ds\right|
                 \le\left|\int_0^x |s|^{-n}|f_j(s)|\,ds\right|.
$$
The integration operator has $L^2$ norm at most $R$ there by Cauchy–Schwarz. Thus by (16) the first term on the right in (18) is at most $C R^2$ times the left side, with $C$ independent of $n$. Fix $R$ so this is below one half. For any $0<r<R$ the unweighted integral of $|f_j|^2$ on $[-r,r]$ is now bounded by $C_R(r/R)^{2n}$. Let $n\to\infty$. The zero boundary interval implies $f\equiv0$ by reflection, hence $V_j(z,b)\equiv0$ in the first coordinate on the arriving determination. Continuing in that coordinate along a fixed path to an incident growth ray contradicts the layer bound, since $j$ is a nonzero real combination of the two phases. This excludes $D_*=\infty$.

## 6. Conclusion for prescribed incident waves

The finite and infinite cases exhaust the local possibilities. The compactness reduction of Section 1 proves (1). Reflection and interchange of the coordinates give the other bound. By the global bound on the continued curve set, no partners occur outside a fixed disk in either coordinate, giving the statement for prescribed positive clearance. For two prescribed waves use the inclusion of their joint curve germs in those for either single wave. This step also covers opposite directions.

For example, for a nested comparison $A\cup K$ and $A\cup W$ with $K$ strictly inside $W$, use $D=A\cup K$. Agreement would put the complexified analytic rim of $W$ in $\mathcal C$. Over any compact free region of the first coordinate it has only boundedly many distinct reflected partners, even if the latter approach a nonanalytic common component. A proposed continuation with unboundedly many such partners rules out the comparison at the very first illumination.

The [finite checks](check_compact_partner_counts.py) test the polynomial orders, the mixed correction and the weighted identity. The proof does not assume finite branching at a boundary point. It obtains separation of the occupied offsets from the scaled equations in the finite-order case. The real boundary condition supplies (16) in the flat case. Neither step controls a sequence where both coordinates approach their walls. A bounded extra wall with finitely many partners still has to be dealt with for the two-wave problem.

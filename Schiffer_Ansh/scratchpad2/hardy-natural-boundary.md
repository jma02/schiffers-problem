# Unbounded Smirnov conformal charts with a circular natural boundary

Let \(f(t)=ct+\phi(1/t)\), \(c>0\), be holomorphic for \(1<|t|<\infty\) and have no holomorphic continuation through **any** point of \(|t|=1\). Assume
\[
            \log^+|\phi|\le\mathcal P m,\qquad
           0\le m\in L^1(\mathbb S^1),
\]
where \(\mathcal P\) denotes Poisson extension. This is the Smirnov class \(N^+(\mathbb D)\) hypothesis. In particular every Hardy class \(H^a\), \(a>0\), is allowed. Suppose the exterior chart is regular and injective on and outside the true parameter circle \(|t|=e^L\), \(L>0\). We allow critical points, arbitrarily many sheets and unbounded values between these two circles.

**The filled Jordan solid \(D\) bounded by \(f(e^L\mathbb S^1)\) is identified against every admissible planar sound-soft rival by every prescribed single traveling plane wave at every \(k>0\).** In particular this permits any inner continuation of finite Dirichlet energy on a bounded annulus down to the natural boundary. Indeed Parseval gives \(\sum n|\phi_n|^2<\infty\) in that case and hence the Hardy hypothesis. There is no regularity assumption on an auxiliary physical wall at the inner radius.

The new estimates below address unbounded charts. The [bounded-chart proof](bounded-natural-boundary.md) and the [exterior-level construction for a regular auxiliary wall](every-outer-level-of-a-nowhere-analytic-solid.md) give the underlying geometric strategy.

## 1. The joint continuation and large radial values

Use \(A,B\) in the right half-plane, \(X(A)=f(e^A)\), \(Y(B)=f^\#(e^B)\), \(f^\#(t)=\overline{f(\bar t)}\). Write \(U\) for the vector of two real physical quadratures continued in independent characteristics, \(p=k^2/4\). The [mixed rectangle construction](every-outer-level-of-a-nowhere-analytic-solid.md) on compact subdomains uses only holomorphy of \(X,Y\) behind the true rim. In particular, with no edge values used,
\[
 U_{AB}=-pX'(A)Y'(B)U,\qquad
 U(A,2L-A)=0\quad(0<\Re A<2L).                                 \tag{1}
\]
The real lift is periodic under \((A,B)\mapsto(A+2\pi i,B-2\pi i)\). Neither \(U_1+iU_2\) nor its complex conjugate on the physical slice is a fixed phase times a real solution. The quadratures are independent over \(\mathbb C\) by the traveling asymptotic. As in the mixed rectangle proof, no nonzero shift \(B=2L-A+2\pi i j\) is a joint-zero graph. Indeed the change in the total is \(j\) times a nonzero constant times the entire Herglotz wave of the measured far column. Vanishing of that wave on the true rim would force the integral of the squared far modulus to vanish by pairing with the physical conormal.

Set
\[
        R(A)=1+\sup_{s\ge0}|\phi(e^{-A-s})|,\qquad R^*(B)=R(\bar B).
\]
We do not assume that \(\log R\) has an integrable harmonic majorant. Instead, for every large \(l\) there is a bounded positive harmonic \(P_l\) on the half-plane such that
\[
        P_l(A)\ge1\ \text{where }\log R(A)>l,\qquad
               P_l(A)=o(1/l)\ \text{at every fixed } A .            \tag{2}
\]
Indeed write \(z=e^{-A}\). If \(\log R(A)>l\), the Poisson integral of \(m_l=(m-l/3)_+\) exceeds \(l/3\) somewhere on \([0,z]\). Hence there is an arc centered at the angle of \(z\), of length at least \(1-|z|\), with average of \(m_l\) at least \(c_0 l\) for an absolute \(c_0>0\). To see this, sum the Poisson kernel on successive doubled arcs starting at the distance of the witnessing point from the circle. The integral is bounded by a constant times the largest average there since the geometric weights sum to a constant. Include the full circle as the last arc. The union \(G_l\) of all arcs of that large average has length at most \(C\|m_l\|_1/l=o(1/l)\), by the weak maximal inequality or the elementary disjoint-interval covering bound. At \(z\) the harmonic measure of the witnessing arc is bounded below by an absolute constant. Thus \(P_l(A)=C\mathcal P[1_{G_l}]\,(e^{-A})\) works. Use the reflected construction for \(R^*\).

In particular for every holomorphic disk map \(A\) into the half-plane, \(R(A)\) is bounded on nontangential approaches at almost every disk boundary point. Indeed the positive harmonic functions \(P_{2^j}(A)\) have summable values at the center. Almost everywhere their angular limits therefore tend to zero by the Poisson integral and summability. At each such point choose one index with angular limit below \(1/2\) and use (2).

## 2. One exponential in the size of the chart

For each compact \(B\)-set in the right half-plane and each bounded range of \(\Im A\), on \(0<\Re A\le b<L\) one has
\[
      \log^+\sup_B\big(|U(A,B)|+|U_B(A,B)|\big)
                                     \le C R(A).         \tag{3}
\]
The constant is allowed to depend on those compact ranges. Take the horizontal path from \(b+i\Im A\) to \(A\), denoting the moving point by \(\alpha\). Put \(d_\alpha=2L-\alpha\). On a fixed closed convex rectangle of \(B\)-values inside the right half-plane containing all \(d_\alpha\) in its interior and the desired compact set, write \(F(\alpha,B)=U_B(\alpha,B)\). By (1),
\[
 F_\alpha=-pX'(\alpha)J_\alpha F,\qquad
 (J_\alpha F)(B)=Y'(B)\int_{d_\alpha}^B F(y)\,dy .
\]
On the space of functions holomorphic inside and continuous up to the closed rectangle take the moving norm
\[
             \|F\|_\alpha=\sup_B e^{-M|B-d_\alpha|}|F(B)|,
         \qquad M=C_0 R(A)
\]
with \(C_0\) large enough that \(|X(\alpha)|\le M\) throughout the path, by the definition of \(R\). Straight segment integration gives \(\|J_\alpha\|_\alpha\le C/M\). Its derivative as an operator on the fixed underlying function space is \(F\mapsto Y'(B)F(d_\alpha)\), of moving norm at most \(C\). Thus the gauge \(G=e^{p X(\alpha)J_\alpha}F\) and its inverse change norms by at most a fixed factor. Its derivative involves **no** \(X'\) term. Differentiate the operator exponential, using commutation of \(J_\alpha\) with its own exponential for that term, and cancel \(F_\alpha\). For the remainder, differentiation of the power series bounds the moving norm by \(C M\|G\|_\alpha\), since \(\|pX J_\alpha\|_\alpha\le C\). The moving norm contributes at most another \(M\) to logarithmic growth per unit path length by the triangle inequality for \(|B-d_\alpha|\). Gronwall, bounded starting values and the loss at most \(e^{C M}\) when returning to the ordinary norm prove (3), using \(U=\int_{d_\alpha}^B F\). Interior Cauchy estimates give the same bound for each fixed number of \(B\)-derivatives.

Let \(W,\widetilde W\) denote the two continued scattered fields after subtraction of the opposite incident exponentials from \(U_1\pm iU_2\). Define
\[
       D_0=2+|A|+|B|+R(A)+R^*(B),\qquad
       H=\Re A,\quad J=\Re B .
\]
For a fixed finite exponent \(C_1\), in the range \(H\ge L\) one has
\[
                  \log^+(|W|+|\widetilde W|)
                     \le C D_0^{C_1} e^{(H+J)/2}.                 \tag{4}
\]
When both coordinates are exterior this follows from the physical layer. We give the estimate when \(0<J<L,\ H\ge L\). Reduce the imaginary parts of \(A,B\) modulo \(2\pi\) initially. Use the [large-coordinate primitive calculation in §1](bounded-natural-boundary.md) with the two axes exchanged. For precision the following are its bounds with the large gauge parameter. Move \(B\) horizontally from \(\Re B=L\) to its required value, holding \(A\) as the large coordinate. Write \(d=2L-B,\ M=C_0 R^*(B_{\rm end})\). For one of the complex totals write \(I=\exp(aX+bY)\), \(ab=-p\), and \(F=\partial_A(U_1\pm iU_2)\). Define
\[
    J_d h(A)=X'(A)\int_d^A h(s)\,ds,\qquad Q=e^{pY J_d}F .
\]
The moving norm argument above applies also with starting real part \(L\), giving \(|F(d)|\le\exp(CM)\) throughout. At the starting point of the motion,
\[
   F=a X'I+O\big((1+|X'|)\exp(C\sqrt{1+|X|})\big)
\]
by the physical layer at large \(A\), and bounded arguments on compact ranges. For \(n\ge1\),
\[
       J_d^n h=X'(A)\int_d^A\frac{(X(A)-X(s))^{n-1}}{(n-1)!}h(s)\,ds.
\]
Differentiating this formula in the moving lower endpoint brings down only \(F(d)\) when used in \(Q_B\), since the terms involving \(Y'\) cancel. Hence \(Q_B\) has modulus at most \(\exp(CM+C\sqrt{M e^H})\) after enlarging constants to absorb powers of \(M,e^H\). Indeed \(|X(A)|+|X'(A)|\le Ce^H\) here and the series has both factorials \(n!(n-1)!\). The operators \(\exp(hJ_d)\) for \(|h|\le CM\) preserve this error bound up to increasing \(C\), by the same primitive formula along bounded initial paths then horizontal paths to the right. On the leading term,
\[
 \exp(hJ_d)(X'e^{aX})=X'e^{aX+h/a}
                  +O\big(\exp(CM+C\sqrt{M e^H})\big).
\]
Indeed the omitted primitive terms are Taylor polynomials at \(X(d)\) of degrees \(n-1\), times \(a^{-n}\). Their exponential-series tails are bounded by
\(\sum_{n>j}|h/a|^n/n!\le e^{CM}(CM)^{j+1}/(j+1)!\), leaving a factorial-squared bound after including the Taylor coefficients. Thus the starting leading term in \(Q\) is \(aX'e^{aX}\) since \(b+p/a=0\). Integrate \(Q_B\), undo the gauge and integrate \(F\) from \(d\). The prescribed incident term is restored with error \(\exp(CM+C\sqrt{M e^H})\), including its lower-endpoint value at \(d\). Finally the two integer periods cost at most the factor \(C(1+|A|+|B|)\) times a regular Bessel potential bounded by \(\exp(C\sqrt{M e^H})\). This proves (4).

## 3. Contact with the natural boundary and the harmonic estimate

Consider a nonprimary joint-zero component carrying a real arc. Here we test either a real arc on \(H>L\), or an arc on \(0<H<L\) whose physical projection lies strictly inside \(D\). Take the disk normalization with coordinates \(A,B\). The [bounded-chart argument](bounded-natural-boundary.md) for finite endpoints requires angular limits of the state \(U(A,\cdot)\) on compact free \(B\)-patches, rather than uniform boundedness on the entire half-strip. We check that condition and recall the ODE.

At almost every disk boundary point both coordinates have finite angular limits. Suppose a positive-measure set has \(H_b=0,\ J_b>0\). On a nontangential approach to almost every such point the radial supremum \(R(A)\) remains bounded, by (2) and its dyadic consequence. Thus (3) bounds the states \(U(A,\cdot)\) on every compact free patch in this approach. The local Fatou theorem for angularly bounded holomorphic functions gives finite angular limits of all their scalar evaluations almost everywhere on this set. Use a countable dense evaluation set and normal families to obtain limits locally uniformly on the free patches, including all fixed derivative orders. The same argument bounds \(X(A)\). These uses of angular limits can also be made by taking smaller cones with bounded values on closed positive-measure subsets and applying the bounded holomorphic Fatou theorem on the regions swept by those cones.

Put \(b=2L-A,\ Z=B,\ V(\beta)=U(A,\beta)\). Treat \(Z\) as a local function of \(A\) away from its isolated projection branch points. Define \(q=V_\beta(b),\ r=V_\beta(Z)\), \(H_0=\int_b^Z Y' V\). Then
\[
    V'=q-pX'\int_b^\beta Y' V,\qquad
    r Z'=-q+p X'H_0 ,
\]
where primes on unknowns refer to \(A\). If \(r,H_0\) are generically independent, solve for \(Z',X'\). Otherwise the conormal ratios agree, say \(e=q_1/q_2=r_1/r_2\). This ratio is nonconstant on each patch by analytic continuation of the primary conormal to the physical rim. Its derivative is \(-(V_{1,\beta\beta}(b)-eV_{2,\beta\beta}(b))/q_2\) since the mixed derivative vanishes at a zero. The same formula at \(Z\) with factor \(Z'\) replacing \(-1\) gives \(Z'\). If \(H_0\not\equiv0\), use a nonzero component for \(X'\). If \(H_0\equiv0\), differentiate it to obtain
\[
     0=(Y(Z)-Y(b))q
           -p X'\int_b^Z (Y(Z)-Y(\beta))Y'(\beta)V(\beta)\,d\beta .
\]
These formulas need only interior evaluation in a fixed compact second-coordinate patch. The components used as denominators are nonidentically zero by noncharacteristic Cauchy uniqueness at ordinary points of the graphs and the indicated case splits. The possible exception \(Y(Z)\equiv Y(b)\) is discussed below.

On countably many small range charts containing the terminal pairs, the analytic expressions in the ODE have the angular limits just proved. At almost every contact in the stated set the nonidentically zero denominators have nonzero limits by angular uniqueness. More explicitly localize by taking cones in the covering disk on which \(0<\Re A<2L\) and the second evaluations stay in fixed compact sets. On each connected component of this open preimage the identities and splits apply meromorphically. If a nontrivial denominator has angular limit zero on positive measure, restrict to a union of truncated cones over a closed positive-measure subset within that same component, yielding the contradiction by Luzin–Privalov uniqueness. Each expression with divisions can first have its denominators cleared.

At such a terminal pair, the Banach-valued holomorphic ODE (using \(V\) on a fixed compact rectangle in the second variable as in Section 2) has uniform positive existence radius in \(A\) when started at ordinary interior points sufficiently close along the approach, since their states converge and the denominators have nonzero limits. A local solution agrees with \(X\) by uniqueness. The intersection of its disk with \(\Re A>0\) is connected, so it continues \(X\) through the natural boundary. This contradiction excludes the designated positive-measure set.

If \(Y(B)\equiv Y(2L-A)\) on one of the patches, the identity continues throughout its component where \(H<2L\). In fact \(H<2L\) everywhere. A crossing of \(H=2L\) would provide an ordinary projection point on that level by the local harmonic structure and discreteness of critical points. Inverting \(A\) there extends \(Y\) through the natural boundary, impossible. Reflection on the real arc now gives \(J<2L\) on that arc and \(X(A)=X(2L-B)\) there. The same argument gives \(J<2L\) on the whole disk. At almost every boundary point at least one of \(H,J\) has zero limit by local properness of normalization, so \(H+J\le2L\) everywhere by boundedness. This excludes the selected exterior arc. For the selected interior arc \(0<H=J<L\), the equality projects it by \(X(2L-B)\) to the exterior of \(D\), again impossible.

The interchanged argument excludes \(H_b>0,\ J_b=0\), so both heights have zero almost-everywhere radial limits.

## 4. The singular harmonic step for Smirnov tails

On the covering disk, for every large \(l\) there is a positive harmonic function \(p_l\) with
\[
        p_l\ge1\quad\text{on }\{\log D_0\ge l\},\qquad
        p_l=o(1/l)\quad\text{at every fixed disk point}.           \tag{5}
\]
For the \(R,R^*\) terms apply (2) with \(l/2\) and compose with the disk coordinates. For \(\log|1+A|\) and \(\log|1+B|\), these are positive harmonic with \(L^2\) boundary densities and no singular part, since the holomorphic logarithms have bounded imaginary parts and the nonconstant real and imaginary parts have equal circular mean squares. For such a function \(Q=\mathcal P q\) use \((4/l)\mathcal P[(q-l/4)_+]\), which dominates one on \(Q\ge l/2\) and costs \(o(1/l)\). Adding the four bounds gives (5).

Fix \(0<\delta<1/10\). For large \(T\), choose \(l=c_1\delta T\) with \(c_1>0\) sufficiently small depending on (4). On
\[
              O=\{H-J>\delta T,\quad\log D_0<l\}
\]
we have \(H>L\). The two opposite incident exponentials at a joint zero, estimate (4), and \(|X-ce^A|+|Y-ce^B|\le D_0\) give, for the incident unit complex direction \(\omega\),
\[
 |\Im(c\bar\omega e^A+c\omega e^B)|\le C D_0^{C_1} e^{(H+J)/2}.
\]
Take \(C_1\ge1\) without loss. After division by \(c e^H\) the right side is exponentially small in \(\delta T\). Thus on each connected component of \(O\), \(|\Im A-b|\le\pi\) for some real constant \(b\).

On that component use the bounded subharmonic function
\[
  \left[H-J-\delta T
        -\frac{\delta}{T}\{\Re((A-ib)^2)+\pi^2\}
        -\frac{T}{\delta}p_l\right]_+ ,
\]
extended by zero elsewhere. This pasting is valid. The positive part without the last term is at most \(T/(4\delta)\), since the penalty is at least \(\delta H^2/T\), and (5) applies on the interior boundary where \(\log D_0=l\). The other interior boundary has \(H-J=\delta T\). The continuity of \(R\) used here follows by taking the maximum on a compact radial segment. The radial upper limits are zero almost everywhere since the function is bounded by \(H\). Thus the function vanishes by the submean inequality and dominated convergence. At any point with \(H=T,\ J\le(1-4\delta)T\), this gives \(p_l\ge\delta^2\) for large \(T\), or the same bound follows directly from (5) outside \(O\).

Now on \(H<T\) use
\[
               [\,H-J/(1-4\delta)-T p_l/\delta^2\,]_+
\]
and extend by zero outside. The preceding level estimate permits pasting. This is bounded and also vanishes by its almost-everywhere zero upper limits. At every fixed point \(T p_l\to0\) by (5). Hence \(H\le J/(1-4\delta)\), and sending \(\delta\) to zero and interchanging the coordinates gives \(H=J\). Thus \(A-B\) is a constant imaginary number. On the real lift the arc has constant parameter angle, impossible by continuation along that radius to infinity.

## 5. Buried rivals when the chart is unbounded

The absence of exterior arcs gives \(K\subset D\) for any matching rival by last exit in the connected exterior, and same-side contact leaves either \(K=D\) or strict burial. In the latter case \(X\) takes the whole right half-plane into the exterior of \(K\). Indeed if the open image met the solid, it would meet its interior. Join an exterior parameter to such an interior image in the parameter half-plane and take the first hit, choosing a path avoiding the discrete critical parameters. At the regular hit the image wall is inside \(D\), hence \(0<H<L\). The continued real lift agrees with the field for \(K\) on the exterior approach by continuation from infinity on the preimage component. It therefore vanishes along an open wall arc in the regular local inverse, contradicting the interior-arc exclusion.

At almost every point of the parameter edge \(X\) has a finite angular limit by the Smirnov hypothesis. If that limit were in the free exterior of \(K\), choose a sufficiently narrow approach cone and a local lift of the field of \(K\) on a product of free neighborhoods about the limiting pair \(X(A),Y(2L-A)\). Such a lift exists by continuation from the true rim, since the entire parameter image avoids \(K\) and the log half-planes are simply connected. The local holomorphic function of \(A,x\) given by \(\mathcal U_{K,1}(x,Y(2L-A))\) vanishes at \(x=X(A)\) in the cone. At the limiting \(A\) it is not identically zero as a function of \(x\) by incident dominance at large free \(x\) with the opposite coordinate fixed. Weierstrass preparation gives a finite polynomial containing these roots. Its reduced branches extend at ordinary points in a punctured neighborhood of the endpoint. Equivalently, select a Puiseux branch in the cone, then continue inside a small punctured half-disk by identity, obtaining extension through a neighboring boundary point. This contradicts the natural boundary.

Thus the almost-everywhere limits lie in the compact set \(\partial K\). The Smirnov function \(\phi\) consequently has essentially bounded boundary values and is bounded. Indeed \(\log^+|\phi|\le\mathcal P m\) gives uniform integrability of its radial logarithms, and subharmonicity on concentric disks then bounds it by the Poisson integral of its radial boundary values. This contradicts unboundedness. For a bounded tail the conclusion follows by the [bounded-chart proof](bounded-natural-boundary.md). Together these give the assertion.

A tail with a nonzero singular contribution to its positive logarithmic majorant may cost order \(1/l\) in (5). The proof needs the strict little-oh bound and does not cover arbitrary holomorphic tails.

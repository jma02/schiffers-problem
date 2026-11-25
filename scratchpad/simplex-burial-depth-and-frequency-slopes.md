# Inward separation and frequency slopes at a simplex collision

Let \(K\subset\mathbb R^n\), \(n\ge2\), have a closed real-analytic boundary of positive principal curvatures and be convex. Use the \(n+1\) traveling directions \(d_j\) of a regular simplex, and fix a length \(\ell>0\). Suppose \(D\ne K\) is a bounded sound-soft \(C^2\) solid with connected exterior matching all the complex columns at \(k\). Write \(U_{D,j}\) for its physical total and \(H_k=\log(2+k\ell)\). Along every such sequence with \(k\to\infty\),
\[
 \frac{k\,\operatorname{dist}(D,\partial K)}{H_k}\longrightarrow\infty,
 \qquad
 \inf_{\sum_j |c_j|^2=1}\frac{k}{H_k}
   \int_{K^\circ\setminus D}
       \left|\Re\sum_j c_j U_{D,j}\right|^2\,dx\longrightarrow\infty.
 \tag{1}
\]
The mass bound controls all \(2(n+1)\) real coefficients, including ones chosen separately for each frequency and rival. In dimension two the first estimate follows by covering the wall with the earlier illuminated arcs. The argument below uses reflected area transport in every dimension. The second estimate uses patches where one simplex direction illuminates the wall and all the others are in shadow. [Planar inward separation](many-wavelength-inward-gap.md) · [Containment and the exterior reflected field](simplex-illuminations-for-a-positively-curved-wall.md)

## Inward ray estimate

Write \(x=y+sv(y)\), \(v=d+2\beta\nu(y)\), \(\beta=-d\cdot\nu(y)\), on a strictly illuminated patch for \(d\). Positive \(s\) points into the exterior. For the scattered field \(w\) define \(V_y(s)=e^{-ik(d\cdot y+s)}w(y+sv)\). On a smaller compact patch the one-sided hyperbolic expansion gives uniform bounds for every fixed \(C^N\) norm in \(s\) down to \(s=0\). The leading term is \(-\det(I+sT_y)^{-1/2}\) with \(T_y>0\), and the error is \(O(k^{-1})\) in \(C^1\). These bounds come from the smooth reflected phase and transport expansion in the closed outgoing collar, differentiating the rapidly decaying residual a fixed number of times. Thus
\[
 V_y(0)=-1,\qquad
 \Re V'_y(0)=\tfrac12\operatorname{tr}T_y+O(k^{-1})\ge c>0 .
\]

For \(R\ge1\), \(R/k\) sufficiently small, \(V_y(z/k)\) extends to \(|z|\le R\) with bound \(C e^{C R}\). To see this, use the total with homogeneous Dirichlet trace. In coordinates \(X=k(x-y)\) its harmonic lift to one more real variable \(Y\) is \(e^Y U_K(y+X/k)\). The exterior total is bounded on a fixed outer neighborhood of the smaller patch by the reflected expansion. On a ball of radius \(L=\Lambda R\) the lifted bound is therefore \(C e^L\). After division of coordinates by \(L\), the analytic boundary flattenings on the unit ball have common analytic and ellipticity bounds. The zero-Dirichlet Caccioppoli estimate supplies the local first Sobolev norm there. The analytic boundary derivative estimates, followed by fixed-order Sobolev embedding, bound the center jets in the original \(X\) coordinates by \(C e^L(C_0/L)^m m!\). Taking \(\Lambda\) large, then restricting the Taylor series to \(zv\), subtracting the entire incident field and demodulating proves the claim. These estimates also hold along any unit direction for a total that is \(O(k^{-N})\) on the exterior half-ball, with the additional factor \(O(k^{-N})\) before demodulation or subtraction. [Costabel, Dauge and Nicaise, Remark 2.6.8 and Theorem 2.7.1(i)](https://costabel.perso.math.cnrs.fr/publis/CoDaNi_Analytic_Part_I.pdf#page=104)

For any fixed \(A>0\) take \(S=A H_k\). In the disk \(|z|<6\) subtract from \(V_y(Sz/k)\) its Taylor polynomial of degree \(N-1\) at zero. The residual is bounded by \(C_{N,A}e^{C S}\) on the disk and by \(C_N(3S/k)^N\) on the positive real slit \([2,3]\). This last bound uses the physical one-sided derivative estimates. The harmonic measure of the slit has positive minimum on a fixed closed complex neighborhood of \([-1,0]\) within the slit disk. The two-constants theorem and a choice of \(N\) depending on \(A\) give an \(O(k^{-3})\) residual there. Cauchy's estimate gives the same bound for its \(z\)-derivative on a smaller neighborhood. The bounded physical Taylor coefficients therefore give
\[
 V_y(s)=-1+o(1),\qquad V_y'(s)=V_y'(0)+o(1)
                \quad (-S/k\le s\le0).
\]
In particular \(\partial_s|V_y|^2\le-c'\) there. Integration from its exact wall value gives \(|w(y+sv)|\ge1+c''|s|\) for negative \(s\) in that interval. Each quantity is a continuation from the native exterior.

Choose compact strictly illuminated patches from the simplex covering \(\partial K\). This is possible with a common positive incidence margin by its inradius. Shrinking larger patches to this compact cover gives uniform ray transversality and a two-sided collar of physical distance \(bS/k\) covered by these ray segments, for a fixed \(b>0\). The exterior simplex theorem already gives \(D\Subset K^\circ\). A first hit of \(D\) on an inward ray would give a zero of the continued total by agreement along the preceding free segment and the Dirichlet condition, whereas \(|w|>1\) there. This proves the first assertion of (1) by choosing \(A\) arbitrarily large.

## Each real incident quadrature has mass in the cleared collar

For each \(j\) choose a compact wall patch \(P_j\) of positive area with normals close to \(-d_j\). At that normal every \(d_i\), \(i\ne j\), has normal component \(1/n>0\). Move the center slightly off \(-d_j\), and shrink the patches so that they are disjoint and
\[
 b_j(y)=d_j\cdot v_j(y)=1-2\beta_j(y)^2
\]
stays in a compact subinterval of \((-1,0)\). Each other total is \(O(k^{-\infty})\) on a small closed *exterior* collar of \(P_j\). At these strictly shadowed points the outgoing hyperbolic branch with the negative incident trace is the negative plane wave to every order, and convexity excludes another incoming branch on a sufficiently small patch collar. This is the local deep-shadow part of the exterior Poisson expansion. The harmonic lift estimate above, with the exterior \(O(k^{-N})\) for arbitrarily large \(N\), preserves \(O(k^{-\infty})\) on the inward segments of length \(S/k\) for each fixed \(A\). [Hyperbolic and deep-shadow branches](simplex-illuminations-for-a-positively-curved-wall.md)

On the same segments the bright total from the preceding section is
\[
 U_{D,j}(y+sv_j)
   =e^{ikd_j\cdot y}\big(e^{ik b_j(y)s}-e^{iks}\big)+o(1)
            \qquad(-S/k\le s\le0).
\]
The gap estimate with a larger fixed multiple ensures these segments lie in the rival fluid. Thus the continuations used here are physical there. For any complex \(a\) the average of
\(\left[\Re\{a(e^{ik b s}-e^{iks})\}\right]^2\) over this interval equals \(|a|^2(1+O(S^{-1}))\), uniformly for the displayed range of \(b\). Indeed the four real frequencies \(b,-b,1,-1\) are uniformly separated. Only the pairs with cancelling frequencies survive averaging up to \(O(S^{-1})\). The ray Jacobian is \(\beta_j(y)+O(S/k)\) against \(d\sigma(y)\,ds\). Summing the integrals on the disjoint segments gives
\[
 \int_{K^\circ\setminus D}
       \left|\Re\sum_j c_j U_{D,j}\right|^2 dx
 \ \ge\ \frac{S}{k}
       \left(\sum_j |c_j|^2\int_{P_j}\beta_j\,d\sigma-o(1)\right)
 \qquad \left(\sum_j|c_j|^2=1\right).
\]
Here the error is uniform in the coefficients and rival for fixed \(A\). The minimum of the finitely many patch integrals is positive and independent of \(A\). Sending \(A\) through arbitrarily large constants proves (1).

## A frequency-slope exclusion

Fix the shapes, directions and coefficients while differentiating at a matching frequency. Set \(u_E=\Re\sum_jc_j U_{E,j}\) and \(\dot u_E=\partial_k u_E\) for \(E=D,K\). On any enclosing sphere \(S_R\) define
\[
 L_R(E,c)=\int_{S_R}
   (\dot u_E\,\partial_r u_E-u_E\,\partial_r\dot u_E)\,d\sigma .
\]
Green's formula for \((\Delta+k^2)\dot u_E=-2k u_E\) and equality of the undifferentiated fields outside \(K\) give
\[
 L_R(D,c)-L_R(K,c)=2k\int_{K^\circ\setminus D}|u_D|^2\,dx.
\]
The surface difference uses just the common totals and the real parts of the differences of the differentiated complex fields. Those complex differences are outgoing at the collision and are determined by the differences of the far-field slopes. Consequently the least eigenvalue of this real quadratic form in \((\Re c_j,\Im c_j)_j\), divided by \(H_k\), tends to infinity along every sequence of strictly smaller rivals. Even one normalized combination with flux difference \(O(H_k)\) excludes such a sequence. This compares additional frequency information. The values of the simplex columns at one frequency alone give the clearance and mass restrictions in (1), and leave competitors deeper in the body open. [Nested flux identity](nested-delays.md)

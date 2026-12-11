# Characteristic traces at two comparable poles

Let a continued holomorphic solution of \(U_{ZY}=-\lambda U\), \(\lambda>0\), vanish on a track
\[
        Z=cY+\delta(1/Y),\qquad c\ne0,
\]
where \(\delta\) is holomorphic at zero. The arguments below use a determination for \(Y\) going to positive real infinity and \(Z\) going in direction \(c\). Assume the solution is holomorphic on the corresponding product of lifted exterior domains, with continuation through any bounded number of turns. A sufficient growth hypothesis is that each fixed characteristic trace grows at most exponentially in its large physical variable, uniformly on each fixed sector of unwrapped angles.

Choose a sufficiently large positive \(Y_0\), put \(Z_0=cY_0+\delta(0)\), and translate to
\[
    G(z,y)=U(Z_0+z,Y_0+y),\quad u(z)=G(z,0),\quad h(y)=G(0,y).
\]
Suppose either \(u\) has sublinear exponential growth \(O(\exp(C |z|^\gamma))\) with \(\gamma<1\), or
\[
                   u(z)=a e^{\eta z}+O(\exp(C |z|^\gamma)),\qquad a\eta\ne0 ,        \tag{1}
\]
uniformly on each bounded sector of unwrapped angles. The determination in the direction \(c\) is the starting one. For the vertical Laplace transform
\[
                         H(\zeta)=\int_0^\infty e^{-\zeta y}h(y)\,dy
\]
the following hold.

* In the first case \(H\) continues holomorphically along every path avoiding 0.
* In the second case it continues along every path avoiding 0 and \(c\eta\). Near \(\zeta_*=c\eta\), along any such access ending on a short straight radial segment into that point,
\[
                 H(\zeta)=\frac{-a}{\zeta-\zeta_*}
                   +O(1+|\log|\zeta-\zeta_*||).                         \tag{2}
\]
In particular the pole coefficient cannot be canceled by the variable part of \(\delta\). The assertion allows multivalued lower terms.

## 1. A straight diagonal

Set \(\alpha=-\lambda c\),
\[
            s=\zeta+\alpha/\zeta,\qquad
            D=\zeta-\alpha/\zeta,\qquad \frac{ds}{D}=\frac{d\zeta}{\zeta}.
\]
Begin at real positive \(\zeta\) sufficiently large. For a bounded complex shift \(b\) near zero define
\[
               A(s,b)=\int_0^\infty e^{-s y} G(cy+b,y)\,dy .
\]
These integrals converge for sufficiently large \(\Re s\), locally uniformly for \(b\) in a fixed disk. In fact the two traces and the rectangular Goursat series with both lengths \(O(1+y)\) give an exponential bound along these shifted diagonals. One has
\[
 D A(s,b)=\zeta H_b(\zeta)
     +\int_0^\infty e^{-\zeta t}\, c\,u'(b+ct)\,dt,\qquad
 H_b(\zeta)=\int_0^\infty e^{-\zeta y}G(b,y)\,dy .                        \tag{3}
\]

To verify (3), use the regular kernel \(\sum_{l\ge0}(\alpha y(y-t))^l/(l!)^2\), which occurs for both traces in the Goursat formula on the diagonal, after rescaling the first trace by \(c\). Its Laplace integral in \(y\ge t\) is \(e^{-\zeta t}/D\). Here is a derivation. Denote that integral by \(J(t)\), with the kernel written \(K(y,t)\). It has \(J(0)=1/\sqrt{s^2-4\alpha}=1/D\) by termwise integration and the binomial series. The kernel satisfies
\[
                      K_{tt}+K_{yt}=-\alpha K
\]
by its mixed equation in \(y,y-t\). Differentiation under the integral and integration by parts give \(J''+sJ'+\alpha J=0\). Indeed \(K(t,t)=1\), so the endpoint terms cancel. For large \(\Re s\), \(|J(t)|\le C e^{-(\Re s-2\sqrt{|\alpha|})t}\) by the series. This excludes the root \(-\alpha/\zeta\) and gives the asserted value. Fubini in the Goursat formula and integration of the vertical derivative now give (3). All these operations are valid near the chosen large initial point by exponential domination.

The transformed mixed equation gives \(\zeta\partial_b H_b+\lambda H_b=u'(b)\). Hence
\[
          D A(s,b)= e^{-\lambda b/\zeta}\zeta H(\zeta)+Q(\zeta,b),       \tag{4}
\]
\[
 Q(\zeta,b)=\int_0^b e^{-\lambda(b-t)/\zeta}u'(t)\,dt+
                    \int_0^\infty e^{-\zeta t}c\,u'(b+ct)\,dt .
\]
The first integral is holomorphic for \(\zeta\ne0\). In the second the sublinear part continues along every path avoiding zero by rotating the final ray in \(t\) with compact connecting arcs. Cauchy estimates on slightly larger sectors give the needed derivative bounds. The exponential in (1) contributes exactly
\[
                         \frac{a e^{\eta b} c\eta}{\zeta-c\eta}.
\]
These assertions are locally uniform in \(b\) on a small disk. For the rotating rays, choose the compact access along the positive axis to a sufficiently large modulus and then use the logarithmic exterior. Only the terminal sector and the compact connecting arcs vary.

## 2. The moving track

Put \(b(\tau)=\delta(\tau)-\delta(0)\). On a fixed disk \(|\tau|<\rho\) expand
\[
 \begin{split}
 G(cy+b(\tau),y)&=\sum_{j\ge0} g_j(y)\tau^j,\\
 e^{-\lambda b(\tau)/\zeta}&=\sum_{j\ge0}d_j(\zeta)\tau^j,\qquad
 Q(\zeta,b(\tau))=\sum_{j\ge0}Q_j(\zeta)\tau^j .
 \end{split}
\]
The first expansion is available uniformly for \(y\ge0\) with \(|g_j(y)|\le C\rho^{-j}e^{Cy}\), after slightly shrinking \(\rho\), taking \(Y_0\) large enough that \(\rho Y_0>1\). This choice is possible because \(Z_0+cy\) stays uniformly far in the chosen exterior sector, where a fixed small shift in \(z\) is allowed. On any compact continuation the other coefficients are bounded by \(C B^j\) with corresponding estimates after removing the indicated simple pole from \(Q\). Coefficient comparison under the integral gives
\[
        \int_0^\infty e^{-sy}g_j(y)\,dy
             =\frac{d_j(\zeta)\zeta H(\zeta)+Q_j(\zeta)}{D}.
\]

Write \(T_j(s)=\int_0^\infty e^{-sy}g_j(y)(Y_0+y)^{-j}dy\). The track identity says \(\sum T_j=0\). For \(j\ge1\) the operator \((Y_0-\partial_s)^j\) on \(T_j\) gives the last displayed transform. Fix an initial point \(s_0=s(\zeta_0)\) with \(\zeta_0\) real positive sufficiently large. Taylor's formula with integrated remainder for \(e^{-Y_0s}T_j\) yields
\[
 \begin{split}
 T_j(s(\zeta))={}&P_j(s(\zeta))\\
 &+(-1)^j\int_{\zeta_0}^{\zeta}e^{Y_0(s(\zeta)-s(v))}
     \frac{(s(\zeta)-s(v))^{j-1}}{(j-1)!}
       \left[d_j(v)vH(v)+Q_j(v)\right]\frac{dv}{v}.                   \tag{5}
 \end{split}
\]
Here \(P_j(s)\) is \(e^{Y_0(s-s_0)}\) times the polynomial
\[
       \sum_{l=0}^{j-1}\frac{(-(s-s_0))^l}{l!}
         \int_0^\infty e^{-s_0y}(Y_0+y)^{l-j}g_j(y)\,dy .
\]
On any compact \(s\)-set these terms are \(O((\rho Y_0)^{-j})\) by summing the exponential majorant in \(l\).

Substitute (5) into
\[
           \zeta H(\zeta)=-Q_0(\zeta)-D(\zeta)\sum_{j\ge1} T_j(s(\zeta)).
                                                                          \tag{6}
\]
The kernels in (5) are normally summable on each compact path by the factorials. The change of variables \(ds/D=d\zeta/\zeta\) has removed both possible square-root degeneracies. Equations (5)–(6) are a second-kind Volterra equation for \(\zeta H(\zeta)\). Ordered iteration gives a unique continuation along every compact path avoiding zero and the possible pole \(c\eta\), by the ordinary factorial majorant on such a path. This continues the existing germ, even when \(\zeta\) crosses a point with \(D=0\).

On a final radial segment into \(\zeta_*=c\eta\), the term \(-Q_0\) has principal part \(-a\zeta_*/(\zeta-\zeta_*)\). The integrated \(Q_j\) terms grow at most logarithmically by the uniform simple-pole bounds and the factorial sum. The kernel multiplying \(vH(v)\) is bounded there. Subtract the principal part from \(\zeta H\) in (6). Its integral also costs only a logarithm, so the new unknown is \(O(1+|\log|\zeta-\zeta_*||)\) by integration of the bounded Volterra kernel. This proves (2).

**Physical sign check.** For one incident plane \(P(Z,Y)=e^{\eta Z+\sigma Y}\), its two characteristic traces at the common shifted origin have the same coefficient \(a=P(Z_0,Y_0)\). If \(c\eta=\sigma\), the residue \(+a\) of its vertical Laplace transform is incompatible with (2) for a horizontal trace of the form (1) with this \(a\). This works for every intercept \(\delta(0)\).

# Testing one factorial plus an arbitrarily small extra rate

Work in odd \(n\ge3\), scale \(k=1\), set \(q=(n-1)/2,\ \nu=(n-2)/2,\ t=1/r,\ b=\omega\cdot d\). Suppose a centered physical far field has spherical harmonic coefficients bounded by \(C^{\ell+1}/(\ell!)^{1+\delta}\), \(0<\delta<1\). The [two-factorial proof](angular-decay-characterizes-ball.md) identified a ball for \(\delta=1\). Here a countermodel locates a genuine obstruction to extending that proof, followed by a positive conclusion for actual nonspherical walls that uses the radial Helmholtz equation.

## 1. The stronger two-scale growth estimate and an exact countermodel

In a meridian the scattered field has the form \(e^{ir}t^q A(t,b,u)\), \(b^2+u^2=1\). Put \(B=1+|b|\). The same partial-wave estimate now gives

\[
 \log^+|A(t,b,u)|\le C\big(1+B^{1/(1+\delta)}+(|t|B)^{1/\delta}
                          +\log(1+|t|)\big).
\tag{1}
\]

Indeed the degree-\(j\) reverse Bessel polynomial has coefficient of \(t^h\) of modulus \((j+h)!/[2^h h!(j-h)!]\). It is at most \(C^j j^h\) for \(0\le h\le j\): use \((j+h)!/j!\le (2j)^h\) and \(\binom jh\le2^j\). Hence the whole polynomial is bounded by \(C^{j+1}(1+j!|t|^j)\) using \(j^j\le e^j j!\). In dimension \(n\) take \(j=\ell+q-1\), absorbing the fixed extra polynomial in \(1+|t|\). The angular factors cost \(C^{\ell+1}B^\ell\). Summing the two resulting series in \(\ell\) proves (1), by Stirling or by splitting at the maximal term. This estimate preserves the improved angular order at \(t=0\).

Even (1), together with the conjugate exponential identity *and a physically realizable far field at \(t=0\)*, permits nonconstant-radius complex curves. Here is an exact example. Choose \(B_0>1\) and an integer \(M\ge\max(3,(1+\delta)/(1-\delta))\). Consider the nonround real analytic star-shaped wall

\[
 r^M=b+B_0
\]

and \(x=t(b+B_0)\), which equals \(r^{M-1}\) on its complex curve. For the outgoing zero-wall identity we need the value

\[
 g(r)=-r^q\exp\big(i(r^{M+1}-(B_0+1)r)\big).
\]

Group its Taylor coefficients by residue class modulo \(M-1\) to write \(g(r)=\sum_{j=0}^{M-2}r^jG_j(r^{M-1})\). Each \(G_j\) is entire with \(\log^+|G_j(x)|\le C(1+|x|^{(M+1)/(M-1)})\). This follows directly by the root-of-unity filter applied to \(g\) on a circle of radius \(|x|^{1/(M-1)}\), and boundedness on \(|x|\le1\). Take

\[
 A_0(t,b)=G_0(x)+\sum_{j=1}^{M-2}t^{M-j}(b+B_0)G_j(x).
\]

It restricts to \(g(r)\) on the curve. Its value at \(t=0\) is zero, since \(q>0\). For any actual centered ball let \(F_{\rm ball}(b)\) be its far field in the normalization of \(A\). Set

\[
 A(t,b)=A_0(t,b)+(1-t^M(b+B_0))F_{\rm ball}(b).
\]

Then \(A(0,b)=F_{\rm ball}(b)\) exactly and \(A\) and its reflection satisfy the two required wall identities throughout the complex curve. Bound (1) holds since \((M+1)/(M-1)\le1/\delta\), all multiplying factors are polynomial, and the actual ball far field has angular order at most \(1/2\). The constructed expression does not obey the radial Helmholtz recurrence and does not produce a physical counterexample. It rules out proving the one-factorial extension from pointwise complex growth and the two exponential identities alone.

## 2. An actual physical obstruction for axial algebraic meridians

**Proposition.** Suppose the true wall and centered illumination are axially symmetric about the incident axis. Suppose it has a meridian arc on an irreducible algebraic curve in \(r,b\), which on its normalization has a point with \(r=0\) and finite \(b=b_0\notin[-1,1]\). Then its measured pattern cannot satisfy the weaker estimate above for **any** \(\delta>0\). In fact it cannot satisfy the weaker condition \(\limsup_{\ell\to\infty}(\ell! |F_\ell|)^{1/\ell}=0\), where \(F_\ell\) is the single zonal modal coefficient in degree \(\ell\), with polynomial-dimensional normalization immaterial.

This applies to every nonconstant real polynomial radial wall \(r=P(b)>0\) on \([-1,1]\), at every physical scale and frequency, since each polynomial root lies outside that closed interval. It also applies to all the nonround walls \(r^M=b+B_0\) in Experiment 1. The conclusion is a limitation on the decay of their **actual measured data**.

To prove it, the limiting coefficient condition gives normal convergence of the outgoing partial-wave series on compact subsets of the punctured complex \(r\)-plane times the entire \(b\)-plane. Only the half-integral finite radial polynomials and the zonal Gegenbauer polynomials appear. The zero-wall identity continues from its real arc over the connected normalization with zeros or poles of the coordinates removed. Take a local parameter \(v\) at the specified point, chosen so that \(r=v^s\), \(s\in\mathbb N\), and \(b=b(v)\) is holomorphic there. On a disk about \(b_0\) choose holomorphically the root \(\eta(b)\) of \(\eta+\eta^{-1}=2b\) with \(|\eta|>1\). Put \(\eta_0=\eta(b_0)\) and change variable to \(z=v(\eta_0/\eta(b(v)))^{1/s}\), taking the root equal to one at zero. This is biholomorphic locally and absorbs the entire leading angular exponential.

For details on the uniform angular factor, put \(w_\ell=(\nu)_\ell/\ell!\). The generating function of \(C_\ell^\nu\) yields

\[
 \frac{C_\ell^\nu(b)}{\eta(b)^\ell w_\ell}
   =\sum_{j=0}^{\ell}\frac{w_{\ell-j}}{w_\ell}w_j\,\eta(b)^{-2j}
   \longrightarrow (1-\eta(b)^{-2})^{-\nu}.
\tag{2}
\]

Convergence is uniform on compact subdisks where \(|\eta|>1\): \(w_\ell\asymp(1+\ell)^{\nu-1}\), so the weight ratio is bounded by a fixed constant times \((1+j)^{|\nu-1|}\), and converges to one for fixed \(j\). The limit in (2) is nonzero. For high \(\ell\) the quotient divided by its value at \(b_0\) is therefore uniformly bounded on a fixed disk and equals one at \(b_0\).

For the degree \(j=\ell+q-1\) radial polynomial \(p_j(t)\), normalize \(r^j p_j(1/r)\) by its constant term. Its coefficient at \(r^h\) is at most \(2^h/h!\) in modulus: the ratio of the absolute radial coefficients of degrees \(j-h\) and \(j\) is \(2^h(j)_h/[(2j)_h h!]\) with falling factorials. These normalized polynomials are uniformly bounded on a fixed \(r\)-disk. Divide the continued zero-wall relation by the outgoing prefactor, and multiply by \(r^{q-1}\) to remove the fixed shift \(j-\ell=q-1\). Apart from finitely many low modes the resulting expansion is

\[
 \sum_{\ell} d_\ell z^{-s\ell}Q_\ell(z),
\]

where \(Q_\ell(0)=1,\ \sup_{|z|\le R}|Q_\ell(z)|\le C_R\) on a fixed disk, independently of high \(\ell\). Indeed \(r^{-\ell}(\eta(b)/\eta_0)^\ell=z^{-s\ell}\); all the other factors are precisely the normalized angular and radial factors above. The coefficients \(d_\ell\) are the original \(F_\ell\) times the leading radial coefficient, the zonal factor at \(b_0\), and phase and dimension factors. Their exponential type at this stage is zero: \(\limsup |d_\ell|^{1/\ell}=0\), since the radial coefficient is at most \(C^{\ell+1}\ell!\) and the angular factors grow at most exponentially. For all sufficiently large \(\ell\), \(d_\ell=0\) if and only if \(F_\ell=0\).

The incident side after this multiplication is \(-r^{2q-1}e^{ir(b-1)}\), holomorphic at \(v=0\). Each low mode has a finite-order pole. The coefficients of \(z^{-sm}\) consequently vanish for all large \(m\). Extracting them from the normally convergent Laurent sum on a sufficiently small circle gives

\[
 d_m=-\sum_{j\ge1}d_{m+j}[z^{sj}]Q_{m+j}(z),\qquad
 |[z^{sj}]Q_{m+j}|\le C_RR^{-sj}.
\]

Choose \(\lambda\) so large that \(\sum_{j\ge1}C_R R^{-sj}e^{-\lambda j}<1\). The supremum of \(e^{\lambda m}|d_m|\) over large \(m\) is finite. The displayed recurrence bounds this supremum by itself times that strict factor, hence forces the entire high tail to vanish.

Finite outgoing angular support is impossible for a physical nonempty soft obstacle by the [two-factorial characterization](angular-decay-characterizes-ball.md). The hypotheses already exclude a centered ball since its nonconstant meridian arc has \(r\) constant, hence no accessible zero of \(r\). This completes the contradiction.

The same conclusion holds if \(b\) has a pole of **any** order \(h>0\) at the zero of \(r\) of order \(s\). Pick \(\eta(b)\sim2b\) and choose a parameter \(z\) with \(z^{s+h}=r/\eta(b)\), possible because the quotient vanishes to order \(s+h\). Formula (2) is uniformly bounded near \(\eta=\infty\) with normalized value one there for each \(\ell\). Consequently \(r^{-\ell}\eta(b)^\ell=z^{-(s+h)\ell}\), and the same bounded Taylor factors occur, with \(s+h\) replacing \(s\) in the coefficient extraction. If \(h\le s\) the incident factor is holomorphic because \(rb\) is bounded, and the same homogeneous contraction gives a finite tail.

For \(h>s\) the incident side has magnitude bounded by \(C\exp(C/|z|^{h-s})\) on a punctured disk. Let \(\alpha_m\) be its Laurent coefficient of \(z^{-(s+h)m}\). Cauchy's inequality on the circle of radius \(c\,m^{-1/(h-s)}\) gives

\[
 |\alpha_m|\le C_1^{m+1}/(m!)^\gamma,\qquad
 \gamma=(s+h)/(h-s)>1 .
\]

The high-tail equation becomes \((1+T)d=\alpha\), with \((Td)_m=\sum_{j\ge1}d_{m+j}[z^{(s+h)j}]Q_{m+j}\). Pick any \(1<\gamma'<\gamma\). The same choice of a sufficiently large \(\lambda\) gives \(\|T\|<1\) both in the weak norm \(\sup_m e^{\lambda m}|d_m|\) and in the stronger norm \(\sup_m (m!)^{\gamma'}e^{\lambda m}|d_m|\), since the extra factor \(m!/(m+j)!\le1\). The right side lies in the strong space. Its Neumann solution there must agree with the physical solution by uniqueness in the weak space. Thus \(|d_\ell|\le C_2^{\ell+1}/(\ell!)^{\gamma'}\). The radial normalization magnitude \((2j)!/(2^j j!)\) for \(j=\ell+q-1\) is bounded below by \(c_2^{\ell+1}\ell!\); all remaining degree factors in this case grow or decay at most polynomially. Hence the physical far field satisfies a bound with \(1+\gamma'>2\) factorials. The [two-factorial result](angular-decay-characterizes-ball.md) then forces the centered ball. Its meridian cannot have the specified branch. This gives the desired contradiction even at a pole of \(b\) faster than \(1/r\).

**Cartesian algebraic corollary.** For a true axial meridian arc lying on an irreducible complex algebraic curve in Cartesian axial and transverse coordinates \(x,y\), it suffices that this affine curve omit the proposed center \((0,0)\) and have nonconstant \(r\). Adjoin \(r\) with \(r^2=x^2+y^2\), take the connected algebraic component carrying the real arc, and compactify its normalization. The nonconstant meromorphic \(r\) has a zero. If \(b=x/r\) were bounded there, then \(x=rb\to0\), and \(y^2=r^2-x^2\to0\) forces \(y\to0\). The Cartesian curve would contain the proposed center. Thus \(b\) has a pole, covered above. This applies in particular to every nonround centered axial spheroid, at every axial incidence and fixed positive frequency. The algebraic condition concerns the full complex curve: a real physical wall excluding the center does not alone rule out an extraneous complex algebraic branch through that point.

**What worked.** The angular exponential \(\eta(b)^\ell\) is normalized by a *single analytic change of radial coordinate*. Keeping this factor inside Taylor coefficient estimates instead would lose powers of \(\ell\) and force an unnecessary positive threshold on \(\delta\). The recurrence uses genuine radial Helmholtz modes, so it rejects the exact analytic countermodel.

**Where it stops.** This proof needs an accessible complex point over the center with an angular coordinate off the physical cut and uses one zonal coefficient per degree. An arbitrary nonalgebraic wall, or an arbitrary incident orientation for a nonspherical body, need not meet these conditions. No physical example separating \(0<\delta<1\) from \(\delta=1\) is established here.

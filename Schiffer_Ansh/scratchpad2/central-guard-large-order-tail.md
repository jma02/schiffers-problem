# Two large angular orders exclude central burial at every \(k\ge64\)

Normalize the true disk to radius one. Put \(x=k\rho\), where \(\rho\) is the reporting guard radius, \(j_{1,1}\) is the first positive zero of \(J_1\), and
\[
 T(k)=\frac{J_1(k)^2}{J_1(k)^2+Y_1(k)^2}.
\]
The two-real-quadrature energy of the continued unit-disk field on this guard is strictly negative for **every** quadrature at each \(k\ge64\), whenever
\[
       3.82\le x<j_{1,1},\qquad j_{1,1}-x\ge T(k)e^{-k^2/16}.       \tag{1}
\]
In particular \(x=3.82\) and \(x=j_{1,1}-e^{-k^2/16}\) work for every such \(k\). At a zero of \(J_1(k)\), every \(x\in[3.82,j_{1,1})\) works. The guard lies strictly below the dipole pole; the result does not evaluate a singular Dirichlet-to-Neumann map at that pole.

The [single-wave quadrature energy argument](central-burial-quadrature.md) then excludes all matching material strictly inside the guard. For any prescribed smaller closed material radius it supplies a positive far-field gap at that \(k\), with no topology or trapping assumption on the rival. The argument below gives the sign of the disk energy, not a numerical lower bound on the measured far-field error.

## Integral and series estimates

For integers \(m\ge1\), let \(A_m(z)=(z/2)^m/m!\) and \(B_m(z)=(m-1)!(2/z)^m\). For every \(z>0\),
\[
 -Y_m(z)\ge B_m(z)/\pi-1-2/(m\pi),\qquad
 |Y_m(z)|\le1+\big(e^{z/2}B_m(z)+1/m\big)/\pi .                  \tag{2}
\]
Indeed the oscillatory integral in the real Schläfli formula has absolute value at most \(\pi\), before its factor \(1/\pi\). The integral weighted by \(e^{-mt}\) is at most \(1/m\). In the term weighted by \(e^{mt}\), substitute \(s=(z/2)e^t\), obtaining \((2/z)^m\int_{z/2}^{\infty}s^{m-1}e^{-s+z^2/(4s)}ds\). Replacing the second exponential factor by \(e^{z/2}\) gives the upper bound. Replacing it by 1 and bounding the missing gamma integral on \([0,z/2]\) by \((z/2)^m/m\) gives the lower bound. For \(m=0\) use \(\sinh t\ge t\) to obtain \(|Y_0(z)|\le1+2/(\pi z)\). The companion real integral gives \(|J_m(z)|,|J'_m(z)|\le1\) at integer orders. [DLMF 10.9.6–7](https://dlmf.nist.gov/10.9#E7)

Let \(n=\lceil k^2/4\rceil\) and \(m\in\{n,n+1\}\). Then \(J_m(k)\ge A_m(k)/6\). In the normalized alternating series put \(q=k^2/[4(m+1)]\le1\); all terms decrease. The sum through index three is
\[
   1-q+\tfrac12 q^2\frac{m+1}{m+2}
                \left(1-\frac{q(m+1)}{3(m+3)}\right)
             \ge 1-q+q^2/6\ge1/6 .
\]
At every \(m\ge3\) and \(x\le3.84\) the first ratio is less than 1, so \(0<J_m(x)\le A_m(x)\). [DLMF 10.2.2](https://dlmf.nist.gov/10.2#E2)

For the two selected orders \(m\ge1024\), \(B_m(k)>100\). Indeed \(m!\ge(m/e)^m\) by integration of \(\log t\), so \(B_m(k)\ge m^{-1}(2m/(ek))^m\ge m^{-1}(k/(2e))^m>100\). Also \(B_m(x)\ge B_m(k)\). Formula (2) gives
\[
 |H_m^{(1)}(k)|\ge B_m(k)/4,\qquad
 |H_m^{(1)}(k)|\le 2e^{k/2}B_m(k),\qquad -Y_m(x)\ge B_m(x)/4 .
\]

## The angular orders retained in the energy

With \(j=J_m(k),y=Y_m(k)\), the normalized weights and unit phase vectors of the disk are
\[
 S_m=\frac{jy-j^2Y_m(x)/J_m(x)}{j^2+y^2},\qquad
 p_m=(\cos\psi_m,\sin\psi_m),\quad
 e^{i\psi_m}=i^{m+1}(j-iy)/|H_m^{(1)}(k)|.
\]
Put \(m_0=1\), \(m_l=2\) for \(l\ge1\). The guard energy of a real projection \(v\in S^1\) is \(-4\sum_{l\ge0}m_l S_l(p_l\cdot v)^2\). For \(m=n,n+1\), using \(jy/(j^2+y^2)\ge-1/2\) and the preceding estimates gives
\[
 S_m+\tfrac12\ \ge\ \frac{e^{-k}}{576}
           \frac{[k^2/(2x)]^{2m}}{m!(m-1)!}
   \ \ge\ \frac1{576e^{k+2}m}
                 \left(\frac{e k^2}{2xm}\right)^{2m}.             \tag{3}
\]
For the last bound, summing \(\log i\) by an upper integral plus \(\log m\) gives \(m!\le em(m/e)^m\). Here \(m\le k^2/4+2\) and \(x\le3.84\), hence the parenthesis in (3) is greater than \(7/5\), using \(e>2.71\). Moreover \((7/5)^4>e\) and \(k\le2\sqrt m\le m/16\). Thus \(S_m+1/2\ge e^{7m/16}/(576e^2m)>10^5m e^{k^2/16}\). For the last comparison use \(k^2/16\le m/4\) and the increase of \(e^{3m/16}/m^2\) above \(1024\), starting with \(e^{192}>2^{192}>576\cdot9\cdot10^5\cdot1024^2\).

The adjacent-order Wronskian gives
\[
 |p_n\cdot p_{n+1}|=\frac{2}{\pi k|H_n^{(1)}(k)||H_{n+1}^{(1)}(k)|}<\tfrac12 .
\]
For two unit vectors the smaller eigenvalue of the sum of their two orthogonal projectors is \(1-|p_n\cdot p_{n+1}|\). Consequently these two terms alone contribute at least \(\min(S_n,S_{n+1})\) to the sum for every \(v\). [DLMF 10.5.2](https://dlmf.nist.gov/10.5#E2)

## Uniform loss bound at the small orders

Throughout \(3.82\le x\le3.84\), \(B_7(x)>6\), and \(B_{l+1}/B_l=2l/x>1\) for \(l\ge7\). Formula (2) gives \(Y_l(x)<0\) at all these orders. Thus \(S_l\ge-1/2\) for \(7\le l<\lceil k\rceil\), with a combined weighted loss at most \(\lceil k\rceil\). For every \(l\ge\lceil k\rceil\), \(J_l\) is positive on \([x,k]\): its first positive zero exceeds \(l\), also immediate from the angular-\(l\) Dirichlet Rayleigh quotient on the unit disk. Its gradient term is positive, and its angular term exceeds \(l^2\) times the mass. The Wronskian makes \(Y_l/J_l\) strictly increasing there, so \(S_l\ge0\). [DLMF 10.5.2](https://dlmf.nist.gov/10.5#E2)

For \(0\le l\le6\) we have \(|Y_l(x)|<10\) by (2), \(B_l(3.82)<3\) for \(1\le l\le6\), and the separate \(l=0\) estimate. For \(l=0,2,3,4,5,6\), the alternating series at \(3.82\) gives \(|J_l(3.82)|>0.0225\). With \(|J'_l|\le1\) it follows that \(|J_l(x)|>1/400\). These modes cost less than \(11(4000+1/2)\).

Finally \(J_0(3.82)<-.36,\ J_2(3.82)>.36\). Thus \(J'_1=(J_0-J_2)/2<-1/3\) throughout the interval. Direct rational series give \(J_1(3.83)>0>J_1(3.84)\). To identify the first zero on this interval, \(J_1(z)/z\) is decreasing up to \(3.84\) because its derivative is \(-J_2(z)/z\). For \(J_2\), with \(q=z^2/12\), positivity follows from the first two terms when \(q<1\); for \(1\le q\le5/4\), the sum through the cubic is \(1-q+(3q^2/8)(1-q/5)>0\), and the remaining alternating terms have nonnegative sum. Hence \(3.83<j_{1,1}<3.84\). In particular \(J_1(x)\ge(j_{1,1}-x)/3\) below that zero. The weighted dipole loss is bounded by \(1+60T(k)/(j_{1,1}-x)\le1+60e^{k^2/16}\) under (1). The combined loss of all orders is strictly less than the lower bound for the selected pair in (3). The sign is therefore strict for all real quadratures.

The [rational checker](central_guard_tail_check.py) uses only the standard library and consecutive upper/lower alternating sums. It checks the small endpoint values and elementary constant comparisons.

**What worked.** Choosing two adjacent evanescent orders of size \(k^2/4\) makes the continued radial growth quantitative while their phase vectors stay separated. The only denominator near a pole in the guard is \(J_1(x)\); its dangerous term has the exactly measured radial factor \(T(k)\).

**Where it stops.** This argument addresses arbitrary material confined inside the guard. It does not identify every unrestricted rival of a perturbed disk. The endpoint \(x=j_{1,1}\) and guards beyond it require a separate treatment of the dipole eigenspace. The exponent in (1) is a proved bound, not an optimal rate.

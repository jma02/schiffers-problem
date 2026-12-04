# The same three fixed positive receivers through a larger all-shape guard

Use the three-dimensional convention, angular probability measure and real masks \(w_j(\omega)=(2+\omega_j)/3\) of [the three-receiver theorem](three-fixed-positive-receivers.md). Its reciprocal-field comparison and its two-real-mask obstruction are valid. A sharper use of the positive Helmholtz comparison fields gives the following bounds for **all** smooth nested sound-soft solids \(K\subset D\subset\overline B_R(c)\) with connected exteriors, including contact between their walls. Put \(x=kR,\ r=k|c|\), \(Q=(\operatorname{cap}(D)-\operatorname{cap}(K))/(4\pi)\), and \(G_c=F_K-F_D\) for one prescribed illumination. Write \(S=\max(Q,\|G_c\|_\infty)\).

| Maximum \(x\) | Lower bound on \(\max_j|\int w_jG_c\,d\sigma|\) |
|---|---:|
| \(1/100\) | \(S/[13\max(1,r)]\) |
| \(1/90\) | \(S/[16\max(1,r)]\) |
| \(1/64\) | \(S/[100\max(1,r)]\) |

These estimates use the same fixed weights at all positions and independent of incidence. The common angular lower bounds are verified by [a rational-arithmetic check](three_mask_pressure_check.py).

## 1. Audit the reciprocal pressure estimate when the capacity increment tends to zero

Move the enclosing center to the origin, with centered discrepancy \(G=e^{-ik(d-\omega)\cdot c}G_c\). Let \(h_J=1-p_J\) be the static exterior total field and \(H_J\) the positive Helmholtz field on \(B_{3R}\setminus J\) with zero material trace and outer trace \(h_J\). Write
\[
 P=\frac1{4\pi}\int_{\partial D} H_K\,\partial_\nu H_D\,dS .
\]
The centered exact reciprocal identity is \(G(\omega)=(4\pi)^{-1}\int_{\partial D}U_K^d\,q_D^{-\omega}\,dS\), with the material-to-fluid normal and **no conjugation**. The static capacity identity and \(H_J\ge h_J,\ \partial_\nu H_D\ge\partial_\nu h_D\) give \(P\ge Q\). The integrand vanishes on shared wall points. The representation uses only the exterior of \(D\), so no smoothness of a possibly touching intervening shell is needed. [Ordered identity and comparison](../scratchpad/one-angle-ordered-capacity-gap.md)

For two reciprocal directions at chord distance \(a\), the incident-plane difference has modulus at most \(xa\) on the material and \(3xa\) on the reporting sphere. Adding its outgoing correction costs \((1/3+x)xa/(1-3x)\) on that sphere. As \(h_D\ge2/3\) there, comparison of the real projection at every phase with \(LaH_D\), followed by one-sided differentiation into the fluid on the zero wall, gives
\[
 |q_D^{-\omega}-q_D^{-\omega'}|\le La\,\partial_\nu H_D,\qquad
 L=\tfrac32\left(3+\frac{1/3+x}{1-3x}\right)x.
\]
The comparison divides neither by the capacity increment nor by the physical pressure. This is essential for deep or thin fluid passages, where \(P/Q\) may be large. For a complex-valued function the gradient bound deduced from a chord estimate is the operator norm of its differential on **real unit tangent vectors**. Only that directional norm is required below.

## 2. Two-sided bounds from the quadratic estimate on the reporting sphere

For \(x\le1/20\), the centered fields and their conormals obey the following normalized bounds, with \(U_J/H_J\) in the fluid and \(q_J/\partial_\nu H_J\) on the material:
\[
              1-20x^2\le\Re z\le1+20x^2,\qquad |\Im z|\le7.36x.
\]
The lower real and absolute imaginary bounds are the positive-propagation estimates of the [quadratic capacity proof](../scratchpad/nested-capacity-relative-lower.md). For the upper real bound in the same proof, its explicit trial on the reporting sphere satisfies
\[
 \Re U_{\rm tr}-h_J=\cos(kd\cdot y)-1+
    \int N(y-z)\{1-\cos(k[|y-z|+d\cdot z])\}\,d\mu_J(z).
\]
The first term lies in \([-9x^2/2,0]\), the second in \([0,25x^2/6]\) because \(p_J\le1/3\) there. The quoted proof's absolute real correction estimate and \(h_J\ge2/3\) therefore give \(|\Re U_J/h_J-1|\le20x^2\); the rational checker verifies the constant at \(x=1/20\). The Dirichlet maximum principle propagates both real inequalities to the fluid and then to the conormals. For two such factors their product has absolute value at most \(M^2\) and real part at least \(m\), where
\[
 M=\sqrt{(1+20x^2)^2+(7.36x)^2},\qquad m=(1-20x^2)^2-(7.36x)^2 .
\]
Consequently
\[
   \Re G(\omega)\ge mP,\quad \|G\|_\infty\le M^2P,\quad
              |G(\omega)-G(\omega')|\le bP|\omega-\omega'|,\quad b=ML .
\]
These three inequalities use the very same \(P\), irrespective of its ratio to \(Q\). Thus \(S\le M^2P\).

## 3. Subtract the midpoint of the two pole values

For \(c\ne0\) let \(v=c/|c|\), \(g_0=(G(v)+G(-v))/2\), \(Z=G-g_0\); choose any \(v\) for \(c=0\). Then \(|g_0|\ge mP,\ |Z(\pm v)|\le bP,\ \|Z\|_\infty\le\sqrt2\,bP\), the last inequality using \(|\omega-v|+|\omega+v|\le2\sqrt2\). In polar angle \(\theta\) about \(v\), every longitude has \(\omega(\theta)=v\cos\theta+e\sin\theta,\ e\in S^1\subset v^\perp\). Thus \(|\partial_\theta Z|\le bP\), the longitude average of \(w_j\) is \((2+v_j\cos\theta)/3\), and on each longitude
\[
      \int_0^\pi|\partial_\theta w_j|\,d\theta
             =\tfrac23\sqrt{v_j^2+e_j^2}\le\tfrac23 .
\]
Integration by parts once in \(t=\cos\theta\) yields
\[
 \left|\int w_j Z\,e^{-ir\omega\cdot v}d\sigma\right|
     \le\frac{2+\pi+\sqrt2}{3r}\,bP .
\]
Indeed the endpoint contribution is at most \((2/3)bP/r\) by the sum of the antipodal weights. The derivative of \(Z\) costs \((\pi/3)bP/r\) after the longitude mean, and the derivative of \(w_j\) costs \((\sqrt2/3)bP/r\) using its integrated derivative above.

For a constant input the outputs are \((2j_0(r)+iv_jj_0'(r))/3\). Their maximum is at least \(5/9\) for \(0\le r\le1\) and at least \(0.19/r\) for \(r\ge1\). For the latter bound use \(2\sin r>0.57\) on \(1\le r\le2\). For \(r\ge2\) choose \(|v_j|\ge1/\sqrt3\); the squared constant response times \(9r^2\) is at least
\[
 4\sin^2r+(\cos r-\sin r/r)^2/3\ \ge\ (0.57)^2 .
\]
The underlying quadratic form on \((\sin r,\cos r)\) minus \(hI\), \(h=0.57^2\), is positive definite: its determinant is \((4-h)(1/3-h)-h/(3r^2)>0\). The common incident translation phase has modulus one.

For \(r\ge1\) the lower factor multiplying \(S/r\) is at least \([0.19m-(2+\pi+\sqrt2)b/3]/M^2\). For \(r\le1\) use the direct absolute error \(\sqrt2 bP\), giving \([(5/9)m-\sqrt2b]/M^2\) times \(S\). On the listed intervals the adverse terms are increasing and \(m\) is decreasing. Evaluating at the three endpoints gives the table; the rational lower bounds for the high-\(r\) coefficient are respectively \(0.0770087,\ 0.0640732,\ 0.0109741\).

**What worked.** Centering the error at the two actual pole values tightens both endpoint terms, and the latitude variation of a linear mask can be integrated exactly. The quadratic reporting-sphere estimate keeps the physical signal and the angular error tied to the same positive integral even when the capacity increment is arbitrarily small. **What failed.** Subtracting two individually bounded layer densities puts \(\operatorname{cap}(D)+\operatorname{cap}(K)\) into the error. That scale cannot certify the limiting behavior of a general nearly coincident pair.

# Two small balls show a linear change of in-phase charge

The [quadratic modulus bound in a small enclosing ball](soft-physical-charge-fixed-radius.md) cannot hold with capacitary radius alone. There are true smooth two-component obstacles at a single fixed prescribed wavenumber and direction, with \(\kappa=k\operatorname{cap}(K)/(4\pi)\to0\), for which

\[
 \frac{\|q\|_{\rm TV}}{\operatorname{cap}(K)}
 \ge 1+\frac{\kappa}{\pi}+O(\kappa^2),\qquad
 \frac{1}{\operatorname{cap}(K)}\int\Re(\bar I q)
 =1+\frac{\kappa}{\pi}+O\big(\kappa^2\log(1/\kappa)\big).
\]

In particular the linear order for the [in-phase wall measure](soft-equilibrium-column-sharp.md) is optimal. It already changes the real part of the forward scattering coefficient.

Scale to \(k=1\). Take two radius-\(\epsilon\) balls whose centers \(c_1,c_2\) have separation \(\pi\), with \(c_j\cdot d=0\). The electrical diameter tends to \(\pi\). Reflection interchanging the two balls preserves the incident plane. Write \(Q\) for the total complex physical charge on either sphere. By subadditivity of Newton capacity and the diameter-free charge bound, their summed physical total variation is \(O(\epsilon)\).

Average the wall relation \(G*q=I\) on the sphere about \(c_1\). For each source point \(y\) with \(|y-c_1|\ge\epsilon\), the spherical mean of \(G(\cdot-y)\) is \(j_0(\epsilon)G(c_1-y)\), with equality on the sphere by continuity of a single-layer potential. The incident average is \(j_0(\epsilon)\). On the other sphere \(G(c_1-y)=-1/(4\pi^2)+O(\epsilon)\). Hence

\[
 1=\left(\frac{e^{i\epsilon}}{4\pi\epsilon}-\frac1{4\pi^2}\right)Q
   +O(\epsilon^2),\qquad
 Q=4\pi\epsilon\,[1-i\epsilon+\epsilon/\pi+O(\epsilon^2)] .
\]

The same calculation for the positive Newtonian equilibrium charge \(C=\operatorname{cap}(K)\), with the sign of the cross interaction now positive, gives

\[
 C=8\pi\epsilon\,[1-\epsilon/\pi+O(\epsilon^2)].
\]

Since \(\|q\|\ge|2Q|\), this proves the first estimate after \(\kappa=2\epsilon+O(\epsilon^2)\). For the second, put \(s=x\cdot d\), so \(|s|\le\epsilon\) on both walls. Reflection in the common equatorial plane gives \(\int s\,d\mu=0\). The [diameter-free wall estimate](soft-physical-charge-balayage.md) gives \(\int s\,dq=\int sI\,d\mu+O(\epsilon^2\log(1/\epsilon)C)=O(\epsilon^2\log(1/\epsilon)C)\). Multiplying by \(\bar I=1-is+O(\epsilon^2)\) now gives the formula.

**What worked.** The exact spherical mean at each true wall extracts its full complex charge without truncating higher multipoles. A half-wavelength separation reverses the sign of the dynamic interaction relative to the static one. **Where it stops.** This lower bound does not show that the logarithm in the full complex wall-measure upper estimate is necessary.

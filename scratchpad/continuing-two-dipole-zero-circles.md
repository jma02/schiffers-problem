# Can a resonant insert and its next zero circle move together?

One way to design a silent insert is to construct the field first. At wave number one the regular dipole \(U_0(r,\theta)=J_1(r)e^{i\theta}\) has two independent real quadratures. Both vanish on the circles of radii \(a=j_{1,1}\) and \(b=j_{1,2}\). We tried to deform the first circle into an asymmetric insert and use a surviving zero arc near the second circle for a surrounding wall. In the regular filled-disk model, the two circles have only the two translation directions available at first order. For the specific third- and fourth-harmonic insert, even keeping an open arc of the second circle presents an obstruction.

## The linearized construction

Suppose a differentiable family of complex solutions of \((\Delta+1)U_t=0\) is regular throughout a neighborhood of the closed disk \(r\le b\) and equals the dipole at \(t=0\). Suppose its zero set contains two differentiable families of radial graphs, initially the two circles. Write \(h(\theta),v(\theta)\) for their real radial velocities. A common translation realizes such a family. Taking \(U_t(x)=U_0(x-tp)\) gives \(h=v=p\cdot(\cos\theta,\sin\theta)\). We show that these are all the possibilities.

Put \(q_x=J_1'(x)=J_0(x)\) at either zero. The derivative \(V=\partial_t U_t|_0\) is a regular Helmholtz solution with traces
\[
 V(a,\theta)=-q_a h(\theta)e^{i\theta},\qquad
 V(b,\theta)=-q_b v(\theta)e^{i\theta}.
\]
In angular frequency \(m\) its radial factor is \(C_m J_{|m|}(r)\). Taking \(m=1,-1\) gives \(h_0=v_0=h_{-2}=v_{-2}=0\). Reality also removes the positive second harmonic. For \(n\ge1\), \(n\ne2\), pairing \(m=1+n\) with \(m=1-n\) gives
\[
 q_b v_n=q_a h_n\frac{J_{n+1}(b)}{J_{n+1}(a)}
         =q_a h_n\frac{J_{n-1}(b)}{J_{n-1}(a)} .
\]
For \(n=1\) both ratios are \(q_b/q_a\), since \(J_2(x)=-J_0(x)\) at a zero of \(J_1\). Thus \(v_1=h_1\).

For \(n=3,4\) the two ratios cannot agree. At either positive zero \(x\) the Bessel recurrence gives
\[
 \frac{J_4(x)}{J_2(x)}=\frac{24}{x^2}-1,\qquad
 \frac{J_5(x)}{J_3(x)}=\frac{48}{x^2}-3.
\]
Both expressions are strictly decreasing. For example the third harmonic at the first two circles would require the same number to equal both \(J_2(b)/J_2(a)\approx-0.74515\) and \(J_4(b)/J_4(a)\approx+0.60158\). In particular, neither harmonic can occur even if one starts with a different pair of positive dipole zeros, as is also seen by cross multiplication. [Bessel recurrence](https://dlmf.nist.gov/10.6)

For \(n\ge5\) we use \(b<j_{4,1}\). Indeed, monotonicity of positive zeros in the order gives \(b>j_{1/2,2}=2\pi\) and \(b<j_{4,2}\). Since \(q_b>0\), the recurrence gives \(J_4(b)=(1-24/b^2)q_b>0\). Simplicity of the zeros now places \(b\) before the first positive zero of \(J_4\). Both \(f=J_{n-1}\) and \(g=J_{n+1}\) are positive through \(b\) on \(x>0\). Their Bessel equations give
\[
 \big[x(fg'-gf')\big]'=\frac{(n+1)^2-(n-1)^2}{x}fg>0.
\]
The bracket tends to zero at the origin. Thus \(g/f\) strictly increases and its values at \(a,b\) differ. This completes the linearized calculation. [Monotonicity and simplicity of Bessel zeros](https://dlmf.nist.gov/10.21)

The same calculation rules out a noncircular **analytic deformation path** of the two interfaces in this model when the radial graphs are jointly real analytic in angle and deformation parameter. It suffices that the fields converge to the base field in spatial \(C^1\) on a common neighborhood of the closed disk. Translate the families so the inner region has fixed centroid, using a slightly smaller common neighborhood if necessary. Suppose a graph first changes at order \(s\) in either family, with coefficients \(h,v\), one of which could initially be zero. Taylor expansion in the radial coordinate gives \(t^{-s}U_t(a,\theta)\to-q_a h(\theta)e^{i\theta}\), and the corresponding limit at \(b\). For each \(t\) the two Fourier traces of order \(m\) at the *fixed* radii are the same multiple of \(J_{|m|}(a)\) and \(J_{|m|}(b)\), respectively. Passing to the limit gives precisely the previous equations, including the zero dipole traces. The centroid condition kills the first harmonic of \(h\) at this first varying order. Both coefficients must therefore vanish, a contradiction. This argument concerns analytic paths and supplies no size of a neighborhood free of isolated pairs. A varying positive wave number can be fixed by a common dilation before applying the result.

## Keeping only an open arc for the asymmetric insert

The [symmetry-free insert](nonvanishing-curvature-resonant-insert.md) starts with radial velocity proportional to \(\cos3\theta+0.7\cos(4\theta+\pi/4)\). Support variation equals radial variation at a centered disk to first order. The disk shape derivative gives zero first variation of the double eigenvalue for these two harmonics. Scaling to fix the frequency therefore leaves this first-order shape unchanged. Suppose the base disk and an open arc of \(r=b\) can be joined through a fixed fluid corridor carrying a differentiable family of regular fields that vanish on the moving insert, with the two base modes normalized to make \(U_0=J_1e^{i\theta}\). In a one-wave silent family this normalization is allowed whenever its real quadratures at the limit are independent, since an invertible real linear combination preserves the zero set. Assume that the derivative field extends to the arc, for example through a common neighborhood, and that this arc is also to move differentiably as a zero trace.

The derivative at the inner circle is then a finite angular Fourier sum. Each nonresonant order continues uniquely as the corresponding regular Bessel mode above. Only the two dipole terms remain free, and they vanish at \(b\). Unique continuation of this finite sum gives \(V\) all the way along the corridor. A real normal displacement of the outer arc would require \(\Im(e^{-i\theta}V(b,\theta))=0\) there. This is a trigonometric polynomial, hence vanishes on an interval only if it vanishes on the whole circle. The nonzero third harmonic violates the paired-ratio condition proved above. Thus this particular first-order deformation loses every open arc of the second zero circle under the stated regular-continuation hypotheses.

These restrictions matter for interpreting the experiment. The base dipole is a superposition of incident directions. A physical scatterer may put material or a field singularity inside the disk used in the filled-disk argument. The [exterior Bessel-to-plane-wave construction](from-two-bessel-zero-circles-to-one-plane-wave.md) exploits this freedom by allowing Hankel terms singular at the center. It obeys a different linearized system. Neither calculation settles exact scattering equality for unrestricted obstacles and a single plane wave.

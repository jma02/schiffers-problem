# One plane wave identifies a 2D hard disk for every 0 < ka <= 1

This is the planar analogue of [the 3D hard-ball theorem](hard-sphere-equator.md).
Suppose the full complex far field at one prescribed \(k,d\) comes from a
sound-hard disk of radius \(a\) with \(0<ka\le1\). **The disk is the
only admissible hard obstacle with these data, and no admissible soft
obstacle has them either.** The rival's position, size, topology and
symmetry are unrestricted, and no inner core is assumed. Rescale to
\(k=1\), write \(z=ka\), center at the disk, and measure \(\theta\) from
\(d\). Only the coefficient estimates change from 3D; the two geometric
steps (exterior phase, inner path test) do not depend on the dimension.

## 1. Expansion and the normalized coefficients

With \(\varepsilon_0=1,\ \varepsilon_n=2\),
\[
 u(r,\theta)=\sum_{n\ge0}\varepsilon_n i^n b_n w_n(r)\cos n\theta,\qquad
 b_n=J_n(z)-\frac{J_n'(z)}{H_n'(z)}H_n(z)=\frac{2i}{\pi z H_n'(z)},
\]
\[
 w_n(r)=\tfrac{\pi z}{2}\bigl(Y_n'(z)J_n(r)-J_n'(z)Y_n(r)\bigr),\qquad
 (rw_n')'=(n^2/r-r)w_n,\quad w_n(z)=1,\ w_n'(z)=0 .
\]
The \(w_n\) are real and single-valued on \(r>0\) (the logarithm is in
\(r\), not in the angle). Write \(B_n=\Re b_n=2Y_n'(z)/(\pi z|H_n'|^2)\)
and \(q_n=\Im b_n/B_n=J_n'(z)/Y_n'(z)\). The scattered part of the series
has terms \(O\bigl((z^2/2r)^n/n!\bigr)\), so it and all its derivatives
converge locally uniformly in the punctured plane. Removing one point
does not disconnect a connected planar open set. Thus the continued
field equals the physical field of any rival in that rival's exterior
minus the center.

Tests certified on \(0\le z\le1\) (see §5 for which script covers which range):
\[
 \begin{split}
 C_{\rm out}&=\sum_n\varepsilon_n|b_n-J_n(z)|<1,\\
 \gamma&=\frac{B_0z^2}{2B_2(4-z^2)},\qquad
 1-\gamma-\delta_{\rm odd}\bigl(|q_0|\gamma+\delta_{\rm even}\bigr)>0,\\
 L&=2B_1-\sum_{n\ge2}2n^2|\Im(i^nb_n)|>0,
 \end{split}                                                  \tag{1}
\]
with \(\delta_{\rm odd}=\sup_{n\ \rm odd}|q_n|\) and
\(\delta_{\rm even}=\sup_{n\ge2\ \rm even}|q_n|\). Also \(B_n>0\) for every \(n\).

## 2. Exterior: every hard or soft rival lies in the disk

Nicholson's integral makes \(J_n^2+Y_n^2\) decreasing in \(r\), so
\(|u^s|\le C_{\rm out}<1\) for \(r\ge z\) when \(z\le0.62\). For
\(0.6\le z\le1\) the triangle bound fails and `disk_exterior.py` proves
\(|u^s|<0.9747\) on \(r\ge z\) directly (§5). The total field then has the
global phase \(x\cdot d+\arg(1+e^{-ix\cdot d}u^s)\) in the disk's exterior.
The [phase obstruction](phase-obstruction.md) (any dimension, either
boundary type) forbids a protruding rival: a bounded discrepancy
component in that exterior would need a loop with nonzero winding.

## 3. The inner perpendicular segment

On \(0<r<z\le1\):

* \(n\ge1\): \(rw_n'(r)=-\int_r^z(n^2/x-x)w_n\,dx\). While \(w_n>0\) the
  integrand is positive, so \(w_n'<0\) and \(w_n\ge1\) (there is no first zero).
  For \(n=2\), \(-rw_2'\ge4\ln(z/r)-(z^2-r^2)/2\).
* \(n=0\): \(w_0'=\tfrac{\pi z}{2}Y_1(r)Y_1(z)\bigl[J_1/Y_1(r)-J_1/Y_1(z)\bigr]>0\),
  because \((J_1/Y_1)'=-2/(\pi rY_1^2)<0\) and \(Y_1<0\) on \((0,2.19]\).
  Hence \(w_0\le1\) and \(0<rw_0'=\int_r^zxw_0\le(z^2-r^2)/2\).

At \(\theta=\pi/2\), \(i^n\cos(n\pi/2)=1\) for even \(n\), and
\(-i^n n\sin(n\pi/2)=-in\) for odd \(n\). Put \(A=u_r\) and
\(C=iu_\theta/r=(2/r)\sum_{\rm odd}nb_nw_n\). Then \(\Re C>0\) and
\(|\Im C|\le\delta_{\rm odd}\Re C\). Every even \(n\ge2\) contributes a
negative real part to \(A\). Their total \(S\) exceeds the degree-two
part \(2B_2[4\ln(z/r)-(z^2-r^2)/2]/r\). The only positive contribution
is the monopole \(B_0w_0'\le B_0(z^2-r^2)/(2r)\). Using
\(-\ln s\ge(1-s^2)/2\) with \(s=r/z\), this is at most \(\gamma S\).
Hence \(\Re A\le-(1-\gamma)S\), \(|\Im A|\le(|q_0|\gamma+\delta_{\rm even})S\), and
\[
 \det\bigl(\nabla\Re u,\nabla\Im u\bigr)\big|_{(e_r,e_\theta)}
 =-(\Re A\,\Re C+\Im A\,\Im C)
 \ge\bigl[1-\gamma-\delta_{\rm odd}(|q_0|\gamma+\delta_{\rm even})\bigr]S\,\Re C>0 .  \tag{2}
\]
This holds at every \(0<r<z\), right up to the center.

**Blow-up.** \(\Re u(r,\pi/2)\ge B_0w_0+2B_2w_2\), since the other even
terms are positive. Integrating the bounds above, with \(\ell=\ln(z/r)\),
\(w_0\ge1-z^2\ell/2\) and \(w_2\ge1+2\ell^2-z^2\ell/2\). So
\(\Re u\to+\infty\) as \(r\downarrow0\). The monopole's logarithmic
growth cannot cancel the \(\ell^2\) term. No asymptotics of
\(Y_2\) are needed.

## 4. Contact, then the circle flow

The path test of [hard-sphere-equator.md](hard-sphere-equator.md) §3
uses only the punctured-space germ, the invertibility (2), and the
blow-up. It applies verbatim to the two half-segments \(\{sv:0<s<z\}\),
\(v=\pm e_\perp\). Both lie in the open interior of every hard
realization. The rim points \(\pm ze_\perp\) are therefore on the rival's
boundary, because the rival lies in the disk.

On the circle,
\(\partial_\theta\Im u(z,\theta)=-\sum\varepsilon_nn\sin(n\theta)\Im(i^nb_n)\le-L\sin\theta<0\)
for \(0<\theta<\pi\), using \(|\sin n\theta|\le n\sin\theta\). The symmetric
statement holds on \((-\pi,0)\). The analytic field \(\nabla\Im u\) is
tangent to both walls. Its flow from each rim point runs over the whole
open semicircle and stays on both walls. So the circle lies in the
rival's boundary, the rival's closure is the closed disk, and by regular
openness the rival is the disk.

**A soft rival.** On the ray \(\theta=\pi/2\): \(\Re u=1+\Re u^s>0\) for
\(r\ge z\), and \(\partial_r\Re u=\Re A<0\) inside. So \(\Re u>0\) on the
whole punctured ray. The outermost-contact argument and the
"center not interior" plus blow-up argument of the 3D note §3 then
exclude every soft obstacle.

## 5. Certificate

`disk_equator.py` uses exact rational intervals (outward rounding at
\(10^{-24}\)) on bins of \([0,Z]\). Everything is written in quantities
that stay bounded as \(z\to0\):
\(\tilde J_n=n!(2/z)^nJ_n\), and
\(\tilde y_n=-\pi z^nY_n/(2^n(n-1)!)\) with
\(\tilde y_{n+1}=\tilde y_n-z^2\tilde y_{n-1}/(4n(n-1))\) for \(n\ge2\).
The initial values are \(\tilde y_2=\tilde y_1+P_0/2\) and
\(P_0=\tfrac{\pi}{2}z^2Y_0\). The logarithms appear only as
\(z^2\ln(z/2)\), which is monotone on \([0,0.7]\) and enclosed at the bin
ends by a rigorous atanh series; \(\pi\) and Euler's constant enter as
rational intervals. Orders above 8 are handled by an analytic tail:
\(\tilde y_n\) decreases and stays above \(\tilde y_8\) minus
\(z^2\max\tilde y/28\), and the majorant ratios are below \(1/4\).

| Range | Bins | \(C_{\rm out}\le\) | rank margin \(\ge\) | \(L/z\ge\) |
| --- | ---: | ---: | ---: | ---: |
| \([0,0.5]\) | 128 | 0.78766 | 0.49995 | 1.7712 |
| \([0,0.6]\) | 512 | 0.95077 | 0.49999 | 1.5771 |
| \([0,0.62]\) | 1024 | 0.98116 | 0.49999 | 1.5315 |
| \([0.6,1]\) | 256 | (not used) | 0.46849 | 0.36186 |

**Exterior for \(0.6\le z\le1\).** Write \(a_n=-J_n'/H_n'=(-q_n^2+iq_n)/(1+q_n^2)\).
With \(t=\cos\theta\), orders \(0,1,2\) of \(u^s\) form the complex quadratic
\(c_0+c_1t+c_2(2t^2-1)\). `disk_exterior.py` bounds its modulus on
48 \(t\)-subintervals and on closed \(r\)-boxes: width \(1/200\) within
\(1/4\) of the wall and \(1/50\) out to \(R=5/2\). It adds triangle bounds
for orders 3–8 and the analytic tail above order 8. Beyond \(R\) it
evaluates the triangle bound at \(R\) (0.7821 there). The Hankel values
come from exact rational enclosures of the ascending series of
\(J_n,Y_0,Y_1\) with upward recurrence; they agree with SciPy to
\(10^{-14}\). 64 ka-bins of width \(1/160\) all pass without bisection,
with \(\sup|u^s|\le0.974683\). The \(r\)-boxes start at the bin's lower
radius, so they over-cover \(r<z\) slightly; this is harmless.

At thin intervals the enclosures of \(\gamma,q_0,q_1\) and \(L/z\) agree
with SciPy to about \(10^{-12}\). An early version was off by 3% in
\(\gamma\) at \(z=0.2\), which exposed a wrong initial value
\(\tilde y_2=\tilde y_1+P_0\). The pointwise comparison caught it.

## What worked and what failed

**Worked:** every step of the 3D proof except the coefficient algebra is
dimension-free. In 2D the monopole is logarithmic, and an
\(\ell^2\)-versus-\(\ell\) comparison replaces the 3D \(r^{-3}\)
blow-up. The interior rank margin is about \(1/2\) uniformly, since
\(\gamma\to1/2\) as \(z\to0\) (it tends to \(3/5\) in 3D).

**What failed / limits:** the plain triangle bound \(C_{\rm out}\) reaches
1 near \(z\approx0.63\), because it ignores phase cancellation between
orders. Treating orders 0–2 exactly in \(\theta\) recovers it, with the
supremum at the wall: about 0.946 at \(z=1\). The interior argument
itself stops at \(z=1\), where \(w_1\) loses monotonicity, and so does
\(\partial_\theta\Im u\) through the crude bound \(L\). Going further would
need both a new interior argument and an exterior zero-free test. The
exterior only needs \(u\ne0\) on \(|x|\ge z\): every exterior loop is a
multiple of a large circle, where the winding is zero.
Numerically \(\Re(e^{-ix\cdot d}u)\) stays positive up to \(z\approx1.6\).
The same three-term exterior device should extend the
[3D ball theorem](hard-sphere-equator.md) only as far as its interior
steps allow, which is also \(ka\le1\) there.

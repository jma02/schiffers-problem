# A radius-32 enclosure up to the first disk resonance within 0.000000058

Let a planar sound-soft solid with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) boundary be contained in a closed disk of radius \(R\). For any prescribed incident traveling plane, if \(kR\le2.4048255\), every rival giving the same full complex far field lies strictly inside the concentric disk of radius \(32/k\). This confines all rivals. A separate interior mode count is required for uniqueness. A shorter pressure-and-tangency check proves the same enclosure for \(kR\le2.3\). [Curvature verifier](184-radial-curvature.py) · [First-derivative verifier](184-far-guard.py)

Scale to \(k=1\), center the disk at the origin and let \(p=e^{ix}\). The calculations use the largest stated native disk, which also contains each smaller solid. The Bessel series certify that \(J_0(a)>0\) at each reporting radius. Since \(J_1(t)\ge(t/2)(1-t^2/8)>0\) up to \(5/2\), the whole disk remains below its first Dirichlet resonance. The native trace inequality extends to a solid meeting the reporting circle by inward dilation and continuity of the physical exterior field and its derivatives. [Trace inequality](../quantitative-trace.md) · [Bessel enclosures](162-trace.py)

## What a farthest point requires

Suppose a rival reaches its maximum radius \(r\ge32\). The local outside of that wall meets the common exterior from infinity, so the native field \(U=p+w\) vanishes on the wall there. At the contact,
\[
 U=U_\theta=0,\qquad U_{\theta\theta}=s U_r\quad\text{for some }s\ge0 .
\]
Indeed, at a regular zero a real quadrature with nonzero normal derivative gives an analytic wall graph. Its curvature towards the disk center satisfies \(\kappa\ge1/r\) by tangential comparison with the containing circle. Thus \(U_{\theta\theta}=(r^2\kappa-r)U_r\). At a singular zero the tangential Hessian vanishes by Taylor expansion along the \(C^1\) wall. Both readings are then zero. [Supporting-jet argument](172-walls.md)

Write \(u=1/r\), \(H_n=H_n^{(1)}\), \(w_0=1\), \(w_n=2\) for positive orders. At any admitted multiplier the outgoing-coefficient ball has weights \(q_n=(\lambda-Y_n(a)/J_n(a))^{-1}\), squared radius \(B=(1+\lambda^2)\sum w_nq_n/4\), and cosine centers \(-i^n(\lambda+i)q_n/2\) in the signed angular expansion. Cauchy–Schwarz at the radius-32 anchor gives
\[
 |w|\le F\sqrt{32/r},\qquad |\partial_\theta w|\le D\sqrt{32/r}.
\]
Here \(F<2.508\), \(D<11.582\) at \(a=2.4048255\). This uses that \(r|H_n(r)|^2\) decreases in \(r\) for \(n\ge1\); the order-zero product is bounded above by \(2/\pi\). It follows that \(U\ne0\) on \(r\ge256\). At any remaining contact \(j=r^2\sin^2\theta\le32D^2u\). Reflection in the incidence axis lets us use \(\sin\theta\ge0\) and two cones \(\cos\theta=\pm c\), where \(c=\sqrt{1-u^2j}\). In the forward cone \(e^{-ir}p=\exp(-iuj/(1+c))\). The rear test permits every unit incident phase. [Radial Hankel monotonicity](161-shifted-enclosure.md)

## Remove the outgoing monopole before comparing curvatures

Let \(T_0=H'_0(r)/H_0(r)\) and use the readings
\[
 h=uU_{\theta\theta},\qquad v=r(U_r-T_0U).
\]
At a contact \(h=tv\) with \(t\ge0\). Neither scattered reading contains the monopole. In the forward cone, after removing \(e^{ir}\), their incident contributions are the forward phase times \(-uj-ic\) and \(-iuj/(1+c)-(T_0-i)/u\), respectively. If \(z_n=i^n\sqrt r\,e^{-ir}H_n\), the corresponding outgoing symbols with their incident angular phases included are
\[
 \sqrt u\,(-n^2u)z_n,\qquad \sqrt u\,v_n,\quad
 v_n=-u z_0(z_n/z_0)' .
\]
The prime in this expression differentiates in \(u\). The recurrence \(z_{n+1}=z_{n-1}+2inu z_n\) gives
\(v_{n+1}=v_{n-1}+2inu(v_n-z_n)\). The verifier starts with the first ten terms of the ordinary Hankel expansions at orders zero and one. On the positive real axis the omitted even and odd sums are bounded by their first omitted terms at these orders; it uses twice those bounds. Writing \(z_i=(1-i)(1+u a_i)/\sqrt\pi\) for \(i=0,1\) evaluates both \((T_0-i)/u\) and \(v_1\) without dividing differences of nearly equal Hankel values. [Hankel expansions and real-argument remainders](https://dlmf.nist.gov/10.17.iii) · [Order recurrences](https://dlmf.nist.gov/10.6)

For a linear reading write \(m\) for its value at the center of the ball and \(G_{ij}=\sum q_n K_{i,n}\overline{K_{j,n}}\) for the Gram matrix of its signed-order symbols. The pressure and angular-derivative rows are orthogonal, and the angular-derivative row is orthogonal to both curvature rows. This follows by pairing \(\pm n\). Conditioning on both zero readings reduces the squared budget to
\[
 B'=B-|m_p|^2/G_{pp}-|m_\theta|^2/G_{\theta\theta}.
\]
The conditional curvature means are \(m_i'=m_i-G_{ip}m_p/G_{pp}\), and the conditional Gram entries are \(G'_{ij}=G_{ij}-G_{ip}G_{pj}/G_{pp}\). A negative budget already excludes the contact. Otherwise let \(d_i=|m_i'|^2-B'G'_{ii}\). In the forward cone the sufficient tests
\[
 d_h,d_v>0,\qquad
 \Re(m_h'\overline{m_v'}-B'G'_{hv})<\sqrt{d_hd_v}
\]
exclude \(h-tv=0\) simultaneously for all \(t\ge0\), by expansion of the resulting real quadratic. The verifier also tries the unconditional inequality. In the rear cone it tests pressure alone, then opposite signs for the incident-phase-normalized imaginary parts of the two curvature readings, with conditional or unconditional uncertainty. A nonnegative real multiple would have the same imaginary-part sign.

The 65,536 boxes partition \(u\in[1/256,1/32]\) and \(j/(32D^2u)\in[0,1]\). The sums enclose orders through sixteen individually. For the rest they use the complete geometric tails of the trace verifier, with the seed Hankel modulus enclosed at 32. The final test covers both signs of \(\cos\theta\) in every closed box. For the shorter result at \(a=2.3\), the same cone argument and pressure alone after imposing tangency give positive forward and rear margins exceeding \(0.03519\) and \(0.38311\).

Run either proof from the repository root with NumPy available.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/184-far-guard.py
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --python 3.11 --with numpy python -IB scratchpad/unconditional-round/184-radial-curvature.py
```

## What this says about list length

For every true obstacle in the stated disk the list has at most \(2^{80}\) members, of which at most 81 can be connected. Indeed each witness chamber assigned by the finite-list comparison tree lies inside the radius-32 disk. At a step where the common exterior grows, both exteriors contain the whole outside of that disk, and the chamber lies in their difference. At a step where a material component is replaced, the new chamber lies inside that component. The replacement leaves each of the earlier chambers intact. This argument uses only the enclosure of the candidate solids. It does not require information about other zeros of the pressure outside the disk. [One chamber per step](../../finite_list_short.tex)

The disk has exactly 240 Dirichlet modes through one. In angular order \(n\) they correspond to positive zeros of \(J_n\) below 32. For \(n\ge32\) the angular term in the Rayleigh quotient already rules out any such mode. For lower orders the counts at consecutive orders differ by zero or one by Bessel zero interlacing. The sign of \(J_n(32)\) fixes the parity of each count, since the function is positive near zero and its positive zeros are simple. Exact alternating-series intervals verify all the signs and exclude endpoint zeros. Counting the sine and cosine modes separately gives 240. Three modes per witness chamber allow at most 80 steps on a path. The binary tree bounds the full list, and the connected sublist grows by a chamber for each candidate after the first. [Exact 32-disk count in standard Python](184-guard-spectrum.py) · [Bessel zero interlacing](https://dlmf.nist.gov/10.21.i)

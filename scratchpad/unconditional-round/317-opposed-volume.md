# How much fluid must scatter more strongly than the incoming wave?

Let \(U\ne0\) be a complex Dirichlet eigenfunction at \(k^2>0\) on a bounded open set \(C\subset\mathbb R^n\), \(n\ge2\). For the unit plane \(p=e^{i(kd\cdot x+\alpha)}\), set \(\rho=|U|\), \(M=\int_C\rho^2\), and \(A=\{\operatorname{Re}(\bar pU)<0\}\cap C\). Write \(m=\int_A\rho^2/M\). Let \(v_k\) be the volume of the ball whose first Dirichlet eigenvalue is \(k^2\), and put
\[
 H_n=(e/(2\pi n))^{n/2},\qquad
 \gamma=(n-1)n^{-n/(n-1)}(v_k/|C|)^{2/(n-1)} .
\]
Every such field satisfies
\[
 m\ \ge\ \frac{\gamma^6}{132^2},\qquad
 k^n|A|\ \ge\ \frac{\gamma^6}{132^2 H_n}.                       \tag{1}
\]
With the actual incident plane, \(A\) is contained in \(\{|U-p|>1\}\). The exponent on \(v_k/|C|\) in the volume estimate falls from \(24/(n-1)\) to \(12/(n-1)\). The earlier proof also bounds the squared **negative real part** of \(\bar pU\), whereas (1) counts its full squared modulus where that real part is negative. The distinction matters for estimates linear in the pressure. [Earlier volume and negative-part bounds](../../finite-list/finite_list.tex#L1294)

## What the phase current forces into the opposed region

Normalize \(M=1\). Put \(J=\operatorname{Im}(\bar U\nabla U)\), \(T=\int_{\rho>0}|J|^2/\rho^2\) and \(t=T/k^2\). The Dirichlet energy gives \(\|\nabla\rho\|_2^2=k^2(1-t)\). Write \(\bar pU=a+ib\), \(s=\max(-a,0)\), \(X=\|s\|_2\), \(Y=\|\mathbf1_A b\|_2\), so \(X^2+Y^2=m\). We will use
\[
            t/\pi\ \le\ m+\sqrt{(4-3t)m}.                           \tag{2}
\]
In particular a lower bound for the phase energy gives an opposed mass even without knowing the chamber volume.

The real equation is \(\Delta a=2k\,\partial_d b\). Test with \(-s\), then integrate the derivative of the compactly supported product \(s b\) after zero extension. This gives \(\|\nabla s\|_2^2\le 2kY\|\partial_d s\|_2\), hence \(\|\nabla s\|_2\le 2kY\). For \(\chi=\arg(\bar pU)\), the signed pushforward of \(J\cdot\nabla\chi\) by \(\chi\) is uniform with total mass \(T\). Indeed \(\operatorname{div}J=0\) for the zero-extended current and \(\int_C J=0\). Test conservation with a periodic function of \(\chi\) cut off where \(\rho\) tends to zero. The cutoff error is bounded by a constant times \(\int_{0<\rho<2\epsilon}|\nabla U|^2\), which tends to zero. The pushforward annihilates derivatives of periodic tests, giving the asserted uniformity including when \(T=0\). [Signed flux identity](../signed-phase-flux-in-scattered-excursions.md)

The angular average of \(s/\rho=(-\cos\chi)_+\) is \(1/\pi\). In the amplitude equation \(-\Delta\rho=k^2\rho-|J|^2/\rho^3\), test with \(s\). Together these identities give
\[
 T/\pi=k^2\int_A s\rho-\int_A\nabla s\cdot\nabla\rho
                    -k\int_A (s/\rho)J\cdot d .
\]
The test is valid across interior zeros and at a variational Dirichlet wall. Insert the same amplitude cutoff in \(s\), use \(s\le\rho\) to bound the differentiated-cutoff term by the vanishing energy integral, and let \(\epsilon\downarrow0\). Equivalently the cutoff amplitude equation follows by testing the two real weak equations against their unit radial vector times the cutoff test. The three terms after division by \(k^2\) are bounded above by \(m,\ 2Y\sqrt{1-t},\ X\sqrt t\), respectively. Cauchy–Schwarz on the last two numbers proves (2).

## An axial estimate without cutting the chamber into slabs

Keep \(0<\tau<1\) free. On the favorable half of the phase circle, \(|\chi|\le\pi/2\), put \(v(\chi)=-\tau\tan(\tau\chi)\). Continue \(v\) linearly on the other half-circle from \(-B\) back to \(B\), where \(B=\tau\cot((1-\tau)\pi/2)\). This bounded periodic Lipschitz function satisfies \(-v'-v^2=\tau^2\) on the favorable half. Its slope on the opposite half is \(2B/\pi\). On the whole circle \(v'\ge-(\tau^2+B^2)\).

Expand \(\int_C|\partial_d\rho+kv(\chi)\rho|^2\ge0\) and integrate its cross term by parts. Since \(\nabla\chi=J/\rho^2-kd\) off the zeros,
\[
 \int_C|\partial_d\rho|^2
 \ \ge\ k^2\int_C(-v'-v^2)\rho^2+
                      \int_C v'\frac{|J|^2}{\rho^2}.
\]
Here \(\int_CJ\cdot\nabla v(\chi)=0\) replaces \(k\int_C v'J\cdot d\) by the last term. One may multiply by the amplitude cutoff in both integrations, or integrate the directional derivative of the compactly supported Sobolev product \(\rho^2v(\chi)\). At an angular corner the gradient of \(\chi\) vanishes almost everywhere on its level set, so the same bounded choice of derivative works throughout the identity. At the endpoints of the favorable half take the favorable one-sided derivative. It follows that
\[
 \frac{\|\partial_d\rho\|_2^2}{k^2}
 \ \ge\ \tau^2-(\tau^2+2B/\pi+B^2)m-(\tau^2+B^2)t .              \tag{3}
\]

Write \(z=(v_k/|C|)^{2/n}\) and \(\eta=(z/n)^{n/(n-1)}\). Stretch \(C\) in direction \(d\) by \(1/\sqrt\eta\). Faber–Krahn on the stretched set gives
\[
 \eta\|\partial_d\rho\|_2^2+\|\nabla_{d^\perp}\rho\|_2^2
                    \ \ge\ k^2 z\eta^{1/n}.
\]
Since \(z\eta^{1/n}-\eta=\gamma\), adding the remaining axial energy from (3) shows
\[
 \gamma\ \le\ 1-\tau^2+(\tau^2+2B/\pi+B^2)m+B^2 t .
\]
Take \(\tau=1-\gamma/3\), using \(0<\gamma\le1\). Then \(B\le 6/(\pi\gamma)\), \(\gamma^2(\tau^2+2B/\pi+B^2)\le1+48/\pi^2<6\), and \(\gamma^2B^2<4\). Hence \(\gamma^3/3\le6m+4t\). By (2), \(t\le3\pi\sqrt m\), so \(\gamma^3\le132\sqrt m\). This proves the mass claim. Free heat-kernel domination applied to the Dirichlet eigenfunction gives \(\|\rho\|_\infty^2\le H_n k^n\) at unit mass, proving the volume claim. [Faber–Krahn inequality](https://talus.maths.usyd.edu.au/u/daners/publ/abstracts/krahn/krahn.pdf) · [Dirichlet heat-kernel estimates](https://arxiv.org/abs/1410.1816)

If a planar chamber fits in a strip of transverse width \(W\), the same estimates hold with \(\gamma\) increased to \(\max(\gamma,\pi^2/(kW)^2)\). In fact the transverse slice Poincaré inequality gives \(\|\nabla_{d^\perp}\rho\|_2^2\ge\pi^2/W^2\) and hence the same inequality before choosing \(\tau\), with \(\pi^2/(kW)^2\) on its left. More generally any certified lower bound for \(\sup_{0<e\le1}\{\lambda_1(-e\,\partial_d^2-\Delta_{d^\perp},C)/k^2-e\}\) can replace \(\gamma\) if larger. This follows from (3) by the same split of the axial energy. The supremum is at most one by testing with \(\rho\).

## A sharp mass scale at small phase energy

If \(t\le\gamma^3/24\), the intermediate estimate \(\gamma^3/3\le6m+4t\) already gives \(m\ge\gamma^3/36\). In the general normalization \(t=T/(k^2M)\). The power three in this conditional **mass** bound is optimal, including for two independent quadratures in a connected nonzero chamber.

Here is a check using the rectangular doublet from the earlier quadrature test. Work at \(k=1\), choose an integer \(N\ge3\) sufficiently large, and put \(b^2=3/(4N^2+3n-7)\), \(a^2=1-(n-1)b^2\). The box has axial interval \((0,2\pi/a)\) and \(n-1\) transverse intervals \((0,\pi/b)\). Multiply both functions below by \(\prod_{j=3}^n\sin(bx_j)\), with empty product one:
\[
 f=\sin(ax_1)\sin(bx_2),\qquad g=\sin(ax_1/2)\sin(Nbx_2).
\]
They have Dirichlet eigenvalue one. For \(U=f+i\epsilon g,\ \epsilon>0\), their common interior zeros are the finitely many codimension-two slices \(x_1=\pi/a,\ x_2=j\pi/(Nb)\), \(1\le j<N\). Removing them leaves the nonzero chamber connected. The restricted modes have zero Dirichlet trace there by signed truncation. At each fixed \(N\), \(t\to0\) as \(\epsilon\downarrow0\), by dominated convergence using \(|J|^2/\rho^2\le |\nabla f|^2+|\nabla g|^2\) for \(\epsilon\le1\).

For the carrier \(p=e^{i(x_1-\pi/2)}\), the limiting opposed mass fraction is
\[
 m_0=\frac{1}{\pi}\sum_{j=1}^2\int_0^{j\pi(1-a)}\sin^2 s\,ds
          \ \sim\ 3\pi^2(1-a)^3 .
\]
Indeed \(f\sin x_1<0\) on the two axial intervals \((j\pi,j\pi/a)\) when \(a>2/3\). Outside their finitely many endpoints the sign converges almost everywhere as \(\epsilon\downarrow0\). Now \(\gamma\) has order \(b^2\) and \(1-a\sim(n-1)b^2/2\). Choosing \(\epsilon\) separately at each \(N\) gives \(t\le\gamma^3/24\) and \(m\le2m_0=O(\gamma^3)\). These local modes establish sharpness for mass in the stated phase-energy regime. Realization by a traveling wave radiating from a physical obstacle remains open. [Original rectangular doublet](169-chamber-phase-mass.md) · [Numerical controls](317-opposed-check.py)

## Consequence for the first measurement

Let \(P\) bound, on every possible finite-list witness, the volume in the common hidden region \(H_F\) on which \(|U-p|>1\). Set \(\beta=12/(n-1)\) and \(c=[(n-1)n^{-n/(n-1)}]^6/(132^2 H_n)\). For \(b\ge1\) disjoint chambers on one witness, add (1) and use convexity of \(x^{-\beta}\) to obtain
\[
                   k^n P\ \ge\ c\,b^{1+\beta}(v_k/|H_F|)^\beta .   \tag{4}
\]
When \(k^nP<c(v_k/|H_F|)^\beta\) this excludes even one chamber on a witness and gives uniqueness for that datum. For a list of length \(L\), one may take \(b=\lceil\log_2 L\rceil\) in (4) if \(L\ge2\). Among \(L_c\ge2\) connected candidates one can take \(b=L_c-1\). This counts the field of a single actual candidate. A bound verified solely in the unbounded common exterior does not bound \(P\) on a hidden continuation. [Finite-list witness](../../finite_list_short.tex#L164)

There is also an absolute pressure consequence on a particular chamber. On \(A\), \(|U-p|^2-1=\rho^2+2s\), so the integrated positive excess is at least \(M\gamma^6/132^2\). A subset of volume at least \(\gamma^6/(2\cdot132^2 H_n k^n)\) even satisfies \(|U-p|^2>1+M\gamma^6/(2\cdot132^2|C|)\), by discarding points where \(\rho^2\) is below that threshold. An actual entrance moment or an observed ball supplies a lower bound for \(M\). For \(h\le t\) from a measured patch one may also use the mass lower bound \(((\sqrt{4-3h+4h/\pi}-\sqrt{4-3h})/2)^2\) obtained from (2). [Entrance moments](../../finite-list/finite_list.tex#L1428) · [Observed phase energy and total mass ceiling](314-superlevel-winding.md)

The estimate applies to a chamber with primitive winding and even to real Dirichlet modes. There is still no general upper bound on \(P\) below the cost of one chamber, and the explicit size range for one-wave uniqueness stays at \(kR\le2.3006\). [Current one-wave certificate](315-native-radius.md)

# Nonzero local Helmholtz fields on two genuine intersecting circles

The all-frequency one-traveling-wave exclusions at planar crossing angles [sixty degrees](soft-sixty-degree-circles.md) and [forty-five degrees](soft-fortyfive-degree-circles.md) use independence of the two real phases. This distinction is necessary. In the surviving symmetric geometries the discrete necessary parameters in those notes actually yield a nonzero real analytic Helmholtz germ vanishing on both circular arcs. In particular one cannot exclude every such circular crossing by a universal nonexistence statement for just one real solution.

Write \(p_0,p_1\) for the two circle intersections. The geometric parameter in the previous calculations is \(t=k^2|p_0-p_1|^2\), because \(F(w)=p_0+Aw/(1-bw)\) sends infinity to \(p_1=p_0-A/b\). Set \(q=3\) or 4 and take the symmetric surviving ray arrangement at \(\pm\beta\), \(\beta=\pi/(2q)\), after the normalization \(w\leftarrow bw\). In physical space these are equal circles with their common chord along the bisector of the acute angle. Such pairs exist at every prescribed chord length: take endpoints on a common line, draw the two tangent directions at the first endpoint making angles \(\pm\beta\) to that line, and take the unique circle through both endpoints tangent to each direction. Both supporting circles are finite because neither tangent is the chord.

**Classification.** For each \(n\in q\mathbb N\) there is a one-dimensional real space of local germs of order \(n\) at each of the following parameters, and the full real space then has dimension one.

- For \(q=3\) the parameter is \(t=6(n^2+6n+7)\). The first case has \(n=3\) and \(t=204\).
- For \(q=4\) there are two parameters, the two roots of \(Q_{\sqrt2}(n(n+8),t)\) in the forty-five-degree note. Both roots are positive and distinct, since their sum and product are positive and their discriminant has all three positive coefficients \((866+696\sqrt2), (23780+18384\sqrt2), (170754+117016\sqrt2)\) in descending powers of \(x=n(n+8)\).

Different orders have disjoint parameter lists by the two obstruction calculations. At all other geometries/parameters for these crossing angles there is no nonzero real analytic germ. These locally constructed solutions are not given incident scattering fields.

## 1. Resolve the subsequent compatibility equations

In the symmetric Möbius chart the potential \(V=t|1-w|^{-4}\) is real analytic and even under complex conjugation. Retain the parity of the leading harmonic \(r^n\sin(n(\theta-\beta))\). Seek a real analytic solution with angular homogeneous rows \(P_m(\theta)\) of degree \(m\), \(m\ge n\), using trigonometric polynomials of frequencies \(h\equiv m\pmod2\), \(|h|\le m\), of this same parity. Define rows by solving

\[
 (\partial_\theta^2+m^2)P_m
       =-\sum_{a=0}^{m-n-2}V_a P_{m-2-a}
\]

and imposing \(P_m(\beta)=0\). Parity supplies the other ray. All forcing frequencies have absolute value at most \(m-2\). The unique zero-top-frequency particular solution follows by dividing each Fourier coefficient by \(m^2-h^2\). At \(m\not\equiv n\pmod{2q}\) add the unique homogeneous trigonometric term of that parity to set the upper-ray value to zero. Its upper-ray magnitude as a unit harmonic is at least \(\sin(\pi/(2q))\), since the angular lattice is finite. At \(m\equiv n\pmod{2q}\) this term is zero on both rays automatically; the particular solution's upper-ray trace must vanish, and the top harmonic amplitude at \(m\) remains free.

Start with the chosen nonzero top harmonic at order \(n\). The obstruction at \(n+2q\) vanishes by the selected parameter. For each subsequent resonance \(m>n\), choose its free amplitude *by enforcing the equation at \(m+2q\)*. Indeed its contribution to that future compatibility is exactly the previously computed obstruction \(R_q(m,t)\) for a unit seed at order \(m\), up to a sign and nonzero fixed normalization of the upper trace. This follows by linearity, since there are no intermediate resonances of the same parity. Multiples of \(2q\) change \(\sin(m\theta-m\beta)\) relative to the fixed parity carrier by only a sign. At our fixed parameter \(R_q(m,t)\ne0\) for every \(m>n\) by the different-order separation. Moreover

\[
 |R_q(m,t)|\ge c_{q,t,n}/m\qquad
 (m\equiv n\pmod{2q},\ m>n).
\]

For \(q=3\) this follows from its explicit rational formula with leading term \(-3t/(2m)\); for \(q=4\) it follows from the leading term of \(-t m(m+4)Q_{\sqrt2}(m(m+8),t)/(16D_7(m))\), namely \(-(2+\sqrt2)t/m\). A finite number of initial nonzero values can be absorbed into \(c\). Thus the formal solution exists at every degree, with its resonant amplitudes uniquely determined by looking one period ahead.

## 2. The formal construction is convergent

Use the sum of absolute angular Fourier coefficients as row norm \(X_m\). It is multiplicative as an upper bound, controls a point trace, and \(\|V_a\|\le C L^a\) for some fixed \(C,L>1\) by the explicit Taylor expansion. The particular-inverse norm is at most \(1/[4(m-1)]\) for \(m\ge2\), because \(|h|\le m-2\). The nonresonant upper-ray correction only increases the row norm by a constant factor. It follows that each nonresonant row is bounded by

\[
 X_m\le \frac{C_0}{m}\sum_{\ell<m} L^{m-\ell} X_\ell .
\]

For a resonant \(m>n\) temporarily set its free amplitude to zero, retaining the actual particular row. Compute the next \(2q-1\) nonresonant rows and the particular upper trace at \(m+2q\). There are a fixed finite number of intervening steps. Repeated substitution of the preceding bound (discarding the harmless denominators at these intervening steps) gives for that trace

\[
 |H^0_{m+2q}|\le \frac{C_1}{m}\sum_{\ell<m} L^{m-\ell}X_\ell .
\]

The \(1/m\) comes from the final particular inverse, and the constants absorb the fixed factors \(L^{2q}\) and the finite number of substitutions involving provisional rows. Dividing by \(|R_q(m,t)|\ge c/m\) to cancel this obstruction bounds the chosen harmonic amplitude by \(C_2\sum_{\ell<m} L^{m-\ell}X_\ell\). The existing particular row satisfies the same bound. Recompute the subsequent regular rows using this chosen amplitude. Induction thus gives the common estimate \(X_m\le C_3\sum_{\ell<m} L^{m-\ell}X_\ell\). Dividing by \(L^m\) and using a geometric-series induction yields \(X_m\le C_4 B^m\) for a fixed finite \(B\).

Every \(r^m P_m(\theta)\) is a homogeneous polynomial in \((w,\bar w)\), since the frequencies have the stated parity and absolute bounds. The angular coefficient norm is also an upper bound for the sum of its monomial coefficients in these two variables. The resulting series converges absolutely for small independent \(|w|,|\bar w|\), with derivative convergence on smaller polydisks. It solves the prescribed PDE, vanishes on both rays and has the nonzero chosen leading term. Pulling back by the regular Möbius chart gives the stated real analytic Helmholtz solution on two genuine circular arcs.

**What worked.** Every higher-order constraint determines the preceding free resonant coefficient. Its apparent linear loss in the order is canceled by the particular Helmholtz inverse in the future equation. **Where it stops.** A local real germ alone does not meet a physical plane wave's two-independent-phase condition or supply a global radiating collision.

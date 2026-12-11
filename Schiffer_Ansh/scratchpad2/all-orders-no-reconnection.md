# No reconnection of a common planar Helmholtz divisor, at any order

Let \(u,v\) be jointly real analytic in a real parameter \(s\) and in two spatial variables near the origin. Suppose
\[
                   \Delta u+q u=\Delta v+q v=0
\]
with the same real analytic \(q\), \(q(0,0)\ne0\). Assume the two spatial germs at \(s=0\) are linearly independent over the reals. Let \(g\) be a common real analytic factor of the two functions in **all three variables**, with spatial order \(m\ge2\) on the central slice at the origin.

**Theorem.** Locally, on every nearby real slice, the zero set of \(g\) consists of \(m\) analytic arcs with distinct tangents through a single real analytic moving center. The arcs vary analytically with the parameter. No upper bound on the orders of \(u,v\) relative to \(m\) is needed.

The [full-order argument](frequency-interval-investigation.md) and the [two-line argument](double-crossing-chebyshev.md) suggest comparing the first forced mixed terms in the two equations. Here we use all cycles of a finite bipartite graph and the polynomiality of the Newton sums of the common factor. Each gives one side of an orthogonality contradiction.

## 1. First scale of a splitting

The degree \(m\) initial spatial form of \(g(0,\cdot)\) divides a nonzero real harmonic homogeneous polynomial in the plane. Thus it is a product of distinct real lines. Its two first partial derivatives are linearly independent as homogeneous forms of degree \(m-1\): otherwise the form depends on just one linear coordinate. Choose two real linear functionals on forms of degree \(m-1\) giving an invertible matrix on these derivatives. By the real analytic implicit function theorem translate the spatial origin to a moving center where both functionals annihilate the degree \(m-1\) Taylor term of \(g\). The Laplacian is unchanged.

If all terms of degree below \(m\) vanish identically along this center, the result follows. Indeed the leading form retains its simple angular roots. Divide by the \(m\)-th power of signed polar radius and apply the analytic implicit function theorem at those roots, pairing opposite rays using signed radius. Compactness of the angular circle excludes additional branches.

Otherwise write \(g_j(s)\) for its degree \(j\) spatial homogeneous term after translation, and put
\[
       \frac ab=\min_{j<m,\ g_j\not\equiv0}
                    \frac{\operatorname{ord}_s g_j}{m-j}
\]
with positive integers \(a,b\). Set \(s=\tau^b\), scale the two spatial variables by \(\tau^a\), and divide \(g\) by \(\tau^{am}\). The initial polynomial \(G\) of the scaled factor \(G_\tau\) has degree \(m\), has at least one nonzero lower term, and its degree \(m-1\) part satisfies the two centering conditions. Complexify spatial coordinates to independent \(z=x+iy,\ w=x-iy\). Rotate the physical axes so one of the top lines is \(w=z\). The top lines are \(w=\zeta_i z,\ 1\le i\le m\), with \(\zeta_1=1\), \(|\zeta_i|=1\), and distinct slopes. The centering conditions still annihilate the degree \(m-1\) part and remain independent on the complex translation derivatives after this change of coordinates. Normalize \(G\) to be monic in \(w\).

Scale the two solutions in the same coordinates. Divide out their lowest powers of \(\tau\) and take parameter-dependent linear combinations so the two initial polynomials are independent. This elementary elimination terminates: a nonzero two-by-two minor of spatial coefficients of the original pair at the center has finite order after scaling. Whenever the initial polynomials are proportional, subtract a constant multiple and divide out the resulting positive power of \(\tau\), strictly decreasing the order of the corresponding minor. Divisibility by \(G_\tau\) persists, since this factor has \(\tau\)-order zero. Every scaled Taylor series used here has polynomial coefficients at fixed order in \(\tau\), and converges near \(\tau=0\) on each fixed compact set in scaled space.

For \(L=2a\) the scaled equation is
\[
                U_{zw}+\tau^L p_\tau U=0,\qquad p_0=q(0,0)/4\ne0 .
\]
In particular the two initial polynomials have the form \(U_0=A(z)-B(w)\) and \(V_0=C(z)-D(w)\), both divisible by \(G\). A nonzero such polynomial has degree at least \(m\), with the highest degrees in both variables equal since the leading form vanishes on \(w=z\). Their leading coefficients coincide in the pure functions. If the two total degrees agree, subtract a multiple to cancel the highest degrees. By independence we can therefore assume the pure functions monic, with degrees \(n\) in \(U_0\), \(N>n\) in \(V_0\). In particular
\[
                \zeta_i^n=\zeta_i^N=1\qquad(1\le i\le m).
\]

## 2. The first nonlinear displacement is orthogonal to two characters

Near infinity the roots of \(G(z,w)\) as a polynomial in \(w\) are analytic Laurent branches
\[
                     w_i(z)=\zeta_i z+c_i+O(z^{-1}).
\]
This follows by using \(1/z\) and \(w/z\) at each simple top slope. Since \(A(z)=B(w_i(z))\), comparison of degree \(n-1\) gives
\[
                    c_i=(a_{n-1}\zeta_i-b_{n-1})/n ,
\]
where \(a_{n-1},b_{n-1}\) are the corresponding coefficients in \(A,B\). These offsets are precisely a common translation of the top lines. The degree \(m-1\) term of \(G=\prod_i(w-w_i(z))\) consequently belongs to the span of the two translation derivatives. The centering conditions force that term to be zero. Evaluating it on each distinct top line gives \(c_i=0\).

There is a first correction shared in order by at least one branch,
\[
               w_i(z)=\zeta_i z+\Delta_i z^r+O(z^{r-1}),
               \qquad 1-m\le r\le-1,\quad \Delta\ne0.                \tag{1}
\]
Indeed if all corrections were \(O(z^{-m})\), the product would have only its homogeneous term, contradicting the choice of scale. The \(j\)-th Newton sum of all \(m\) roots is a polynomial in \(z\). For \(1\le j\le-r\), the negative power \(z^{j-1+r}\) has coefficient \(j\sum_i\zeta_i^{j-1}\Delta_i\), since (1) uses the first correction. Taking \(j=1,-r\) gives
\[
                  \sum_i\Delta_i=0,\qquad
                  \sum_i\overline{\zeta_i^{\,r+1}}\Delta_i=0 .       \tag{2}
\]
Thus \(\Delta\) is Hermitian-orthogonal to the span of the vectors \(1\) and \((\zeta_i^{\,r+1})_i\), even when these coincide.

## 3. Actual cycles on the initial algebraic curve

Let \(H\) be the finite multiplicative group generated by the slopes. For a large positive real \(X\) take inverse branches
\[
 A(z_\gamma)=X^n,\quad z_\gamma=\gamma X+O(1),
 \qquad B(w_\eta)=X^n,\quad w_\eta=\eta X+O(1),\qquad \gamma,\eta\in H .
\]
They exist by inversion at infinity. Take a bipartite graph with left and right vertices indexed by \(H\) and oriented edges
\[
                           \gamma\longrightarrow\gamma\zeta_i.
\]
Each edge is an actual point \((z_\gamma,w_{\gamma\zeta_i})\) of \(G=0\): the branch \(w_i(z_\gamma)\) solves the required \(B\)-equation and has that leading slope, so it equals this root. Both partial derivatives of \(G\) are nonzero at every such point for large \(X\), by the simple top slopes. The graph is connected since the slope 1 is present.

Write \({\cal S}\) for the signed sum along any fixed closed walk, with positive sign in the indicated orientation. Begin at a left vertex \(\gamma_0\). For this fixed \(X\) deform the walk onto \(G_\tau=0\), holding the initial \(z_{\gamma_0}\) fixed. Solve alternately for the next \(w\) at a given \(z\), then for the next \(z\) at that \(w\), always near the old points. The implicit function theorem supplies these steps. Only consecutive vertices are identified in the deformation; the final left coordinate \(z_{\rm end}(\tau)\) need not return exactly to its start.

Let \(J\) be the double primitive from 0 in both coordinates. By the equation,
\[
             U=A_\tau(z)-B_\tau(w)-\tau^L p_0 JU_0+O(\tau^{L+1}),
\]
where the pure functions at \(\tau=0\) are \(A,B\), up to a common constant. Take the signed sum on the deformed walk. The pure terms telescope, and the zeros give
\[
 A_\tau(z_{\gamma_0})-A_\tau(z_{\rm end}(\tau))
             =\tau^L p_0{\cal S}JU_0+O(\tau^{L+1}).
\]
Since \(A'(z_{\gamma_0})\ne0\), the endpoint displacement is \(O(\tau^L)\). Comparing the identical displacement for \(V\) yields the exact identity for every sufficiently large fixed \(X\)
\[
                   \frac{{\cal S}JU_0}{A'(z_{\gamma_0})}
                    =\frac{{\cal S}JV_0}{C'(z_{\gamma_0})}.          \tag{3}
\]
No estimate uniform in \(X\) for the \(\tau\)-expansion has been used.

## 4. The cycle identity gives the opposite inclusion

On the branch \(w=w_i(z)\),
\[
 JU_0=w\int_0^z A(t)\,dt-z\int_0^w B(t)\,dt.
\]
Use \(B(w_i)=A\) and integrate by parts. Up to constants of integration times \(z\) or \(w_i\), this becomes
\[
             z\int^z w_i(t)A'(t)\,dt-w_i(z)\int^z t A'(t)\,dt .
\]
The contributions from \(w_i(t)=\zeta_i t\) cancel exactly. The first remaining term is
\[
      JU_0(z,w_i(z))=
             n\left(\frac1{n+r}-\frac1{n+1}\right)
                         \Delta_i z^{n+r+1}+o(|z|^{n+r+1}).         \tag{4}
\]
Here \(n+r\ge1\), so linear terms and any lower primitive terms are harmless. The formula holds as well with \(N,C,D\) replacing \(n,A,B\). It depends on the actual branch displacement, including when the two polynomial inversions share many earlier coefficients.

Divide (3) by \(X^{r+2}\) and let \(X\to\infty\). Since \(\gamma^n=\gamma^N=1\) on \(H\), formula (4) gives
\[
 \gamma_0\left(\frac{1-r}{(n+r)(n+1)}
          -\frac{1-r}{(N+r)(N+1)}\right)
                         {\cal S}(\gamma^{r+1}\Delta_i)=0.
\]
The prefactor is nonzero. Thus the edge values \(\gamma^{r+1}\Delta_i\) have zero signed sum around **every** closed walk. They are differences of vertex potentials, by integrating from one base vertex. For some functions \(P,Q\) on \(H\) this means
\[
                \gamma^{r+1}\Delta_i=P(\gamma)-Q(\gamma\zeta_i).
\]
Multiply by \(\gamma^{-r-1}\) and average over \(H\). The change of variable \(\eta=\gamma\zeta_i\) gives
\[
                          \Delta_i=P_*-\zeta_i^{\,r+1}Q_*
\]
for constants \(P_*,Q_*\). This puts \(\Delta\) in precisely the span excluded by (2), a contradiction.

Hence no first scale of splitting exists. The analytic moving center in §1 carries all \(m\) arcs for every nearby slice, proving the theorem.

## Consequence for the one-wave problem

In the [frequency-interval transport argument](frequency-interval-investigation.md), at a regular parameter of the spatial Laurent map the common analytic divisor cannot reconnect through any singularity. The hypothesis on the value of the elliptic coefficient is essential to the displacement comparison (3). At critical parameters of the Laurent map that coefficient is zero. The theorem also does not address loss of embeddedness of a projected curve on different sheets, or an isolated matching frequency without a joint parameter-dependent divisor.
